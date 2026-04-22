#!/usr/bin/env python
"""Standalone SNPE-C trainer for Delta GPU — multi-round atomic loss.

Reads a ``manifest.json`` listing N rounds, each with its own ``theta_rK.pt``,
``x_rK.pt``, and a ``proposal`` tag. Round 1 proposes from the (throwaway MVN)
prior; rounds 2+ propose from ``DirectPosterior(prev_estimator, prior, x=obs)``.

Manifest schema::

    {
      "num_rounds": 4,
      "obs_transformed": [...],                 # (n_obs,) list[float]
      "npe_config": {"hidden_features": 256, ...},
      "rounds": [
        {"theta_file": "theta_r1.pt", "x_file": "x_r1.pt", "proposal": "prior"},
        {"theta_file": "theta_r2.pt", "x_file": "x_r2.pt",
         "proposal": "posterior_from_round_1"},
        ...
      ]
    }

All per-round ``theta`` tensors are in log-space, ``x`` tensors in copula-space,
same as :mod:`train_npe_delta` expects. The throwaway MVN prior is fit from
the round-1 theta (so rounds 2+ share the same prior footprint for proposal
conditioning — sbi needs the same prior object across append_simulations calls).
"""
import argparse
import json
import threading
import time
from pathlib import Path

import torch
from sbi.inference import NPE
from sbi.neural_nets import posterior_nn


def _fit_mvn_prior(theta: torch.Tensor, device: str) -> torch.distributions.MultivariateNormal:
    """Moment-match an MVN to log-theta. Same recipe as ``train_npe_delta``."""
    return torch.distributions.MultivariateNormal(
        theta.mean(0).to(device),
        torch.diag(theta.var(0).to(device) + 1e-6),
    )


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--manifest", required=True)
    ap.add_argument("--input-dir", required=True,
                    help="Directory containing per-round theta/x tensors.")
    ap.add_argument("--output-dir", required=True)
    ap.add_argument("--device", default=None)
    ap.add_argument("--seed", type=int, default=2025)
    args = ap.parse_args()

    device = args.device or ("cuda" if torch.cuda.is_available() else "cpu")
    torch.manual_seed(args.seed)

    in_dir = Path(args.input_dir)
    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)

    manifest = json.loads(Path(args.manifest).read_text())
    rounds = manifest["rounds"]
    num_rounds = manifest.get("num_rounds", len(rounds))
    if num_rounds != len(rounds):
        raise ValueError(f"manifest num_rounds={num_rounds} disagrees with rounds list length {len(rounds)}")

    cfg = manifest["npe_config"]
    max_epochs = int(cfg.get("max_epochs", 80))
    obs_vec = torch.tensor(manifest["obs_transformed"], dtype=torch.float32).to(device)
    obs_for_posterior = obs_vec.unsqueeze(0)  # (1, n_obs) for set_default_x

    print(f"[train] device={device}  rounds={num_rounds}", flush=True)
    if device == "cuda":
        props = torch.cuda.get_device_properties(0)
        print(f"[train] gpu: {torch.cuda.get_device_name(0)}  vram={props.total_memory/1e9:.1f}GB",
              flush=True)

    # Fit throwaway MVN prior from round-1 theta. Kept constant across all rounds
    # so proposal objects all share the same prior footprint — required by sbi
    # for multi-round append_simulations to compose a valid atomic loss.
    theta_r1 = torch.load(in_dir / rounds[0]["theta_file"], weights_only=False)
    prior = _fit_mvn_prior(theta_r1, device)

    de = posterior_nn(
        model="nsf",
        hidden_features=int(cfg["hidden_features"]),
        num_transforms=int(cfg["num_transforms"]),
        num_bins=int(cfg["num_bins"]),
    )
    inference = NPE(prior=prior, density_estimator=de, device=device)

    # Build an internal registry of estimators-by-round so "posterior_from_round_K"
    # proposals can be constructed lazily. Only the *previous* round's estimator
    # is used as proposal for round K; earlier ones are recorded for provenance.
    prev_posterior = None

    round_wall: list[float] = []
    per_round_epochs: list[int] = []
    per_round_best_val: list[float] = []

    for k, rd in enumerate(rounds, start=1):
        theta_k = torch.load(in_dir / rd["theta_file"], weights_only=False)
        x_k = torch.load(in_dir / rd["x_file"], weights_only=False)
        prop_tag = rd.get("proposal", "prior")
        print(f"[train] round {k}/{num_rounds}: theta={tuple(theta_k.shape)}  "
              f"x={tuple(x_k.shape)}  proposal={prop_tag}", flush=True)

        if prop_tag == "prior" or prev_posterior is None:
            proposal = prior
        elif prop_tag.startswith("posterior_from_round_"):
            # Use the most recent round's posterior as the proposal, regardless
            # of which specific round the tag points to. Sequential SNPE-C only
            # needs the *immediately* preceding proposal — earlier rounds'
            # samples are already accounted for via the data in the inference
            # object's round accumulator.
            proposal = prev_posterior.set_default_x(obs_for_posterior)
        else:
            raise ValueError(f"round {k}: unknown proposal tag {prop_tag!r}")

        inference = inference.append_simulations(theta_k, x_k, proposal=proposal)

        # Progress poll across all rounds. sbi restarts its summary on train(),
        # so per-round losses overwrite the accumulator; we snapshot at the end.
        stop = threading.Event()

        def _poll() -> None:
            t0 = time.time()
            last = 0
            while not stop.wait(5.0):
                tl = inference._summary.get("training_loss", [])
                vl = inference._summary.get("validation_loss", [])
                n = len(tl)
                if n > last:
                    last = n
                    print(
                        f"[train r{k}] epoch {n}/{max_epochs}  "
                        f"train={tl[-1]:.4f}  val={vl[-1]:.4f}  "
                        f"elapsed={time.time()-t0:.1f}s",
                        flush=True,
                    )

        t = threading.Thread(target=_poll, daemon=True)
        t.start()
        t_start = time.time()
        try:
            estimator = inference.train(
                training_batch_size=int(cfg["batch_size"]),
                max_num_epochs=max_epochs,
                show_train_summary=True,
            )
        finally:
            stop.set()
        wall = time.time() - t_start
        round_wall.append(wall)

        tl = list(inference._summary["training_loss"])
        vl = list(inference._summary["validation_loss"])
        best_val = float(inference._summary["best_validation_loss"][-1])
        per_round_epochs.append(len(tl))
        per_round_best_val.append(best_val)

        # Save per-round learning curve so convergence plots can reassemble
        # the training trajectory across rounds.
        lc_path = out / f"learning_curve_r{k}.csv"
        with open(lc_path, "w") as f:
            f.write("epoch,train_loss,val_loss\n")
            for i, (tr, va) in enumerate(zip(tl, vl)):
                f.write(f"{i+1},{tr},{va}\n")

        print(f"[train r{k}] done  epochs={len(tl)}  best_val={best_val:.4f}  wall={wall:.1f}s",
              flush=True)

        # Build the posterior for this round; next iteration will use it as
        # the proposal. Also save the estimator to disk so laptop-side can
        # reconstruct a DirectPosterior for sampling / diagnostics.
        posterior = inference.build_posterior()
        prev_posterior = posterior

        # Always write the latest estimator; overwrite as we go so crashes
        # leave the most recent one on disk. Also snapshot per-round copies.
        cpu_est = estimator.to("cpu")
        torch.save(cpu_est, out / "density_estimator.pt")
        torch.save(cpu_est, out / f"density_estimator_r{k}.pt")
        estimator = estimator.to(device)

    metrics = {
        "num_rounds": num_rounds,
        "best_val_loss_per_round": per_round_best_val,
        "best_val_loss": per_round_best_val[-1],
        "epochs_per_round": per_round_epochs,
        "wall_seconds_per_round": [round(w, 1) for w in round_wall],
        "wall_seconds": round(sum(round_wall), 1),
        "device": device,
        "gpu_name": torch.cuda.get_device_name(0) if device == "cuda" else None,
        "n_params": int(theta_r1.shape[1]),
        "n_obs": int(obs_vec.numel()),
        "hidden_features": int(cfg["hidden_features"]),
        "num_transforms": int(cfg["num_transforms"]),
        "num_bins": int(cfg["num_bins"]),
        "batch_size": int(cfg["batch_size"]),
        "max_epochs": max_epochs,
        "n_train_per_round": [
            int(torch.load(in_dir / rd["theta_file"], weights_only=False).shape[0])
            for rd in rounds
        ],
    }
    (out / "metrics.json").write_text(json.dumps(metrics, indent=2))
    print(f"[train] all rounds done  total_wall={sum(round_wall):.1f}s  "
          f"final_best_val={per_round_best_val[-1]:.4f}", flush=True)


if __name__ == "__main__":
    main()
