"""Score the model on treatment CONTRASTS rather than levels.

    python -m workflows.run_contrast_score [--vpop-weights figures/vpop_shrunk] [--out ...]

Reads the same simulation pool the VPop and the SBI audit read, derives every readout that
was measured in two or more treatment arms, and scores the model's treatment effect against
the observed one -- computing the model's effect BOTH paired (its intrinsic, noise-free
mechanism) and between-group (under the data's own 9-vs-10-patient sampling design, so the
comparison is like for like).

Read `data_shows_effect` first. Where it is False the published sample sizes cannot resolve
the contrast at all, and a model "miss" there is not evidence of anything.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from workflows.contrast_score import derive_contrasts, score_contrasts
from workflows.run_vpop import DEFAULT_CLASSIFIER, load_cloud, select_observables
from workflows.run_config import DEFAULT_SCENARIOS as SCENARIOS


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", default="figures/contrast_score")
    ap.add_argument("--seed", type=int, default=2025)
    ap.add_argument("--reps", type=int, default=2000)
    ap.add_argument("--classifier-dir", default=DEFAULT_CLASSIFIER,
                    help="restriction classifier; '' to skip the plausibility filter")
    ap.add_argument("--vpop-weights", default="",
                    help="dir with prevalence_weights.csv; score the WEIGHTED cloud instead "
                         "of the raw prior-predictive one")
    ap.add_argument("--anchor-theta-hash", default="newest",
                    help="pool θ-hash, or 'newest' (default) for the freshest by mtime")
    args = ap.parse_args()

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    pd.set_option("display.width", 250)

    scenarios = list(SCENARIOS)
    anchor = args.anchor_theta_hash
    if anchor == "newest":
        from workflows.emulator import newest_pool_hash
        from workflows.run_vpop import MODEL_VERSION
        anchor = newest_pool_hash("baseline_no_treatment", MODEL_VERSION)
        print(f"--anchor-theta-hash newest → {anchor}")
    theta, param_names, obs_frames = load_cloud(scenarios, anchor_theta_hash=anchor)
    sim_obs, obs_names, observed, n_obs = select_observables(scenarios, obs_frames)

    keep = np.isfinite(sim_obs).all(axis=1)
    if args.classifier_dir:
        from qsp_inference.inference.restriction import RestrictionClassifier

        clf = RestrictionClassifier.load(args.classifier_dir)
        keep &= np.asarray(
            clf.accept_named(theta, param_names, threshold=0.5), dtype=bool
        )
    sim_c = sim_obs[keep]
    print(f"\nCloud: {len(theta)} sims → {keep.sum()} plausible")

    weights = None
    if args.vpop_weights:
        w = pd.read_csv(Path(args.vpop_weights) / "prevalence_weights.csv")["weight"].to_numpy()
        if len(w) != len(sim_c):
            raise SystemExit(
                f"weights have {len(w)} rows but the plausible cloud has {len(sim_c)}; "
                "the VPop was fitted on a different pool."
            )
        weights = w
        print(f"Scoring the VPop-WEIGHTED cloud (ESS {1/np.sum(w**2):.0f}).")
    else:
        print("Scoring the RAW cloud (prior-predictive reachability).")

    contrasts = derive_contrasts(obs_names, n_obs)
    print(f"\n{len(contrasts)} treatment contrasts derived:")
    for c in contrasts:
        print(f"   {c.readout:44s}  n={c.n_control} vs {c.n_treated}")

    cal_dirs = sorted({d for sc in SCENARIOS.values() for d in sc.get('calibration_targets', [])})
    df = score_contrasts(
        sim_c, observed, obs_names, contrasts, reps=args.reps, seed=args.seed,
        weights=weights, cal_dirs=cal_dirs,
    )
    df.to_csv(out / "contrast_score.csv", index=False)

    if not len(df):
        raise SystemExit("no contrasts scored")

    show = df[[
        "readout", "n_ctrl", "n_treat",
        "obs_ratio", "obs_lo", "obs_hi", "mw_p", "data_shows_effect",
        "model_paired", "inert_in_model", "arm_corr",
        "model_bg", "model_bg_lo", "model_bg_hi", "model_covers", "POWERED_FAIL",
    ]].copy()
    show["mw_p"] = show["mw_p"].map(lambda v: f"{v:.4f}" if np.isfinite(v) else "—")
    for c in ["obs_ratio", "obs_lo", "obs_hi", "model_paired", "arm_corr",
              "model_bg", "model_bg_lo", "model_bg_hi"]:
        show[c] = show[c].map(lambda v: f"{v:.3f}" if np.isfinite(v) else "—")
    print("\n" + "=" * 130)
    print(show.to_string(index=False))
    print("=" * 130)

    n_powered = int(df.data_shows_effect.sum())
    n_fail = int(df.POWERED_FAIL.sum())
    n_inert = int(df.inert_in_model.sum())
    print(f"\n  {n_powered}/{len(df)} contrasts are POWERED (observed CI excludes 1.0 at the "
          f"real n). The rest cannot test the model at all.")
    print(f"  {n_fail}/{n_powered} powered contrasts are MISSED by the model "
          f"(between-group interval excludes the observed ratio).  <-- the estimand failures")
    print(f"  {n_inert}/{len(df)} readouts are INERT in the model (paired ratio within 2% of 1).")
    print(f"\n  Mechanistic note: 'inert_in_model' + 'model_covers' can BOTH be true -- the "
          f"model\n  has no treatment effect, but at n={df.n_ctrl.iloc[0]}-ish the "
          f"between-group noise is wide enough to hide it.\n  That is a POWER statement about "
          f"the data, not a pass for the model.")
    print(f"\nWrote → {out}/contrast_score.csv")


if __name__ == "__main__":
    main()
