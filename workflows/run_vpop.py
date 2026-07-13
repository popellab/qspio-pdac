"""Build a virtual population by prevalence-weighting the existing simulation pool.

The top-down VPop construction (notes/calibration/unit_panel_spread_design.md §13.6):
rather than estimating each parameter's between-patient spread a priori and pushing it
forward, take a large cloud of already-simulated candidate patients, drop the
implausible ones, and weight the survivors so the ensemble reproduces the observed
patient distributions.

The cloud is **already on disk**. The SBI training pool is exactly a plausible-patient
cloud -- 30k theta draws, simulated once, with every observable stored. Prevalence
weighting needs one cloud and then fits weights analytically on the stored observables,
so no new simulation is required and the GBM emulator (which exists to make the
hierarchical scheme's per-cohort *resimulation* affordable) is not needed here at all.

Only ``across_patient`` targets take part in the fit. They are the ones that carry an
observed population distribution to match; ``center_only`` targets pin a median and are
the flat SBI's business, not the VPop's.

Read ``support_deficient`` in the output before trusting anything: reweighting cannot
conjure a patient the cloud does not contain. That state means widen the population
prior (workflows/omega_prior.py), not push the optimiser.

    python -m workflows.run_vpop
    python -m workflows.run_vpop --n-bins 4 --out figures/vpop
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from qsp_inference.vpop import (
    conflict_ranking,
    duplicate_observables,
    ess_scaling,
    fit_prevalence_weights,
    greedy_core,
    self_target_control,
)
from workflows.emulator import resolve_current_pools, scenario_observable_map
from workflows.observation_bootstrap import build_bootstrap_samples
from workflows.run_config import DEFAULT_SCENARIOS as SCENARIOS

MODEL_VERSION = "multi_scenario_v5_qual_migration"
DEFAULT_CLASSIFIER = "tests/fixtures/restriction_classifier"


def load_cloud(scenarios: list[str]) -> tuple[np.ndarray, list[str], dict[str, pd.DataFrame]]:
    """Theta block + per-scenario observable frames from the current pools."""
    pools, theta_hash = resolve_current_pools(scenarios, MODEL_VERSION)
    print(f"Pools resolved (θ-hash {theta_hash}):")

    theta = None
    param_names: list[str] = []
    obs_frames: dict[str, pd.DataFrame] = {}

    for scen in scenarios:
        df = pd.read_parquet(pools[scen])
        pcols = [c for c in df.columns if c.startswith("param:")]
        tcols = [c for c in df.columns if c.startswith("ts:")]
        print(f"  {scen:44s} {len(df):6d} sims, {len(tcols):3d} observables")

        if theta is None:
            theta = df[pcols].to_numpy(dtype=np.float64)
            param_names = [c.removeprefix("param:") for c in pcols]
        obs_frames[scen] = df[tcols]

    return theta, param_names, obs_frames


def select_observables(scenarios, obs_frames) -> tuple[np.ndarray, list[str], dict[str, np.ndarray]]:
    """Keep the across-patient observables and pair each with its observed samples.

    Cross-scenario (``::role``) columns are excluded -- they are simulator inputs, not
    standalone observables. ``center_only`` targets are excluded too: with no
    across-patient samples there is no population distribution to weight toward.
    """
    sim_cols: list[np.ndarray] = []
    names: list[str] = []
    observed: dict[str, np.ndarray] = {}
    skipped = {"cross": 0, "center_only": 0, "no_samples": 0}

    for scen in scenarios:
        cal_dirs = SCENARIOS[scen].get("calibration_targets", [])
        cross_dirs = SCENARIOS[scen].get("cross_scenario_targets", [])
        omap = scenario_observable_map(scen, cal_dirs, cross_dirs)

        ids = [r.test_statistic_id for r in omap.itertuples() if not r.is_cross]
        samples = build_bootstrap_samples(ids, list(cal_dirs), verbose=False)
        by_id = dict(zip(ids, samples))

        frame = obs_frames[scen]
        for pos, row in enumerate(omap.itertuples()):
            if row.is_cross:
                skipped["cross"] += 1
                continue
            if row.center_only:
                skipped["center_only"] += 1
                continue
            s = by_id.get(row.test_statistic_id)
            if s is None or np.isfinite(np.asarray(s, dtype=float)).sum() < 4:
                skipped["no_samples"] += 1
                continue

            key = f"{scen}/{row.test_statistic_id}"
            sim_cols.append(frame.iloc[:, pos].to_numpy(dtype=np.float64))
            names.append(key)
            observed[key] = np.asarray(s, dtype=np.float64)

    print(
        f"\nObservables for the fit: {len(names)} across-patient "
        f"(skipped {skipped['center_only']} center_only, {skipped['cross']} cross, "
        f"{skipped['no_samples']} without samples)"
    )
    return np.column_stack(sim_cols), names, observed


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--n-bins", type=int, default=5,
                    help="quantile bins per observable; more = finer shape match, lower ESS")
    ap.add_argument("--ridge", type=float, default=1e-3,
                    help="softens the constraints; larger = higher ESS, looser fit")
    ap.add_argument("--classifier-dir", default=DEFAULT_CLASSIFIER,
                    help="restriction classifier; '' to skip the plausibility filter")
    ap.add_argument("--restriction-threshold", type=float, default=0.5)
    ap.add_argument("--n-virtual-patients", type=int, default=2000,
                    help="how many patients to resample from the weighted cloud")
    ap.add_argument("--out", default="figures/vpop")
    ap.add_argument("--seed", type=int, default=2025)
    ap.add_argument("--diagnose", action="store_true",
                    help="run the joint-reachability diagnostics (greedy core, blocker "
                         "conflict ranking, duplicate observables, self-target control)")
    args = ap.parse_args()

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(args.seed)
    scenarios = list(SCENARIOS)

    theta, param_names, obs_frames = load_cloud(scenarios)
    sim_obs, obs_names, observed = select_observables(scenarios, obs_frames)

    # A failed sim is not a patient.
    finite = np.isfinite(sim_obs).all(axis=1)
    print(f"\nCloud: {len(theta)} sims → {finite.sum()} with all observables finite")

    # Plausibility filter. The classifier decides who is allowed to be a patient at
    # all; its errors become VPop errors, so it is part of the model, not a detail.
    keep = finite.copy()
    if args.classifier_dir:
        from qsp_inference.inference.restriction import RestrictionClassifier

        clf = RestrictionClassifier.load(args.classifier_dir)
        accept = clf.accept_named(
            theta, param_names, threshold=args.restriction_threshold
        )
        keep &= np.asarray(accept, dtype=bool)
        print(f"       → {keep.sum()} plausible after the restriction classifier")

    if keep.sum() < 1000:
        raise SystemExit(
            f"Only {keep.sum()} plausible patients survive; too thin a cloud to weight. "
            "Simulate more, or loosen --restriction-threshold."
        )

    theta_c, sim_c = theta[keep], sim_obs[keep]
    kw = dict(n_bins=args.n_bins, ridge=args.ridge)

    # Guard first: near-duplicate observables produce collinear constraints, and if their
    # observed targets disagree at all the dual becomes unsolvable — weights explode and ESS
    # collapses while the fit still looks perfect. That is indistinguishable from a genuine
    # joint conflict unless you look for it.
    dup = duplicate_observables(sim_c, obs_names)
    if len(dup):
        print(f"\n{len(dup)} near-duplicate observable pair(s) (|rho| >= 0.99) — the model "
              f"treats each pair as ONE variable:")
        for _, r in dup.iterrows():
            print(f"   rho={r.spearman:+.4f}  {r.observable_a.split('/')[-1][:34]} ~ "
                  f"{r.observable_b.split('/')[-1][:34]}")
        dup.to_csv(out / "duplicate_observables.csv", index=False)

    res = fit_prevalence_weights(sim_c, observed, obs_names, **kw)
    print("\n" + res.summary())

    if args.diagnose:
        ctrl = self_target_control(sim_c, obs_names, **kw)
        print(f"\n[control] self-target ESS fraction = {ctrl:.1%} "
              f"({'OK' if ctrl > 0.4 else 'LOW — the weighting is unsound, ignore everything below'})")

        scaling = ess_scaling(sim_c, observed, obs_names, seed=args.seed, **kw)
        scaling.to_csv(out / "vpop_ess_scaling.csv", index=False)
        print("\n[ess scaling] constant fraction => plain importance-sampling cost (more sims "
              "help);\n              flat absolute ESS => genuinely unreachable (they won't).")
        print(scaling.to_string(index=False))

        core = greedy_core(sim_c, observed, obs_names, min_ess=1000, max_tv=0.05, **kw)
        print(f"\n[core] {len(core.core)}/{len(obs_names)} observables jointly reachable, "
              f"ESS {core.core_ess:.0f}/{len(sim_c)}")
        core.trajectory.to_csv(out / "vpop_core_trajectory.csv", index=False)

        rank = conflict_ranking(sim_c, observed, obs_names, core, max_tv=0.05, **kw)
        rank.to_csv(out / "vpop_blockers.csv", index=False)
        print(f"\n[blockers] {len(rank)} observables cannot join the core:")
        print(rank.to_string(index=False))
        print("\n  coupling    = fits alone, fights the core -> the model's WIRING is wrong")
        print("  costly      = reachable only in a thin corner of the cloud")
        print("  unreachable = the model cannot produce it at all (judged by FIT, not ESS)")

    # Resample virtual patients in proportion to prevalence.
    idx = rng.choice(len(theta_c), size=args.n_virtual_patients, p=res.weights, replace=True)
    vpop = pd.DataFrame(theta_c[idx], columns=param_names)
    vpop.to_csv(out / "virtual_patients.csv", index=False)

    pd.DataFrame({"weight": res.weights}).to_csv(out / "prevalence_weights.csv", index=False)
    res.per_observable.to_csv(out / "vpop_fit_by_observable.csv", index=False)

    # How much did prevalence weighting actually move each parameter off the prior?
    w = res.weights
    shift = []
    for j, name in enumerate(param_names):
        lg = np.log(np.clip(theta_c[:, j], 1e-300, None))
        prior_sd = float(lg.std())
        wm = float((w * lg).sum())
        post_sd = float(np.sqrt((w * (lg - wm) ** 2).sum()))
        shift.append(
            {"parameter": name, "prior_sigma_log": prior_sd, "vpop_sigma_log": post_sd,
             "ratio": post_sd / prior_sd if prior_sd > 0 else np.nan}
        )
    shift_df = pd.DataFrame(shift).sort_values("ratio")
    shift_df.to_csv(out / "vpop_parameter_shift.csv", index=False)

    print("\nParameters the data actually constrained (VPop σ / prior σ, smallest first):")
    print(shift_df.head(8).to_string(index=False))
    n_moved = int((shift_df["ratio"] < 0.9).sum())
    print(f"\n{n_moved} of {len(param_names)} parameters had their spread pulled in "
          f">10% by the weighting; the rest keep the population prior's spread.")

    (out / "vpop_summary.json").write_text(json.dumps({
        "n_cloud": int(len(theta)),
        "n_plausible": int(keep.sum()),
        "n_observables": len(obs_names),
        "ess": res.ess,
        "ess_fraction": res.ess_fraction,
        "converged": res.converged,
        "support_deficient": res.support_deficient,
        "n_params_constrained": n_moved,
        "n_bins": args.n_bins,
        "ridge": args.ridge,
    }, indent=2))
    print(f"\nWrote → {out}/")


if __name__ == "__main__":
    main()
