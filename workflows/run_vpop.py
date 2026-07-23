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
    duplicate_observables,
    fit_prevalence_weights,
    self_target_control,
)
from workflows.emulator import resolve_current_pools, scenario_observable_map
from workflows.observation_bootstrap import build_bootstrap_samples
from workflows.run_config import DEFAULT_SCENARIOS as SCENARIOS

MODEL_VERSION = "multi_scenario_v5_qual_migration"
DEFAULT_CLASSIFIER = "tests/fixtures/restriction_classifier"


def load_cloud(scenarios: list[str], anchor_theta_hash: str) -> tuple[np.ndarray, list[str], dict[str, pd.DataFrame]]:
    """Theta block + per-scenario observable frames from the pinned pool set.

    ``anchor_theta_hash`` is REQUIRED — it pins the pool set (e.g. a fresh 10k
    re-sim). There is no default: ``resolve_current_pools`` no longer guesses,
    because a stale larger pool used to silently win. To take the freshest pool,
    call ``newest_pool_hash("baseline_no_treatment", MODEL_VERSION)`` and pass it.
    """
    pools, theta_hash = resolve_current_pools(scenarios, MODEL_VERSION, anchor_theta_hash=anchor_theta_hash)
    print(f"Pools resolved (θ-hash {theta_hash}):")

    # Align every scenario on `sample_index` rather than assuming equal row
    # counts in a shared order. A top-up or a retried job APPENDS rows, so pools
    # routinely end up ragged with different amounts of duplication per scenario
    # (a 60k re-sim left 71780/68140/65520/63200/60120 rows -- all 60000 unique).
    # Stacking those positionally either raises deep inside np.column_stack or,
    # worse, silently pairs one scenario's patient with another's.
    frames: dict[str, pd.DataFrame] = {}
    common: set | None = None
    for scen in scenarios:
        df = pd.read_parquet(pools[scen])
        if "sample_index" not in df.columns:
            raise ValueError(
                f"{scen}: pool has no 'sample_index' column, so scenarios cannot be "
                f"aligned. Re-simulate; positional alignment is not safe here."
            )
        n_raw = len(df)
        df = df.drop_duplicates(subset="sample_index", keep="first")
        frames[scen] = df.set_index("sample_index")
        ids = set(frames[scen].index)
        common = ids if common is None else (common & ids)
        tcols = [c for c in df.columns if c.startswith("ts:")]
        dup = n_raw - len(df)
        print(f"  {scen:44s} {len(df):6d} sims, {len(tcols):3d} observables"
              + (f"  ({dup} duplicate row(s) dropped)" if dup else ""))

    index = np.sort(np.fromiter(common, dtype=np.int64))
    if len(index) < max(len(f) for f in frames.values()):
        print(f"  -> aligned on {len(index):,} sample_index common to all scenarios")

    theta = None
    param_names: list[str] = []
    obs_frames: dict[str, pd.DataFrame] = {}
    for scen in scenarios:
        df = frames[scen].loc[index]
        pcols = [c for c in df.columns if c.startswith("param:")]
        if theta is None:
            theta = df[pcols].to_numpy(dtype=np.float64)
            param_names = [c.removeprefix("param:") for c in pcols]
        obs_frames[scen] = df[[c for c in df.columns if c.startswith("ts:")]]

    return theta, param_names, obs_frames


def select_observables(scenarios, obs_frames) -> tuple[np.ndarray, list[str], dict[str, np.ndarray], dict[str, int]]:
    """Keep the across-patient observables and pair each with its observed samples.

    Cross-scenario (``::role``) columns are excluded -- they are simulator inputs, not
    standalone observables. ``center_only`` targets are excluded too: with no
    across-patient samples there is no population distribution to weight toward.

    Also returns each target's REAL published sample size. The fit needs it: without it
    the solver matches the observed bin proportions EXACTLY, which treats a 12-patient
    proportion as exact truth and burns the cloud reproducing its sampling noise. A
    known-perfect model scores ESS 0.4% unshrunk and 100% shrunk -- so an unshrunk ESS
    carries almost no information about the model.
    """
    sim_cols: list[np.ndarray] = []
    names: list[str] = []
    observed: dict[str, np.ndarray] = {}
    n_obs: dict[str, int] = {}
    skipped = {"cross": 0, "center_only": 0, "no_samples": 0}

    for scen in scenarios:
        cal_dirs = SCENARIOS[scen].get("calibration_targets", [])
        cross_dirs = SCENARIOS[scen].get("cross_scenario_targets", [])
        omap = scenario_observable_map(scen, cal_dirs, cross_dirs)

        ids = [r.test_statistic_id for r in omap.itertuples() if not r.is_cross]
        samples = build_bootstrap_samples(ids, list(cal_dirs), verbose=False)
        by_id = dict(zip(ids, samples))

        frame = obs_frames[scen]
        for row in omap.itertuples():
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

            # BY NAME, not by position. Pool columns are keyed by
            # test_statistic_id, so a pool simulated from a different target set
            # raises here instead of silently pairing an observable with some
            # other target's column.
            col = f"ts:{row.test_statistic_id}"
            if col not in frame.columns:
                raise ValueError(
                    f"{scen}: pool has no column {col!r}. It was simulated from a "
                    f"different calibration-target set and must be re-simulated."
                )
            key = f"{scen}/{row.test_statistic_id}"
            sim_cols.append(frame[col].to_numpy(dtype=np.float64))
            names.append(key)
            observed[key] = np.asarray(s, dtype=np.float64)
            n_obs[key] = max(int(row.sample_size), 1)

    print(
        f"\nObservables for the fit: {len(names)} across-patient "
        f"(skipped {skipped['center_only']} center_only, {skipped['cross']} cross, "
        f"{skipped['no_samples']} without samples)"
    )
    ns = np.array(list(n_obs.values()))
    print(f"Published sample sizes: min={ns.min()} median={int(np.median(ns))} max={ns.max()}")
    return np.column_stack(sim_cols), names, observed, n_obs


def marginal_table(
    sim_c: np.ndarray,
    observed: dict[str, np.ndarray],
    obs_names: list[str],
    n_obs: dict[str, int],
) -> pd.DataFrame:
    """The dead-simple diagnostic: is the model CENTERED on the data, per observable?

    No solver, no ESS, no null model. For each observable: observed median, model median,
    their ratio, and the fraction of the cloud above the observed median (50% = perfectly
    centered, →0% = model too low, →100% = model too high). This is what caught the CD8
    centering bug that every ESS-based joint diagnostic missed. Sorted by |log ratio| so the
    worst-centered observables — the ones worth chasing — sit at the top.
    """
    rows = []
    for k, name in enumerate(obs_names):
        m = sim_c[:, k]
        m = m[np.isfinite(m)]
        o = np.asarray(observed[name], float)
        o = o[np.isfinite(o)]
        if len(m) < 50 or len(o) < 4:
            continue
        om, mm = float(np.median(o)), float(np.median(m))
        rows.append({
            "observable": name.split("/")[-1],
            "scenario": name.split("/")[0].split("_")[0],
            "n": n_obs.get(name, 0),
            "obs_median": om,
            "model_median": mm,
            "ratio": mm / om if om != 0 else np.nan,
            "pct_cloud_above_obs": float((m > om).mean()),
        })
    df = pd.DataFrame(rows)
    if len(df):
        df["abs_log_ratio"] = np.abs(np.log(df["ratio"].clip(lower=1e-12)))
        df = df.sort_values("abs_log_ratio", ascending=False).drop(columns="abs_log_ratio")
    return df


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
                    help="also run the self-target solver-sanity control (the marginal "
                         "centering table and duplicate-observable guard always run)")
    ap.add_argument("--anchor-theta-hash", required=True,
                    help="REQUIRED: pin the baseline pool set by θ-hash. No default — "
                         "pass 'newest' to auto-select the freshest pool by mtime.")
    args = ap.parse_args()
    if args.anchor_theta_hash == "newest":
        from workflows.emulator import newest_pool_hash
        args.anchor_theta_hash = newest_pool_hash("baseline_no_treatment", MODEL_VERSION)
        print(f"--anchor-theta-hash newest → {args.anchor_theta_hash}")

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(args.seed)
    scenarios = list(SCENARIOS)

    theta, param_names, obs_frames = load_cloud(scenarios, anchor_theta_hash=args.anchor_theta_hash)
    sim_obs, obs_names, observed, n_obs = select_observables(scenarios, obs_frames)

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

    # n_obs turns on shrinkage: each bin target is pulled back toward the model's own
    # marginal by how much of the gap sampling noise alone explains. Without it the fit
    # matches a 12-patient proportion EXACTLY -- a known-perfect model then scores ESS
    # 0.4%, and the self-target control reads 32% ("unsound") when the solver is fine.
    kw = dict(n_bins=args.n_bins, ridge=args.ridge, n_obs=n_obs)

    # THE dead-simple diagnostic: is the model centered on the data? (No solver, no ESS.)
    # This is the one that actually finds problems -- see notes/diagnostics/
    # what_our_diagnostics_actually_measure.md for why the ESS-based joint diagnostics were
    # dropped (an ESS collapse is near-binary once shrinkage is on, so it carries almost no
    # information about HOW displaced the model is; the marginal ratios say it directly).
    marg = marginal_table(sim_c, observed, obs_names, n_obs)
    marg.to_csv(out / "marginal_centering.csv", index=False)
    print("\n=== marginal centering: observed vs model median (worst-centered first) ===")
    print("    ratio 1.0 = centered | pct_above 50% = centered, →0% too low, →100% too high\n")
    with pd.option_context("display.width", 200, "display.max_rows", 60,
                           "display.float_format", lambda v: f"{v:.3f}"):
        print(marg.to_string(index=False))

    # Guard: near-duplicate observables produce collinear constraints, and if their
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
    print(f"tau2 = {res.tau2:.4f}  (0 = indistinguishable from a perfect model)")

    if args.diagnose:
        # Sanity control only: feed the cloud its OWN marginals and refit. A sound solver
        # returns ~100% (no tilting needed). Anything lower means the WEIGHTING machinery is
        # broken and every fit number is meaningless -- check it before believing a collapse.
        ctrl = self_target_control(sim_c, obs_names, **kw)
        print(f"\n[control] self-target ESS fraction = {ctrl:.1%} "
              f"({'OK — solver sound' if ctrl > 0.9 else 'LOW — weighting is unsound, ignore the fit'})")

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
