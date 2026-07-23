"""Local JOINT prior-reachability + tension check for mechanistic iteration.

The fast, no-HPC, no-NPE check to reach for when testing whether a structural
model change works — instead of a full SBI run. Runs N composite-prior draws
through the local C++ simulator (same machinery as local_prior_pc_smoke.py) and
reports the things that actually diagnose a mechanistic fix:

  1. MARGINAL reachability  — % of draws with each target in its CI95 (context).
  2. JOINT reachability     — per-draw count of targets simultaneously satisfied
                              (median k/T, p95, max), and the all-targets joint %.
  3. PAIRWISE TENSION       — for each target pair, P_i, P_j, P_ij and the phi
                              coefficient. Negative phi with both marginals
                              healthy = the pair is mutually exclusive under the
                              prior (a real conflict marginal reachability hides).
  4. FOCAL-PAIR CLOUD-SPLIT — for --pair A B (or the most-tense pair), the
                              BOTH/ONLY_A/ONLY_B/NEITHER counts, plus per-parameter
                              separation (BOTH-vs-ONLY_*) ranking which knob would
                              open the joint corner (§7 of the debugging runbook).
  5. LEVER SCREEN (--screen) — prescribe-or-certify-structural. Importance-reweights
                              the EXISTING pool to score candidate prior changes
                              (recenter ±kσ / widen ×c per param) against a failing
                              joint set — which knob, in which direction, by how much,
                              most opens the corner. No new sims, no rebuild. Each
                              candidate carries an ESS; below --ess-min the reweight is
                              extrapolation beyond the pool's support (flagged → needs a
                              targeted re-sim, not trustable). The valuable null result:
                              if NO trustworthy lever lifts the corner, that is fast,
                              cheap evidence the fix is STRUCTURAL, not parametric (the
                              "misses are formulation, not priors" verdict before you
                              waste a rebuild + SBI run). Caveat: a recenter on a
                              copula-correlated param ignores the correlated drag on its
                              partners — the screen prescribes a direction to try, the
                              rebuild+SBI confirms.

WHY joint, not marginal: two targets can each be 30% reachable yet 0% jointly
reachable (the draws that fix one break the other). Marginal reachability gives a
false green on exactly that coupling; the joint count + phi + cloud-split catch it.

Caveats (honest): this is PRIOR joint reachability — it tells you whether ANY
parameter setting satisfies the targets together (the structural verdict), not the
posterior or fit quality (still the full SBI's job). Single-scenario, so it catches
WITHIN-scenario tension; cross-scenario joint tension needs the multi-scenario
HPC prior-PC log.

Usage:
    # gvax-scenario cd8 tension, auto-pick the most-tense pair:
    .venv/bin/python scripts/joint_reachability.py --scenario gvax_neoadjuvant_zheng2022

    # focus a specific pair (the cd8exh <-> cd8_pct coupling), more draws:
    .venv/bin/python scripts/joint_reachability.py \
        --scenario gvax_neoadjuvant_zheng2022 --n-draws 300 \
        --pair cd8exh_pct_nonLA_gvax_d21 cd8_pct_nonLA_gvax_d21

    # restrict the joint to a target subset:
    .venv/bin/python scripts/joint_reachability.py --targets cd8_pct cd8exh_pct m2tam_pct

    # lever screen: which prior change opens the failing CD8 corner (no new sims)?
    .venv/bin/python scripts/joint_reachability.py \
        --scenario gvax_neoadjuvant_zheng2022 --n-draws 600 --screen \
        --fail-targets cd8_pct cd8exh_pct
"""
from __future__ import annotations

import argparse
import sys
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO / "scripts"))
sys.path.insert(0, str(REPO))

from local_prior_pc_smoke import run_smoke, discover_targets, load_target_ci  # noqa: E402

MIN_MARGINAL = 0.05  # both marginals must clear this for a pair to count as "tense"


def _resolve_pool_parquet(pool_path: Path) -> Path:
    """Accept a test_stats.parquet, or a pool dir, and return the parquet path."""
    pool_path = pool_path.resolve()
    if pool_path.is_file():
        return pool_path
    hits = sorted(pool_path.glob("**/test_stats.parquet"))
    if not hits:
        raise FileNotFoundError(f"no test_stats.parquet under {pool_path}")
    if len(hits) > 1:
        print(f"  warning: {len(hits)} test_stats.parquet under {pool_path}; using newest")
        hits.sort(key=lambda p: p.stat().st_mtime)
    return hits[-1]


def load_pool(scenario: str, pool_path: Path):
    """Load an existing sbi_simulations pool (indexed ts:0..N) as a named screen df.

    The raw HPC/training pool stores observables as ts:0,ts:1,... in the order the
    workflow enumerates the scenario's calibration targets (sbi_runner.py:987,
    target_df['test_statistic_id']). We build the CppSimulator (no simulation —
    just __init__) to read that authoritative order, then rename ts:i -> ts:<name>
    so the rest of the screen plumbing is identical to run_smoke's output. theta +
    param_names come straight from the pool's param:* columns. status=0 for rows
    with all observables finite.

    Returns (df, theta, param_names) — same signature as run_smoke.
    """
    from workflows.run_config import RunConfig, DEFAULT_SCENARIOS
    from qsp_hpc.simulation.cpp_simulator import CppSimulator
    from maple.core.calibration import load_calibration_targets

    rc = RunConfig()
    scen = DEFAULT_SCENARIOS[scenario]
    sim = CppSimulator(
        priors_csv=REPO / rc.priors_csv, binary_path=rc.cpp_binary_path,
        template_xml=rc.cpp_template_xml, subtree=getattr(rc, "cpp_subtree", "QSP"),
        model_version=rc.model_version, scenario=scenario,
        submodel_priors_yaml=REPO / rc.submodel_priors_yaml,
        scenario_yaml=REPO / f"scenarios/{scenario}.yaml",
        drug_metadata_yaml=rc.cpp_drug_metadata_yaml,
        healthy_state_yaml=rc.cpp_healthy_state_yaml,
        test_stats_df=load_calibration_targets([REPO / p for p in scen["calibration_targets"]]),
        model_structure_file=REPO / rc.model_structure_file,
        t_end_days=scen.get("t_end_days", 21), min_cadence_hours=24.0, seed=17,
        cache_dir=REPO / "cache" / "local_prior_pc_smoke", verbose=False,
    )
    obs_names = pd.read_csv(sim.test_stats_csv)["test_statistic_id"].tolist()

    parquet = _resolve_pool_parquet(pool_path)
    raw = pd.read_parquet(parquet)
    ts_cols = sorted([c for c in raw.columns if c.startswith("ts:")],
                     key=lambda c: int(c.split(":")[1]))
    if len(ts_cols) != len(obs_names):
        raise ValueError(
            f"pool has {len(ts_cols)} ts columns but the scenario's test_stats_csv has "
            f"{len(obs_names)} observables — calibration-target set changed since this pool "
            f"was built; the ts:index->name map is unsafe. Regenerate the pool or pass a "
            f"matching one.")
    param_cols = [c for c in raw.columns if c.startswith("param:")]
    param_names = [c[len("param:"):] for c in param_cols]
    theta = raw[param_cols].apply(pd.to_numeric, errors="coerce").to_numpy(float)

    df = pd.DataFrame(index=raw.index)
    for i, c in enumerate(ts_cols):
        df[f"ts:{obs_names[i]}"] = pd.to_numeric(raw[c], errors="coerce")
    finite = np.isfinite(df.to_numpy(float)).all(axis=1) & np.isfinite(theta).all(axis=1)
    df["status"] = np.where(finite, 0, 1)
    print(f"  loaded pool {parquet.parent.parent.name}: {len(df)} draws, "
          f"{len(ts_cols)} observables, {len(param_names)} params, "
          f"{int(finite.sum())} finite/OK")
    return df, theta, param_names


def membership_matrix(df: pd.DataFrame, targets: dict[str, Path]):
    """Boolean (n_ok x T) matrix: is each target in its CI95 per OK draw.
    Returns (ok_mask, names, M, info) — only targets with a CI95 and a ts: column."""
    ok_mask = (df["status"] == 0).values
    ok = df[ok_mask]
    names, cols, info = [], [], {}
    for tname, ypath in sorted(targets.items()):
        med, ci = load_target_ci(ypath)
        col = f"ts:{tname}"
        if ci is None or col not in ok.columns:
            continue
        vals = pd.to_numeric(ok[col], errors="coerce").values
        lo, hi = ci
        inci = (vals >= lo) & (vals <= hi) & np.isfinite(vals)
        names.append(tname); cols.append(inci.astype(bool))
        info[tname] = dict(median=med, lo=lo, hi=hi, marg=float(np.mean(inci)))
    M = np.array(cols).T if cols else np.zeros((ok_mask.sum(), 0), bool)
    return ok_mask, names, M, info


def phi(mi, mj):
    """Phi coefficient between two binary vectors. Negative => anti-association."""
    Pi, Pj = mi.mean(), mj.mean()
    Pij = (mi & mj).mean()
    denom = np.sqrt(Pi * (1 - Pi) * Pj * (1 - Pj))
    return (Pij - Pi * Pj) / denom if denom > 0 else 0.0, Pi, Pj, Pij


def per_param_separation(theta_log, param_names, grp_a, grp_b, topn=6):
    """Rank params by standardized log-space mean separation between two draw groups."""
    if grp_a.sum() < 4 or grp_b.sum() < 4:
        return None
    A, B = theta_log[grp_a], theta_log[grp_b]
    mu = A.mean(0) - B.mean(0)
    sd = np.sqrt((A.var(0) + B.var(0)) / 2) + 1e-12
    z = mu / sd
    order = np.argsort(-np.abs(z))[:topn]
    return [(param_names[i], float(z[i])) for i in order]


# ----------------------------------------------------------------------------
# Lever screen: which prior change (recenter/widen) most opens the failing
# joint corner, answered by importance-reweighting the EXISTING pool — no new
# sims, no rebuild. See module docstring §5.
# ----------------------------------------------------------------------------

def _normal_logpdf(x, mu, sigma):
    return -0.5 * ((x - mu) / sigma) ** 2 - np.log(sigma)  # +const dropped (ratios)


def _reweight(joint_ind, logw):
    """Weighted joint reachability + effective sample size for a log-weight vector."""
    w = np.exp(logw - logw.max())
    sw = w.sum()
    if sw <= 0:
        return 0.0, 0.0
    reach = float((w * joint_ind).sum() / sw)
    ess = float(sw * sw / (w * w).sum())
    return reach, ess


def _candidate_logw(col_log, mu0, sd0, *, recenter=0.0, widen=1.0):
    """Log importance weight q/p for one param's marginal change (normal in log-space).

    recenter: shift the log-mean by `recenter` * sd0 (units of the prior's own σ).
    widen:    scale the log-std by `widen`.
    """
    mu_new = mu0 + recenter * sd0
    sd_new = widen * sd0
    return _normal_logpdf(col_log, mu_new, sd_new) - _normal_logpdf(col_log, mu0, sd0)


def lever_screen(theta_log_ok, param_names, names, M, fail_names, lever_names,
                 recenter_grid, widen_grid, ess_min, screen_pair=True, target_ind=None):
    """Reweight the pool to score candidate prior changes against a target indicator.

    `target_ind` is the boolean (n_ok,) vector the screen tries to lift. Default
    is the joint of all fail_names. Pass a single-target marginal vector to run
    the per-target fallback when the joint set has too few satisfying draws to
    reweight (the common "joint is broken" case).

    Returns (baseline_reach, n_pos, rows, pair_rows) sorted by reweighted reach.
    A candidate is trustworthy only when ESS >= ess_min (else it is
    extrapolation beyond the pool's support → flagged 'low-ESS → re-sim').
    """
    if target_ind is None:
        fail_idx = [names.index(n) for n in fail_names]
        target_ind = M[:, fail_idx].all(axis=1)
    target_ind = target_ind.astype(float)
    n_pos = int(target_ind.sum())
    base_reach = float(target_ind.mean())

    # per-param realized log marginals (the pool's own effective prior)
    mu0 = theta_log_ok.mean(0)
    sd0 = theta_log_ok.std(0) + 1e-12
    pidx = {p: i for i, p in enumerate(param_names)}

    rows = []
    for lv in lever_names:
        if lv not in pidx:
            continue
        j = pidx[lv]
        col = theta_log_ok[:, j]
        for k in recenter_grid:
            reach, ess = _reweight(target_ind, _candidate_logw(col, mu0[j], sd0[j], recenter=k))
            rows.append(dict(param=lv, kind=f"recenter {k:+g}σ", reach=reach, ess=ess,
                             delta=reach - base_reach))
        for c in widen_grid:
            reach, ess = _reweight(target_ind, _candidate_logw(col, mu0[j], sd0[j], widen=c))
            rows.append(dict(param=lv, kind=f"widen ×{c:g}", reach=reach, ess=ess,
                             delta=reach - base_reach))
    rows.sort(key=lambda r: -r["delta"])
    joint_ind = target_ind  # for the pair block below

    # top pair: best two distinct trustworthy single-levers, combined weights
    pair_rows = []
    if screen_pair:
        trusted = [r for r in rows if r["ess"] >= ess_min and r["delta"] > 0]
        seen, picks = set(), []
        for r in trusted:
            if r["param"] not in seen:
                seen.add(r["param"]); picks.append(r)
            if len(picks) == 2:
                break
        if len(picks) == 2:
            ra, rb = picks
            ja, jb = pidx[ra["param"]], pidx[rb["param"]]
            def _lw(r, j):
                col = theta_log_ok[:, j]
                if r["kind"].startswith("recenter"):
                    k = float(r["kind"].split()[1].rstrip("σ"))
                    return _candidate_logw(col, mu0[j], sd0[j], recenter=k)
                c = float(r["kind"].split("×")[1])
                return _candidate_logw(col, mu0[j], sd0[j], widen=c)
            reach, ess = _reweight(joint_ind, _lw(ra, ja) + _lw(rb, jb))
            pair_rows.append(dict(a=f"{ra['param']} {ra['kind']}",
                                  b=f"{rb['param']} {rb['kind']}",
                                  reach=reach, ess=ess, delta=reach - base_reach))
    return base_reach, n_pos, rows, pair_rows


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--scenario", default="gvax_neoadjuvant_zheng2022")
    ap.add_argument("--n-draws", type=int, default=250,
                    help="Prior draws (default 250; more than the marginal smoke since "
                         "joint corners are rarer and need tighter estimates).")
    ap.add_argument("--targets", nargs="*", default=None,
                    help="Restrict to these targets (substring match). Default: all in scenario.")
    ap.add_argument("--pair", nargs=2, default=None, metavar=("A", "B"),
                    help="Focal pair for the cloud-split. Default: auto-pick the most-tense pair.")
    ap.add_argument("--seed", type=int, default=17)
    ap.add_argument("--from-pool", type=Path, default=None,
                    help="Load an EXISTING sbi_simulations pool (path to its test_stats.parquet "
                         "or pool dir) instead of running fresh local sims. Reuses the draws an "
                         "HPC/SBI run already produced — e.g. a completed run's 20k-draw training "
                         "pool. The ts:index->name map is read from the scenario's test_stats_csv.")
    ap.add_argument("--cache-dir", type=Path, default=None)
    ap.add_argument("--pool-suffix", default="joint_reach")
    ap.add_argument("--csv-out", type=Path, default=Path("/tmp/joint_reachability.csv"))
    # --- lever screen (§5): prescribe-or-certify-structural via reweighting ---
    ap.add_argument("--screen", action="store_true",
                    help="Run the lever screen: which prior recenter/widen most opens the "
                         "failing joint corner, by reweighting the pool (no new sims).")
    ap.add_argument("--fail-targets", nargs="*", default=None,
                    help="Targets the screen tries to jointly lift (substring match). "
                         "Default: targets with marginal reachability < --fail-thresh.")
    ap.add_argument("--fail-thresh", type=float, default=0.10,
                    help="Marginal-reachability cutoff for auto-picking the failing set (default 0.10).")
    ap.add_argument("--levers", nargs="*", default=None,
                    help="Candidate lever params (exact names). Default: auto-pick top-8 by "
                         "separation between draws that do/don't satisfy the failing set.")
    ap.add_argument("--recenter-grid", type=float, nargs="*", default=[-2, -1, 1, 2],
                    help="Recenter offsets in units of each param's prior σ (default -2 -1 1 2).")
    ap.add_argument("--widen-grid", type=float, nargs="*", default=[1.5, 2, 3],
                    help="σ-scale factors to test (default 1.5 2 3).")
    ap.add_argument("--ess-min", type=float, default=30.0,
                    help="Min effective sample size to trust a candidate (default 30; below "
                         "this the reweight is extrapolation → needs a targeted re-sim).")
    args = ap.parse_args()

    if args.cache_dir is None:
        args.cache_dir = REPO / "cache" / "local_prior_pc_smoke"
    args.cache_dir.mkdir(parents=True, exist_ok=True)

    targets = discover_targets(args.scenario, args.targets)
    if args.from_pool:
        print(f"=== joint_reachability: {args.scenario} | from-pool | {len(targets)} targets ===")
        print(f"  loading existing pool (no new sims): {args.from_pool}")
        df, theta, param_names = load_pool(args.scenario, args.from_pool)
    else:
        print(f"=== joint_reachability: {args.scenario} | {args.n_draws} draws | {len(targets)} targets ===")
        print("  running local prior-predictive sims (cached if pool exists)...")
        df, theta, param_names = run_smoke(args.scenario, args.n_draws, args.seed,
                                           args.cache_dir, args.pool_suffix)
    theta_arr = np.asarray(theta, float)
    theta_log = np.log(np.clip(theta_arr, 1e-300, None))  # guard fixed/zero params from -inf

    ok_mask, names, M, info = membership_matrix(df, targets)
    theta_log_ok = theta_log[ok_mask]
    n_ok, T = M.shape
    print(f"  {n_ok}/{len(df)} OK draws | {T} targets with CI95\n")
    if T == 0:
        print("  no targets with CI95 + ts: column; nothing to do."); return 1

    # 1. marginal
    print("  === 1. Marginal reachability (% of OK draws in CI95) ===")
    for nm in sorted(names, key=lambda n: info[n]["marg"]):
        m = info[nm]["marg"]
        print(f"    {nm:<46s} {100*m:>6.1f}%  {'✓' if m>=MIN_MARGINAL else '✗'}")

    # 2. joint count distribution
    k = M.sum(1)
    print(f"\n  === 2. Joint reachability (targets satisfied simultaneously, out of {T}) ===")
    print(f"    per-draw count: median={np.median(k):.0f}  p95={np.percentile(k,95):.0f}  "
          f"max={k.max()}  | all-{T} joint = {100*np.mean(k==T):.1f}%")

    # 3. pairwise tension
    print(f"\n  === 3. Pairwise tension (phi<0 with both marginals >= {MIN_MARGINAL:.0%}) ===")
    pairs = []
    for a, b in combinations(range(T), 2):
        ph, Pi, Pj, Pij = phi(M[:, a], M[:, b])
        if Pi >= MIN_MARGINAL and Pj >= MIN_MARGINAL:
            pairs.append((ph, names[a], names[b], Pi, Pj, Pij))
    pairs.sort(key=lambda r: r[0])
    if not pairs:
        print("    (no pairs with both marginals reachable — can't assess tension; widen priors / more draws)")
    else:
        print(f"    {'phi':>7} {'P_i':>6} {'P_j':>6} {'P_ij':>6}  {'P_ij/(Pi*Pj)':>12}  pair")
        for ph, na, nb, Pi, Pj, Pij in pairs[:12]:
            lift = Pij / (Pi * Pj) if Pi * Pj > 0 else float("nan")
            flag = "  <-- mutually exclusive" if (ph < -0.2 and Pij < Pi * Pj) else ""
            print(f"    {ph:>7.2f} {Pi:>6.2f} {Pj:>6.2f} {Pij:>6.2f}  {lift:>12.2f}  {na} / {nb}{flag}")

    # 4. focal-pair cloud-split
    def find(sub):
        c = [n for n in names if sub in n]
        return c[0] if c else None
    if args.pair:
        A, B = find(args.pair[0]), find(args.pair[1])
    elif pairs:
        A, B = pairs[0][1], pairs[0][2]   # most-tense
    else:
        A = B = None
    if A and B:
        ia, ib = names.index(A), names.index(B)
        ma, mb = M[:, ia], M[:, ib]
        BOTH = ma & mb; ONLY_A = ma & ~mb; ONLY_B = ~ma & mb; NEITHER = ~ma & ~mb
        Pi, Pj = ma.mean(), mb.mean()
        exp_both = Pi * Pj * n_ok          # joint count expected if independent
        print(f"\n  === 4. Cloud-split: [{A}] x [{B}] ===")
        print(f"    BOTH={BOTH.sum()}  ONLY_A={ONLY_A.sum()}  ONLY_B={ONLY_B.sum()}  NEITHER={NEITHER.sum()}")
        print(f"    expected BOTH if independent = {exp_both:.2f}  (marginals {Pi:.1%} x {Pj:.1%})")
        # Honest verdict: only call tension when marginals are high enough to assess
        # AND the joint is meaningfully below the independence baseline.
        if min(Pi, Pj) < MIN_MARGINAL:
            verdict = (f"INCONCLUSIVE for tension — a marginal is <{MIN_MARGINAL:.0%} reachable, "
                       f"so BOTH≈0 is expected even under independence. The bottleneck is "
                       f"MARGINAL reachability of the low target(s), not the pair coupling. "
                       f"Fix/raise the marginal first (or add draws), then re-assess the joint.")
        elif BOTH.sum() < 0.5 * exp_both and exp_both >= 2:
            verdict = ("TENSION — joint far below the independence baseline; the targets are "
                       "mutually exclusive under the prior (structural conflict).")
        elif BOTH.sum() >= max(2, 0.02 * n_ok):
            verdict = "JOINTLY REACHABLE — posterior can find the corner; tension resolvable."
        else:
            verdict = ("WEAK — few joint draws but consistent with independence at these "
                       "marginals; add draws to resolve.")
        print(f"    verdict: {verdict}")
        for lab, grp in [("BOTH vs NEITHER (global levers)", NEITHER),
                         ("BOTH vs ONLY_A (what B's side needs)", ONLY_A),
                         ("BOTH vs ONLY_B (what A's side needs)", ONLY_B)]:
            sep = per_param_separation(theta_log_ok, param_names, BOTH, grp)
            if sep is None:
                print(f"    {lab}: (too few draws in a group to rank)")
            else:
                print(f"    {lab}:")
                for p, z in sep:
                    print(f"        {p:<28s} sep_z={z:+.2f}")

    # 5. lever screen
    if args.screen:
        if args.fail_targets:
            fail_names = [n for n in names if any(f in n for f in args.fail_targets)]
        else:
            fail_names = [n for n in names if info[n]["marg"] < args.fail_thresh]
        print(f"\n  === 5. Lever screen (reweight pool — no new sims) ===")
        MIN_JOINT = 8  # below this, reweighting the joint is too noisy → per-target fallback

        def _render(target_ind, label, lever_names):
            """Run + print a screen table for one indicator; return (best_row, best_pair)."""
            base, n_pos, srows, prows = lever_screen(
                theta_log_ok, param_names, names, M, fail_names, lever_names,
                args.recenter_grid, args.widen_grid, args.ess_min, target_ind=target_ind)
            print(f"    [{label}] baseline reach = {100*base:.1f}%  ({n_pos} satisfying draws)")
            print(f"    {'param':<26s} {'change':<14s} {'reach':>7s} {'Δreach':>7s} {'ESS':>6s}  flag")
            shown = 0
            for r in srows:
                if r["delta"] <= 0 and shown >= 5:
                    continue
                trust = r["ess"] >= args.ess_min
                flag = ("✓ prescribe" if (trust and r["delta"] >= 0.05)
                        else "✗ low-ESS → re-sim" if not trust else "~")
                print(f"    {r['param']:<26s} {r['kind']:<14s} {100*r['reach']:>6.1f}% "
                      f"{100*r['delta']:>+6.1f}% {r['ess']:>6.0f}  {flag}")
                shown += 1
            if prows:
                pr = prows[0]
                tr = pr["ess"] >= args.ess_min
                print(f"    PAIR: [{pr['a']}] + [{pr['b']}] → {100*pr['reach']:.1f}% "
                      f"({100*pr['delta']:+.1f}%) ESS {pr['ess']:.0f}  {'✓' if tr else '✗ low-ESS'}")
            best = max((r for r in srows if r["ess"] >= args.ess_min),
                       key=lambda r: r["delta"], default=None)
            best_pair = prows[0] if (prows and prows[0]["ess"] >= args.ess_min) else None
            return best, best_pair

        if len(fail_names) < 1:
            print(f"    no failing targets (none below marg {args.fail_thresh:.0%}); "
                  f"pass --fail-targets to name them.")
        else:
            print(f"    failing set ({len(fail_names)}): {', '.join(fail_names)}")
            fail_idx = [names.index(n) for n in fail_names]
            joint_ind = M[:, fail_idx].all(axis=1)
            n_joint = int(joint_ind.sum())

            if n_joint >= MIN_JOINT:
                # joint has enough mass to reweight directly
                if args.levers:
                    lev = args.levers
                else:
                    sep = per_param_separation(theta_log_ok, param_names, joint_ind, ~joint_ind, topn=8)
                    lev = [p for p, _ in sep] if sep else []
                    print(f"    levers (sep on joint): {', '.join(f'{p}({z:+.1f})' for p, z in (sep or []))}")
                print(f"\n    JOINT screen ({n_joint} draws satisfy all {len(fail_names)}):")
                best, best_pair = _render(joint_ind.astype(bool), "joint", lev) if lev else (None, None)
                print("    verdict:", end=" ")
                if best and best["delta"] >= 0.05:
                    print(f"recenter/widen [{best['param']} {best['kind']}] → {100*best['reach']:.0f}% "
                          f"(Δ{100*best['delta']:+.0f}%, ESS {best['ess']:.0f}). Try before any rebuild.")
                elif best_pair and best_pair["delta"] >= 0.05:
                    print(f"no single lever, but PAIR [{best_pair['a']}]+[{best_pair['b']}] → "
                          f"{100*best_pair['reach']:.0f}%. Try that combo.")
                else:
                    print("NO trustworthy lever opens the joint — STRUCTURAL, not parametric.")
            else:
                # joint is (near-)empty — can't reweight it. Screen each target's MARGINAL
                # separately: if no lever can even lift the individual marginals, definitively
                # structural; if levers lift each, the joint may open with more draws.
                print(f"\n    ⚠ joint is empty ({n_joint} draws satisfy all {len(fail_names)}) — "
                      f"reweighting can't manufacture a satisfying draw. Falling back to PER-TARGET "
                      f"marginal screens (can any lever lift each target on its own?).")
                per_target_best = {}
                for tname in fail_names:
                    ti = M[:, names.index(tname)].astype(bool)
                    if args.levers:
                        lev = args.levers
                    else:
                        sep = per_param_separation(theta_log_ok, param_names, ti, ~ti, topn=8)
                        lev = [p for p, _ in sep] if sep else []
                    print(f"\n    --- target: {tname} (marg {100*ti.mean():.1f}%) ---")
                    if not lev:
                        print(f"      <4 satisfying draws — can't auto-pick levers; name --levers.")
                        per_target_best[tname] = None
                        continue
                    print(f"      levers: {', '.join(f'{p}({z:+.1f})' for p, z in sep)}")
                    best, _ = _render(ti, tname, lev)
                    per_target_best[tname] = best
                print("\n    verdict:", end=" ")
                liftable = {t: b for t, b in per_target_best.items() if b and b["delta"] >= 0.05}
                if not liftable:
                    print("NO trustworthy lever lifts ANY failing target's marginal — strong, cheap "
                          "signal the fix is STRUCTURAL, not parametric. Toy the steady state; "
                          "don't rebuild-and-pray.")
                elif len(liftable) < len(fail_names):
                    stuck = [t for t in fail_names if t not in liftable]
                    print(f"levers lift {sorted(liftable)} but NOT {stuck} — the stuck target(s) are "
                          f"the structural blocker; the joint can't open until they move. Focus there.")
                else:
                    pres = "; ".join(f"{t}: {b['param']} {b['kind']}" for t, b in liftable.items())
                    print(f"each target is individually liftable ({pres}) but never jointly — likely "
                          f"TENSION (the lever that lifts one breaks the other) OR just needs more draws. "
                          f"Re-run with ≥500 --n-draws to see if the joint corner exists.")

    # CSV
    rows = [{"target": n, **info[n]} for n in names]
    pd.DataFrame(rows).to_csv(args.csv_out, index=False)
    print(f"\n  summary CSV -> {args.csv_out}")
    print("  NOTE: prior joint reachability = structural verdict (can ANY theta satisfy "
          "the pair); not posterior/fit quality. Single-scenario.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
