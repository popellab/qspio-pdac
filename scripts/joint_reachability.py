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
    ap.add_argument("--cache-dir", type=Path, default=None)
    ap.add_argument("--pool-suffix", default="joint_reach")
    ap.add_argument("--csv-out", type=Path, default=Path("/tmp/joint_reachability.csv"))
    args = ap.parse_args()

    if args.cache_dir is None:
        args.cache_dir = REPO / "cache" / "local_prior_pc_smoke"
    args.cache_dir.mkdir(parents=True, exist_ok=True)

    targets = discover_targets(args.scenario, args.targets)
    print(f"=== joint_reachability: {args.scenario} | {args.n_draws} draws | {len(targets)} targets ===")
    print("  running local prior-predictive sims (cached if pool exists)...")
    df, theta, param_names = run_smoke(args.scenario, args.n_draws, args.seed,
                                       args.cache_dir, args.pool_suffix)
    theta_log = np.log(np.asarray(theta, float))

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

    # CSV
    rows = [{"target": n, **info[n]} for n in names]
    pd.DataFrame(rows).to_csv(args.csv_out, index=False)
    print(f"\n  summary CSV -> {args.csv_out}")
    print("  NOTE: prior joint reachability = structural verdict (can ANY theta satisfy "
          "the pair); not posterior/fit quality. Single-scenario.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
