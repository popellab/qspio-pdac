"""Prior-predictive bounds diagnostic.

Probes the live prior + restriction classifier + C++ simulator to discover
which qualitative bounds the model is structurally unable to satisfy, and
which prior parameters most drive each binding bound. Complements
``scripts/parameter_audit.py`` by operating *before* NPE training:

  parameter_audit.py     -> "after calibration, are observables covered?"
  prior_predictive_bounds_diagnostic.py -> "before calibration, can the
                                             prior+model even reach the
                                             literature-feasible region?"

Pipeline
--------
  1. Sample N theta draws from the live prior, filtered through the
     restriction classifier (via the existing test-suite fixture).
  2. Run baseline + clinical_progression scenarios via the C++ binary;
     extract diagnosis-state species snapshots for each surviving theta.
  3. Evaluate every snapshot-checkable qualitative bound per theta ->
     binary pass/fail matrix (n_valid x n_bounds).
  4. For each binding bound, compute PRCC of every prior parameter vs
     the binary pass vector. Rank parameters by |PRCC|.
  5. Bucket each binding bound: prior-range (strong single-prior signal),
     mechanism (combinatorial), or weak-signal (bound itself may be off).
  6. Compute failure-mode fingerprints (species values among failing draws)
     and co-failure pairs.
  7. Emit a markdown report + cache the raw probe matrices for fast re-runs.

Run
---
    .venv/bin/python workflows/prior_predictive_bounds_diagnostic.py \
        --n-draws 1000 --out results/prior_diagnostic
"""

from __future__ import annotations

import argparse
import json
import sys
from collections import Counter
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT))

from tests.qualitative_bounds import (  # noqa: E402
    SNAPSHOT_OBSERVABLES,
    _check_one_bound,
    load_bounds,
)
from tests.scenarios._cpp_helper import build_coverage_outputs  # noqa: E402

# Bucketing thresholds for |PRCC| against binary pass/fail.
STRONG_PRCC = 0.4   # >= -> prior-range issue (single prior carries signal)
MODERATE_PRCC = 0.15  # >= -> mechanism (combinatorial)
# below MODERATE -> weak / probably-not-prior


def species_dict_at(coverage: dict, section: str, i: int) -> dict:
    return {k: float(v[i]) for k, v in coverage[section].items()}


def evaluate_bounds(coverage: dict) -> tuple[np.ndarray, np.ndarray, list[str], dict[str, list[float]]]:
    """Return (pass_matrix [n_valid x n_bounds], value_matrix, bound_ids, fail_examples)."""
    bounds = load_bounds()
    bound_ids = [bid for bid in SNAPSHOT_OBSERVABLES if bid in bounds]
    n_valid = int(coverage["n_valid"])
    n_b = len(bound_ids)
    vol_cell_mL = float(coverage["vol_cell_mL"])

    pass_mat = np.zeros((n_valid, n_b), dtype=np.int8)
    val_mat = np.full((n_valid, n_b), np.nan, dtype=np.float64)
    fail_examples: dict[str, list[float]] = {bid: [] for bid in bound_ids}

    for i in range(n_valid):
        sd = species_dict_at(coverage, "base", i)
        for j, bid in enumerate(bound_ids):
            res = _check_one_bound(bid, sd, bounds[bid], vol_cell_mL=vol_cell_mL)
            val_mat[i, j] = res.value
            if "skipped" in res.message:
                pass_mat[i, j] = 1  # skip = not failing (parity with checker)
            elif res.passed:
                pass_mat[i, j] = 1
            else:
                if len(fail_examples[bid]) < 5 and not np.isnan(res.value):
                    fail_examples[bid].append(res.value)

    return pass_mat, val_mat, bound_ids, fail_examples


#: Minimum residual df for PRCC to be trustworthy. df = n_samples - n_vars.
#: Below this the rank-correlation matrix inversion goes singular and PRCCs
#: collapse to spurious +/- 1.0 with degenerate p-values.
MIN_PRCC_DF = 30


def prcc_against_binary(theta_log: np.ndarray, y_binary: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """PRCC of each column of theta_log vs binary y. Returns (prcc, pvals).

    Returns NaNs if y is constant or if residual df is too small to trust.
    """
    n_samples, n_vars = theta_log.shape
    if y_binary.std() == 0:
        return np.full(n_vars, np.nan), np.full(n_vars, np.nan)
    if n_samples - n_vars < MIN_PRCC_DF:
        return np.full(n_vars, np.nan), np.full(n_vars, np.nan)

    X_ranked = np.apply_along_axis(stats.rankdata, 0, theta_log)
    y_ranked = stats.rankdata(y_binary)
    data = np.column_stack([X_ranked, y_ranked])
    R = np.corrcoef(data, rowvar=False)
    try:
        P = np.linalg.inv(R)
    except np.linalg.LinAlgError:
        P = np.linalg.pinv(R)
    diag = P.diagonal()
    denom = np.sqrt(diag[:-1] * diag[-1])
    denom = np.where(denom == 0, np.nan, denom)
    prcc = -P[:-1, -1] / denom
    prcc = np.clip(prcc, -1, 1)
    df = max(n_samples - n_vars, 1)
    t_stat = prcc * np.sqrt(df) / np.sqrt(1 - prcc**2 + 1e-15)
    pvals = 2 * stats.t.sf(np.abs(t_stat), df)
    return prcc, pvals


def bucket(prcc: np.ndarray) -> str:
    abs_p = np.abs(prcc)
    abs_p = abs_p[~np.isnan(abs_p)]
    if abs_p.size == 0:
        return "weak-signal"
    top = abs_p.max()
    if top >= STRONG_PRCC:
        return "prior-range"
    if top >= MODERATE_PRCC:
        return "mechanism"
    return "weak-signal"


def species_fingerprint(coverage: dict, bound_id: str, fail_idx: np.ndarray, top_n: int = 6) -> str:
    """Median species values for failing draws, focused on the bound's required species."""
    from tests.qualitative_bounds import _REQUIRED_SPECIES
    required = _REQUIRED_SPECIES.get(bound_id, [])
    if fail_idx.size == 0:
        return "(no failures)"
    base = coverage["base"]
    parts = []
    for sp in required:
        if sp in base:
            vals = base[sp][fail_idx]
            med = float(np.nanmedian(vals))
            parts.append(f"{sp}={med:.3g}")
    return ", ".join(parts) if parts else "(no required species in snapshot)"


def render_report(
    out_dir: Path,
    coverage: dict,
    pass_mat: np.ndarray,
    bound_ids: list[str],
    fail_examples: dict[str, list[float]],
    prcc_results: dict[str, dict],
    bounds_lib: dict,
) -> str:
    n_valid = int(coverage["n_valid"])
    n_req = int(coverage["n_draws_requested"])
    joint_pass = int(pass_mat.all(axis=1).sum())

    lines: list[str] = []
    lines.append("# Prior-predictive bounds diagnostic")
    lines.append("")
    lines.append(f"_Generated: {datetime.now().isoformat(timespec='seconds')}_")
    lines.append("")
    lines.append(f"- **N draws requested**: {n_req}")
    lines.append(f"- **N valid (post classifier + sim)**: {n_valid}")
    lines.append(f"- **Joint pass (all snapshot bounds)**: {joint_pass}/{n_valid} ({joint_pass/n_valid:.1%})")
    lines.append("")

    # Per-bound table
    lines.append("## Per-bound pass rates")
    lines.append("")
    lines.append("| bound_id | pass | fail | fail % | bucket |")
    lines.append("|---|---:|---:|---:|---|")
    for j, bid in enumerate(bound_ids):
        col = pass_mat[:, j]
        n_pass = int(col.sum())
        n_fail = n_valid - n_pass
        rate = n_fail / n_valid * 100
        if n_fail == 0:
            bk = "—"
        else:
            bk = prcc_results[bid]["bucket"]
        lines.append(f"| `{bid}` | {n_pass} | {n_fail} | {rate:.1f}% | {bk} |")
    lines.append("")

    # Binding-bound deep dive
    lines.append("## Binding bounds — driver priors and failure fingerprints")
    lines.append("")
    binding_sorted = sorted(
        [bid for bid in bound_ids if (n_valid - pass_mat[:, bound_ids.index(bid)].sum()) > 0],
        key=lambda b: -(n_valid - pass_mat[:, bound_ids.index(b)].sum()),
    )
    for bid in binding_sorted:
        j = bound_ids.index(bid)
        col = pass_mat[:, j]
        n_fail = n_valid - int(col.sum())
        b = bounds_lib[bid]
        info = prcc_results[bid]
        lines.append(f"### `{bid}` ({n_fail} failures, {n_fail/n_valid:.0%})")
        lines.append("")
        lines.append(f"- **Bound**: lower={b.lower}, upper={b.upper}")
        lines.append(f"- **Bucket**: {info['bucket']}")
        if fail_examples[bid]:
            samps = ", ".join(f"{v:.3g}" for v in fail_examples[bid])
            lines.append(f"- **Sample failing values**: {samps}")
        fail_idx = np.where(col == 0)[0]
        fp = species_fingerprint(coverage, bid, fail_idx)
        lines.append(f"- **Failure fingerprint (median species in failing draws)**: {fp}")
        lines.append("")
        lines.append("Top-5 driver priors (PRCC vs pass):")
        lines.append("")
        lines.append("| rank | param | PRCC | p-value |")
        lines.append("|---:|---|---:|---:|")
        for rank, (name, prcc, p) in enumerate(info["top5"], start=1):
            lines.append(f"| {rank} | `{name}` | {prcc:+.3f} | {p:.2g} |")
        lines.append("")

    # Co-failure pairs
    lines.append("## Co-failure pairs")
    lines.append("")
    pair_counts: Counter = Counter()
    for i in range(n_valid):
        failed = [bound_ids[j] for j in range(len(bound_ids)) if pass_mat[i, j] == 0]
        for a in range(len(failed)):
            for b_ in range(a + 1, len(failed)):
                pair_counts[tuple(sorted((failed[a], failed[b_])))] += 1
    if pair_counts:
        lines.append("Top 15 (co-failure count):")
        lines.append("")
        lines.append("| count | bound A | bound B |")
        lines.append("|---:|---|---|")
        for (a, b_), c in pair_counts.most_common(15):
            lines.append(f"| {c} | `{a}` | `{b_}` |")
        lines.append("")

    # Global "fix this prior, helps these bounds"
    lines.append("## Global driver priors — bounds where each prior ranks top-5")
    lines.append("")
    driver_to_bounds: dict[str, list[tuple[str, float]]] = {}
    for bid, info in prcc_results.items():
        if info["bucket"] == "—":
            continue
        for name, prcc, _ in info["top5"]:
            driver_to_bounds.setdefault(name, []).append((bid, prcc))
    rows = sorted(driver_to_bounds.items(), key=lambda kv: -len(kv[1]))
    if rows:
        lines.append("| prior | n bounds | bounds (PRCC) |")
        lines.append("|---|---:|---|")
        for name, hits in rows[:25]:
            entry = ", ".join(f"`{bid}` ({prcc:+.2f})" for bid, prcc in hits)
            lines.append(f"| `{name}` | {len(hits)} | {entry} |")
        lines.append("")

    lines.append("## Notes on buckets")
    lines.append("")
    lines.append(
        f"- **prior-range** (max |PRCC| ≥ {STRONG_PRCC}): a single prior carries the signal — try shifting its median or tightening its range."
    )
    lines.append(
        f"- **mechanism** (max |PRCC| in [{MODERATE_PRCC}, {STRONG_PRCC})): no single prior dominates — the bound responds to a combination. Look at the top-5 jointly; consider reparameterizing as a ratio or fixing the rate-constant balance."
    )
    lines.append(
        "- **weak-signal** (max |PRCC| < " + str(MODERATE_PRCC) + "): no prior in the live set strongly predicts pass/fail. Either the bound itself is mis-derived (re-check evidence_snippet against source) or the failure stems from a structural model issue not captured by these priors."
    )
    lines.append("")

    return "\n".join(lines)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-draws", type=int, default=1000)
    ap.add_argument("--seed", type=int, default=2025)
    ap.add_argument("--out", type=Path, default=REPO_ROOT / "results" / "prior_diagnostic")
    ap.add_argument("--no-cache", action="store_true", help="Force fresh sim")
    ap.add_argument(
        "--prior",
        choices=("base", "composite"),
        default="base",
        help="base = pdac_priors.csv only (raw prior); "
        "composite = base CSV tightened by --submodel-priors-yaml (Stage-1-calibrated, what NPE actually sees)",
    )
    ap.add_argument(
        "--submodel-priors-yaml",
        type=Path,
        default=REPO_ROOT / "notes" / "calibration" / "submodel_priors.yaml",
        help="Composed-prior YAML produced by parameter_audit.py (default: notes/calibration/submodel_priors.yaml)",
    )
    ap.add_argument(
        "--no-restriction",
        action="store_true",
        help="Skip the restriction classifier (use when composite-prior samples "
        "fall outside the classifier's training distribution)",
    )
    args = ap.parse_args()

    out_dir = args.out / args.prior
    out_dir.mkdir(parents=True, exist_ok=True)

    composite_yaml = args.submodel_priors_yaml if args.prior == "composite" else None
    label = f"{args.prior} prior" + (f" ({composite_yaml.name})" if composite_yaml else "")
    print(f"[1/5] sampling {args.n_draws} thetas (seed={args.seed}), {label}, "
          f"{'no classifier' if args.no_restriction else 'classifier-filtered'} ...")
    # Composite prior is harder for the classifier (trained on base) -- bump
    # the resample budget so we don't fail to reach n_target.
    over = 2.5 if composite_yaml else 1.6
    attempts = 12 if composite_yaml else 6
    coverage = build_coverage_outputs(
        n_draws=args.n_draws,
        seed=args.seed,
        use_restriction=not args.no_restriction,
        include_treatment=False,
        cache=not args.no_cache,
        composite_prior_yaml=composite_yaml,
        sampler_oversample_factor=over,
        sampler_max_attempts=attempts,
    )
    n_valid = int(coverage["n_valid"])
    print(f"      {n_valid}/{args.n_draws} thetas survived classifier+sim")

    if "theta_valid" not in coverage:
        raise RuntimeError(
            "coverage cache is from before the theta_valid patch — rerun with --no-cache to regenerate"
        )
    theta_valid = np.asarray(coverage["theta_valid"], dtype=np.float64)
    param_names = list(np.asarray(coverage["param_names"], dtype=object).tolist())

    print("[2/5] evaluating snapshot bounds per theta ...")
    pass_mat, val_mat, bound_ids, fail_examples = evaluate_bounds(coverage)
    bounds_lib = load_bounds()

    print("[3/5] running PRCC for each binding bound ...")
    theta_log = np.log(np.clip(theta_valid, 1e-30, None))
    prcc_results: dict[str, dict] = {}
    for j, bid in enumerate(bound_ids):
        col = pass_mat[:, j]
        n_fail = n_valid - int(col.sum())
        if n_fail == 0:
            prcc_results[bid] = {"bucket": "—", "top5": [], "prcc": None}
            continue
        prcc, pvals = prcc_against_binary(theta_log, col.astype(np.float64))
        order = np.argsort(-np.abs(np.nan_to_num(prcc, nan=0.0)))
        top5 = [(param_names[k], float(prcc[k]), float(pvals[k])) for k in order[:5]]
        prcc_results[bid] = {
            "bucket": bucket(prcc),
            "top5": top5,
            "prcc": prcc.tolist(),
            "pvals": pvals.tolist(),
        }

    print("[4/5] writing markdown report ...")
    report = render_report(out_dir, coverage, pass_mat, bound_ids, fail_examples, prcc_results, bounds_lib)
    (out_dir / "report.md").write_text(report)

    print("[5/5] caching probe data ...")
    np.savez_compressed(
        out_dir / "probe_data.npz",
        theta_valid=theta_valid,
        param_names=np.asarray(param_names, dtype=object),
        bound_ids=np.asarray(bound_ids, dtype=object),
        pass_mat=pass_mat,
        val_mat=val_mat,
    )
    summary = {
        "n_draws_requested": int(coverage["n_draws_requested"]),
        "n_valid": n_valid,
        "joint_pass": int(pass_mat.all(axis=1).sum()),
        "buckets": {bid: prcc_results[bid]["bucket"] for bid in bound_ids},
    }
    (out_dir / "summary.json").write_text(json.dumps(summary, indent=2))
    print(f"      report: {out_dir / 'report.md'}")
    print(f"      data:   {out_dir / 'probe_data.npz'}")


if __name__ == "__main__":
    main()
