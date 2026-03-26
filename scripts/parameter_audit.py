#!/usr/bin/env python3
"""Parameter coverage audit for PDAC QSP model.

Auto-detects available data and reports:
- Stage 0: Prior coverage, submodel target coverage, PRCC-weighted priority
- Stage 1: Submodel posterior contraction (when inference results exist)
- Stage 2: NPE posterior shifts vs submodel posteriors (when SBI results exist)

Usage:
    python scripts/parameter_audit.py
    python scripts/parameter_audit.py --output notes/calibration/parameter_audit_report.md
"""

import argparse
import csv
import re
from collections import defaultdict
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parent.parent
PRIORS_CSV = ROOT / "parameters" / "pdac_priors.csv"
SUBMODEL_DIR = ROOT / "calibration_targets" / "submodel_targets"
PARAM_GROUPS = SUBMODEL_DIR / "parameter_groups.yaml"
PRCC_CSV = ROOT / "results" / "prcc_sensitivity" / "aggregate_parameter_ranking.csv"
SUBMODEL_PRIORS = SUBMODEL_DIR / "submodel_priors.yaml"
COMPARE_RESULTS = SUBMODEL_DIR / "compare_inference_results.yaml"
SBI_DIR = ROOT / "figures"


# ---------------------------------------------------------------------------
# Data loaders
# ---------------------------------------------------------------------------


def load_priors(path: Path) -> dict:
    """Load pdac_priors.csv → {name: {median, sigma, units, distribution}}."""
    params = {}
    with open(path) as f:
        reader = csv.reader(f)
        for row in reader:
            if len(row) < 6 or not row[0].strip():
                continue
            name = row[0].strip()
            try:
                median = float(row[1])
                sigma = float(row[5])
            except (ValueError, IndexError):
                continue
            params[name] = {
                "median": median,
                "units": row[2].strip(),
                "distribution": row[3].strip(),
                "sigma": sigma,
            }
    return params


def load_submodel_targets(submodel_dir: Path) -> dict:
    """Scan submodel target YAMLs → {param_name: [target_ids]}."""
    coverage = defaultdict(list)
    for yaml_path in sorted(submodel_dir.glob("*_deriv*.yaml")):
        try:
            with open(yaml_path) as f:
                data = yaml.safe_load(f)
        except Exception:
            continue
        if not data or "calibration" not in data:
            continue
        target_id = data.get("target_id", yaml_path.stem)
        for p in data["calibration"].get("parameters", []):
            name = p.get("name", "")
            if not p.get("nuisance", False) and name:
                coverage[name].append(target_id)
    return dict(coverage)


def load_parameter_groups(path: Path) -> dict:
    """Load parameter_groups.yaml → {param_name: group_id}."""
    if not path.exists():
        return {}
    with open(path) as f:
        data = yaml.safe_load(f)
    membership = {}
    for group in data.get("groups", []):
        gid = group.get("group_id", "unknown")
        for member in group.get("members", []):
            membership[member["name"]] = gid
    return membership


def load_prcc(path: Path) -> dict:
    """Load PRCC rankings → {param_name: {rank, mean_abs_prcc, significant}}."""
    if not path.exists():
        return {}
    rankings = {}
    with open(path) as f:
        reader = csv.DictReader(f)
        for row in reader:
            name = row.get("parameter", "").strip()
            if not name:
                continue
            rankings[name] = {
                "rank": int(row.get("rank_prcc", 999)),
                "mean_abs_prcc": float(row.get("mean_abs_prcc", 0)),
                "significant": row.get("significant", "").lower() == "true",
            }
    return rankings


def load_submodel_priors(path: Path) -> dict | None:
    """Load submodel_priors.yaml → {param_name: {median, sigma, cv, source_targets}}."""
    if not path.exists():
        return None
    with open(path) as f:
        data = yaml.safe_load(f)
    if not data or "parameters" not in data:
        return None
    result = {"metadata": data.get("metadata", {}), "parameters": {}}
    for p in data["parameters"]:
        name = p["name"]
        marginal = p.get("marginal", {})
        result["parameters"][name] = {
            "distribution": marginal.get("distribution", "?"),
            "mu": marginal.get("mu"),
            "sigma": marginal.get("sigma"),
            "median": marginal.get("median"),
            "cv": marginal.get("cv"),
            "source_targets": p.get("source_targets", []),
        }
    return result


def load_compare_results(path: Path) -> dict | None:
    """Load compare_inference_results.yaml → structured comparison data."""
    if not path.exists():
        return None
    with open(path) as f:
        data = yaml.safe_load(f)
    if not data or "parameters" not in data:
        return None
    return data


def find_sbi_posteriors(sbi_dir: Path) -> list:
    """Find SBI posterior summary CSVs."""
    results = []
    for d in sorted(sbi_dir.glob("sbi_*")):
        summary = d / "posterior_summary.csv"
        samples = d / "posterior_samples.csv"
        if summary.exists() and samples.exists():
            results.append(
                {
                    "name": d.name,
                    "summary_path": summary,
                    "samples_path": samples,
                }
            )
    return results


def load_posterior_summary(path: Path) -> dict:
    """Load posterior_summary.csv → {param: {mean, std, median, ci_lo, ci_hi}}."""
    posteriors = {}
    with open(path) as f:
        reader = csv.DictReader(f)
        for row in reader:
            name = row.get("", row.get("Unnamed: 0", "")).strip()
            if not name:
                continue
            try:
                posteriors[name] = {
                    "mean": float(row.get("mean", 0)),
                    "std": float(row.get("std", 0)),
                    "median": float(row.get("50%", 0)),
                    "ci_lo": float(row.get("2.5%", 0)),
                    "ci_hi": float(row.get("97.5%", 0)),
                }
            except (ValueError, TypeError):
                continue
    return posteriors


# ---------------------------------------------------------------------------
# Priority scoring
# ---------------------------------------------------------------------------


def classify_param(name: str) -> str:
    """Classify parameter by type based on naming conventions."""
    if re.search(r"_50|EC50|ec50", name):
        return "EC50"
    if re.search(r"^k_.*sec$|^k_.*Sec$|^k_.*_sec_", name):
        return "secretion"
    if re.search(r"^k_.*deg$|^k_.*_deg$|^k_.*clear$", name):
        return "degradation"
    if re.search(r"^k_.*death$|^k_.*_death$", name):
        return "death"
    if re.search(r"^k_.*pro$|^k_.*prolif$|^k_.*_pro_", name):
        return "proliferation"
    if re.search(r"^k_.*rec$|^k_.*_rec$|^q_", name):
        return "trafficking"
    if re.search(r"^k_.*pol$|^k_.*_pol$", name):
        return "polarization"
    if re.search(r"^k_.*act$|^k_.*_act$|^k_.*activation", name):
        return "activation"
    if re.search(r"^k_.*kill$|^k_.*phago$", name):
        return "killing"
    if re.search(r"^k_.*exh", name):
        return "exhaustion"
    if re.search(r"^f_|^rho_|^r_", name):
        return "fraction"
    if re.search(r"^n_|^N_|^N0$", name):
        return "count"
    if re.search(r"^d_|^phi_|^E_", name):
        return "biophysical"
    return "rate"


def _fmt_sigma(val) -> str:
    """Format sigma values consistently."""
    if val is None:
        return "---"
    return f"{float(val):.2f}"


def _contraction_bar(contraction: float) -> str:
    """Visual contraction indicator."""
    if contraction >= 0.5:
        return f"**{contraction:.0%}**"
    if contraction >= 0.2:
        return f"{contraction:.0%}"
    if contraction >= 0:
        return f"~{contraction:.0%}~"
    return f"_{contraction:.0%}_"


def compute_priority(
    sigma: float,
    prcc_rank: int | None,
    n_targets: int,
    in_group: bool,
) -> float:
    """Higher score = higher priority for extraction.

    Factors:
    - High sigma (unconstrained) → high priority
    - Low PRCC rank (high sensitivity) → high priority
    - No existing targets → high priority
    - Not in a parameter group (no partial pooling fallback) → higher priority
    """
    # Sigma contribution (0-1, normalized to typical range 0.3-1.5)
    sigma_score = min(sigma / 1.0, 1.5)

    # PRCC contribution (0-1, rank 1 = highest)
    if prcc_rank is not None:
        prcc_score = max(0, 1.0 - (prcc_rank - 1) / 194)
    else:
        prcc_score = 0.3  # unknown sensitivity → moderate

    # Target coverage penalty
    coverage_penalty = 1.0 / (1 + n_targets)

    # Group membership discount (grouped params get partial pooling)
    group_factor = 0.7 if in_group else 1.0

    return sigma_score * prcc_score * coverage_penalty * group_factor


# ---------------------------------------------------------------------------
# Report generation
# ---------------------------------------------------------------------------


def generate_report(
    priors: dict,
    targets: dict,
    groups: dict,
    prcc: dict,
    submodel_posteriors: dict | None,
    compare_results: dict | None,
    sbi_runs: list,
) -> str:
    import math

    lines = []
    n_total = len(priors)
    n_covered = sum(1 for p in priors if p in targets)
    n_grouped = sum(1 for p in priors if p in groups)
    has_prcc = bool(prcc)

    # Compute scored list early (used in summary and detail)
    scored = []
    for name, info in priors.items():
        if name in targets:
            continue
        prcc_info = prcc.get(name, {})
        prcc_rank = prcc_info.get("rank") if prcc_info else None
        scored.append({
            "name": name,
            "score": compute_priority(info["sigma"], prcc_rank, 0, name in groups),
            "sigma": info["sigma"],
            "units": info["units"],
            "prcc_rank": prcc_rank,
            "prcc_significant": prcc_info.get("significant", False),
            "group": groups.get(name),
            "type": classify_param(name),
        })
    scored.sort(key=lambda x: x["score"], reverse=True)

    # ================================================================
    # HEADER + EXECUTIVE SUMMARY
    # ================================================================
    lines.append("# Parameter Coverage Audit\n")

    # Progress bar
    pct = 100 * n_covered / n_total
    filled = round(pct / 5)
    bar = "=" * filled + "-" * (20 - filled)
    lines.append(f"**Coverage: [{bar}] {n_covered}/{n_total} ({pct:.0f}%)**\n")

    # Stages available
    stages = ["Stage 0 (targets + PRCC)"]
    if submodel_posteriors:
        stages.append("Stage 1 (submodel posteriors)")
    if compare_results:
        stages.append("Stage 1b (single vs joint)")
    if sbi_runs:
        stages.append(f"Stage 2 ({len(sbi_runs)} SBI runs)")
    lines.append(f"Data available: {' | '.join(stages)}\n")

    # Action items
    lines.append("### Action Items\n")

    # Top 3 to extract
    if scored:
        lines.append("**Next parameters to extract** (highest priority score):\n")
        for i, s in enumerate(scored[:5], 1):
            rank_str = f"PRCC #{s['prcc_rank']}" if s['prcc_rank'] else "no PRCC"
            # Show post-inference sigma if available, otherwise prior
            name = s["name"]
            sigma_val = s["sigma"]
            sigma_src = "prior"
            if compare_results and name in compare_results.get("parameters", {}):
                joint = compare_results["parameters"][name].get("joint", {})
                if joint and joint.get("sigma") is not None:
                    sigma_val = joint["sigma"]
                    sigma_src = "joint"
            elif submodel_posteriors and name in submodel_posteriors.get("parameters", {}):
                sp_sigma = submodel_posteriors["parameters"][name].get("sigma")
                if sp_sigma is not None:
                    sigma_val = sp_sigma
                    sigma_src = "post"
            lines.append(f"{i}. `{s['name']}` — {s['type']}, sigma={sigma_val:.2f} ({sigma_src}), {rank_str}")
        lines.append("")

    # Tension warnings from compare_inference
    if compare_results:
        tension = {k: v for k, v in compare_results["parameters"].items() if v.get("tension")}
        high_z = {
            k: v for k, v in compare_results["parameters"].items()
            if v.get("flags") and "high_z_score" in v["flags"]
        }
        if tension:
            lines.append(f"**Inter-target tension** ({len(tension)} params with >3x disagreement):\n")
            for pname in sorted(tension):
                lines.append(f"- `{pname}` — review targets for conflicting data")
            lines.append("")
        if high_z:
            lines.append(f"**Prior-data conflict** ({len(high_z)} params with z-score > 2):\n")
            for pname, pdata in sorted(high_z.items(), key=lambda x: -x[1]["joint"]["z_score"]):
                z = pdata["joint"]["z_score"]
                lines.append(f"- `{pname}` (z={z:.1f}) — consider updating prior")
            lines.append("")

    if not has_prcc:
        lines.append("**PRCC rankings are stale or missing.** Run `python workflows/prcc_sensitivity.py` to update.\n")

    # ================================================================
    # STAGE 0: COVERAGE
    # ================================================================
    lines.append("---\n")
    lines.append("## Stage 0: Parameter Coverage\n")

    # Covered parameters (compact)
    lines.append(f"### Covered Parameters ({n_covered})\n")
    lines.append("| Parameter | Type | Sigma | Targets | Group | PRCC |")
    lines.append("|-----------|------|-------|---------|-------|------|")
    for name in sorted(targets.keys()):
        if name not in priors:
            continue
        ptype = classify_param(name)
        sigma = priors[name]["sigma"]
        n_t = len(targets[name])
        group = groups.get(name, "")
        rank = prcc.get(name, {}).get("rank")
        rank_str = f"#{rank}" if rank else ""
        lines.append(f"| `{name}` | {ptype} | {sigma:.2f} | {n_t} | {group} | {rank_str} |")
    lines.append("")

    # Priority list
    lines.append(f"### Unconstrained Priority List ({len(scored)} parameters)\n")
    lines.append("> Score = sigma x PRCC sensitivity x coverage penalty x group discount\n")
    lines.append("| # | Parameter | Type | Sigma | PRCC | Group | Score |")
    lines.append("|--:|-----------|------|------:|-----:|-------|------:|")
    for i, s in enumerate(scored[:30], 1):
        group = s["group"] or ""
        rank = f"#{s['prcc_rank']}" if s["prcc_rank"] is not None else ""
        lines.append(
            f"| {i} | `{s['name']}` | {s['type']} | {s['sigma']:.2f} | "
            f"{rank} | {group} | {s['score']:.2f} |"
        )
    if len(scored) > 30:
        lines.append(f"| | *...{len(scored) - 30} more* | | | | | |")
    lines.append("")

    # By-type summary (horizontal, compact)
    type_counts = defaultdict(int)
    for s in scored:
        type_counts[s["type"]] += 1
    type_summary = " | ".join(f"**{t}** {c}" for t, c in sorted(type_counts.items(), key=lambda x: -x[1]))
    lines.append(f"Unconstrained by type: {type_summary}\n")

    # Easy extraction candidates (EC50s and secretion rates together)
    easy = [s for s in scored if s["type"] in ("EC50", "secretion")]
    if easy:
        lines.append("### Easy Extraction Candidates\n")
        lines.append("EC50s use `direct_fit` (Hill curve). Secretion rates use `batch_accumulation` (ELISA data).\n")
        lines.append("| Parameter | Type | Sigma | PRCC | Units |")
        lines.append("|-----------|------|------:|-----:|-------|")
        for s in sorted(easy, key=lambda x: x["score"], reverse=True)[:20]:
            rank = f"#{s['prcc_rank']}" if s["prcc_rank"] is not None else ""
            lines.append(f"| `{s['name']}` | {s['type']} | {s['sigma']:.2f} | {rank} | {s['units']} |")
        lines.append("")

    # Parameter group coverage (compact table)
    if groups:
        lines.append("### Parameter Group Coverage\n")
        group_members = defaultdict(list)
        for name, gid in groups.items():
            group_members[gid].append((name, name in targets))
        lines.append("| Group | Coverage | Covered | Uncovered |")
        lines.append("|-------|----------|---------|-----------|")
        for gid, members in sorted(group_members.items()):
            n_cov = sum(1 for _, c in members if c)
            n_tot = len(members)
            covered = ", ".join(f"`{n}`" for n, c in members if c) or "---"
            uncovered = ", ".join(f"`{n}`" for n, c in members if not c) or "---"
            lines.append(f"| {gid} | {n_cov}/{n_tot} | {covered} | {uncovered} |")
        lines.append("")

    # ================================================================
    # STAGE 1: SUBMODEL POSTERIORS
    # ================================================================
    if submodel_posteriors:
        sp = submodel_posteriors["parameters"]
        meta = submodel_posteriors["metadata"]
        lines.append("---\n")
        lines.append("## Stage 1: Submodel Posteriors\n")
        lines.append(
            f"*{meta.get('n_targets', '?')} targets, "
            f"{meta.get('n_parameters', '?')} parameters, "
            f"{meta.get('timestamp', '?')[:10]}*\n"
        )

        # Sort by contraction (best first)
        sp_sorted = []
        for name, info in sp.items():
            prior_sigma = priors.get(name, {}).get("sigma")
            post_sigma = info.get("sigma")
            if prior_sigma and post_sigma:
                contr = 1.0 - post_sigma / prior_sigma
            else:
                contr = None
            sp_sorted.append((name, info, contr))
        sp_sorted.sort(key=lambda x: -(x[2] or -99))

        lines.append("| Parameter | Prior Sigma | Post Sigma | Median | CV | Contraction |")
        lines.append("|-----------|:----------:|:---------:|-------:|---:|:-----------:|")
        for name, info, contr in sp_sorted:
            prior_sigma = priors.get(name, {}).get("sigma")
            ps = _fmt_sigma(info.get("sigma"))
            pm = f"{info['median']:.4g}" if info.get("median") is not None else "---"
            cv = f"{info['cv']:.2f}" if info.get("cv") is not None else "---"
            contr_str = _contraction_bar(contr) if contr is not None else "---"
            lines.append(f"| `{name}` | {_fmt_sigma(prior_sigma)} | {ps} | {pm} | {cv} | {contr_str} |")
        lines.append("")

        # Weak contraction callout
        weak = [(n, i, c) for n, i, c in sp_sorted if c is not None and c < 0.2]
        if weak:
            lines.append(
                f"> **{len(weak)} parameters with weak contraction (<20%):** "
                + ", ".join(f"`{n}`" for n, _, _ in weak)
                + "\n"
            )

    # ================================================================
    # STAGE 1b: COMPARE INFERENCE
    # ================================================================
    if compare_results:
        cr_meta = compare_results["metadata"]
        cr_params = compare_results["parameters"]
        lines.append("---\n")
        lines.append("## Stage 1b: Inference Comparison\n")
        n_div = cr_meta.get("num_divergences", 0)
        div_warn = f" ({n_div} divergences)" if n_div > 0 else ""
        lines.append(
            f"*{cr_meta.get('n_targets', '?')} targets, "
            f"{cr_meta.get('n_parameters', '?')} parameters, "
            f"{cr_meta.get('timestamp', '?')[:10]}{div_warn}*\n"
        )

        # Tension
        tension_params = {k: v for k, v in cr_params.items() if v.get("tension")}
        if tension_params:
            lines.append("### Inter-target Tension\n")
            lines.append("These parameters get different estimates from different targets (>3x spread).\n")
            for pname, pdata in sorted(tension_params.items()):
                singles = pdata.get("single_targets", [])
                medians = [s["median"] for s in singles]
                ratio = max(medians) / min(medians) if min(medians) > 0 else float("inf")
                lines.append(f"**`{pname}`** ({ratio:.1f}x spread)\n")
                lines.append("| Target | Median | Contraction |")
                lines.append("|--------|-------:|:-----------:|")
                for s in singles:
                    lines.append(f"| {s['target_id']} | {s['median']:.4g} | {s['contraction']:.0%} |")
                lines.append("")

        # Flagged — split by category
        weak_contr = {
            k: v for k, v in cr_params.items()
            if v.get("flags") and "weak_contraction" in v["flags"]
        }
        high_z = {
            k: v for k, v in cr_params.items()
            if v.get("flags") and "high_z_score" in v["flags"]
        }

        if high_z:
            lines.append("### Prior-Data Conflict (z-score > 2)\n")
            lines.append("The data strongly disagrees with the CSV prior. Consider updating the prior.\n")
            lines.append("| Parameter | z-score | Contraction | Joint Median |")
            lines.append("|-----------|:------:|:-----------:|------------:|")
            for pname, pdata in sorted(high_z.items(), key=lambda x: -x[1]["joint"]["z_score"]):
                j = pdata["joint"]
                lines.append(
                    f"| `{pname}` | {j['z_score']:.1f} | "
                    f"{j['contraction']:.0%} | {j['median']:.4g} |"
                )
            lines.append("")

        if weak_contr:
            # Exclude ones already shown in high_z
            weak_only = {k: v for k, v in weak_contr.items() if k not in high_z}
            if weak_only:
                lines.append("### Weak Contraction (data barely moved the prior)\n")
                lines.append(
                    "> "
                    + ", ".join(f"`{k}`" for k in sorted(weak_only))
                    + "\n"
                )

        # MCMC warnings
        diag_warnings = [
            (pname, pdata.get("mcmc_diagnostics", {}))
            for pname, pdata in cr_params.items()
            if pdata.get("mcmc_diagnostics", {}).get("n_eff", 999) < 100
            or pdata.get("mcmc_diagnostics", {}).get("r_hat", 1.0) > 1.05
        ]
        if diag_warnings:
            lines.append("### MCMC Warnings\n")
            for pname, diag in diag_warnings:
                lines.append(f"- `{pname}`: n_eff={diag.get('n_eff', '?')}, r_hat={diag.get('r_hat', '?')}")
            lines.append("")

    # ================================================================
    # STAGE 2: SBI POSTERIORS
    # ================================================================
    if sbi_runs:
        lines.append("---\n")
        lines.append("## Stage 2: SBI Posteriors\n")
        for run in sbi_runs:
            posteriors = load_posterior_summary(run["summary_path"])
            if not posteriors:
                continue
            lines.append(f"### {run['name']}\n")
            lines.append("| Parameter | Prior | Post Median | CI95 | Contracted? |")
            lines.append("|-----------|------:|----------:|------|:-----------:|")
            for name, post in sorted(posteriors.items()):
                if name not in priors:
                    continue
                prior = priors[name]
                prior_sig = prior["sigma"]
                post_med = post["median"]
                ci_lo, ci_hi = post["ci_lo"], post["ci_hi"]
                prior_ci_width = math.exp(prior_sig * 1.96) / math.exp(-prior_sig * 1.96)
                post_ci_width = ci_hi / max(ci_lo, 1e-30)
                contracted = "Yes" if post_ci_width < prior_ci_width * 0.8 else "No"
                lines.append(
                    f"| `{name}` | {prior['median']:.4g} | "
                    f"{post_med:.4g} | [{ci_lo:.3g}, {ci_hi:.3g}] | {contracted} |"
                )
            lines.append("")

    return "\n".join(lines)


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------


def main():
    parser = argparse.ArgumentParser(description="Parameter coverage audit")
    parser.add_argument(
        "--output",
        type=Path,
        default=None,
        help="Output markdown file (default: print to stdout)",
    )
    args = parser.parse_args()

    priors = load_priors(PRIORS_CSV)
    targets = load_submodel_targets(SUBMODEL_DIR)
    groups = load_parameter_groups(PARAM_GROUPS)
    prcc = load_prcc(PRCC_CSV)
    submodel_posteriors = load_submodel_priors(SUBMODEL_PRIORS)
    compare_results = load_compare_results(COMPARE_RESULTS)
    sbi_runs = find_sbi_posteriors(SBI_DIR)

    report = generate_report(
        priors, targets, groups, prcc, submodel_posteriors, compare_results, sbi_runs
    )

    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(report)
        print(f"Report written to {args.output}")
    else:
        print(report)


if __name__ == "__main__":
    main()
