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
        return "secretion_rate"
    if re.search(r"^k_.*deg$|^k_.*_deg$|^k_.*clear$", name):
        return "degradation_rate"
    if re.search(r"^k_.*death$|^k_.*_death$", name):
        return "death_rate"
    if re.search(r"^k_.*pro$|^k_.*prolif$|^k_.*_pro_", name):
        return "proliferation_rate"
    if re.search(r"^k_.*rec$|^k_.*_rec$|^q_", name):
        return "trafficking_rate"
    if re.search(r"^f_|^n_|^rho_|^N_|^r_", name):
        return "dimensionless"
    return "other"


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
    lines = []
    lines.append("# Parameter Coverage Audit Report\n")

    # ---- Summary stats ----
    n_total = len(priors)
    n_covered = sum(1 for p in priors if p in targets)
    n_grouped = sum(1 for p in priors if p in groups)
    n_prcc = len(prcc)
    lines.append("## Summary\n")
    lines.append(f"- **Total parameters:** {n_total}")
    lines.append(f"- **With submodel targets:** {n_covered} ({100*n_covered/n_total:.0f}%)")
    lines.append(f"- **In parameter groups:** {n_grouped}")
    lines.append(f"- **PRCC rankings available:** {'Yes' if n_prcc else 'No (re-run prcc_sensitivity.py)'}")
    if sbi_runs:
        lines.append(f"- **SBI posterior runs found:** {len(sbi_runs)} ({', '.join(r['name'] for r in sbi_runs)})")
    else:
        lines.append("- **SBI posterior runs found:** None")
    lines.append("")

    # ---- Covered parameters ----
    lines.append("## Parameters with Submodel Targets\n")
    lines.append("| Parameter | Sigma | # Targets | Group | PRCC Rank |")
    lines.append("|-----------|-------|-----------|-------|-----------|")
    for name in sorted(targets.keys()):
        if name not in priors:
            continue
        sigma = priors[name]["sigma"]
        n_t = len(targets[name])
        group = groups.get(name, "—")
        rank = prcc.get(name, {}).get("rank", "—")
        lines.append(f"| `{name}` | {sigma:.2f} | {n_t} | {group} | {rank} |")
    lines.append("")

    # ---- Priority list (unconstrained) ----
    lines.append("## Priority Extraction List (Unconstrained Parameters)\n")
    lines.append("Ranked by: sigma x PRCC sensitivity x (no existing targets) x (no group fallback)\n")

    scored = []
    for name, info in priors.items():
        if name in targets:
            continue  # already covered
        prcc_info = prcc.get(name, {})
        prcc_rank = prcc_info.get("rank") if prcc_info else None
        in_group = name in groups
        score = compute_priority(
            info["sigma"],
            prcc_rank,
            0,
            in_group,
        )
        ptype = classify_param(name)
        scored.append(
            {
                "name": name,
                "score": score,
                "sigma": info["sigma"],
                "units": info["units"],
                "prcc_rank": prcc_rank,
                "prcc_significant": prcc_info.get("significant", False),
                "group": groups.get(name),
                "type": ptype,
            }
        )

    scored.sort(key=lambda x: x["score"], reverse=True)

    # Top 30
    lines.append("### Top 30 Priority Parameters\n")
    lines.append("| # | Parameter | Type | Sigma | PRCC Rank | Sig? | Group | Score |")
    lines.append("|---|-----------|------|-------|-----------|------|-------|-------|")
    for i, s in enumerate(scored[:30], 1):
        sig = "Y" if s["prcc_significant"] else "N" if s["prcc_rank"] else "?"
        group = s["group"] or "—"
        rank = s["prcc_rank"] if s["prcc_rank"] is not None else "—"
        lines.append(
            f"| {i} | `{s['name']}` | {s['type']} | {s['sigma']:.2f} | "
            f"{rank} | {sig} | {group} | {s['score']:.3f} |"
        )
    lines.append("")

    # ---- By type breakdown ----
    lines.append("### Unconstrained by Type\n")
    type_counts = defaultdict(int)
    for s in scored:
        type_counts[s["type"]] += 1
    for ptype, count in sorted(type_counts.items(), key=lambda x: -x[1]):
        lines.append(f"- **{ptype}:** {count}")
    lines.append("")

    # ---- EC50s specifically (easy extraction candidates) ----
    ec50s = [s for s in scored if s["type"] == "EC50"]
    if ec50s:
        lines.append("### Unconstrained EC50 Parameters (direct_fit candidates)\n")
        lines.append("| Parameter | Sigma | PRCC Rank | Units |")
        lines.append("|-----------|-------|-----------|-------|")
        for s in ec50s:
            rank = s["prcc_rank"] if s["prcc_rank"] is not None else "—"
            lines.append(f"| `{s['name']}` | {s['sigma']:.2f} | {rank} | {s['units']} |")
        lines.append("")

    # ---- Secretion rates (batch_accumulation candidates) ----
    sec_rates = [s for s in scored if s["type"] == "secretion_rate"]
    if sec_rates:
        lines.append("### Unconstrained Secretion Rates (batch_accumulation candidates)\n")
        lines.append("| Parameter | Sigma | PRCC Rank | Units |")
        lines.append("|-----------|-------|-----------|-------|")
        for s in sec_rates:
            rank = s["prcc_rank"] if s["prcc_rank"] is not None else "—"
            lines.append(f"| `{s['name']}` | {s['sigma']:.2f} | {rank} | {s['units']} |")
        lines.append("")

    # ---- Parameter group coverage ----
    if groups:
        lines.append("## Parameter Group Coverage\n")
        group_members = defaultdict(list)
        for name, gid in groups.items():
            covered = "covered" if name in targets else "uncovered"
            group_members[gid].append((name, covered))
        for gid, members in sorted(group_members.items()):
            n_cov = sum(1 for _, s in members if s == "covered")
            lines.append(f"### {gid} ({n_cov}/{len(members)} covered)\n")
            for name, status in members:
                icon = "+" if status == "covered" else "-"
                sigma = priors.get(name, {}).get("sigma", "?")
                lines.append(f"  {icon} `{name}` (sigma={sigma})")
            lines.append("")

    # ---- Stage 1: Submodel posterior analysis ----
    if submodel_posteriors:
        meta = submodel_posteriors["metadata"]
        sp = submodel_posteriors["parameters"]
        lines.append("## Stage 1: Submodel Posterior Summary\n")
        lines.append(
            f"*Generated by `{meta.get('generated_by', '?')}` — "
            f"{meta.get('n_targets', '?')} targets, "
            f"{meta.get('n_parameters', '?')} parameters, "
            f"{meta.get('n_samples', '?')} samples, "
            f"{meta.get('timestamp', '?')[:10]}*\n"
        )
        lines.append("| Parameter | Prior Sigma | Post Sigma | Post Median | CV | Contraction | # Targets |")
        lines.append("|-----------|-------------|------------|-------------|-----|-------------|-----------|")
        for name in sorted(sp.keys()):
            info = sp[name]
            prior_sigma = priors.get(name, {}).get("sigma")
            post_sigma = info.get("sigma")
            post_median = info.get("median")
            cv = info.get("cv")
            n_src = len(info.get("source_targets", []))
            if prior_sigma and post_sigma:
                contraction = 1.0 - post_sigma / prior_sigma
                contraction_str = f"{contraction:.0%}"
            else:
                contraction_str = "—"
            ps_str = f"{post_sigma:.3f}" if post_sigma is not None else "—"
            pm_str = f"{post_median:.4g}" if post_median is not None else "—"
            cv_str = f"{cv:.2f}" if cv is not None else "—"
            lines.append(
                f"| `{name}` | {prior_sigma or '—'} | "
                f"{ps_str} | {pm_str} | "
                f"{cv_str} | {contraction_str} | {n_src} |"
            )
        lines.append("")

        # Flag params that didn't contract well
        weak = [
            (name, info)
            for name, info in sp.items()
            if info.get("sigma")
            and priors.get(name, {}).get("sigma")
            and info["sigma"] / priors[name]["sigma"] > 0.8
        ]
        if weak:
            lines.append("### Weak contraction (post_sigma > 80% of prior_sigma)\n")
            lines.append("These parameters have submodel targets but the data barely moved the prior.\n")
            for name, info in sorted(weak, key=lambda x: -x[1]["sigma"]):
                ratio = info["sigma"] / priors[name]["sigma"]
                src = ", ".join(info.get("source_targets", []))
                lines.append(f"- `{name}` ({ratio:.0%} of prior) — targets: {src}")
            lines.append("")

    # ---- Stage 1b: Compare inference (single vs joint) ----
    if compare_results:
        cr_meta = compare_results["metadata"]
        cr_params = compare_results["parameters"]
        lines.append("## Stage 1b: Single vs Joint Inference Comparison\n")
        lines.append(
            f"*{cr_meta.get('n_targets', '?')} targets, "
            f"{cr_meta.get('n_parameters', '?')} parameters, "
            f"{cr_meta.get('num_divergences', '?')} divergences, "
            f"{cr_meta.get('timestamp', '?')[:10]}*\n"
        )

        # Tension flags
        tension_params = {
            k: v for k, v in cr_params.items() if v.get("tension")
        }
        if tension_params:
            lines.append("### Inter-target Tension (single-target estimates disagree >3x)\n")
            for pname, pdata in sorted(tension_params.items()):
                singles = pdata.get("single_targets", [])
                medians = [s["median"] for s in singles]
                ratio = max(medians) / min(medians) if min(medians) > 0 else float("inf")
                lines.append(f"- **`{pname}`** ({ratio:.1f}x spread):")
                for s in singles:
                    lines.append(f"  - {s['target_id']}: median={s['median']:.4g}, contraction={s['contraction']:.0%}")
            lines.append("")
        else:
            lines.append("No inter-target tension detected (all <3x spread).\n")

        # Flagged parameters
        flagged = {
            k: v for k, v in cr_params.items() if v.get("flags")
        }
        if flagged:
            lines.append("### Flagged Parameters\n")
            for pname, pdata in sorted(flagged.items()):
                flags = ", ".join(pdata["flags"])
                joint = pdata.get("joint", {})
                contr = joint.get("contraction", 0)
                z = joint.get("z_score", 0)
                lines.append(f"- `{pname}`: [{flags}] contraction={contr:.0%}, z_score={z:.2f}")
            lines.append("")

        # MCMC diagnostics warnings
        diag_warnings = []
        for pname, pdata in cr_params.items():
            diag = pdata.get("mcmc_diagnostics", {})
            if diag.get("n_eff", 999) < 100 or diag.get("r_hat", 1.0) > 1.05:
                diag_warnings.append((pname, diag))
        if diag_warnings:
            lines.append("### MCMC Diagnostic Warnings\n")
            for pname, diag in diag_warnings:
                lines.append(f"- `{pname}`: n_eff={diag.get('n_eff', '?')}, r_hat={diag.get('r_hat', '?')}")
            lines.append("")

    # ---- Stage 2: SBI posterior analysis ----
    if sbi_runs:
        lines.append("## SBI Posterior Analysis\n")
        for run in sbi_runs:
            posteriors = load_posterior_summary(run["summary_path"])
            if not posteriors:
                continue
            lines.append(f"### {run['name']}\n")
            lines.append("| Parameter | Prior Median | Prior Sigma | Post Median | Post CI95 | Contracted? |")
            lines.append("|-----------|-------------|-------------|-------------|-----------|-------------|")
            for name, post in sorted(posteriors.items()):
                if name not in priors:
                    continue
                prior = priors[name]
                prior_med = prior["median"]
                prior_sig = prior["sigma"]
                post_med = post["median"]
                ci_lo = post["ci_lo"]
                ci_hi = post["ci_hi"]
                # Simple contraction check: posterior CI95 narrower than prior?
                import math
                prior_ci_width = math.exp(prior_sig * 1.96) / math.exp(-prior_sig * 1.96)
                post_ci_width = ci_hi / max(ci_lo, 1e-30)
                contracted = "Yes" if post_ci_width < prior_ci_width * 0.8 else "No"
                lines.append(
                    f"| `{name}` | {prior_med:.4g} | {prior_sig:.2f} | "
                    f"{post_med:.4g} | [{ci_lo:.4g}, {ci_hi:.4g}] | {contracted} |"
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
