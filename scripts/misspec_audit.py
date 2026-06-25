#!/usr/bin/env python3
"""Short-and-sweet misspecification audit for a promoted SBI run.

Reads artifacts already on disk (no NPE retraining, no simulations) and emits a
focused diagnosis + recommended action per outside-CI target. Designed for fast
iteration cycles between model edits — complements the longer
``scripts/parameter_audit.py`` rather than replacing it.

Single-run usage:
    python scripts/misspec_audit.py                       # uses figures/sbi_stage2_current
    python scripts/misspec_audit.py --run figures/<run>

Comparison usage:
    python scripts/misspec_audit.py --run <new> --baseline <old> \
        --intended-fix cd8_density,m1_m2_ratio

Reseed stability usage (NPE-variance check):
    # First produce one or more reseed runs with sbi_runner, varying --seed but
    # keeping --split-seed and --cache-sampling-seed fixed so train/test split
    # and sim draws are identical. Then:
    python scripts/misspec_audit.py --run <primary> \
        --reseed-runs <reseed1>,<reseed2>,<reseed3>

    Targets whose diagnosis flips across seeds are flagged as NPE artifacts —
    don't act on those without retraining or more sims.

Inputs expected in the run directory (all produced by ``workflows/sbi_runner``):
    predictive_summary.csv               — prior/posterior CI per observable (raw)
    posterior_samples.csv                — posterior θ samples (raw, linear space)
    artifacts/theta_train.pt             — prior θ samples (log-space tensor)
    artifacts/x_train.pt                 — prior x samples (transformed/z-space)
    artifacts/obs_transformed.npy        — target in transformed/z-space
    artifacts/observable_names.json
    artifacts/param_names.json
    jacobian/jacobian.csv                — elasticity matrix
    jacobian/misspec_verdicts.csv        — sbi_runner's per-target verdicts
    jacobian/target_conflicts.csv        — cosine conflict pairs (may be absent)
    artifacts/x_train_raw.npy            — prior x samples, raw units (optional;
                                           enables prior-predictive coverage)
    artifacts/x_posterior_pred_transformed.npy — posterior predictive in
                                           z-space (optional; enables the
                                           prior-vs-posterior D² ratio)

Outputs (written to ``<run_dir>/misspec_audit/``):
    report.md          — markdown report (headline + tables)
    diagnosis.csv      — per-target diagnosis + action
    rail_pinning.csv   — per-param rail-pinning flags
    joint_reachability.csv — joint-reachability for conflict pairs
    prior_predictive_coverage.csv — per-observable prior coverage (when
                                    x_train_raw.npy is present)
    prior_loo_predictive.png, prior_self_reference_null.png,
    prior_predictive_coverage.png — prior-predictive diagnostic figures
"""
from __future__ import annotations

import argparse
import json
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Optional

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
DEFAULT_RUN = ROOT / "figures" / "sbi_stage2_current"


# Diagnosis labels and the action each one implies.
DIAGNOSIS_ACTIONS = {
    "MECHANISM_MISSING": "Fix forward model — target unreachable under prior.",
    "TARGET_CONFLICT": "Framework reaches target individually (posterior reach ≥10%); resolve target conflict (LOO drop, partner extraction) — do NOT change model structure.",
    "TOPOLOGY_CONFLICT": "Fix model coupling — paired targets jointly unreachable.",
    "DEGENERACY": "Extract a discriminating submodel target to break the ridge.",
    "PRIOR_TIGHT": "Widen prior or question the submodel target on the named driver.",
    "PRIOR_MEDIAN_OR_SOFT": "Check target source; if primary PDAC, revisit data / wider prior.",
    "NPE_UNDER_TRAINED": "More sims / NPE capacity / sequential rounds.",
    "OK_INSIDE_CI": "No action.",
}

# Reach-rate thresholds (audit upgrade #3 from qsp-inference#40).
# Joint reachability is the per-sample fraction of draws whose simulated
# observable falls inside the target's empirical CI95. It is a finer
# signal than the median-inside-CI flag used by compute_reachability:
# the median can be outside CI even when a substantial fraction of
# samples reach the target. When that's the case, the misspec is a
# target conflict (joint inference fights between competing targets),
# NOT a structural model ceiling.
REACH_RATE_FRAMEWORK_REACHES = 0.10  # posterior reach above this -> TARGET_CONFLICT, not MECHANISM_MISSING
REACH_RATE_STRUCTURAL = 0.05         # both prior + posterior reach below this -> genuine structural unreachability


# ---------------------------------------------------------------------------
# Loading
# ---------------------------------------------------------------------------

@dataclass
class RunArtifacts:
    run_dir: Path
    predictive: pd.DataFrame
    verdicts: pd.DataFrame
    conflicts: pd.DataFrame
    jacobian: pd.DataFrame
    posterior_samples: pd.DataFrame
    theta_train: np.ndarray  # log-space
    x_train: np.ndarray  # transformed/z-space
    obs_transformed: np.ndarray  # transformed/z-space
    observable_names: list[str]
    param_names: list[str]
    run_config: dict
    # Joint reachability (per-target fraction of joint sim draws whose
    # observable lands inside the target's empirical CI95). Indexed by
    # observable; columns prior_reach_rate, posterior_reach_rate. Empty
    # frame when the diagnostic CSVs are missing.
    joint_reach: pd.DataFrame


def _load_torch(path: Path) -> np.ndarray:
    import torch
    t = torch.load(path, map_location="cpu", weights_only=False)
    if hasattr(t, "numpy"):
        return t.numpy()
    return np.asarray(t)


# ---------------------------------------------------------------------------
# Audit compute (extracted from workflows/sbi_runner.py section 7e)
# ---------------------------------------------------------------------------

def _compute_jacobian(theta_post_log: np.ndarray, x_pred: np.ndarray) -> np.ndarray | None:
    """OLS Jacobian J[i,j] = d log x_i / d log θ_j on posterior samples.
    Returns None if XtX is singular (caller must handle)."""
    log_x_post = np.log(np.clip(x_pred, 1e-30, None))
    log_theta_c = theta_post_log - theta_post_log.mean(axis=0)
    log_x_c = log_x_post - log_x_post.mean(axis=0)
    XtX = log_theta_c.T @ log_theta_c
    try:
        XtX_inv = np.linalg.inv(XtX + 1e-8 * np.eye(XtX.shape[0]))
    except np.linalg.LinAlgError:
        return None
    return (XtX_inv @ (log_theta_c.T @ log_x_c)).T  # (n_obs, n_params)


def _compute_sensitivity_summary(
    jacobian: np.ndarray, observable_names: list[str], param_names: list[str]
) -> tuple[pd.DataFrame, np.ndarray]:
    """Per-observable max |elasticity|, top driver, count of params above 0.1."""
    max_sens = np.max(np.abs(jacobian), axis=1)
    n_obs = len(observable_names)
    sens_df = pd.DataFrame({
        "observable": observable_names,
        "max_abs_elasticity": max_sens,
        "top_param": [param_names[np.argmax(np.abs(jacobian[i]))] for i in range(n_obs)],
        "top_param_elasticity": [
            float(jacobian[i, np.argmax(np.abs(jacobian[i]))]) for i in range(n_obs)
        ],
        "n_params_above_01": [int(np.sum(np.abs(jacobian[i]) > 0.1)) for i in range(n_obs)],
    }).sort_values("max_abs_elasticity", ascending=True)
    return sens_df, max_sens


def _compute_svd(
    jacobian: np.ndarray, target_log_scale: np.ndarray, param_names: list[str]
) -> dict:
    """SVD of the CI-weighted Jacobian. Returns S, Vt, sloppy_df, svd_df,
    sloppy_threshold, n_eff."""
    n_obs, n_params = jacobian.shape
    J_w = jacobian / target_log_scale[:, np.newaxis]
    U, S, Vt = np.linalg.svd(J_w, full_matrices=False)
    n_eff = float(np.sum(S) ** 2 / np.sum(S ** 2)) if np.sum(S ** 2) > 0 else 0.0
    svd_df = pd.DataFrame({
        "index": range(len(S)),
        "singular_value": S,
        "cumulative_variance_frac": np.cumsum(S ** 2) / np.sum(S ** 2),
    })
    sloppy_threshold = float(S[0] * 0.01) if len(S) else 0.0
    n_sloppy = int(np.sum(S < sloppy_threshold))
    if n_sloppy > 0:
        sloppy_directions = Vt[-n_sloppy:]
        sloppy_loading = np.sum(sloppy_directions ** 2, axis=0)
        sloppy_df = pd.DataFrame({
            "parameter": param_names,
            "sloppy_loading": sloppy_loading,
        }).sort_values("sloppy_loading", ascending=False)
    else:
        sloppy_df = pd.DataFrame(columns=["parameter", "sloppy_loading"])
    return {
        "S": S,
        "Vt": Vt,
        "n_eff": n_eff,
        "sloppy_threshold": sloppy_threshold,
        "n_sloppy": n_sloppy,
        "svd_df": svd_df,
        "sloppy_df": sloppy_df,
    }


_CONFLICT_COLS = ["target_a", "target_b", "cosine_similarity", "cosine_raw",
                  "z_a", "z_b"]


def _compute_conflict_pairs(
    jacobian: np.ndarray,
    residuals: np.ndarray,
    outside_idx: np.ndarray,
    observable_names: list[str],
    param_names: list[str],
    cos_threshold: float = -0.3,
    n_deflate: int = 1,
) -> tuple[pd.DataFrame, np.ndarray]:
    """Cosine-conflict detection on residual-aware Jacobian rows.

    The OLS Jacobian is typically near-rank-1: one dominant shared SVD mode
    — an aliasing artifact, e.g. a parameter the regression over-weights —
    carries most of the elasticity structure, so a raw row-cosine flags
    pairs that merely co-load on that mode rather than share a mechanism
    (the 2026-05-22 `k_PSC_to_apCAF` finding: mode 0 = 82.6% of variance,
    12/12 flagged conflicts → 3/12 after deflation). Before cosining,
    project the top ``n_deflate`` right-singular directions out of every
    row. ``cosine_similarity`` is the deflated value (consumed downstream
    by the verdicts + joint-reachability code); ``cosine_raw`` is kept
    alongside so a collapse is visible. Pairs are flagged on the deflated
    cosine.

    Returns (conflict_pairs_df, desired_normed) — desired_normed is the
    row-normalized *deflated* correction direction matrix (coupling heatmap).
    """
    def _signed_normed(J: np.ndarray) -> np.ndarray:
        d = np.where((residuals > 0)[:, np.newaxis], -J, J)
        norms = np.clip(np.linalg.norm(d, axis=1, keepdims=True), 1e-10, None)
        return d / norms

    desired_raw = _signed_normed(jacobian)

    # Deflate the top-n_deflate shared right-singular directions.
    J_def = jacobian
    deflate_msg = ""
    if n_deflate > 0 and min(jacobian.shape) > n_deflate:
        try:
            _, S, Vt = np.linalg.svd(jacobian, full_matrices=False)
            var_frac = float(S[0] ** 2 / np.sum(S ** 2)) if np.sum(S ** 2) > 0 else 0.0
            P = Vt[:n_deflate].T @ Vt[:n_deflate]
            J_def = jacobian - jacobian @ P
            top_p = param_names[int(np.argmax(np.abs(Vt[0])))]
            deflate_msg = (
                f"  [conflict-deflation] removed {n_deflate} shared Jacobian "
                f"mode(s); mode 0 = {var_frac:.1%} of variance, top-loading "
                f"param '{top_p}'"
            )
        except np.linalg.LinAlgError:
            deflate_msg = "  [conflict-deflation] SVD failed; cosine_similarity == cosine_raw"
    desired_def = _signed_normed(J_def)

    # Deflation can both *drop* a raw-flagged pair (shared-mode aliasing) and
    # *reveal* one the dominant mode was masking (raw cosine ≥ threshold,
    # deflated cosine < threshold). cp_df is flagged on the deflated cosine;
    # the counters below separate the two effects for the log line.
    pairs = []
    n_raw_flagged = n_both = n_revealed = 0
    if len(outside_idx) >= 2:
        for ii, i in enumerate(outside_idx):
            for jj in range(ii + 1, len(outside_idx)):
                j = outside_idx[jj]
                cos_raw = float(desired_raw[i] @ desired_raw[j])
                cos_def = float(desired_def[i] @ desired_def[j])
                raw_flag = cos_raw < cos_threshold
                def_flag = cos_def < cos_threshold
                n_raw_flagged += raw_flag
                if def_flag:
                    n_both += raw_flag
                    n_revealed += not raw_flag
                    pairs.append({
                        "target_a": observable_names[i],
                        "target_b": observable_names[j],
                        "cosine_similarity": cos_def,
                        "cosine_raw": cos_raw,
                        "z_a": float(residuals[i]),
                        "z_b": float(residuals[j]),
                    })
    if deflate_msg:
        print(deflate_msg)
        print(
            f"  [conflict-deflation] {n_both}/{n_raw_flagged} raw-flagged "
            f"pair(s) survive deflation ({n_raw_flagged - n_both} were "
            f"shared-mode aliasing); {n_revealed} pair(s) revealed that the "
            f"dominant mode had masked. {len(pairs)} flagged on deflated cosine."
        )
    cp_df = (
        pd.DataFrame(pairs).sort_values("cosine_similarity")
        if pairs else pd.DataFrame(columns=_CONFLICT_COLS)
    )
    return cp_df, desired_def


def _compute_misspec_verdicts(
    jacobian: np.ndarray,
    x_pred: np.ndarray,
    target_medians: np.ndarray,
    target_log_scale: np.ndarray,
    residuals: np.ndarray,
    outside_idx: np.ndarray,
    max_sens: np.ndarray,
    conflict_pairs_df: pd.DataFrame,
    coverage_df: pd.DataFrame,
    observable_names: list[str],
    param_names: list[str],
) -> pd.DataFrame:
    """Build the per-target misspec verdict table (LIKELY MISSPECIFIED vs
    MARGINAL) from the residual + reachability + conflict analysis."""
    obs_pp_log = np.log(np.clip(x_pred, 1e-30, None))
    pred_log_q05 = np.percentile(obs_pp_log, 5, axis=0)
    pred_log_q95 = np.percentile(obs_pp_log, 95, axis=0)
    post_medians = np.median(x_pred, axis=0)
    target_log_med = np.log(np.clip(target_medians, 1e-30, None))
    gap_log = np.abs(target_log_med - np.log(np.clip(post_medians, 1e-30, None)))
    span_log = pred_log_q95 - pred_log_q05
    with np.errstate(divide="ignore", invalid="ignore"):
        leverage = np.where(gap_log > 1e-9, span_log / gap_log, np.inf)
    target_unreachable = (target_log_med < pred_log_q05) | (target_log_med > pred_log_q95)

    rows = []
    pairs_by_name: dict[str, list[tuple[str, float]]] = {}
    for _, p in conflict_pairs_df.iterrows():
        pairs_by_name.setdefault(p["target_a"], []).append((p["target_b"], float(p["cosine_similarity"])))
        pairs_by_name.setdefault(p["target_b"], []).append((p["target_a"], float(p["cosine_similarity"])))

    cov_by = coverage_df.set_index("observable") if "observable" in coverage_df.columns else coverage_df

    for i in outside_idx:
        obs = observable_names[i]
        reasons = []
        if max_sens[i] < 0.05:
            reasons.append(f"insensitive (max |elasticity|={max_sens[i]:.4f})")
        if target_unreachable[i]:
            reasons.append(
                f"target unreachable in posterior predictive "
                f"(span={span_log[i]:.2f}, gap={gap_log[i]:.2f}, "
                f"leverage={leverage[i]:.2f}; structural fix required)"
            )
        for other, cos in pairs_by_name.get(obs, []):
            reasons.append(f"conflicts with {other} (cos={cos:.2f})")

        p_val = float(cov_by.loc[obs, "p_value"]) if obs in cov_by.index else np.nan
        if reasons:
            verdict = "LIKELY MISSPECIFIED"
            reason_str = "; ".join(reasons)
        else:
            top_p = param_names[np.argmax(np.abs(jacobian[i]))]
            verdict = "MARGINAL — sensitive, no conflicts"
            reason_str = (
                f"sensitive to params (top: {top_p}, leverage={leverage[i]:.2f}), "
                "no competing targets outside CI"
            )
        rows.append({
            "observable": obs,
            "verdict": verdict,
            "reasons": reason_str,
            "p_value": p_val,
            "z_residual": float(residuals[i]),
            "max_abs_elasticity": float(max_sens[i]),
            "top_param": param_names[np.argmax(np.abs(jacobian[i]))],
            "pred_log_span": float(span_log[i]),
            "gap_log": float(gap_log[i]),
            "leverage_ratio": float(leverage[i]),
            "target_unreachable": bool(target_unreachable[i]),
        })
    return pd.DataFrame(rows)


def _save_audit_plots(
    out_dir: Path,
    jacobian: np.ndarray,
    desired_normed: np.ndarray,
    S: np.ndarray,
    sloppy_threshold: float,
    n_eff: float,
    observable_names: list[str],
    param_names: list[str],
) -> None:
    """Three matplotlib figures: Jacobian heatmap, SVD spectrum, target
    coupling heatmap. Inlined here to keep this script self-contained."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import TwoSlopeNorm

    n_obs, n_params = jacobian.shape
    vmax = max(np.percentile(np.abs(jacobian), 95), 1e-10)
    norm = TwoSlopeNorm(vmin=-vmax, vcenter=0, vmax=vmax)
    fig, ax = plt.subplots(figsize=(max(10, n_params * 0.4), max(6, n_obs * 0.35)))
    im = ax.imshow(jacobian, aspect="auto", cmap="RdBu_r", norm=norm)
    ax.set_xticks(range(n_params)); ax.set_xticklabels(param_names, rotation=90, fontsize=6)
    ax.set_yticks(range(n_obs)); ax.set_yticklabels(observable_names, fontsize=7)
    ax.set_title("Posterior Jacobian: d(log observable) / d(log parameter)")
    fig.colorbar(im, ax=ax, shrink=0.8, label="Elasticity")
    fig.tight_layout(); fig.savefig(out_dir / "jacobian_heatmap.png", dpi=150, bbox_inches="tight")
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(8, 4))
    ax.semilogy(range(len(S)), S, "o-", markersize=4)
    ax.axhline(sloppy_threshold, color="red", linestyle="--", alpha=0.5,
               label=f"1% of max ({sloppy_threshold:.2g})")
    ax.set_xlabel("Singular value index"); ax.set_ylabel("Singular value")
    ax.set_title(f"Posterior Jacobian SVD (eff. rank = {n_eff:.1f})")
    ax.legend(); fig.tight_layout()
    fig.savefig(out_dir / "svd_spectrum.png", dpi=150, bbox_inches="tight")
    plt.close(fig)

    coupling = desired_normed @ desired_normed.T
    fig, ax = plt.subplots(figsize=(max(8, n_obs * 0.4), max(8, n_obs * 0.4)))
    im = ax.imshow(coupling, aspect="auto", cmap="RdBu_r",
                   norm=TwoSlopeNorm(vmin=-1, vcenter=0, vmax=1))
    ax.set_xticks(range(n_obs)); ax.set_xticklabels(observable_names, rotation=90, fontsize=7)
    ax.set_yticks(range(n_obs)); ax.set_yticklabels(observable_names, fontsize=7)
    ax.set_title("Target coupling (desired correction cosine, mode-deflated)")
    fig.colorbar(im, ax=ax, shrink=0.8, label="Cosine similarity")
    fig.tight_layout()
    fig.savefig(out_dir / "target_coupling_heatmap.png", dpi=150, bbox_inches="tight")
    plt.close(fig)


def compute_audit_from_artifacts(
    run_dir: Path,
    posterior_samples: pd.DataFrame,
    observable_names: list[str],
    param_names: list[str],
    *,
    emit_plots: bool = True,
) -> dict:
    """Compute Jacobian + sensitivity + SVD + sloppy + conflict pairs +
    misspec verdicts from x_posterior_pred.npy + target_df.csv artifacts.
    Writes the per-output CSVs into <run_dir>/jacobian/ to preserve the
    on-disk contract that downstream tools (symmetric_driver_audit etc.)
    rely on. Emits the three legacy plots into <run_dir>/."""
    art = run_dir / "artifacts"
    x_pred_path = art / "x_posterior_pred.npy"
    target_df_path = art / "target_df.csv"
    if not x_pred_path.is_file() or not target_df_path.is_file():
        raise FileNotFoundError(
            "Audit compute requires artifacts/x_posterior_pred.npy and "
            "artifacts/target_df.csv (sbi_runner v2 artifact contract). "
            f"Missing in {art}."
        )
    x_pred = np.load(x_pred_path)
    target_df = pd.read_csv(target_df_path)
    # sbi_runner's target_df.csv keys targets by `test_statistic_id`.
    if list(target_df["test_statistic_id"]) != list(observable_names):
        target_df = (
            target_df.set_index("test_statistic_id")
            .loc[observable_names]
            .reset_index()
        )

    theta_post = np.log(np.clip(
        posterior_samples[param_names].to_numpy(dtype=float), 1e-30, None
    ))
    if theta_post.shape[0] != x_pred.shape[0]:
        # x_pred was filtered to valid_mask rows; align posterior_samples to
        # the same count by taking the first N rows (sbi_runner appends them
        # in the same order). If a valid_mask is saved, prefer it.
        vmp = art / "valid_mask_posterior_pred.npy"
        if vmp.is_file():
            mask = np.load(vmp).astype(bool)
            # The mask indexes the posterior-predictive draw set, which is a
            # prefix of posterior_samples (sbi_runner simulates the first
            # len(mask) draws) — not all posterior samples. Subset to that
            # prefix before applying the validity mask.
            theta_post = theta_post[: mask.shape[0]][mask]
        else:
            theta_post = theta_post[: x_pred.shape[0]]

    jacobian = _compute_jacobian(theta_post, x_pred)
    if jacobian is None:
        raise RuntimeError("Jacobian estimation failed (singular XtX)")

    out_dir = run_dir / "jacobian"
    out_dir.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(jacobian, index=observable_names, columns=param_names).to_csv(
        out_dir / "jacobian.csv"
    )

    sens_df, max_sens = _compute_sensitivity_summary(jacobian, observable_names, param_names)
    sens_df.to_csv(out_dir / "sensitivity_summary.csv", index=False)

    target_medians = target_df["median"].to_numpy(dtype=float)
    ci_lo = target_df["ci95_lower"].to_numpy(dtype=float)
    ci_hi = target_df["ci95_upper"].to_numpy(dtype=float)
    target_log_scale = np.where(
        (ci_lo > 0) & (ci_hi > 0),
        (np.log(ci_hi) - np.log(ci_lo)) / (2 * 1.96),
        1.0,
    )

    svd_out = _compute_svd(jacobian, target_log_scale, param_names)
    svd_out["svd_df"].to_csv(out_dir / "svd_spectrum.csv", index=False)
    if not svd_out["sloppy_df"].empty:
        svd_out["sloppy_df"].to_csv(out_dir / "sloppy_params.csv", index=False)

    # Residuals (z-score scaled by per-target CI95 log-span)
    post_medians = np.median(x_pred, axis=0)
    residuals = np.zeros(len(observable_names))
    for i in range(len(observable_names)):
        s, t = post_medians[i], target_medians[i]
        if s > 0 and t > 0:
            residuals[i] = (np.log(s) - np.log(t)) / target_log_scale[i]

    # Coverage (which targets are outside 90% predictive CI?). The original
    # 7e block used coverage_df from sbi_runner; reconstruct it from x_pred.
    obs_q05 = np.percentile(x_pred, 5, axis=0)
    obs_q95 = np.percentile(x_pred, 95, axis=0)
    in_90ci = (target_medians >= obs_q05) & (target_medians <= obs_q95)
    # p-value: fraction of posterior predictive sims more extreme than the
    # observed value (two-sided). Same formula sbi_runner used internally
    # (sbi_posterior_predictive_coverage). For the verdict we only need the
    # in_90ci mask + a p_value column.
    obs_log = np.log(np.clip(x_pred, 1e-30, None))
    t_log = np.log(np.clip(target_medians, 1e-30, None))
    obs_log_med = np.log(np.clip(post_medians, 1e-30, None))
    diff = obs_log - obs_log_med[np.newaxis, :]
    t_diff = t_log - obs_log_med
    p_values = np.minimum(
        np.mean(diff >= t_diff[np.newaxis, :], axis=0),
        np.mean(diff <= t_diff[np.newaxis, :], axis=0),
    ) * 2
    coverage_df = pd.DataFrame({
        "observable": observable_names,
        "in_90ci": in_90ci,
        "p_value": p_values,
    })
    outside_idx = np.where(~in_90ci)[0]

    cp_df, desired_normed = _compute_conflict_pairs(
        jacobian, residuals, outside_idx, observable_names, param_names
    )
    if not cp_df.empty:
        cp_df.to_csv(out_dir / "target_conflicts.csv", index=False)

    verdicts = _compute_misspec_verdicts(
        jacobian, x_pred, target_medians, target_log_scale, residuals,
        outside_idx, max_sens, cp_df, coverage_df,
        observable_names, param_names,
    )
    if not verdicts.empty:
        verdicts.to_csv(out_dir / "misspec_verdicts.csv", index=False)

    if emit_plots:
        _save_audit_plots(
            out_dir.parent, jacobian, desired_normed,
            svd_out["S"], svd_out["sloppy_threshold"], svd_out["n_eff"],
            observable_names, param_names,
        )

    return {
        "jacobian": pd.DataFrame(jacobian, index=observable_names, columns=param_names),
        "verdicts": verdicts,
        "conflicts": cp_df,
    }


def load_run(run_dir: Path) -> RunArtifacts:
    run_dir = run_dir.resolve()
    predictive = pd.read_csv(run_dir / "predictive_summary.csv")
    posterior_samples = pd.read_csv(run_dir / "posterior_samples.csv")
    with open(run_dir / "artifacts" / "observable_names.json") as f:
        _obs_names = json.load(f)
    with open(run_dir / "artifacts" / "param_names.json") as f:
        _param_names = json.load(f)

    # Compute Jacobian + verdicts + conflict pairs fresh from artifacts when
    # the v2 artifact contract is met (sbi_runner saves x_posterior_pred.npy +
    # target_df.csv since the section-7e extraction). Falls back to reading
    # the legacy jacobian/ CSVs for older runs.
    fresh_inputs = (
        (run_dir / "artifacts" / "x_posterior_pred.npy").is_file()
        and (run_dir / "artifacts" / "target_df.csv").is_file()
    )
    if fresh_inputs:
        computed = compute_audit_from_artifacts(
            run_dir, posterior_samples, _obs_names, _param_names, emit_plots=True
        )
        jacobian = computed["jacobian"]
        verdicts = computed["verdicts"]
        conflicts = computed["conflicts"]
        if conflicts.empty:
            conflicts = pd.DataFrame(
                columns=_CONFLICT_COLS
            )
        if verdicts.empty:
            verdicts = pd.DataFrame(
                columns=["observable", "verdict", "reasons", "p_value", "z_residual",
                         "max_abs_elasticity", "top_param", "pred_log_span", "gap_log",
                         "leverage_ratio", "target_unreachable"]
            )
    else:
        verdicts_path = run_dir / "jacobian" / "misspec_verdicts.csv"
        conflicts_path = run_dir / "jacobian" / "target_conflicts.csv"
        if not verdicts_path.is_file():
            raise FileNotFoundError(
                "Run is missing both v2 artifacts (artifacts/x_posterior_pred.npy "
                "+ artifacts/target_df.csv) and the legacy jacobian/misspec_verdicts.csv. "
                f"Cannot audit {run_dir}. Re-run sbi_runner to produce v2 artifacts."
            )
        print(f"  (legacy run: reading cached jacobian/*.csv; "
              f"re-run sbi_runner to compute fresh from artifacts)")
        verdicts = pd.read_csv(verdicts_path)
        conflicts = pd.read_csv(conflicts_path) if conflicts_path.exists() else pd.DataFrame(
            columns=_CONFLICT_COLS
        )
        jacobian = pd.read_csv(run_dir / "jacobian" / "jacobian.csv", index_col=0)
    theta_train = _load_torch(run_dir / "artifacts" / "theta_train.pt")
    x_train = _load_torch(run_dir / "artifacts" / "x_train.pt")
    obs_transformed = np.load(run_dir / "artifacts" / "obs_transformed.npy")
    observable_names = _obs_names
    param_names = _param_names
    run_config_path = run_dir / "run_config.json"
    run_config = json.loads(run_config_path.read_text()) if run_config_path.exists() else {}

    # Joint reachability — per-target fraction of joint sim draws whose
    # observable lands inside the empirical CI95. Both files emitted by
    # sbi_runner._joint_reachability_check. Absent for older runs.
    def _load_reach(label: str) -> pd.Series | None:
        p = run_dir / "diagnostics" / f"{label}_joint_reachability.csv"
        if not p.is_file():
            return None
        df_r = pd.read_csv(p)
        if "observable" not in df_r.columns or "reach_rate" not in df_r.columns:
            return None
        return df_r.set_index("observable")["reach_rate"].rename(f"{label}_reach_rate")

    prior_reach = _load_reach("prior")
    post_reach = _load_reach("posterior")
    if prior_reach is not None or post_reach is not None:
        cols = [s for s in (prior_reach, post_reach) if s is not None]
        joint_reach = pd.concat(cols, axis=1).reset_index()
    else:
        joint_reach = pd.DataFrame(
            columns=["observable", "prior_reach_rate", "posterior_reach_rate"]
        )

    return RunArtifacts(
        run_dir=run_dir,
        predictive=predictive,
        verdicts=verdicts,
        conflicts=conflicts,
        jacobian=jacobian,
        posterior_samples=posterior_samples,
        theta_train=theta_train,
        x_train=x_train,
        obs_transformed=obs_transformed.ravel(),
        observable_names=observable_names,
        param_names=param_names,
        run_config=run_config,
        joint_reach=joint_reach,
    )


# ---------------------------------------------------------------------------
# Metrics
# ---------------------------------------------------------------------------

def compute_reachability(run: RunArtifacts) -> pd.DataFrame:
    """Per-target prior + posterior reachability flags (target inside CI95 raw)."""
    df = run.predictive.copy()
    # Reachable = target within [q05, q95] of the predictive distribution
    df["prior_reachable"] = (
        (df["obs_raw"] >= df["prior_q05_raw"]) & (df["obs_raw"] <= df["prior_q95_raw"])
    )
    df["posterior_reachable"] = (
        (df["obs_raw"] >= df["post_q05_raw"]) & (df["obs_raw"] <= df["post_q95_raw"])
    )
    # Distance to nearest CI edge in log-space (positive = inside, negative = outside)
    def _log_margin(obs, lo, hi):
        if obs <= 0 or lo <= 0 or hi <= 0:
            return np.nan
        return min(np.log(obs) - np.log(lo), np.log(hi) - np.log(obs))

    df["prior_log_margin"] = [
        _log_margin(o, lo, hi)
        for o, lo, hi in zip(df["obs_raw"], df["prior_q05_raw"], df["prior_q95_raw"])
    ]
    df["post_log_margin"] = [
        _log_margin(o, lo, hi)
        for o, lo, hi in zip(df["obs_raw"], df["post_q05_raw"], df["post_q95_raw"])
    ]
    out = df[
        [
            "observable",
            "obs_raw",
            "prior_med_raw",
            "post_med_raw",
            "prior_reachable",
            "posterior_reachable",
            "prior_log_margin",
            "post_log_margin",
            "shift_sigma",
        ]
    ].copy()
    # Attach per-target joint reach rates (fraction of joint sim draws
    # whose observable lands inside the target's empirical CI95) from
    # the diagnostic CSVs. Columns default to NaN when the diagnostic
    # files are absent (older runs) — downstream logic falls back to
    # the median-inside-CI flag in that case.
    jr = run.joint_reach
    if not jr.empty:
        out = out.merge(
            jr[["observable", *[c for c in ("prior_reach_rate", "posterior_reach_rate") if c in jr.columns]]],
            on="observable",
            how="left",
        )
    else:
        out["prior_reach_rate"] = np.nan
        out["posterior_reach_rate"] = np.nan
    return out


def compute_rail_pinning(
    run: RunArtifacts,
    edge_frac: float = 0.15,
    max_post_width_frac: float = 0.40,
) -> pd.DataFrame:
    """Per-param rail-pinning flag.

    A param is pinned against a prior edge if the posterior is *narrow*
    (posterior 5–95% span ≤ ``max_post_width_frac`` of the prior 5–95% span)
    *and* concentrated against that edge (posterior 95th-pctl below the
    prior's lower ``edge_frac`` band, or posterior 5th-pctl above the prior's
    upper ``edge_frac`` band). This separates "posterior wanted to push past
    the prior" from "NPE didn't update" (posterior ≈ prior).
    """
    theta_log = run.theta_train  # already log-space
    post = run.posterior_samples[run.param_names].to_numpy()
    with np.errstate(invalid="ignore", divide="ignore"):
        post_log = np.where(post > 0, np.log(post), np.nan)

    prior_q05 = np.nanpercentile(theta_log, 5, axis=0)
    prior_q95 = np.nanpercentile(theta_log, 95, axis=0)
    post_q05 = np.nanpercentile(post_log, 5, axis=0)
    post_q95 = np.nanpercentile(post_log, 95, axis=0)
    prior_span = prior_q95 - prior_q05
    post_span = post_q95 - post_q05

    width_ratio = np.where(prior_span > 0, post_span / prior_span, np.inf)
    narrow = width_ratio < max_post_width_frac

    # Pinned_low: entire posterior 5-95% sits in the bottom edge_frac of the prior CI
    low_band = prior_q05 + edge_frac * prior_span
    high_band = prior_q95 - edge_frac * prior_span
    pinned_low = narrow & (post_q95 < low_band)
    pinned_high = narrow & (post_q05 > high_band)

    return pd.DataFrame({
        "parameter": run.param_names,
        "prior_log_q05": prior_q05,
        "prior_log_q95": prior_q95,
        "post_log_q05": post_q05,
        "post_log_q95": post_q95,
        "post_width_frac": width_ratio,
        "pinned_low": pinned_low,
        "pinned_high": pinned_high,
        "rail_pinned": pinned_low | pinned_high,
    })


# Minimum "alone reach" for a target to participate in a *true* topology
# conflict diagnosis. If alone-reach falls below this, the joint-reach=0%
# is just a co-occurrence of single-target unreachability, not coupling.
TOPOLOGY_ALONE_REACH_MIN = 0.05

# Threshold on jacobian-reported gap_log (log-distance from target to nearest
# posterior-predictive CI edge). Beyond this, the modal posterior is too far
# from the target for a discriminating submodel target (DEGENERACY action) to
# close the gap by tightening the param ridge — escalate to MECHANISM_MISSING.
# Empirical motivation: gap_log ≈ 0.7 corresponds to a 2× factor in raw space,
# already past what one extra anchor on a top driver is likely to shift the
# modal posterior in a multi-target NPE fit.
MISSPEC_GAP_LOG_MIN = 0.5


def compute_joint_reachability(
    run: RunArtifacts, conflicts: pd.DataFrame, z_window: float = 1.96
) -> pd.DataFrame:
    """For each conflict pair, fraction of prior draws that simultaneously land
    both observables within ``z_window`` (default 1.96 ≈ 95%) of the target in
    transformed space.
    """
    if conflicts.empty:
        return pd.DataFrame(columns=[
            "target_a", "target_b", "cosine_similarity", "cosine_raw",
            "frac_joint_reachable", "frac_a_alone", "frac_b_alone",
        ])
    x = run.x_train  # (n_prior, n_obs) in z-space
    obs = run.obs_transformed  # (n_obs,) in z-space
    name_to_idx = {n: i for i, n in enumerate(run.observable_names)}

    rows = []
    for _, c in conflicts.iterrows():
        if c["target_a"] not in name_to_idx or c["target_b"] not in name_to_idx:
            continue
        i = name_to_idx[c["target_a"]]
        j = name_to_idx[c["target_b"]]
        # Use only rows finite in both columns
        col_i, col_j = x[:, i], x[:, j]
        ok = np.isfinite(col_i) & np.isfinite(col_j)
        if not ok.any():
            continue
        ci, cj = col_i[ok], col_j[ok]
        within_i = np.abs(ci - obs[i]) <= z_window
        within_j = np.abs(cj - obs[j]) <= z_window
        rows.append({
            "target_a": c["target_a"],
            "target_b": c["target_b"],
            "cosine_similarity": float(c["cosine_similarity"]),
            # Legacy conflict CSVs predate cosine_raw — fall back to the
            # deflated value so the column is always present.
            "cosine_raw": float(c.get("cosine_raw", c["cosine_similarity"])),
            "frac_a_alone": float(within_i.mean()),
            "frac_b_alone": float(within_j.mean()),
            "frac_joint_reachable": float((within_i & within_j).mean()),
        })
    return pd.DataFrame(rows)


def compute_joint_consistency(run: RunArtifacts) -> Optional[dict]:
    """Calibrated joint-consistency check: is the observed data jointly reachable
    by a single theta, or do the per-target CIs conflict?

    Reads the raw posterior-predictive draws (artifacts/x_posterior_pred.npy) and
    per-target CI95s (diagnostics/posterior_joint_reachability.csv). Pure counting
    / depth — NO covariance inversion, so it avoids the near-singular-Sigma
    artifact that inflates the Mahalanobis self-reference influence (which can flag
    a marginally-fine observable as a joint driver; cf. cd8cd137).

    Two statistics, each calibrated against a SELF-REFERENCE null — every model
    draw used as a pseudo-observation, with the same per-target (log) CI widths
    re-centered on it, and the leave-one-out reach/depth over the other draws:

    - intersection fraction: draws inside ALL CIs at once. Dimensionality-saturated
      (J simultaneous 95% intervals ⇒ ~0 even for a perfect model), so only its
      null-calibrated p is meaningful.
    - joint depth: the best single draw's worst-target deviation, in CI-half-width
      units (non-saturated — the sharp statistic). depth_obs > 1 ⇔ no single draw
      satisfies all CIs.

    p = P(a model dataset is as-hard-or-harder to jointly fit than the observed
    data). Small p (<0.05) ⇒ observed data sits in the joint tail ⇒ tension;
    moderate/large p ⇒ observed data is jointly typical ⇒ no tension.
    Returns None when the required artifacts are absent.
    """
    art = run.run_dir / "artifacts" / "x_posterior_pred.npy"
    jr_path = run.run_dir / "diagnostics" / "posterior_joint_reachability.csv"
    if not art.is_file() or not jr_path.is_file():
        return None
    X_all = np.load(art)
    names = run.observable_names
    jr = pd.read_csv(jr_path)
    if not {"observable", "ci95_lower", "ci95_upper"}.issubset(jr.columns):
        return None
    jr = jr.set_index("observable")
    lo = np.array([jr.loc[n, "ci95_lower"] if n in jr.index else np.nan
                   for n in names], dtype=float)
    hi = np.array([jr.loc[n, "ci95_upper"] if n in jr.index else np.nan
                   for n in names], dtype=float)
    col_ok = np.arange(len(names)) < X_all.shape[1]
    keep = np.isfinite(lo) & np.isfinite(hi) & (hi > lo) & col_ok
    if keep.sum() < 2:
        return None
    X = X_all[:, keep]
    lo, hi = lo[keep], hi[keep]
    J = X.shape[1]
    X = X[np.all(np.isfinite(X), axis=1)]
    n = X.shape[0]
    if n < 20:
        return None

    inside = (X >= lo) & (X <= hi)
    k = inside.sum(1)
    reach_obs = float(np.mean(inside.all(1)))

    # log-scale intervals for positive targets, linear otherwise
    pos = (lo > 0) & np.all(X > 0, axis=0)
    Lx = np.where(pos, np.log(np.clip(X, 1e-300, None)), X)
    hi_l = np.log(np.clip(hi, 1e-300, None))
    lo_l = np.log(np.clip(lo, 1e-300, None))
    half = np.where(pos, (hi_l - lo_l) / 2.0, (hi - lo) / 2.0)
    ctr_obs = np.where(pos, (hi_l + lo_l) / 2.0, (hi + lo) / 2.0)

    def _reach_at(center, exclude=None):
        ok = (np.abs(Lx - center) <= half).all(1)
        if exclude is not None:
            ok = ok.copy(); ok[exclude] = False
            return ok.sum() / (n - 1)
        return float(ok.mean())

    def _depth_at(center, exclude=None):
        worst = (np.abs(Lx - center) / half).max(1)
        if exclude is not None:
            worst = worst.copy(); worst[exclude] = np.inf
        return float(worst.min())

    reach_obs_log = _reach_at(ctr_obs)
    reach_null = np.array([_reach_at(Lx[m], exclude=m) for m in range(n)])
    p_intersection = float(np.mean(reach_null <= reach_obs_log))

    depth_obs = _depth_at(ctr_obs)
    depth_null = np.array([_depth_at(Lx[m], exclude=m) for m in range(n)])
    p_depth = float(np.mean(depth_null >= depth_obs))

    return {
        "n_draws": int(n),
        "n_targets": int(J),
        "intersection_fraction": reach_obs,
        "max_k": int(k.max()),
        "median_k": int(np.median(k)),
        "p_intersection": p_intersection,
        "depth_obs": depth_obs,
        "depth_null_median": float(np.median(depth_null)),
        "depth_null_q05": float(np.quantile(depth_null, 0.05)),
        "depth_null_q95": float(np.quantile(depth_null, 0.95)),
        "p_depth": p_depth,
    }


def _d2_summary(run: RunArtifacts) -> Optional[dict]:
    """Pull the posterior-predictive D² + empirical p-value if available."""
    diag = run.run_dir / "diagnostics"
    summary_path = diag / "summary.json"
    if summary_path.exists():
        try:
            data = json.loads(summary_path.read_text())
        except json.JSONDecodeError:
            return None
        # Try a few likely keys; bail silently if absent.
        d2 = data.get("d2_post") or data.get("posterior_d2")
        p = data.get("d2_post_p_value") or data.get("posterior_d2_p_value")
        if d2 is not None:
            return {"d2_post": float(d2), "p_value": float(p) if p is not None else None}
    return None


def participation_ratio(x: np.ndarray) -> float:
    """Effective DoF ``k_eff = (Σλ)² / Σλ²`` of the covariance spectrum.

    Equals ``n_obs`` when observables are independent, smaller when
    correlated. Used as the χ² reference dof for the Mahalanobis D².
    """
    cov = np.cov(np.asarray(x, dtype=float), rowvar=False)
    ev = np.linalg.eigvalsh(np.atleast_2d(cov))
    ev = ev[ev > 0]
    if ev.size == 0:
        return float("nan")
    return float(ev.sum() ** 2 / np.sum(ev ** 2))


def compute_prior_predictive(run: RunArtifacts) -> Optional[dict]:
    """Prior-predictive misspecification diagnostics, recomputed from the
    ``artifacts/`` bundle.

    These moved out of ``sbi_runner`` section 3 — the runner now writes
    only the artifacts plus the fast joint-reachability CSV. Here we
    recompute, from ``x_train.pt`` (z-space) + ``obs_transformed.npy``:

    - LOO Mahalanobis D², effective DoF ``k_eff``, χ² p-value
    - self-reference null empirical p-value

    and, when ``x_train_raw.npy`` is present, the raw-space per-observable
    coverage table; when ``x_posterior_pred_transformed.npy`` is present,
    the posterior D² and the structural ratio ``D²_post / D²_prior``.

    Returns None when the z-space prior artifacts or qsp_inference are
    unavailable (older runs render without this section).
    """
    import scipy.stats as sp_stats

    try:
        from qsp_inference.inference import (
            sbi_loo_predictive_check,
            sbi_posterior_predictive_coverage,
            sbi_self_reference_null,
        )
    except Exception as exc:  # noqa: BLE001
        print(f"  [prior-predictive] qsp_inference unavailable ({exc}) — skipping")
        return None

    x_prior = np.asarray(run.x_train, dtype=float)
    obs_z = np.asarray(run.obs_transformed, dtype=float)
    names = run.observable_names
    if x_prior.ndim != 2 or x_prior.shape[0] < 2 or x_prior.shape[1] != len(names):
        print("  [prior-predictive] x_train artifact unusable — skipping")
        return None

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    out_dir = run.run_dir / "misspec_audit"
    out_dir.mkdir(exist_ok=True)

    loo_df, fig_loo = sbi_loo_predictive_check(x_prior, obs_z, names)
    fig_loo.savefig(out_dir / "prior_loo_predictive.png", dpi=150, bbox_inches="tight")
    plt.close(fig_loo)
    k_eff = participation_ratio(x_prior)
    d2_prior = float(loo_df["d_full"].iloc[0])
    chi2_p_prior = float(1.0 - sp_stats.chi2.cdf(d2_prior, df=k_eff))

    sr_prior, fig_sr = sbi_self_reference_null(
        x_prior, obs_z, names, loo_bias_correction=True
    )
    fig_sr.savefig(
        out_dir / "prior_self_reference_null.png", dpi=150, bbox_inches="tight"
    )
    plt.close(fig_sr)

    result: dict = {
        "d2_prior": d2_prior,
        "k_eff_prior": k_eff,
        "chi2_p_prior": chi2_p_prior,
        "sr_p_prior": float(sr_prior["p_value"]),
        "n_obs": len(names),
        "top_drivers": [
            (str(r["observable"]), float(r["influence"]))
            for _, r in loo_df.head(5).iterrows()
        ],
        "coverage": None,
        "d2_post": None,
        "k_eff_post": None,
        "d2_ratio": None,
    }

    # Raw-space per-observable coverage — needs x_train_raw.npy (fresh runs).
    raw_path = run.run_dir / "artifacts" / "x_train_raw.npy"
    tdf_path = run.run_dir / "artifacts" / "target_df.csv"
    if raw_path.exists() and tdf_path.exists():
        x_raw = np.load(raw_path)
        tdf = pd.read_csv(tdf_path)
        if len(tdf) == len(names) and x_raw.ndim == 2 and x_raw.shape[1] == len(names):
            obs_original = {
                names[i]: float(tdf["median"].iloc[i]) for i in range(len(names))
            }
            cov_df, fig_cov = sbi_posterior_predictive_coverage(
                x_raw, obs_original, names, log_scale=True
            )
            fig_cov.suptitle("Prior predictive coverage", fontsize=14)
            fig_cov.savefig(
                out_dir / "prior_predictive_coverage.png", dpi=150, bbox_inches="tight"
            )
            plt.close(fig_cov)
            cov_df.to_csv(out_dir / "prior_predictive_coverage.csv", index=False)
            result["coverage"] = cov_df

    # Posterior D² + structural ratio — needs x_posterior_pred_transformed.npy.
    pp_z_path = run.run_dir / "artifacts" / "x_posterior_pred_transformed.npy"
    if pp_z_path.exists():
        x_post_z = np.load(pp_z_path)
        if (
            x_post_z.ndim == 2
            and x_post_z.shape[1] == len(names)
            and x_post_z.shape[0] >= 2
        ):
            loo_post, fig_lp = sbi_loo_predictive_check(x_post_z, obs_z, names)
            plt.close(fig_lp)
            d2_post = float(loo_post["d_full"].iloc[0])
            result["d2_post"] = d2_post
            result["k_eff_post"] = participation_ratio(x_post_z)
            result["d2_ratio"] = (
                d2_post / d2_prior if d2_prior > 0 else float("nan")
            )

    return result


# ---------------------------------------------------------------------------
# Diagnosis tree
# ---------------------------------------------------------------------------

def compute_partial_correlations(
    run: RunArtifacts, ridge: float = 1e-3
) -> pd.DataFrame:
    """Per-observable rank-partial correlations against every parameter,
    computed over the prior cloud (theta_train, x_train).

    For each (observable, parameter) pair, returns the Spearman partial
    correlation controlling for all *other* parameters — i.e., the
    parameter's *unique* monotonic contribution to that observable with the
    variance shared with correlated parameters projected out. This is the
    same PRCC statistic produced by ``workflows/prcc_sensitivity.py``,
    re-derived here against the audit's cal-target-granularity observables.

    Replaces ``|Jacobian|.idxmax`` for driver attribution: a parameter with
    a large raw |dY/dX| at the posterior mean can be a Jacobian-aliasing
    red herring when several correlated parameters share a common effect
    channel (e.g. ``k_PSC_to_apCAF`` topping six unrelated misspec rows in
    the cdc1 / CAF / IL-1 cluster). Partial correlation breaks the alias.

    Returns:
        DataFrame indexed by observable name with parameter-name columns.
        Same shape as ``run.jacobian``; signs follow the same convention
        (positive → param↑ tends to increase obs).
    """
    from scipy.stats import rankdata

    theta = np.asarray(run.theta_train, dtype=np.float64)
    x = np.asarray(run.x_train, dtype=np.float64)
    p = theta.shape[1]
    m = x.shape[1]

    # Rank-transform each column (mid-rank handles ties).
    theta_r = np.apply_along_axis(rankdata, 0, theta)
    x_r = np.apply_along_axis(rankdata, 0, x)

    # Joint correlation matrix over (theta_ranks | x_ranks). With finite N
    # and >100 parameters that share latent structure, the raw Spearman C is
    # near-singular; ridge-regularize before inverting.
    Z = np.concatenate([theta_r, x_r], axis=1)
    C = np.corrcoef(Z, rowvar=False)
    C = C + ridge * np.eye(p + m)
    P = np.linalg.inv(C)
    diag = np.diag(P)

    # Partial corr between param k and obs j: -P[k, p+j] / sqrt(P[k,k]*P[p+j,p+j])
    block = P[:p, p : p + m]  # (p, m)
    denom = np.sqrt(np.outer(diag[:p], diag[p : p + m]))
    partial = -block / denom  # (p, m) → params × obs

    return pd.DataFrame(
        partial.T,  # (m, p) → obs × params, matching run.jacobian shape
        index=run.observable_names,
        columns=run.param_names,
    )


def _top_param_pinned_in_correction_dir(
    obs_name: str,
    driver_matrix: pd.DataFrame,
    rail_df: pd.DataFrame,
    z_residual: float,
) -> tuple[Optional[str], bool]:
    """Identify the top driver (max |partial correlation|, or |elasticity|
    under the legacy Jacobian scorer) and whether it's rail-pinned in the
    direction that would correct the residual.

    ``driver_matrix`` carries either rank-partial correlations
    (:func:`compute_partial_correlations`, default) or raw Jacobian
    elasticities. Sign convention matches across both: positive value means
    ↑param tends to ↑obs.

    Sign convention: if z_residual > 0 (sim > target), the driver must move
    *against* its score sign. So a positive-score driver needs to decrease
    — check pinned_low. A negative-score driver needs to increase — check
    pinned_high. Vice versa for z_residual < 0.
    """
    if obs_name not in driver_matrix.index:
        return None, False
    row = driver_matrix.loc[obs_name]
    top_param = row.abs().idxmax()
    score = float(row.loc[top_param])

    rail = rail_df.set_index("parameter").loc[top_param]
    # Direction the driver must move to close the gap
    if z_residual > 0:
        # sim too high — driver must move opposite to its score sign
        need_pinned_low = score > 0
    else:
        need_pinned_low = score < 0
    pinned_in_dir = bool(rail["pinned_low"] if need_pinned_low else rail["pinned_high"])
    return top_param, pinned_in_dir


def diagnose(
    run: RunArtifacts,
    reachability: pd.DataFrame,
    rail: pd.DataFrame,
    joint: pd.DataFrame,
    conflicts: pd.DataFrame,
    driver_matrix: Optional[pd.DataFrame] = None,
) -> pd.DataFrame:
    """Apply the decision tree per observable.

    ``driver_matrix`` carries the obs × param score table used for the
    ``top_driver`` column. When ``None``, falls back to ``run.jacobian``
    (legacy raw-elasticity scorer); pass :func:`compute_partial_correlations`
    output for partial-correlation scoring (default in :func:`run_audit`).
    """
    if driver_matrix is None:
        driver_matrix = run.jacobian
    reach_by_name = reachability.set_index("observable")
    verdict_by_name = run.verdicts.set_index("observable")

    # Per-observable conflict membership with joint-reachability
    joint_by_pair = {
        (r["target_a"], r["target_b"]): r for _, r in joint.iterrows()
    }
    # Per-observable conflict membership with joint-reachability AND alone-reach
    # for both partners (so we can tell single-target unreachability from real
    # coupling). joint_by_pair already carries frac_a_alone / frac_b_alone.
    obs_conflict_info: dict[str, list[tuple[str, float, float, float, float]]] = {}
    for (a, b), r in joint_by_pair.items():
        a_alone = float(r["frac_a_alone"])
        b_alone = float(r["frac_b_alone"])
        jr = float(r["frac_joint_reachable"])
        cos = float(r["cosine_similarity"])
        # entry: (partner, cosine, joint_reach, self_alone, partner_alone)
        obs_conflict_info.setdefault(a, []).append((b, cos, jr, a_alone, b_alone))
        obs_conflict_info.setdefault(b, []).append((a, cos, jr, b_alone, a_alone))

    rows = []
    for obs_name in reachability["observable"]:
        rch = reach_by_name.loc[obs_name]
        prior_ok = bool(rch["prior_reachable"])
        post_ok = bool(rch["posterior_reachable"])

        if post_ok:
            rows.append({
                "observable": obs_name,
                "diagnosis": "OK_INSIDE_CI",
                "action": DIAGNOSIS_ACTIONS["OK_INSIDE_CI"],
                "prior_reachable": prior_ok,
                "posterior_reachable": post_ok,
                "z_residual": float(
                    verdict_by_name.loc[obs_name, "z_residual"]
                    if obs_name in verdict_by_name.index else np.nan
                ),
                "top_driver": "",
                "driver_pinned_for_fix": False,
                "joint_unreachable_with": "",
                "joint_reach_frac": np.nan,
                "note": "",
            })
            continue

        v = verdict_by_name.loc[obs_name] if obs_name in verdict_by_name.index else None
        z_res = float(v["z_residual"]) if v is not None else np.nan
        target_unreachable = bool(v["target_unreachable"]) if v is not None and "target_unreachable" in v.index else False
        gap_log = float(v["gap_log"]) if v is not None and "gap_log" in v.index else np.nan

        # Joint reach (per-target fraction of joint sim draws inside CI95).
        # Distinguishes "framework cannot reach target" (structural ceiling)
        # from "framework reaches target but median is outside CI because of
        # joint inference tension with competing targets" (target conflict).
        prior_reach_rate = float(rch["prior_reach_rate"]) if "prior_reach_rate" in rch.index else np.nan
        post_reach_rate = float(rch["posterior_reach_rate"]) if "posterior_reach_rate" in rch.index else np.nan

        diagnosis = None
        note = ""
        joint_partner = ""
        joint_frac = np.nan

        # Audit upgrade #3 (qsp-inference#40): framework-reaches-target
        # override. When a non-trivial fraction of joint posterior draws
        # actually land inside the target's CI95, the misspec is a joint
        # inference tension — not a structural ceiling. Skips the
        # MECHANISM_MISSING / conflict branches below in that case. The
        # 10% threshold was set in #40 from the #192 cd8_fc case (56% post
        # reach masked by median-outside-CI flag).
        if np.isfinite(post_reach_rate) and post_reach_rate >= REACH_RATE_FRAMEWORK_REACHES:
            diagnosis = "TARGET_CONFLICT"
            delta = (post_reach_rate - prior_reach_rate) if np.isfinite(prior_reach_rate) else np.nan
            note = (
                f"framework reaches target (posterior_reach={post_reach_rate:.1%}"
                + (f", prior_reach={prior_reach_rate:.1%}, delta={delta:+.1%}" if np.isfinite(prior_reach_rate) else "")
                + "); misspec is target conflict not structural ceiling"
            )

        # Single-target unreachability dominates: if THIS target is unreachable
        # under the prior on its own, the diagnosis is mechanism/prior, not a
        # conflict — any joint-reach=0% with another outside-CI partner is a
        # co-occurrence of independent failures, not coupling.
        elif not prior_ok:
            diagnosis = "MECHANISM_MISSING"
            note = "target outside prior 90% predictive CI"
            if np.isfinite(prior_reach_rate) and np.isfinite(post_reach_rate):
                note += (
                    f" (prior_reach={prior_reach_rate:.1%},"
                    f" posterior_reach={post_reach_rate:.1%}; both <{REACH_RATE_FRAMEWORK_REACHES:.0%})"
                )
        # Posterior-predictive gap is too large for partner-tightening to close:
        # even if there's a conflict pair, a discriminating submodel target
        # won't shift the modal posterior far enough. The jacobian step
        # already flagged `target_unreachable` (target outside posterior
        # predictive support) and computed `gap_log` (log distance to nearest
        # CI edge); if gap_log > MISSPEC_GAP_LOG_MIN, escalate to MECHANISM_MISSING
        # regardless of conflict-pair existence. See
        # notes/calibration/cd8fc_vegf_trace_2026_05_12.md for the motivating
        # case (cd8_fc_nivo: posterior median 2.4, target 5.98, gap_log≈0.93;
        # 25× sweep on top driver moves it only 13%, so partner-tightening
        # can't close the gap).
        elif target_unreachable and np.isfinite(gap_log) and gap_log > MISSPEC_GAP_LOG_MIN:
            diagnosis = "MECHANISM_MISSING"
            note = f"target outside posterior predictive (gap_log={gap_log:.2f} > {MISSPEC_GAP_LOG_MIN}); structural fix likely required"
        else:
            # Target IS individually reachable in prior. Now check for *true*
            # topology / degeneracy conflicts: pairings where BOTH targets are
            # individually reachable (alone_reach ≥ TOPOLOGY_ALONE_REACH_MIN)
            # but jointly are not. Excludes "fake" conflicts where the partner
            # is just independently unreachable.
            conflicts_for_obs = obs_conflict_info.get(obs_name, [])
            real_conflict_partners = [
                (other, cos, jr, self_alone, partner_alone)
                for (other, cos, jr, self_alone, partner_alone) in conflicts_for_obs
                if other in reach_by_name.index
                and not bool(reach_by_name.loc[other, "posterior_reachable"])
                and self_alone >= TOPOLOGY_ALONE_REACH_MIN
                and partner_alone >= TOPOLOGY_ALONE_REACH_MIN
            ]

            topology_partners = [t for t in real_conflict_partners if t[2] <= 0.001]
            if topology_partners:
                other, cos, jr, _, _ = sorted(topology_partners, key=lambda r: r[1])[0]
                diagnosis = "TOPOLOGY_CONFLICT"
                joint_partner = other
                joint_frac = jr
                note = f"jointly unreachable with {other} (cos={cos:.2f}); both individually reachable"
            elif real_conflict_partners:
                other, cos, jr, _, _ = sorted(real_conflict_partners, key=lambda r: r[2])[0]
                diagnosis = "DEGENERACY"
                joint_partner = other
                joint_frac = jr
                note = f"degenerate with {other} (cos={cos:.2f}, joint_reach={jr:.2%})"

        # No-conflict path: target is individually reachable in prior but
        # outside posterior CI — distinguish prior-tight (rail-pinned driver)
        # from NPE-under-trained vs prior-median / soft-data mismatch.
        if diagnosis is None:
            top_param, pinned_for_fix = _top_param_pinned_in_correction_dir(
                obs_name, driver_matrix, rail, z_res
            )
            if pinned_for_fix:
                diagnosis = "PRIOR_TIGHT"
                note = f"driver {top_param} pinned against the prior edge in correction direction"
            else:
                post_margin = float(rch["post_log_margin"])
                if not np.isfinite(post_margin) or post_margin < -1.0:
                    diagnosis = "PRIOR_MEDIAN_OR_SOFT"
                    note = "outside posterior CI by >1 log unit; check target source / widen prior"
                else:
                    diagnosis = "NPE_UNDER_TRAINED"
                    note = "small posterior gap, driver not pinned; more sims may suffice"

        top_param, pinned_for_fix = _top_param_pinned_in_correction_dir(
            obs_name, driver_matrix, rail, z_res
        )
        rows.append({
            "observable": obs_name,
            "diagnosis": diagnosis,
            "action": DIAGNOSIS_ACTIONS[diagnosis],
            "prior_reachable": prior_ok,
            "posterior_reachable": post_ok,
            "z_residual": z_res,
            "top_driver": top_param or "",
            "driver_pinned_for_fix": bool(pinned_for_fix),
            "joint_unreachable_with": joint_partner,
            "joint_reach_frac": joint_frac,
            "note": note,
        })

    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# Rendering
# ---------------------------------------------------------------------------

def _headline_counts(diagnosis_df: pd.DataFrame) -> dict[str, int]:
    counts = diagnosis_df["diagnosis"].value_counts().to_dict()
    return {k: int(counts.get(k, 0)) for k in DIAGNOSIS_ACTIONS}


def render_report(
    run: RunArtifacts,
    diagnosis: pd.DataFrame,
    rail: pd.DataFrame,
    joint: pd.DataFrame,
    d2: Optional[dict],
    baseline: Optional[dict] = None,
    intended_fix: Optional[list[str]] = None,
    reseed_stability: Optional[pd.DataFrame] = None,
    sweep_df: Optional[pd.DataFrame] = None,
    prior_pred: Optional[dict] = None,
    joint_consistency: Optional[dict] = None,
) -> str:
    counts = _headline_counts(diagnosis)
    outside = diagnosis[diagnosis["diagnosis"] != "OK_INSIDE_CI"]

    lines: list[str] = []
    lines.append(f"# Misspecification audit — `{run.run_dir.name}`\n")

    # Headline
    total = sum(counts.values())
    ok = counts.get("OK_INSIDE_CI", 0)
    bad_counts = ", ".join(
        f"{k}: {v}" for k, v in counts.items() if v > 0 and k != "OK_INSIDE_CI"
    )
    short_counts = (
        f"OK: {ok}/{total}" + (f"  •  {bad_counts}" if bad_counts else "  •  all inside posterior 90% CI")
    )
    d2_line = ""
    if d2 is not None:
        p = d2.get("p_value")
        d2_line = (
            f"  •  D²_post = {d2['d2_post']:.1f}"
            + (f" (p={p:.3f})" if p is not None else "")
        )
    lines.append(f"**Headline:** {short_counts}{d2_line}\n")

    # Prior predictive & prior-vs-posterior (recomputed from artifacts/;
    # moved here out of sbi_runner section 3).
    if prior_pred is not None:
        lines.append("\n## Prior predictive & prior-vs-posterior\n")
        lines.append(
            f"- **Prior LOO D²** = {prior_pred['d2_prior']:.1f} "
            f"(k_eff = {prior_pred['k_eff_prior']:.1f}/{prior_pred['n_obs']}, "
            f"χ² p = {prior_pred['chi2_p_prior']:.3f}, "
            f"self-reference p = {prior_pred['sr_p_prior']:.3f})"
        )
        if prior_pred["d2_post"] is not None:
            ratio = prior_pred["d2_ratio"]
            verdict = "mostly structural" if ratio > 0.5 else "mostly parametric"
            lines.append(
                f"- **Posterior LOO D²** = {prior_pred['d2_post']:.1f} "
                f"(k_eff = {prior_pred['k_eff_post']:.1f}); "
                f"D²_post/D²_prior = {ratio:.3f} ({verdict})"
            )
        else:
            lines.append(
                "- _Posterior D² unavailable_ — re-run sbi_runner to emit "
                "`artifacts/x_posterior_pred_transformed.npy`."
            )
        lines.append("\nTop-5 prior LOO misfit drivers (influence):\n")
        for name, infl in prior_pred["top_drivers"]:
            lines.append(f"- `{name}`: {infl:.1f}")
        cov = prior_pred.get("coverage")
        if cov is not None:
            n_in = int(cov["in_90ci"].sum())
            lines.append(
                f"\nPrior-predictive coverage: {n_in}/{len(cov)} observables "
                "inside the 90% prior CI."
            )
            outside_cov = cov[~cov["in_90ci"]]
            if not outside_cov.empty:
                lines.append("\n| observable | obs | prior 90% CI | p |")
                lines.append("|---|---|---|---|")
                for _, r in outside_cov.iterrows():
                    lines.append(
                        f"| `{r['observable']}` | {r['obs_value']:.3g} | "
                        f"[{r['pp_q05']:.3g}, {r['pp_q95']:.3g}] | {r['p_value']:.4f} |"
                    )

    # Joint-consistency (single-theta reachability of the data; tension test)
    if joint_consistency is not None:
        jc = joint_consistency
        verdict = ("TENSION" if jc["p_depth"] < 0.05
                   else "no tension")
        lines.append("\n## Joint consistency (single-θ reachability)\n")
        lines.append(
            f"- **Joint depth p = {jc['p_depth']:.3f}** ({verdict}) — best single "
            f"draw's worst-target deviation = {jc['depth_obs']:.2f} half-CI-widths "
            f"vs null median {jc['depth_null_median']:.2f} "
            f"(5–95%: {jc['depth_null_q05']:.2f}–{jc['depth_null_q95']:.2f}). "
            f"Small p ⇒ data jointly harder to fit than typical model data ⇒ tension."
        )
        lines.append(
            f"- Best single θ reaches **{jc['max_k']}/{jc['n_targets']}** targets "
            f"(median draw {jc['median_k']}/{jc['n_targets']}); all-CI intersection "
            f"= {jc['intersection_fraction']:.4f} (dimensionality-saturated; "
            f"null-calibrated p = {jc['p_intersection']:.3f})."
        )
        lines.append(
            f"- {jc['n_draws']} joint draws × {jc['n_targets']} targets. "
            f"Pure counting/depth — no covariance inversion, so robust to the "
            f"near-singular-Σ artifact in the Mahalanobis self-reference influence."
        )

    # Intended-fix tracker
    if intended_fix:
        lines.append("\n## Intended-fix tracker\n")
        lines.append("| observable | diagnosis | posterior_reachable | z_residual |")
        lines.append("|---|---|---|---|")
        for name in intended_fix:
            match = diagnosis[diagnosis["observable"].str.contains(name, case=False)]
            if match.empty:
                lines.append(f"| {name} | _not found_ | — | — |")
                continue
            for _, r in match.iterrows():
                arrow = "✅" if r["posterior_reachable"] else "❌"
                lines.append(
                    f"| {r['observable']} | {r['diagnosis']} | "
                    f"{arrow} {r['posterior_reachable']} | {r['z_residual']:+.2f} |"
                )

    # Outside-CI table
    lines.append("\n## Targets outside posterior 90% CI\n")
    if outside.empty:
        lines.append("_None._\n")
    else:
        lines.append(
            "| observable | diagnosis | action | prior_reach | top_driver | pinned_for_fix | z | note |"
        )
        lines.append("|---|---|---|---|---|---|---|---|")
        for _, r in outside.sort_values(["diagnosis", "z_residual"], key=lambda s: s.abs() if s.name == "z_residual" else s, ascending=[True, False]).iterrows():
            lines.append(
                f"| `{r['observable']}` | **{r['diagnosis']}** | {r['action']} | "
                f"{'✓' if r['prior_reachable'] else '✗'} | "
                f"{r['top_driver']} | "
                f"{'✓' if r['driver_pinned_for_fix'] else ' '} | "
                f"{r['z_residual']:+.2f} | {r['note']} |"
            )

    # Reach-sweep evidence
    if sweep_df is not None and not sweep_df.empty:
        lines.append("\n## Top-driver reach sweep (forward-sim probe)\n")
        lines.append(
            "Each outside-CI observable's top driver swept at ±3σ_prior around the\n"
            "posterior median; `✓` means at least one sweep point lands in target CI95.\n"
        )
        lines.append("| observable | top_driver | reaches target | range vs target | note |")
        lines.append("|---|---|---|---|---|")
        for _, r in sweep_df.iterrows():
            reaches = "✅" if r["sweep_reaches_target"] else "❌"
            obs_values = [v for v in (r["sweep_obs_values"] or []) if v == v]
            if obs_values:
                rng = f"[{min(obs_values):.3g}, {max(obs_values):.3g}]"
            else:
                rng = "—"
            tgt = (
                f"[{r['target_ci95_lo']:.3g}, {r['target_ci95_hi']:.3g}]"
                if r["target_ci95_lo"] == r["target_ci95_lo"]
                else "—"
            )
            lines.append(
                f"| `{r['observable']}` | {r['top_driver']} | {reaches} | {rng} vs {tgt} | {r['note']} |"
            )

    # Joint reachability for conflict pairs
    if not joint.empty:
        lines.append("\n## Conflict-pair joint reachability (prior predictive)\n")
        lines.append(
            "`cosine` is mode-deflated (shared aliasing direction removed); "
            "`raw` is the pre-deflation value. A pair with raw ≈ -1 but "
            "cosine near 0 was shared-mode aliasing, not a real conflict.\n"
        )
        lines.append("| target_a | target_b | cosine | raw | a_alone | b_alone | joint |")
        lines.append("|---|---|---|---|---|---|---|")
        for _, r in joint.sort_values("frac_joint_reachable").head(15).iterrows():
            lines.append(
                f"| `{r['target_a']}` | `{r['target_b']}` | "
                f"{r['cosine_similarity']:+.2f} | {r['cosine_raw']:+.2f} | "
                f"{r['frac_a_alone']:.2%} | {r['frac_b_alone']:.2%} | "
                f"**{r['frac_joint_reachable']:.2%}** |"
            )

    # Rail-pinned params — only report those that are top drivers of outside-CI targets
    driver_params = set(
        p for p in diagnosis.loc[
            diagnosis["diagnosis"] != "OK_INSIDE_CI", "top_driver"
        ].unique() if p
    )
    pinned = rail[rail["rail_pinned"] & rail["parameter"].isin(driver_params)]
    if not pinned.empty:
        lines.append("\n## Rail-pinned drivers (top-driver params with narrow posterior at a prior edge)\n")
        lines.append("| parameter | edge | post log range (5-95%) | post / prior width |")
        lines.append("|---|---|---|---|")
        for _, r in pinned.iterrows():
            edge = "low" if r["pinned_low"] else "high"
            lines.append(
                f"| `{r['parameter']}` | {edge} | "
                f"[{r['post_log_q05']:.2f}, {r['post_log_q95']:.2f}] "
                f"(prior [{r['prior_log_q05']:.2f}, {r['prior_log_q95']:.2f}]) | "
                f"{r['post_width_frac']:.2f} |"
            )

    # Baseline diff
    if baseline is not None:
        lines.append(f"\n## Diff vs baseline (`{baseline['run_name']}`)\n")
        diff = baseline["diff"]
        if diff.empty:
            lines.append("_No diagnoses changed._\n")
        else:
            lines.append("| observable | baseline | current | change |")
            lines.append("|---|---|---|---|")
            for _, r in diff.iterrows():
                marker = (
                    "🟢 improved"
                    if r["current"] == "OK_INSIDE_CI"
                    else "🔴 regressed"
                    if r["baseline"] == "OK_INSIDE_CI"
                    else "↔ shifted"
                )
                lines.append(
                    f"| `{r['observable']}` | {r['baseline']} | {r['current']} | {marker} |"
                )
        if baseline.get("d2_delta") is not None:
            lines.append(f"\nΔD²_post = {baseline['d2_delta']:+.2f}\n")

    # Reseed stability
    if reseed_stability is not None and not reseed_stability.empty:
        unstable = reseed_stability[~reseed_stability["stable"]]
        n_total = len(reseed_stability)
        n_unstable = len(unstable)
        lines.append(
            f"\n## Reseed stability ({n_total - n_unstable}/{n_total} stable across reseeds)\n"
        )
        if unstable.empty:
            lines.append("_All diagnoses stable across reseeds — verdicts are trustworthy._\n")
        else:
            lines.append(
                "⚠️  Targets below flipped diagnosis under different NPE seeds — "
                "treat as NPE variance, not model evidence.\n"
            )
            lines.append("| observable | primary | reseed diagnoses | flipped |")
            lines.append("|---|---|---|---|")
            for _, r in unstable.sort_values("n_flipped", ascending=False).iterrows():
                lines.append(
                    f"| `{r['observable']}` | {r['primary']} | "
                    f"{r['reseed_diagnoses']} | {r['n_flipped']} |"
                )

    return "\n".join(lines) + "\n"


def compute_reseed_stability(
    primary: pd.DataFrame, reseed_diagnoses: list[pd.DataFrame], reseed_names: list[str]
) -> pd.DataFrame:
    """Per-observable stability: majority diagnosis, flip count, alternatives seen.

    A diagnosis is "stable" if it matches the primary across all reseed runs.
    Any disagreement is treated as NPE variance, not model evidence.
    """
    all_runs = [primary] + reseed_diagnoses
    all_names = ["primary"] + reseed_names
    obs_sets = [set(df["observable"]) for df in all_runs]
    common = set.intersection(*obs_sets) if obs_sets else set()
    rows = []
    for obs in sorted(common):
        diags = [df.set_index("observable").loc[obs, "diagnosis"] for df in all_runs]
        primary_diag = diags[0]
        flips = sum(1 for d in diags[1:] if d != primary_diag)
        unique_diags = sorted(set(diags))
        rows.append({
            "observable": obs,
            "primary": primary_diag,
            "reseed_diagnoses": "; ".join(
                f"{n}={d}" for n, d in zip(all_names[1:], diags[1:])
            ),
            "n_flipped": flips,
            "n_unique_diagnoses": len(unique_diags),
            "stable": flips == 0,
        })
    return pd.DataFrame(rows)


def compute_baseline_diff(
    current: pd.DataFrame, baseline: pd.DataFrame
) -> pd.DataFrame:
    cur = current.set_index("observable")["diagnosis"]
    base = baseline.set_index("observable")["diagnosis"]
    common = cur.index.intersection(base.index)
    diff_rows = []
    for obs in common:
        if cur[obs] != base[obs]:
            diff_rows.append({
                "observable": obs,
                "baseline": base[obs],
                "current": cur[obs],
            })
    return pd.DataFrame(diff_rows)


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def run_audit(
    run_dir: Path,
    baseline_dir: Optional[Path] = None,
    intended_fix: Optional[list[str]] = None,
    reseed_dirs: Optional[list[Path]] = None,
    driver_method: str = "partial_corr",
    reach_sweep: bool = False,
) -> Path:
    run = load_run(run_dir)
    reachability = compute_reachability(run)
    rail = compute_rail_pinning(run)
    joint = compute_joint_reachability(run, run.conflicts)
    driver_matrix = (
        compute_partial_correlations(run)
        if driver_method == "partial_corr"
        else run.jacobian
    )
    diagnosis = diagnose(
        run, reachability, rail, joint, run.conflicts, driver_matrix
    )
    d2 = _d2_summary(run)
    prior_pred = compute_prior_predictive(run)
    joint_consistency = compute_joint_consistency(run)

    sweep_df: Optional[pd.DataFrame] = None
    if reach_sweep:
        # Local import so the audit doesn't require yaml / qsp_sim binary
        # in the common no-sweep path.
        sys.path.insert(0, str(Path(__file__).resolve().parent))
        from misspec_reach_sweep import run_reach_sweep
        sweep_df = run_reach_sweep(diagnosis, run.posterior_samples)
        # Annotate diagnosis with sweep flags (merge by observable; keep
        # the original verdict — the sweep is corroborating evidence, not
        # a re-classification gate).
        if not sweep_df.empty:
            sweep_cols = sweep_df[[
                "observable", "sweep_reaches_target", "note",
            ]].rename(columns={"note": "sweep_note"})
            diagnosis = diagnosis.merge(sweep_cols, on="observable", how="left")

    baseline_block = None
    if baseline_dir is not None:
        base_run = load_run(baseline_dir)
        base_reach = compute_reachability(base_run)
        base_rail = compute_rail_pinning(base_run)
        base_joint = compute_joint_reachability(base_run, base_run.conflicts)
        base_driver = (
            compute_partial_correlations(base_run)
            if driver_method == "partial_corr"
            else base_run.jacobian
        )
        base_diag = diagnose(
            base_run, base_reach, base_rail, base_joint, base_run.conflicts, base_driver
        )
        diff = compute_baseline_diff(diagnosis, base_diag)
        base_d2 = _d2_summary(base_run)
        d2_delta = None
        if d2 is not None and base_d2 is not None:
            d2_delta = d2["d2_post"] - base_d2["d2_post"]
        baseline_block = {
            "run_name": base_run.run_dir.name,
            "diff": diff,
            "d2_delta": d2_delta,
        }

    reseed_stability = None
    if reseed_dirs:
        reseed_diags = []
        reseed_names = []
        for rd in reseed_dirs:
            rr = load_run(rd)
            rrch = compute_reachability(rr)
            rrail = compute_rail_pinning(rr)
            rjoint = compute_joint_reachability(rr, rr.conflicts)
            rdriver = (
                compute_partial_correlations(rr)
                if driver_method == "partial_corr"
                else rr.jacobian
            )
            reseed_diags.append(
                diagnose(rr, rrch, rrail, rjoint, rr.conflicts, rdriver)
            )
            reseed_names.append(rr.run_dir.name)
        reseed_stability = compute_reseed_stability(diagnosis, reseed_diags, reseed_names)

    out_dir = run.run_dir / "misspec_audit"
    out_dir.mkdir(exist_ok=True)
    diagnosis.to_csv(out_dir / "diagnosis.csv", index=False)
    rail.to_csv(out_dir / "rail_pinning.csv", index=False)
    joint.to_csv(out_dir / "joint_reachability.csv", index=False)
    if driver_method == "partial_corr":
        driver_matrix.to_csv(out_dir / "partial_correlations.csv")
    if reseed_stability is not None:
        reseed_stability.to_csv(out_dir / "reseed_stability.csv", index=False)
    if sweep_df is not None:
        sweep_df.to_csv(out_dir / "reach_sweep.csv", index=False)
    if joint_consistency is not None:
        pd.DataFrame([joint_consistency]).to_csv(
            out_dir / "joint_consistency.csv", index=False
        )
    report = render_report(
        run, diagnosis, rail, joint, d2, baseline_block, intended_fix, reseed_stability,
        sweep_df=sweep_df, prior_pred=prior_pred, joint_consistency=joint_consistency,
    )
    (out_dir / "report.md").write_text(report)
    return out_dir / "report.md"


def main() -> int:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--run", type=Path, default=DEFAULT_RUN,
        help=f"Run directory (default: {DEFAULT_RUN})",
    )
    p.add_argument(
        "--baseline", type=Path, default=None,
        help="Comparison run directory; emits a diff section.",
    )
    p.add_argument(
        "--intended-fix", type=str, default=None,
        help="Comma-separated observable substrings to track in a 'did the fix land?' section.",
    )
    p.add_argument(
        "--driver-method",
        choices=["partial_corr", "jacobian"],
        default="partial_corr",
        help=(
            "Driver-attribution scorer. 'partial_corr' (default) uses "
            "rank-partial Spearman correlations over the prior cloud — "
            "decorrelates Jacobian-aliasing red herrings (e.g. k_PSC_to_apCAF "
            "topping unrelated misspec rows). 'jacobian' uses the raw "
            "|elasticity|.idxmax at the posterior mean (legacy)."
        ),
    )
    p.add_argument(
        "--reach-sweep", action="store_true",
        help=(
            "After classifying, for each outside-CI observable sweep its top "
            "driver at ±3σ_prior around the posterior median (5 points) via "
            "local qsp_sim. ❌ in the resulting table = the top driver alone "
            "cannot lift the observable into target CI95, corroborating a "
            "structural MECHANISM_MISSING verdict. ~0.2s per sim; opt-in."
        ),
    )
    p.add_argument(
        "--reseed-runs", type=str, default=None,
        help=(
            "Comma-separated paths to NPE-reseed run dirs (same SPLIT_SEED + "
            "CACHE_SAMPLING_SEED, different SEED). Diagnoses are computed for "
            "each and compared with the primary; per-target flips are flagged."
        ),
    )
    args = p.parse_args()

    if not args.run.exists():
        print(f"error: run dir does not exist: {args.run}", file=sys.stderr)
        return 1

    intended = (
        [s.strip() for s in args.intended_fix.split(",") if s.strip()]
        if args.intended_fix else None
    )
    reseed_dirs = None
    if args.reseed_runs:
        reseed_dirs = [Path(s.strip()) for s in args.reseed_runs.split(",") if s.strip()]
        for rd in reseed_dirs:
            if not rd.exists():
                print(f"error: reseed run dir does not exist: {rd}", file=sys.stderr)
                return 1
    report_path = run_audit(
        args.run, args.baseline, intended, reseed_dirs,
        driver_method=args.driver_method,
        reach_sweep=args.reach_sweep,
    )
    print(f"Wrote {report_path}")
    print(report_path.read_text())
    return 0


if __name__ == "__main__":
    sys.exit(main())
