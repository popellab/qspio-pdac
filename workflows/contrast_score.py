"""Score the model on the ESTIMAND: the treatment effect, not the level.

Every diagnostic we had -- the misspecification audit's per-observable coverage, the VPop's
marginal reweighting -- asks whether the model can reproduce the *level* of a readout. But a
model that cannot tell two treatment arms apart reproduces both arms' levels perfectly well:
it puts them at the same value and eats the residual. That is a total failure of what the
model is for, and it scores as a mild miss. (It is also what our model actually did --
`paired_effect_sizes` found it, and neither pipeline ever called that function.)

This module scores the contrast directly.

LIKE FOR LIKE
-------------
The naive comparison is rigged in the model's favour. The model's treatment effect is
**paired** -- the same theta simulated under both arms -- so it carries no between-patient
noise and its ratio is tight. The observed effect is **between groups** -- Zheng's GVAX arm is
9 patients and the GVAX+nivo arm is a different 10 -- so its ratio of medians is enormously
noisy. Comparing a tight paired model ratio to a wide observed interval makes almost anything
"cover".

So we compute the model's effect BOTH ways:

* ``paired``        -- median over theta of (treated/control at the SAME theta). This is the
                       model's intrinsic, noise-free treatment effect. ~1.000 => the drug is
                       INERT in the model, full stop. This is the mechanistic statement.
* ``between_group`` -- repeatedly draw n_ctrl thetas and a DISJOINT n_treat thetas from the
                       cloud, take the ratio of the two group medians. This reproduces the
                       data's sampling design exactly, so it is directly comparable to the
                       observed interval.

and we bootstrap the OBSERVED ratio at each arm's real published n, the same way.

THE TWO QUESTIONS THAT MATTER
-----------------------------
1. ``data_shows_effect``  -- does the observed CI exclude 1.0? If not, this readout has no
   power to test anything at these sample sizes, and a model "miss" on it is not evidence.
   **Check this before reading anything else.** With n=9 vs n=10 the answer is often no.
2. ``model_covers``       -- does the model's between-group interval contain the observed
   ratio? Only meaningful where (1) is true.

A readout where the data show a real effect and the model's between-group interval misses it
is a genuine, powered failure of the estimand. Those are the only ones worth chasing.
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path
from typing import Sequence

import numpy as np
import pandas as pd
import yaml

__all__ = [
    "ContrastSpec",
    "derive_contrasts",
    "patient_level_values",
    "score_contrasts",
]


@dataclass(frozen=True)
class ContrastSpec:
    """One treatment contrast: a readout measured in a control arm and a treated arm."""

    readout: str
    control: str  # observable key, "scenario/test_statistic_id"
    treated: str
    n_control: int
    n_treated: int


# Arm ordering. A contrast is (control -> treated) between ADJACENT arms in escalation order,
# so gvax->gvax_nivo isolates nivolumab and gvax_nivo->urelumab isolates urelumab.
ARM_ORDER = [
    "baseline_no_treatment",
    "gvax_neoadjuvant_zheng2022",
    "gvax_nivo_neoadjuvant_zheng2022",
    "gvax_nivo_urelumab_neoadjuvant_heumann2023",
]

ARM_LABEL = {
    "baseline_no_treatment": "baseline",
    "gvax_neoadjuvant_zheng2022": "gvax",
    "gvax_nivo_neoadjuvant_zheng2022": "nivo",
    "gvax_nivo_urelumab_neoadjuvant_heumann2023": "urelumab",
}

_ARM_SUFFIX = re.compile(r"_(gvax_nivo|gvax|urelumab)(_d21)?$|_d21$")


def _stem(test_statistic_id: str) -> str:
    """Strip the arm tag so the same readout in two arms collapses to one key."""
    s = test_statistic_id
    for _ in range(3):
        s2 = _ARM_SUFFIX.sub("", s)
        if s2 == s:
            break
        s = s2
    return s


def derive_contrasts(obs_names: list[str], n_obs: dict[str, int]) -> list[ContrastSpec]:
    """Find every readout measured in two or more arms, and pair ADJACENT arms."""
    by_stem: dict[str, dict[str, str]] = {}
    for key in obs_names:
        scen, tid = key.split("/", 1)
        if scen not in ARM_ORDER:
            continue
        by_stem.setdefault(_stem(tid), {})[scen] = key

    out: list[ContrastSpec] = []
    for stem, arms in sorted(by_stem.items()):
        present = [a for a in ARM_ORDER if a in arms]
        for a, b in zip(present[:-1], present[1:]):
            ka, kb = arms[a], arms[b]
            out.append(
                ContrastSpec(
                    readout=f"{stem}: {ARM_LABEL[a]}→{ARM_LABEL[b]}",
                    control=ka,
                    treated=kb,
                    n_control=int(n_obs[ka]),
                    n_treated=int(n_obs[kb]),
                )
            )
    return out


def patient_level_values(
    test_statistic_id: str, calibration_target_dirs: Sequence[str | Path]
) -> np.ndarray | None:
    """Recover a target's raw per-patient values from its ``val_NN`` inputs, if present.

    Fifteen of the Zheng/Heumann arm targets were digitised patient-by-patient, so the
    literal 9 or 10 measurements are sitting in the YAML. That lets us run the EXACT
    two-sample test the trial itself would run, instead of bootstrapping a reconstruction.

    Caveat: most are stored in ASCENDING order, so patient identity is destroyed and these
    cannot be joined ACROSS readouts. Re-extracting them in the figure's own per-patient
    order would recover the within-cohort joint.
    """
    for d in calibration_target_dirs:
        for yp in Path(d).glob("*.yaml"):
            try:
                data = yaml.safe_load(yp.read_text()) or {}
            except yaml.YAMLError:
                continue
            tid = data.get("calibration_target_id") or data.get("test_statistic_id") or yp.stem
            if tid != test_statistic_id:
                continue
            emp = data.get("empirical_data")
            if not isinstance(emp, dict):
                return None
            vals = [
                i["value"]
                for i in (emp.get("inputs") or [])
                if re.fullmatch(r"val_\d+", str(i.get("name", "")))
            ]
            return np.asarray(vals, float) if len(vals) >= 5 else None
    return None


def _ratio_of_group_medians(
    ctrl_pool: np.ndarray,
    treat_pool: np.ndarray,
    n_ctrl: int,
    n_treat: int,
    reps: int,
    rng: np.random.Generator,
    *,
    disjoint: bool,
) -> np.ndarray:
    """Bootstrap the ratio of two INDEPENDENT group medians, at the real group sizes.

    ``disjoint`` matters only for the model, where the two pools are the same cloud indexed
    twice: the two arms must be different simulated patients, or we would smuggle the paired
    (noise-free) comparison back in through the sampling.
    """
    out = np.empty(reps)
    n_pool = len(ctrl_pool)
    for r in range(reps):
        if disjoint:
            pick = rng.choice(n_pool, size=n_ctrl + n_treat, replace=False)
            ci, ti = pick[:n_ctrl], pick[n_ctrl:]
            c = ctrl_pool[ci]
            t = treat_pool[ti]
        else:
            c = rng.choice(ctrl_pool, size=n_ctrl, replace=True)
            t = rng.choice(treat_pool, size=n_treat, replace=True)
        mc = np.median(c)
        out[r] = np.median(t) / mc if mc != 0 else np.nan
    return out


def score_contrasts(
    sim_obs: np.ndarray,
    observed: dict[str, np.ndarray],
    obs_names: list[str],
    contrasts: list[ContrastSpec],
    *,
    reps: int = 2000,
    seed: int = 0,
    weights: np.ndarray | None = None,
    cal_dirs: Sequence[str | Path] | None = None,
) -> pd.DataFrame:
    """Score each contrast three ways: observed, model-paired, model-between-group.

    Args:
        sim_obs: (n_cloud, n_obs) simulated observables.
        observed: observable key -> across-patient sample array (bootstrap replicates).
        contrasts: from :func:`derive_contrasts`.
        weights: optional prevalence weights over the cloud (e.g. a fitted VPop). When given,
            the model's cloud is resampled by weight first, so the score is posterior-ish
            rather than prior-predictive. Default None = prior-predictive reachability.
    """
    rng = np.random.default_rng(seed)
    idx = {nm: k for k, nm in enumerate(obs_names)}

    sim = sim_obs
    if weights is not None:
        pick = rng.choice(len(sim_obs), size=len(sim_obs), replace=True, p=weights)
        sim = sim_obs[pick]

    rows = []
    for c in contrasts:
        if c.control not in idx or c.treated not in idx:
            continue
        mc, mt = sim[:, idx[c.control]], sim[:, idx[c.treated]]
        ok = np.isfinite(mc) & np.isfinite(mt) & (mc != 0)
        mc, mt = mc[ok], mt[ok]
        if len(mc) < 100:
            continue

        # 1. the model's INTRINSIC effect: same patient, both arms. No between-patient noise.
        paired = mt / mc

        # 2. the model's effect UNDER THE DATA'S SAMPLING DESIGN: two disjoint groups.
        model_bg = _ratio_of_group_medians(
            mc, mt, c.n_control, c.n_treated, reps, rng, disjoint=True
        )

        # 3. the OBSERVED effect, bootstrapped at the real published group sizes.
        oc = np.asarray(observed[c.control], float)
        ot = np.asarray(observed[c.treated], float)
        oc, ot = oc[np.isfinite(oc) & (oc != 0)], ot[np.isfinite(ot)]
        obs_bg = _ratio_of_group_medians(
            oc, ot, c.n_control, c.n_treated, reps, rng, disjoint=False
        )

        o_lo, o_med, o_hi = np.nanpercentile(obs_bg, [2.5, 50, 97.5])
        m_lo, m_med, m_hi = np.nanpercentile(model_bg, [2.5, 50, 97.5])
        p_lo, p_med, p_hi = np.nanpercentile(paired, [5, 50, 95])

        # The EXACT test, where the target kept its raw per-patient values: the same
        # two-sample test the trial itself would run. Strictly better than any bootstrap
        # off a reconstructed summary, so it wins when available.
        mw_p = np.nan
        if cal_dirs is not None:
            gc = patient_level_values(c.control.split("/", 1)[1], cal_dirs)
            gt = patient_level_values(c.treated.split("/", 1)[1], cal_dirs)
            if gc is not None and gt is not None:
                from scipy.stats import mannwhitneyu

                mw_p = float(mannwhitneyu(gc, gt, alternative="two-sided").pvalue)

        shows = (mw_p < 0.05) if np.isfinite(mw_p) else bool(o_lo > 1.0 or o_hi < 1.0)

        rows.append(
            {
                "readout": c.readout,
                "n_ctrl": c.n_control,
                "n_treat": c.n_treated,
                # --- observed, between-group, at the real n's ---
                "obs_ratio": o_med,
                "obs_lo": o_lo,
                "obs_hi": o_hi,
                "mw_p": mw_p,
                "data_shows_effect": bool(shows),
                # --- model, PAIRED: the mechanistic statement ---
                "model_paired": p_med,
                "paired_lo": p_lo,
                "paired_hi": p_hi,
                "inert_in_model": bool(abs(p_med - 1.0) < 0.02),
                "arm_corr": float(np.corrcoef(mc, mt)[0, 1]),
                # --- model, BETWEEN-GROUP: like for like ---
                "model_bg": m_med,
                "model_bg_lo": m_lo,
                "model_bg_hi": m_hi,
                "model_covers": bool(m_lo <= o_med <= m_hi),
            }
        )

    df = pd.DataFrame(rows)
    if len(df):
        # A powered failure: the data show a real effect AND the model cannot reach it.
        df["POWERED_FAIL"] = df["data_shows_effect"] & ~df["model_covers"]
        df = df.sort_values(["POWERED_FAIL", "data_shows_effect"], ascending=False)
    return df
