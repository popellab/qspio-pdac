#!/usr/bin/env python
"""The population fit on the PDAC corpus. Composition only.

Every piece this calls already exists in qsp-inference. What lives here is the
wiring that is specific to this corpus: which targets are fit, which arm each one
reads, and where the emulator and the generated observables are. Nothing in
qsp-inference is allowed to know any of that.

Run with ``--stage mechanism`` to build and check the forward map alone, which is
what the shapes below are for, before spending a NUTS run on it.

What this run reads
-------------------

Prior, all under ``--root``::

    parameters/pdac_priors.csv               271 rows, and the parameter order
    notes/calibration/submodel_priors.yaml   178 stage-1 posteriors, 66 correlated
    parameters/derived_priors.yaml           1 power-law child, k_CD8_T_vac_pro
    auxiliary_config.yaml                    the group prior on log R

Evidence::

    calibration_targets/<arm>/**/*.yaml      the 54 live targets, 138 rows
    calibration_targets/cohorts.yaml         n_c, the blocks, the source tags
    core/generated/observables.py            the readout bodies h_r composes

Artifacts, and neither is in the repo::

    artifacts/emulator/emulator_<arm>.pt     11 MB, from the cluster campaign
    artifacts/width_pool/                    120 MB, only for E_B

Where every number in the prior comes from
------------------------------------------

``vpop/fit.py`` samples five things and nothing else: ``mu``, ``s`` and
``u_raw``, ``a`` and ``b``, ``beta_raw``, ``log_R``. Only ``mu`` and ``log_R``
read anything outside this file.

``mu ~ N(mu_0, Sigma_1)``, eq:muprior. ``mu_0``, ``sd_1`` and ``L_R`` are the
median, the sd and the copula Cholesky of the composite prior the three files
above build. A row falls through to the CSV wherever the YAML does not cover it,
so the split is 178 fitted, 92 CSV, 1 derived. 83 of the 92 sit on six round
sigmas (1.0, 0.7, 0.5, 0.3, 1.5, 2.0), which are rubric defaults; the CSV has no
column that says which rows those are.

``log_R ~ N(log_R_0, sigma_R)``, eq:auxprior. One live member,
``R_total_to_free_IL10`` at ``ln(10)``, sigma 1.2, declared on the two Herremans
targets and priced on its group in ``auxiliary_config.yaml``.

Everything else is a constant of the draft. They are declared below and passed
to ``PopulationPrior`` explicitly rather than left to its defaults, so this file
states every number the fit assumes.

Four of those assumptions are not visible in the posterior, so read them here:

- ``mu``'s prior is Gaussian in log space whatever stage 1 found.
  ``build_prior`` keeps each marginal's median and sd, so a fitted posterior's
  shape reaches the campaign pool and the flat path but not this fit.
- ``omega_0`` is a rubric, one number per parameter, resolved by
  ``build_omega_center`` from the role table in ``workflows/omega_prior.py``
  against ``parameters/omega_priors.csv``: 172 at the global 0.35, 50 lumped at
  0.50, 18 patient traits at 0.70, 15 structural at 0.05, 12 packing limits at
  0.15, 4 material constants at 0.10. No entry was measured. Nothing in the corpus
  reports between-patient spread, so a width says what kind of thing a parameter
  is and nothing about what any source found. Each role names the warrant rather
  than the width, which is why ``patient_trait`` and ``lumped`` are separate roles
  at nearby numbers: one claims a clinician sees the variation, the other only
  that the model is too coarse to resolve it.
- ``scale`` is the margin each ``omega`` is a standard deviation on, and is
  orthogonal to the role. Four parameters carry ``logit`` because they are bounded
  on (0, 1) and no lognormal width keeps a patient inside that bound
  (``phi_col_max``, ``alpha_PD1_costim``, ``Emax_Cy_Treg``,
  ``p_T_kill_per_contact``); the other 267 are ``log``. ``mu`` stays on the log
  scale either way, so eq:muprior is untouched.
  Seven further parameters are bounded by something that is not 1 (cell packing, a
  fold-increase floor, a compartment volume) and have no margin here at all; the
  CSV header records why each is immaterial where it currently sits.
- The two correlations are separate objects and neither stands in for the other.
  eq:muprior takes the stage-1 copula's ``R``, which is epistemic: the same data
  constrained these parameters jointly. eq:crn takes ``R_bp`` from the elicited
  axis loadings, which is the between-patient claim: a patient high on an axis is
  high in every parameter loading on it. 107 of the 271 carry a loading; the other
  164 are independent, and say so. Until this split they shared one matrix, so 66
  parameters carried an epistemic correlation into the patient cloud and 205
  asserted independence by default.
- ``f_apCAF_of_total`` and ``f_iCAF_of_non_apCAF`` are CSV ``Beta`` rows, refit
  as log-space normals by the loader, so their (0, 1) bound is not enforced.
"""
from __future__ import annotations

import argparse
import collections
import glob
import hashlib
import json
import os
from dataclasses import replace
from pathlib import Path
from typing import Any, Dict, Optional, Sequence

import numpy as np
import yaml

# The five arms, and the calibration-target directory each is fit from. They
# differ: the directory is the trial arm, the pool tag carries the source.
# Corpus shape. Defaults are this project's; a root overrides them in
# vpop_config.yaml, which is what lets a different corpus use this driver
# unchanged. Nothing here is a modelling choice.
DEFAULT_ARM_OF_DIR = {
    "baseline_no_treatment": "baseline_no_treatment",
    "clinical_progression": "clinical_progression",
    "gvax_neoadjuvant": "gvax_neoadjuvant_zheng2022",
    "gvax_nivo_neoadjuvant": "gvax_nivo_neoadjuvant_zheng2022",
    "gvax_nivo_urelumab_neoadjuvant": "gvax_nivo_urelumab_neoadjuvant_heumann2023",
}

# Readouts the reduce already composed, and the emitted column each one is. They
# bypass the observable body: tumor_doubling_time reads a patient-dependent last
# timepoint, so no fixed readout time expresses it and h_r cannot compose it.
DEFAULT_PRECOMPOSED = {"tumor_doubling_time_PDAC_deriv001": "tumor_doubling_time"}

# eq:crn's omega_0 is not a constant here: it is one number per parameter, read
# from the role table in workflows/omega_prior.py and the deviations in
# parameters/omega_priors.csv. Nothing in this file names a width.
N_CLOUD = 2000        # patients per cloud, eq:crn
CRN_SEED = 20260804   # z is drawn once and frozen
N_BOOT = 2000         # resamples behind V^boot, eq:V
# V's own cloud, and much larger than the fit's. V is built once and outside the
# gradient, so its cost is a one-off 7s, while the fit's cloud is paid at every
# leapfrog step. At the fit's 2000 the per-row sd of V carries +/-9% of pure Monte
# Carlo noise seed to seed, with a worst row off by 2.4x; at 40000 that is +/-4%
# and 1.11x. Noise in an error bar is not conservative in either direction.
N_CLOUD_V = 40000
BOOT_SEED = 90210     # V is frozen, so its draw is too
N_DESIGN = 400        # replicates in a moment row's frozen bootstrap design
N_DIFF = 200          # clouds behind E_B, eq:Ec

# The draft's constants. None is estimated: each is asserted here and passed
# explicitly, so that a PopulationPrior default can never decide one of them and
# the set of things this fit assumes can be read in one place.
#
# Read the identify report against these numbers, not on its own. The shares it
# prints come from vpop.reports._standardised, which forms J * prior_sd, so a
# coordinate's share of tr(J'J) is a joint statement about the corpus AND the
# width asserted below. A wide prior reads as informed and a tight one as
# unidentified, whatever the rows actually say.
#
# TAU_S and SIGMA_B are the two ways the model can widen a scale row,
# eq:omegaassumed and eq:abprior, and they enter additively.

# eq:omegaassumed, the global level of the spreads. omega_0's role table is built
# on OMEGA_GLOBAL_DEFAULT = 0.35, quoted there as the empirical ballpark for
# biological between-subject variability. TAU_S says how uncertain that ballpark
# is, so it is the spread of the ballpark and not of any parameter: the usual
# quoted range is 30-50% CV, log-sd 0.29 to 0.48, and a half-width of that on the
# log scale is ~0.25. 0.30 rounds up, which is the conservative direction for a
# term that scales every width at once.
#
# s carries almost all of the identified dispersion, because it loads on every
# scale row while u_j loads only on the rows that touch parameter j. So this is
# the hyperparameter that decides how wide the shipped population is. It is also
# aliased with b's intercept column; at SIGMA_B 0.5 against 0.3 the posterior
# splits their sum 73/27 into the discarded half, which is why --free-b-intercept
# is off by default.
TAU_S = 0.3

# eq:omegaassumed, the pattern across parameters. Set from the disagreement of
# the panel that produced omega_0, which is the only measurement available of how
# well a parameter's role is known. Mapping each persona's vote in
# parameters/elicitation/role/votes.json through ROLE_OMEGA and taking the
# across-persona sd of log omega, over 271 parameters: rms 0.293, mean 0.132, 179
# unanimous, and among the 92 split parameters mean 0.388. 0.30 is that rms.
#
# The previous value of 0.085 was a quarter of the narrowest role gap (0.336,
# patient_trait / lumped), on the rule that u must not carry a parameter across a
# role boundary. Three things were wrong with it. It bound the term that moves a
# parameter's width least: omega_j moves by s + u_j, and TAU_S = 0.30 clears the
# same 0.336 gap at 1.1 sd while u was held to 4. The choice of four sd rather
# than two (0.168) or three (0.112) was itself a rubric pick; at P = 271, three sd
# already expects 0.2 crossings. And 0.085 asserted the role assignment was known
# 3.4x more precisely than the elicitation that made it, which a prior cannot be.
#
# At 0.30 a one-role misassignment costs (0.336/0.30)^2/2 = 0.63 nats: payable by
# evidence, not free. The boundary is a prior, so it should be movable.
#
# The spurious-individuation risk this used to guard against is guarded better by
# the pooling factor already reported (posterior sd of u_j over TAU_U, near 1
# meaning the corpus said nothing). A tight TAU_U made that number ~1 everywhere
# and so said nothing either way. Read it before believing any width u moved; see
# the u_raw comment in vpop.fit.population_model.
#
# A per-parameter vector would be better and costs no code, since
# Normal(0, tau_u).expand([P]) already broadcasts: tau_u_j = sqrt(floor^2 + s_j^2)
# with s_j the vote sd would state the panel's confidence parameter by parameter
# instead of averaging it. Not done; the scalar carries most of it.
TAU_U = 0.30

# eq:abprior, per COLUMN of Z. Z is intercept + one quantity-kind indicator + one
# assay indicator, each against a reference level, so a row activates one to three
# columns and the prior sd of that row's discrepancy is SIGMA * sqrt(n_active):
#
#   density, mIHC (both at reference)   1 col   0.29   1.3x at 1 sd, 1.8x at 2
#   off-reference in one                2 cols  0.41   1.5x            2.3x
#   off-reference in both               3 cols  0.50   1.6x            2.7x
#
# The row is what the claim is about, so the row is what the number is set from:
# 1.65x at 1 sd for two assays reading the same quantity (IHC vs flow vs mIF
# routinely disagree by 2-3x), giving 0.5/sqrt(3) = 0.29. The previous 0.5 per
# column put the worst row at 0.87, i.e. 5.7x at 2 sd, and that per-row figure had
# never been computed. Combined with the standardisation note above, it is most of
# why `a` took 78.7% of tr(J'J).
#
# Known defect, not fixed here: contrast coding makes this prior depend on which
# level is the reference. build_Z defaults to density / mihc, and choosing
# differently gives the same physical rows different prior widths. Sum-to-zero
# coding or a prior on cell means would be invariant and is more machinery than
# this is worth; the compensation is that SIGMA is set from the widest row rather
# than the reference row.
SIGMA_A = 0.29        # additive, log units
SIGMA_B = 0.29        # multiplicative, on log kappa
TAU_BETA = 0.15       # eq:betaprior, fixed rather than estimated
TAU_ETA = 0.0         # eq:studyeff, fixed rather than estimated. 0 is OFF, and
                      # off is bit-for-bit the V that shipped before it existed.
                      # A study's rows then carry full weight independently,
                      # which is how one study's 59 of 138 rows count as 59.
N_BETA = 0            # |S|. eq:betaprior centres beta, so a lone free species
                      # gives beta = 0 identically: declare the whole
                      # shared-denominator set, or none of it.

# Printed numbers that are not evidence, dropped by name rather than by widening
# SUPPORTED_STATS until nothing raises. row_specs refuses an entry matching no
# statistic, so a corpus edit cannot quietly re-admit one of these.
# Empty since 2026-08-13. Both entries named Kiryu2021's assumed-CV interval on
# treg_fraction_baseline, and that target is now excluded whole: its median was a
# ratio of two reported medians, read against a median of per-patient ratios. The
# refusal above is what caught the stale entries, which is the behaviour to keep.
DEFAULT_EXCLUDED_ROWS = ()



# The rubric constants, in one place because every one of them is asserted. None
# was derived from data and none is estimated. A root may override any of them in
# vpop_config.yaml; whichever value is in force is printed before the fit runs,
# with where it came from, so an assumption cannot sit unread in a module.
RUBRIC = {
    "N_CLOUD": N_CLOUD, "CRN_SEED": CRN_SEED, "N_BOOT": N_BOOT,
    "N_CLOUD_V": N_CLOUD_V, "BOOT_SEED": BOOT_SEED, "N_DESIGN": N_DESIGN,
    "N_DIFF": N_DIFF, "TAU_S": TAU_S, "TAU_U": TAU_U, "SIGMA_A": SIGMA_A,
    "SIGMA_B": SIGMA_B, "TAU_BETA": TAU_BETA, "N_BETA": N_BETA,
}

#: What each rubric constant asserts, printed beside it. A number with no stated
#: meaning is the thing this dictionary exists to prevent.
RUBRIC_MEANS = {
    "N_CLOUD": "patients per cloud, eq:crn",
    "CRN_SEED": "z is drawn once and frozen",
    "N_BOOT": "resamples behind V^boot, eq:V",
    "N_CLOUD_V": "V's own cloud, larger than the fit's",
    "BOOT_SEED": "V is frozen, so its draw is too",
    "N_DESIGN": "replicates in a moment row's frozen bootstrap design",
    "N_DIFF": "clouds behind E_B, eq:Ec",
    "TAU_S": "eq:omegaassumed, the global level of the spreads",
    "TAU_U": "eq:omegaassumed, the pattern across parameters",
    "SIGMA_A": "eq:abprior, additive discrepancy per Z column",
    "SIGMA_B": "eq:abprior, multiplicative",
    "TAU_BETA": "eq:betaprior, fixed rather than estimated",
    "N_BETA": "|S|; 0 runs at the no-mechanism-discrepancy point",
}


def _K(parts) -> dict:
    """The rubric in force for this run. Read off ``parts``, never off a module."""
    return parts["config"]["constants"]


def load_config(root: Path) -> dict:
    """``vpop_config.yaml``: the corpus's shape, and any rubric it overrides.

    Absent, the file's defaults stand and the run says so. Present, it may set
    ``arms``, ``precomposed``, ``excluded_rows`` and any key of ``RUBRIC``.
    """
    path = Path(root) / "vpop_config.yaml"
    raw = yaml.safe_load(path.read_text()) if path.exists() else {}
    raw = raw or {}
    unknown = set(raw.get("constants", {})) - set(RUBRIC)
    if unknown:
        raise SystemExit(
            f"{path} sets constants this fit has no name for: {sorted(unknown)}. "
            f"Known: {sorted(RUBRIC)}")
    # Declared-empty is not absent. A root that says `excluded_rows: []` means it
    # excludes nothing; falling back to this project's list would hand it two
    # pdac exclusions, and row_specs raises on an exclusion matching no row, so a
    # foreign corpus could not be fitted at all. The same for `precomposed: {}`,
    # which would otherwise print a pdac readout as this root's.
    def _declared(key, default):
        value = raw.get(key)
        return default if key not in raw or value is None else value

    cfg = {
        "path": path if path.exists() else None,
        "arms": _declared("arms", dict(DEFAULT_ARM_OF_DIR)),
        "precomposed": _declared("precomposed", dict(DEFAULT_PRECOMPOSED)),
        "excluded_rows": tuple(tuple(x) for x in
                               _declared("excluded_rows", DEFAULT_EXCLUDED_ROWS)),
        "constants": {**RUBRIC, **(raw.get("constants") or {})},
        "overridden": sorted(raw.get("constants", {})),
    }
    if not cfg["arms"]:
        raise SystemExit(f"{path} declares no arms; a fit reads targets per arm")
    return cfg


def print_config(cfg: dict) -> None:
    """Every asserted number, and whether this root moved it."""
    src = cfg["path"] or "module defaults (no vpop_config.yaml at the root)"
    print(f"config         {src}")
    print(f"  arms             {len(cfg['arms'])}  {sorted(cfg['arms'].values())}")
    print(f"  precomposed      {cfg['precomposed'] or 'none'}")
    print(f"  excluded rows    {len(cfg['excluded_rows'])}")
    print(f"  rubric (every number below is asserted, not fitted):")
    for k, v in cfg["constants"].items():
        mark = "  <- this root" if k in cfg["overridden"] else ""
        print(f"    {k:<12} {str(v):<12} {RUBRIC_MEANS.get(k, '')}{mark}")


def load_targets(root: Path, arm_of_dir: Dict[str, str]) -> tuple[Dict[str, Dict[str, Any]], Dict[str, str]]:
    """The live targets, and the arm each one reads.

    Keyed by target id rather than by file, since ``row_specs`` and ``build_Z``
    both index by it and a duplicate id would silently drop a readout.
    """
    targets: Dict[str, Dict[str, Any]] = {}
    arm_of: Dict[str, str] = {}
    for directory, arm in arm_of_dir.items():
        pattern = str(root / "calibration_targets" / directory / "**" / "*.yaml")
        for path in sorted(glob.glob(pattern, recursive=True)):
            if "/excluded/" in path:
                continue
            doc = yaml.safe_load(Path(path).read_text())
            if not isinstance(doc, dict) or not isinstance(doc.get("observable"), dict):
                continue
            tid = doc.get("id") or doc.get("target_id") or Path(path).stem
            if tid in targets:
                raise KeyError(f"duplicate target id {tid!r} at {path}")
            targets[tid] = doc
            arm_of[tid] = arm
    return targets, arm_of


def auxiliary_prior(root: Path, targets, readouts):
    """``(names, log_R_0, sigma_R)`` for eq:auxprior, from the targets that use them.

    Members are declared on the targets and their prior on the group, so both are
    read rather than listed here. Only groups a live readout actually references
    are returned: the config carries parked ones whose targets are excluded.
    """
    config = yaml.safe_load((root / "auxiliary_config.yaml").read_text())
    groups = config.get("groups") or {}

    group_of: Dict[str, str] = {}
    for r in readouts:
        for entry in ((targets[r].get("observable") or {})
                      .get("auxiliary_parameters") or []):
            name, group = entry["name"], entry.get("group")
            if group not in groups:
                raise KeyError(
                    f"{r} declares auxiliary {name!r} in group {group!r}, which "
                    f"auxiliary_config.yaml does not define"
                )
            if group_of.setdefault(name, group) != group:
                raise ValueError(f"auxiliary {name!r} declared in two groups")

    names = sorted(group_of)
    log_R_0, sigma_R = [], []
    for name in names:
        base = groups[group_of[name]]["base_prior"]
        if base.get("distribution") != "lognormal":
            raise ValueError(
                f"{name}: eq:auxprior is normal on log R, so the group's base "
                f"prior must be lognormal, not {base.get('distribution')!r}"
            )
        log_R_0.append(float(base["mu"]))
        sigma_R.append(float(base["sigma"]))
    return tuple(names), np.array(log_R_0), np.array(sigma_R)


def load_observables(root: Path):
    """The generated module, imported by path rather than installed."""
    import importlib.util

    path = root / "core/generated/observables.py"
    if not path.exists():
        raise SystemExit(f"{path} missing; run `make refresh-observables` in pdac-build")
    spec = importlib.util.spec_from_file_location("pdac_observables", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def reorder_arm(arm: Dict[str, Any], param_names) -> Dict[str, Any]:
    """Permute one arm's inputs into ``param_names`` order.

    ``train_emulator`` sorts the parquet's ``param:`` columns, so a surrogate's
    input order is alphabetical while the prior's is the CSV's. Permuting the
    standardisation and the first layer's columns is exact and leaves the rest of
    the network alone, which is cheaper and safer than retraining to fix an order.

    Everything indexed by parameter moves together: both heads' first layers, the
    input standardisation. ``x_mu`` and ``x_sd`` are
    shared by the two heads, so permuting one head's columns alone leaves the
    other reading standardised inputs against unpermuted weights, at full shape
    and with no symptom.
    """
    have = list(arm["param_names"])
    if have == list(param_names):
        return arm
    if set(have) != set(param_names):
        missing = sorted(set(param_names) - set(have))
        raise ValueError(
            f"emulator was trained on a different parameter set; "
            f"{len(missing)} absent, e.g. {missing[:5]}"
        )
    at = {name: i for i, name in enumerate(have)}
    perm = np.array([at[name] for name in param_names])

    def _permuted(layers):
        weight, bias = layers[0]
        return [(weight[:, perm], bias), *layers[1:]]

    out = dict(arm)
    out["layers"] = _permuted(arm["layers"])
    out["status_layers"] = _permuted(arm["status_layers"])
    out["x_mu"] = arm["x_mu"][perm]
    out["x_sd"] = arm["x_sd"][perm]
    out["param_names"] = list(param_names)
    return out


# Every file the fit reads, resolved against --root. One list, so the whole
# dependency surface is visible before anything is built and a missing input is
# named rather than silently replaced by a default.
#
#   (attribute, path relative to root, required)
#
# The omega inputs are here because they used to be absolute paths inside this
# checkout: build_mechanism called build_omega_center/build_omega_corr with no
# path argument, so a different --root got THIS project's roles and loadings for
# parameter names it did not contain, and every parameter fell through to the
# 0.35 global default with R_bp = I. Nothing said so.
ROOT_INPUTS = (
    ("priors_csv", "parameters/pdac_priors.csv", True),
    ("submodel_priors", "notes/calibration/submodel_priors.yaml", True),
    ("derived_priors", "parameters/derived_priors.yaml", True),
    ("omega_roles", "parameters/omega_priors.csv", True),
    ("omega_axes", "parameters/omega_axes.yaml", True),
    ("omega_loadings", "parameters/elicitation/drivers/loadings.json", True),
    ("omega_votes", "parameters/elicitation/role/votes.json", False),
    ("auxiliary_config", "auxiliary_config.yaml", True),
    ("observables", "core/generated/observables.py", True),
    ("cohorts", "calibration_targets/cohorts.yaml", True),
)


class Inputs(dict):
    """Resolved paths, reachable as attributes so a typo fails at the lookup."""

    def __getattr__(self, k):
        try:
            return self[k]
        except KeyError:
            raise AttributeError(k) from None


def resolve_inputs(root: Path) -> Inputs:
    """Resolve every root-relative input and refuse the run if one is missing.

    All of them at once: finding the second missing file only after fixing the
    first is what makes a corpus tedious to stand up.
    """
    out, missing = Inputs(), []
    for name, rel, required in ROOT_INPUTS:
        path = Path(root) / rel
        out[name] = path
        if required and not path.exists():
            missing.append(rel)
    if missing:
        raise SystemExit(
            f"{root} is missing {len(missing)} required input(s):\n  "
            + "\n  ".join(missing)
            + f"\n\nA fit reads only these {len(ROOT_INPUTS)} files plus the "
              f"target YAMLs, the emulator directory and the E_B pool. None of "
              f"them falls back to a default."
        )
    return out


def print_inputs(root: Path, inputs: Inputs, *, emulator_dir=None, pool_dir=None):
    """The dependency surface, before anything is built."""
    print(f"root           {Path(root).resolve()}")
    for name, rel, required in ROOT_INPUTS:
        mark = "" if inputs[name].exists() else "   MISSING (optional)"
        print(f"  {name:<18} {rel}{mark}")
    # The two artifacts, and only when a caller has one: make_pool reads this
    # same manifest and has neither, so printing "E_B pool NONE" there would
    # report a missing input to a script that does not take one.
    if emulator_dir is not None:
        print(f"  {'emulator':<18} {emulator_dir}")
        print(f"  {'E_B pool':<18} "
              f"{pool_dir if pool_dir else 'NONE -- V = V^boot, error bars too small'}")


def _repo_shas() -> Dict[str, str]:
    """Both repositories' commits. What the problem cache keys on, and provenance."""
    import qsp_inference

    return {
        "pdac_build": _git_state(Path(__file__).resolve().parents[1]),
        "qsp_inference": _git_state(
            Path(qsp_inference.__file__).resolve().parents[2]),
    }


def _git_state(path: Path) -> str:
    """``<sha>`` for a clean checkout, ``<sha>-dirty`` otherwise, else unknown."""
    import subprocess

    def _run(*cmd):
        return subprocess.run(cmd, cwd=str(path), capture_output=True,
                              text=True, timeout=10)

    try:
        head = _run("git", "rev-parse", "--short", "HEAD")
        if head.returncode != 0:
            return "unknown"
        dirty = _run("git", "status", "--porcelain")
        return head.stdout.strip() + ("-dirty" if dirty.stdout.strip() else "")
    except (OSError, subprocess.SubprocessError):
        return "unknown"


def provenance(args, *, emulator_dir: Path,
               pool_meta: Optional[Path]) -> Dict[str, Any]:
    """What produced a posterior: the flags, the artifacts, the two checkouts.

    Travels in the npz because the artifact directories are hand-typed and
    date-stamped, so a draws file otherwise cannot say which emulator or which
    pool made it. A dirty checkout is recorded as dirty rather than dropped.
    """
    import sys

    import qsp_inference

    return {
        "argv": " ".join(sys.argv),
        "flags": {k: (str(v) if isinstance(v, Path) else v)
                  for k, v in sorted(vars(args).items())},
        "emulator_dir": str(Path(emulator_dir).resolve()),
        "pool_dir": str(args.pool_dir.resolve()) if args.pool_dir else None,
        "pool_meta": str(Path(pool_meta).resolve()) if pool_meta else None,
        "git_pdac_build": _git_state(Path(__file__).resolve().parents[1]),
        "git_qsp_inference": _git_state(
            Path(qsp_inference.__file__).resolve().parents[2]),
    }


def load_gate(path: Path):
    """``w_fn`` from a saved diameter-space gate. eq:elig, read off the other axis.

    The assigned diameter decides where along a patient's growth curve we stop
    reading and enters no reaction, so ``T in [120, 7300]`` is the same statement
    as ``d in [D(theta;120), D(theta;7300)]`` and both endpoints are functions of
    the other parameters. Two smooth curves and an exact comparison, rather than
    a step function the status head has to carry in its weights.

    The artefact standardises with its own constants, so it is not tied to the
    emulator it is paired with.

    ``p_win`` alone is the weight. The file also carries a ``fail`` head, and it
    used to multiply in as ``(1 - P(solver failed))``, which is a different event:
    eq:elig weights by P(the patient was eligible), and a run we could not
    integrate is a fact about our numerics rather than about them. A population
    tilted by it is not one anybody can name, and the tilt is not flat over theta,
    so it lands on the widths.

    The head stays in the artefact. Where the solver failed is where the species
    head was trained on nothing, which is a question about SUPPORT and worth
    asking on its own; it is not a term in the weight.
    """
    import jax
    import jax.numpy as jnp
    from jax.scipy.stats import norm

    d = np.load(path, allow_pickle=True)
    keep = jnp.asarray(d["keep"])
    gate_idx = int(d["gate_idx"])
    x_mu = jnp.asarray(d["x_mu"][d["keep"]])
    x_sd = jnp.asarray(d["x_sd"][d["keep"]])
    sigma = float(d["sigma"])

    def layers(tag):
        return [(jnp.asarray(d[f"{tag}_W{i}"]), jnp.asarray(d[f"{tag}_b{i}"]))
                for i in range(int(d[f"{tag}_n"]))]

    cut = layers("cut")

    def fwd(ls, h):
        for i, (W, b) in enumerate(ls):
            h = h @ W + b
            if i < len(ls) - 1:
                h = jnp.tanh(h)
        return h

    def w_fn(vartheta: jnp.ndarray) -> jnp.ndarray:
        h = (vartheta[:, keep] - x_mu) / x_sd
        o = fwd(cut, h)
        m_lo = o[:, 0]
        m_hi = m_lo + jax.nn.softplus(o[:, 1])
        ld = vartheta[:, gate_idx]
        p_win = norm.cdf((ld - m_lo) / sigma) - norm.cdf((ld - m_hi) / sigma)
        return jnp.clip(p_win, 1e-8, 1.0)

    return w_fn, json.loads(str(d["meta"])), list(d["param_names"])


def build_mechanism(root: Path, emulator_dir: Path, *, n_cloud: int = N_CLOUD,
                    crn_seed: int = CRN_SEED, eligibility: bool = False,
                    gate: Path | None = None, zb: str = "same"):
    """eq:crn through eq:readout, assembled. Returns the mechanism and its parts.

    There is no ``omega_0`` argument. A width is a claim about a named parameter,
    so it is read from the role table rather than passed: a caller who wants a
    different one edits the CSV, where the reason has to be written down next to
    it, and every run that reads the file gets the same answer.
    """
    import jax.numpy as jnp

    from qsp_inference.priors.inference_prior import PriorSpec
    from qsp_inference.vpop.mechanism import prior_cholesky, scenario_table
    from qsp_inference.vpop.mechanism import build_Z, build_Z_from_labels
    from qsp_inference.vpop.mechanism import (build_elig_fn, build_extra_fn,
                                             build_g_fn, load_arm)
    from qsp_inference.vpop.predict import Mechanism
    from qsp_inference.vpop.mechanism import build_h_fn

    from qsp_inference.vpop.mechanism import NEEDS_TRAJECTORY

    # Sibling module, and this file is run both as a script (sys.path[0] is
    # workflows/) and imported by the campaign scripts, which put workflows/ on
    # the path themselves. Named here so either entry point resolves it.
    import sys
    _here = str(Path(__file__).resolve().parent)
    if _here not in sys.path:
        sys.path.insert(0, _here)
    from omega_prior import build_omega_center, build_omega_corr

    inputs = resolve_inputs(root)
    cfg = load_config(root)
    K = cfg["constants"]
    targets, arm_of = load_targets(root, cfg["arms"])
    # A trajectory functional needs a time vector and branches on the data, so it
    # cannot run under tracing. Dropped rather than approximated, and named, since
    # a readout that silently stops being fit is the failure this has to not have.
    dropped = sorted(set(targets) & NEEDS_TRAJECTORY - set(cfg["precomposed"]))
    readouts = sorted(set(targets) - set(dropped))

    # The parameter order comes from the same PriorSpec the emulator's training
    # pool was drawn from; prior_cholesky refuses a reordering because every
    # matrix here is indexed by parameter and a permutation is silent.
    #
    # What this spec no longer supplies is eq:crn's correlation. Its R is
    # epistemic -- the same data constrained these parameters jointly -- and that
    # is a statement about what we know, not about how patients differ. It belongs
    # on mu, where build_prior still uses it, and nowhere else.
    #
    # No vary_policy, matching campaign/make_pool.py. That is not an oversight to
    # tidy up: the policy pins by driving sigma to zero, and three of the four
    # parameters omega_priors.csv calls `high` are outside its vary list, so
    # adding it here would give a 0.70 between-patient width to directions the
    # pool never moved. Adding it to one side only is worse, since the emulator
    # and the prior would then disagree about which directions exist at all.
    prior_spec = PriorSpec(
        priors_csv=str(inputs.priors_csv),
        submodel_priors_yaml=str(inputs.submodel_priors),
        derived_yaml=str(inputs.derived_priors),
        proposal_temperature=1.0,
    )
    # Built once and carried in parts. It reads three files and fits every
    # marginal, and mu_0, sd_1 and L_R all come off this one object; rebuilding
    # it per caller was four passes over the same files per run.
    from qsp_inference.priors.inference_prior import build_prior_pair

    prior_pair = build_prior_pair(prior_spec, verbose=False)
    L_R_prior, param_names = prior_cholesky(prior_spec, pair=prior_pair)
    P = len(param_names)

    # eq:crn's omega_0, one per parameter, in the same order as L_R. Every entry
    # is a rubric: build_omega_center resolves the role table against
    # parameters/omega_priors.csv and falls back to the global default, so a
    # parameter's width says what kind of thing it is and never what any data
    # measured. omega_prov is the resolved 271-row table, carried so the run can
    # write out what each parameter actually got; the short CSV records only the
    # deviations, and unaudited defaults are the failure mode there.
    omega_0, omega_prov = build_omega_center(
        list(param_names), overrides_path=inputs.omega_roles)

    # Which margin each omega is a standard deviation on. A quantity bounded on
    # (0,1) cannot be given a lognormal margin at any width without putting
    # patients outside its bound, so the scale is a property of the quantity and
    # not of how wide we think it is. Orthogonal to the role: phi_col_max keeps
    # its packing_limit width and changes only its margin.
    logit_mask = jnp.asarray([e.scale == "logit" for e in omega_prov])

    # eq:crn's R, from the axis loadings in parameters/elicitation/drivers and the
    # axes in parameters/omega_axes.yaml. This is the between-patient claim: a
    # patient high on the desmoplasia axis is high in every parameter loading on
    # it. 164 of the 271 load on nothing and so are independent, which is the
    # honest default -- the previous code asserted independence for 205 of them
    # while giving the other 66 an epistemic correlation in a between-patient
    # slot, which is worse than either.
    R_bp, bp_axes = build_omega_corr(
        list(param_names), axes_path=inputs.omega_axes,
        loadings_path=inputs.omega_loadings)
    L_bp = np.linalg.cholesky(R_bp)

    table = scenario_table(targets, arm_of, readouts)
    # Named here rather than surfacing as a FileNotFoundError from inside torch,
    # and all of them at once. The arm set comes from the corpus, so which
    # checkpoints a root needs is not knowable until the targets are read.
    want = {arm: emulator_dir / f"emulator_{arm}.pt" for arm in table.arms()}
    absent = sorted(str(v) for v in want.values() if not v.exists())
    if absent:
        raise SystemExit(
            f"{emulator_dir} is missing {len(absent)} of {len(want)} emulator "
            f"checkpoints this corpus needs:\n  " + "\n  ".join(absent))
    arms = {arm: reorder_arm(load_arm(path), param_names)
            for arm, path in want.items()}

    obs = load_observables(root)
    # The emulator's targets are "species@time"; mapping a scenario onto its
    # columns is build_g_fn's job, and it raises on a missing one.
    species = list(obs.STATES)

    aux_order, log_R_0, sigma_R = auxiliary_prior(root, targets, readouts)

    g_fn = build_g_fn(arms, table.scenarios, species)
    pre = {r: n for r, n in cfg["precomposed"].items() if r in readouts}
    h_fn = build_h_fn(targets, readouts, species, obs.observables,
                      aux_order=aux_order, scenario_of=table.scenario_of,
                      precomposed=pre)
    extra_at = tuple(h_fn.needs_extra)
    extra_fn = build_extra_fn(arms, table.scenarios, extra_at) if extra_at else None

    def _in_readout_order(design):
        """A design's rows, reordered to ``readouts``.

        Z is indexed by readout, so a different order silently reassigns every
        measurement effect to the wrong row.
        """
        M = jnp.asarray(np.asarray(design.Z, dtype=float))
        if list(design.readouts) != list(readouts):
            order = {r: i for i, r in enumerate(design.readouts)}
            M = M[jnp.asarray([order[r] for r in readouts])]
        return M

    # eq:disc's offset and its spread carry their own designs. They default to
    # the SAME crossed kind-by-assay one, which is what the fit did before the
    # two were separated and what measures better: giving b the denominator
    # basis instead cost omega n_eff 84.8 -> 25.6 and s R-hat 1.279 -> 1.861 on
    # 2026-08-10, for no gain in b's own n_eff. The alternative stays reachable
    # because the question -- what biases a dispersion -- is not settled by one
    # comparison, but it is not the default.
    z_design = build_Z(targets)
    if zb == "denominator":
        zb_design = build_Z_from_labels(
            tuple(sorted(targets)), denominator_basis(targets))
    else:
        zb_design = z_design
    Z = _in_readout_order(z_design)
    Z_b = _in_readout_order(zb_design)
    print(f"Z_a            {tuple(z_design.Z.shape)}  cols "
          f"{list(z_design.columns)}")
    print(f"Z_b            {tuple(zb_design.Z.shape)}  cols "
          f"{list(zb_design.columns)}"
          + (f"  folded {list(zb_design.dropped)}" if zb_design.dropped else ""))

    # z is drawn once and frozen: eq:crn is a common-random-numbers construction,
    # so redrawing it per evaluation would make the likelihood stochastic and NUTS
    # would be sampling a different target at every step.
    z = jnp.asarray(np.random.default_rng(crn_seed).standard_normal((n_cloud, P)))

    w_fn = None
    if gate is not None:
        if not eligibility:
            raise ValueError("--gate supplies eq:elig's weight, so it needs "
                             "--eligibility")
        w_fn, gate_meta, gate_names = load_gate(gate)
        if list(gate_names) != list(param_names):
            raise ValueError(
                f"gate was trained on a different parameter vector: "
                f"{len(gate_names)} names against this run's {len(param_names)}")
        print(f"gate           {gate}\n               {gate_meta}")
    elif eligibility:
        w_fn = build_elig_fn(arms, table.scenarios)

    mech = Mechanism(
        L_R=jnp.asarray(L_bp), z=z, Z_a=Z, Z_b=Z_b,
        readouts=tuple(readouts),
        n_species=len(species), n_scenarios=table.n_scenarios,
        beta_species=jnp.zeros(0, dtype=int),   # n_beta = 0 to start, see notes
        g_fn=g_fn, h_fn=h_fn, extra_fn=extra_fn, extra_at=extra_at,
        logit=logit_mask,
        # Read off h_fn rather than rebuilt from the targets here, so the inverse
        # cannot disagree with the channel it inverts.
        logit_readout=h_fn.is_logit,
        # eq:elig. Off by default: it changes what every row means, so a run that
        # wants it says so and the log records that it did.
        w_fn=w_fn,
    )
    return mech, dict(targets=targets, arm_of=arm_of, readouts=readouts,
                      # everything about the mechanism that changes what
                      # build_problem computes, so its cache can key on it
                      mech_tag=f"{Path(emulator_dir).name}|{n_cloud}|"
                               f"{crn_seed}|{eligibility}|{gate}|{zb}",
                      emulator_dir=Path(emulator_dir), arms=arms,
                      table=table, param_names=param_names, species=species,
                      prior_spec=prior_spec, z_design=z_design,
                      prior_pair=prior_pair, L_R_prior=L_R_prior,
                      inputs=inputs, config=cfg,
                      omega_0=omega_0, omega_prov=omega_prov,
                      R_bp=R_bp, bp_axes=bp_axes,
                      dropped=dropped, aux_order=aux_order,
                      log_R_0=log_R_0, sigma_R=sigma_R)


def plug_in(parts):
    """``(mu_0, omega_0, log_R_0)``: the no-discrepancy point eq:disc pivots on.

    The composite prior is fitted in the log domain, so a marginal's median is
    already ``log theta`` and needs no further log. A BOUNDED parameter is the
    exception: ``apply_margins`` reads its ``mu`` as a log-odds, so the median has
    to move through :func:`logit_median_coords` exactly as ``build_prior`` and
    ``make_pool`` move it. All three agree by construction now.

    Returning the raw median here put the four bounded parameters at a different
    median from the one the sampler uses: ``phi_col_max`` at 0.425 against 0.738.
    Not only a diagnostic. :func:`build_problem` pivots ``c_r`` on this point and
    builds ``V`` from its cloud, so eq:disc was centred, and every residual
    standardised, at a point the fit never occupies.
    """
    import jax.numpy as jnp

    from qsp_inference.vpop.predict import logit_median_coords

    marginals = parts["prior_pair"].prior._marginals
    mu_0 = np.array([m.ppf(0.5) for m in marginals])
    logit_mask = np.array([e.scale == "logit" for e in parts["omega_prov"]])
    mu_0, _ = logit_median_coords(mu_0, np.ones_like(mu_0), logit_mask)
    omega = jnp.asarray(parts["omega_0"])
    log_R = jnp.asarray(parts["log_R_0"]) if len(parts["aux_order"]) else None
    return jnp.asarray(mu_0), omega, log_R


def designs_of(specs, seed: int, n_design: int = N_DESIGN):
    """A frozen bootstrap design per row with no closed form, by the row's label.

    sha256 and not hash(): Python salts string hashes per process, which would
    redraw every design on every run and quietly unfreeze what eq:V freezes.
    """
    import jax

    from qsp_inference.vpop.rows import bootstrap_design

    out = {}
    for spec in specs:
        # Everything here is a row whose transform does not commute with its
        # expectation, so eq:obs's mean has to be taken on the transformed
        # scale rather than after it. sd and se always: E[s] depends on the
        # shape of the pushforward at any scale. A logged IQR, and a transformed
        # mean, because g(E[T]) is not E[g(T)] and a mean is not an order
        # statistic. A raw mean needs nothing: E[sample mean] is the population
        # mean exactly.
        if (spec.stat in ("sd", "se")
                or (spec.stat == "iqr" and spec.scale == "log")
                or (spec.stat == "mean" and spec.scale != "raw")):
            digest = hashlib.sha256(spec.label.encode()).digest()[:4]
            key = jax.random.PRNGKey(seed ^ int.from_bytes(digest, "big"))
            out[spec.label] = bootstrap_design(key, spec.n, n_boot=n_design)
    return out


#: How far mu_0 may move from the pool it was drawn at, per parameter, in sd of
#: the pool's own spread at that coordinate. 1.0 is roughly "still inside the
#: training cloud". The pdac failure that motivated it sat at 28.
MU_DRIFT_MAX = 1.0


def study_of_cohort(cohort_ids):
    """``cohort -> study``. eq:studyeff indexes the trial, not the arm.

    Arms of one trial share a lab, a protocol and a patient stream, so their
    levels move together and a study effect that gave each arm its own offset
    would absorb the treatment contrast the arms exist to measure.

    The corpus names cohorts ``<author><year>_<arm>``, so the study is the
    leading token: ``li2022_arm_a``, ``li2022_arm_b`` and ``li2022_baseline``
    are one study, and a cohort with no suffix is its own.
    """
    return {c: c.split("_")[0] for c in cohort_ids}


def denominator_basis(targets):
    """``readout -> basis``, what each row's denominator counts. eq:disc's Z_b.

    A dispersion is biased by how the denominator was taken, not by which
    antibody found the numerator. Counting cells inside a region and measuring
    area in mm^2 do not carry the same sampling variance, and a small TMA core
    does not carry the same one as a whole section.

    Read off ``experimental_denominator``, which the corpus already writes, so
    this needs no new field. A target that leaves it blank is ``unstated`` and,
    being the largest level, becomes the reference.
    """
    out = {}
    for tid, doc in targets.items():
        r = ((doc.get("observable") or {}).get("readout") or {})
        text = str(r.get("experimental_denominator") or "").lower()
        if not text or text == "none":
            out[tid] = "unstated"
        elif "tma" in text or "core" in text:
            out[tid] = "core"
        elif "whole-section" in text or "whole tumor tissue cross-section" in text:
            out[tid] = "whole_section"
        elif "roi" in text or "nucleated" in text:
            out[tid] = "cells_in_region"
        elif "mm^2" in text or "area" in text:
            out[tid] = "area"
        elif "microliter" in text or "blood" in text:
            out[tid] = "volume"
        else:
            out[tid] = "unstated"
    return out


def kept_rows(root: Path, parts, drop_targets: Sequence[str]) -> np.ndarray:
    """Which of the whole corpus's rows a drop set keeps, in the blocks' order.

    A basis file's Jacobian is built on the whole corpus, so a fit that drops
    rows has to drop the same ones out of it. Rebuilt from the row specs rather
    than read off the reduced problem, since that one no longer knows what it
    is missing.
    """
    import fnmatch

    from maple.core.calibration.cohort import load_cohorts

    from qsp_inference.vpop.blocks import block_draw_plan, restrict_plans
    from qsp_inference.vpop.rows import by_cohort, row_specs

    registry = load_cohorts(root / "calibration_targets/cohorts.yaml")
    fit = {r: parts["targets"][r] for r in parts["readouts"]}
    n_of = {c.cohort_id: c.n_c for c in registry.cohorts}
    specs = row_specs(fit, n_of, exclude=tuple(parts["config"]["excluded_rows"]))
    by_c = by_cohort(specs)
    plans = restrict_plans(block_draw_plan(registry, fit), set(by_c))
    keep = [not any(fnmatch.fnmatch(sp.target_id, g) for g in drop_targets)
            for pl in plans for cid in pl.cohort_ids for sp in by_c[cid]]
    return np.asarray(keep, dtype=bool)


def _build_problem(root: Path, mech, parts, *, n_boot: int = N_BOOT,
                  n_cloud_v: int = N_CLOUD_V, seed: int = BOOT_SEED,
                  pool_dir: Optional[Path] = None, n_diff: int = N_DIFF,
                  pool_width: float = 1.0, pool_meta: Optional[Path] = None,
                  mu_drift_max: float = MU_DRIFT_MAX,
                  tau_eta: float = TAU_ETA,
                  drop_targets: Sequence[str] = ()):
    """eq:obs's fixed side: the rows, the blocks, ``V_B``, and ``T-hat``.

    ``V_B`` is ``V^boot_B`` alone unless ``pool_dir`` supplies the held-out
    simulator evaluations eq:Vsplit's ``E_B`` needs. Without it every error bar is
    too small, and by a factor that grows as the fit tightens the cloud.
    """
    import jax
    import jax.numpy as jnp

    from maple.core.calibration.cohort import load_cohorts

    from qsp_inference.vpop.blocks import (assemble_V, bootstrap_V,
                                           study_effect)
    from qsp_inference.vpop.fit import Problem
    from qsp_inference.vpop.predict import natural_cloud, quantile_mass_table, \
        readout_cloud, reference_levels
    from qsp_inference.vpop.blocks import block_draw_plan, restrict_plans
    from qsp_inference.vpop.rows import (by_cohort, hard_rows_fn, row_specs,
                                        to_scale)

    registry = load_cohorts(root / "calibration_targets/cohorts.yaml")
    fit = {r: parts["targets"][r] for r in parts["readouts"]}
    n_of = {c.cohort_id: c.n_c for c in registry.cohorts}

    excluded = tuple(parts["config"]["excluded_rows"])
    # drop_targets is a glob over target_id, expanded against the rows the
    # corpus actually declares rather than guessed, so a pattern that matches
    # nothing is visible instead of silent.
    drop = tuple(drop_targets or ())
    if drop:
        import fnmatch
        all_specs = row_specs(fit, n_of, exclude=excluded)
        hit = tuple(sorted({(sp.target_id, sp.stat) for sp in all_specs
                            if any(fnmatch.fnmatch(sp.target_id, g)
                                   for g in drop)}))
        if not hit:
            raise SystemExit("--drop-target %s matched no rows of %d"
                             % (list(drop), len(all_specs)))
        names = sorted({t for t, _ in hit})
        n_rows = sum(1 for sp in all_specs if (sp.target_id, sp.stat) in set(hit))
        print(f"  dropping {n_rows} rows over {len(names)} targets: "
              f"{', '.join(names[:6])}{' ...' if len(names) > 6 else ''}")
        excluded = excluded + hit

    specs = row_specs(fit, n_of, exclude=excluded)
    specs_by_cohort = by_cohort(specs)
    # The registry declares every cohort the corpus knows; a fit uses fewer.
    plans = restrict_plans(block_draw_plan(registry, fit), set(specs_by_cohort))

    mu_0, omega_0, log_R_0 = plug_in(parts)

    # c_r and V both come off their own cloud, independent of the fit's frozen z,
    # following the toy. Sharing one would make the finite-N fluctuation common to
    # tau and to the V that standardises its residual, which is a coupling with no
    # upside: another cloud is one forward pass.
    rng = np.random.default_rng(seed)
    shape = (n_cloud_v, mech.z.shape[1])
    mech_ref, mech_v = (replace(mech, z=jnp.asarray(rng.standard_normal(shape)))
                        for _ in range(2))
    refs = reference_levels(mu_0, omega_0, mech_ref, log_R_0=log_R_0)

    # V is frozen at the plug-in, where eq:disc is the identity, so the resampled
    # cloud is the readout cloud itself rather than a mapped one. Inverted out of
    # the h_r channel for the same reason tau_block is: hard_row reproduces the
    # source's own estimator, which ran on cells/mm^2 or on a fraction and not on
    # the coordinate either one is carried in.
    x = np.asarray(natural_cloud(
        readout_cloud(mu_0, omega_0, jnp.zeros(0), mech_v, log_R_0), mech_v))
    readout_of = {r: x[:, i] for i, r in enumerate(mech.readouts)}
    rows_fn = hard_rows_fn(specs_by_cohort, readout_of)

    v_boot = [bootstrap_V(p, rows_fn, rng, n_boot=n_boot, n_cloud=x.shape[0])
              for p in plans]

    designs = designs_of(specs, seed, parts["config"]["constants"]["N_DESIGN"])
    mass_table = quantile_mass_table(specs_by_cohort, mech.z.shape[0])

    E = E_means = None
    if pool_dir is not None:
        from qsp_inference.vpop.blocks import emulator_E, statistic_diffs

        # The width the pool must be drawn at is the one V is frozen at. A pool
        # at prior width would understate E several-fold: the surrogate's error
        # against the sampling noise grows as the cloud tightens, from 0.55 at
        # c=1 to 19 at c=0.1, so this is not a detail of which rows to reuse.
        #
        # ``width_of_row`` is a MULTIPLIER on the omega_0 vector, so 1.0 selects
        # the mixture component drawn at exactly phi_0 -- the fit's own operating
        # point, per parameter rather than at a global scalar. The old width pool
        # stored absolute widths and had no such row, so a median stood in for all
        # 271 and E was overstated on the tight parameters and understated on the
        # wide ones. That approximation is gone; component 0 is the thing itself.
        x_e, x_s, n_pool = pool_readouts(pool_dir, mech, parts, width=pool_width,
                                         meta_path=pool_meta)
        diffs = statistic_diffs(x_e, x_s, plans, specs_by_cohort, refs, mech,
                                n_cloud=mech.z.shape[0], n_draw=n_diff, rng=rng,
                                designs=designs, mass_table=mass_table)
        k_of = {c: len(s) for c, s in specs_by_cohort.items()}
        E, E_means = emulator_E(plans, diffs, k_of)

        # The ratio the whole emulator question turns on: the surrogate's error
        # against the sampling noise it is added to, per row.
        r = np.concatenate([np.sqrt(np.diag(np.asarray(e)))
                            / np.maximum(np.sqrt(np.diag(np.asarray(v))), 1e-300)
                            for e, v in zip(E, v_boot)])
        print(f"  E_B from {n_pool} pool patients at width x{pool_width:g} "
              f"of omega_0, {n_diff} clouds")
        print(f"  sqrt(E)/sqrt(V^boot) per row: median {np.median(r):.2f}  "
              f"p90 {np.percentile(r, 90):.2f}  max {r.max():.2f}")
        print(f"  V inflated by a median factor of "
              f"{np.median(np.sqrt(1 + r ** 2)):.2f}")

    # eq:studyeff, marginalised. Off at tau_eta = 0, and then this is zeros and
    # V is what it was before the term existed.
    study_of = study_of_cohort({c for p in plans for c in p.cohort_ids})
    eta = study_effect(plans, specs_by_cohort, study_of, tau_eta)
    if tau_eta:
        n_multi = sum(1 for s in set(study_of.values())
                      if sum(v == s for v in study_of.values()) > 1)
        print(f"  eq:studyeff at tau_eta {tau_eta:g}: "
              f"{len(set(study_of.values()))} studies over {len(study_of)} "
              f"cohorts, {n_multi} of them multi-arm")
    cov = assemble_V(plans, v_boot, E, eta=eta)
    # The addends travel with the assembled matrix so a caller that wants a
    # different V -- a mu_basis fit adding truncation_V -- can re-assemble
    # without paying bootstrap_V and statistic_diffs again. Re-ridging an
    # already-ridged V would be the alternative, and it is not idempotent.
    addends = {"v_boot": v_boot, "E": E, "eta": eta}

    problem = Problem(
        mech=mech, plans=plans, specs_by_cohort=specs_by_cohort, refs=refs,
        designs=designs, mass_table=mass_table,
    )
    # T-hat, through the same to_scale as hard_row and tau_row. All three have
    # to land in one coordinate: the residual is observed - tau and V is built
    # by resampling hard_row, so a row on a different scale in any one of them
    # is a units error that nothing downstream can see.
    observed = [
        jnp.asarray([float(to_scale(np.asarray(s.value), s, np))
                     for c in p.cohort_ids for s in specs_by_cohort[c]])
        for p in plans
    ]
    return problem, cov, observed, specs, E_means, addends


#: Where the built problem is cached. Bumped when the payload's shape changes,
#: so an entry written by an older layout is ignored rather than misread.
PROBLEM_CACHE = Path(os.environ.get(
    "VPOP_CACHE", "/scratch4/apopel1/jeliaso2/vpop/cache"))
PROBLEM_CACHE_FORMAT = 2


def build_problem(root: Path, mech, parts, **kw):
    """:func:`_build_problem`, from cache when nothing it depends on changed.

    The build costs ten to twenty minutes -- a 40k-patient reference cloud,
    ``bootstrap_V`` at 2000 resamples over every block, the pool readouts, and
    ``statistic_diffs`` over 200 clouds -- and every chain of every fit pays it
    again for an answer that is identical across them.

    The key carries both repositories' commits, so an edit to the model
    invalidates the entry rather than being papered over by it. A dirty checkout
    is neither read nor written: there is no sha that describes it, and a fit
    that silently reused yesterday's numbers would be worse than a slow one.
    Set ``VPOP_NO_CACHE=1`` to bypass entirely.

    ``mech`` is rebuilt by the caller and never cached, since it carries jitted
    closures; only the numeric half round-trips.
    """
    import hashlib
    import pickle

    if os.environ.get("VPOP_NO_CACHE"):
        return _build_problem(root, mech, parts, **kw)

    shas = _repo_shas()
    dirty = any(v.endswith("-dirty") or v == "unknown" for v in shas.values())
    ident = repr(sorted(
        [("mech", parts.get("mech_tag", "?")),
         ("fmt", PROBLEM_CACHE_FORMAT),
         ("rows", len(parts.get("readouts", ())))]
        + [(k, str(v)) for k, v in sorted(shas.items())]
        + [(k, str(v)) for k, v in sorted(kw.items())]))
    path = PROBLEM_CACHE / f"problem_{hashlib.sha256(ident.encode()).hexdigest()[:16]}.pkl"

    if not dirty and path.exists():
        try:
            with open(path, "rb") as fh:
                blob = pickle.load(fh)
            from qsp_inference.vpop.fit import Problem
            print(f"problem        cache hit {path.name}")
            return (Problem(mech=mech, plans=blob["plans"],
                            specs_by_cohort=blob["specs_by_cohort"],
                            refs=blob["refs"], designs=blob["designs"],
                            mass_table=blob["mass_table"]),
                    blob["cov"], blob["observed"], blob["specs"],
                    blob["E_means"], blob["addends"])
        except Exception as exc:                     # a bad entry is not fatal
            print(f"problem        cache unreadable ({type(exc).__name__}), "
                  f"rebuilding")

    out = _build_problem(root, mech, parts, **kw)
    if dirty:
        print(f"problem        not cached: {shas}")
        return out
    problem, cov, observed, specs, E_means, addends = out
    try:
        PROBLEM_CACHE.mkdir(parents=True, exist_ok=True)
        tmp = path.with_suffix(".tmp")
        with open(tmp, "wb") as fh:
            pickle.dump({"plans": problem.plans,
                         "specs_by_cohort": problem.specs_by_cohort,
                         "refs": problem.refs, "designs": problem.designs,
                         "mass_table": problem.mass_table, "cov": cov,
                         "observed": observed, "specs": specs,
                         "E_means": E_means, "addends": addends}, fh,
                        protocol=4)
        tmp.replace(path)          # atomic, so a killed job leaves no half file
        print(f"problem        cached as {path.name}")
    except Exception as exc:
        print(f"problem        not cached ({type(exc).__name__}: {exc})")
    return out


def pool_readouts(pool_dir: Path, mech, parts, *, width: float,
                  meta_path: Optional[Path] = None,
                  mu_drift_max: float = MU_DRIFT_MAX):
    """The width pool's readouts, ``(N, M)`` from the simulator and from the emulator.

    The same patients through both, which is what makes the difference the
    surrogate's error rather than two independent clouds' disagreement. A patient
    is kept only if every arm solved it, since one readout can contrast two arms.

    A precomposed readout takes its simulator side from the pool's own ``sp:``
    column, like a species. It used to take the emulator's value on both sides,
    on the belief that the pool predated the column, so those rows differenced to
    exactly zero and carried no ``E`` at all -- the surrogate's worst column got
    the smallest allowance in ``V``.
    """
    import jax.numpy as jnp
    import pandas as pd

    from qsp_inference.vpop.mechanism import arm_forward

    # pool_meta sits next to theta.csv, which is not where the reduced parquets
    # land, so the path is explicit and only falls back to the pool dir.
    meta = json.loads((meta_path or (pool_dir / "pool_meta.json")).read_text())

    # Refuse a pool drawn under the old contract. It also carries width_of_row,
    # and it also has rows at 1.0, but there 1.0 was an ABSOLUTE omega and here it
    # is a MULTIPLIER on the omega_0 vector -- so the old pool's 1.0 block is its
    # widest, not the operating point, and selecting it silently gives an E_B for
    # a cloud the fit never occupies. That pool also predates build_omega_corr and
    # the logit margin, so its patients carry the epistemic correlation and its
    # four bounded parameters sit outside their bound. Every one of those is
    # invisible downstream, which is why this is a raise and not a warning.
    missing = [k for k in ("n_components", "omega_0_sha", "R_bp_sha")
               if k not in meta]
    if missing:
        raise SystemExit(
            f"{pool_dir} was drawn before the mixture contract (no {missing}). "
            f"Its width_of_row means absolute omega, not a multiple of omega_0, "
            f"so --pool-width would select the wrong cloud. Redraw with "
            f"campaign/make_pool.py."
        )
    got = hashlib.sha256(np.asarray(parts["R_bp"]).tobytes()).hexdigest()[:16]
    if meta["R_bp_sha"] != got:
        raise SystemExit(
            f"{pool_dir} was drawn under a different R_bp_sha ({meta['R_bp_sha']} "
            f"against {got}). eq:crn's geometry moved since, so these patients "
            f"are not the ones the fit draws."
        )

    # omega_0 is checked BY DIRECTION, not by hash. A hash refuses both ways and
    # only one of them is a hazard. Widening puts the fit's cloud outside the pool
    # the emulator was trained over, which is the case this guard exists for.
    # Narrowing makes the cloud a subset of the pool: the emulator still
    # interpolates, and E_B measured on the wider cloud overstates its own error,
    # which inflates V rather than flattering it. Refusing that too meant a width
    # could never be tightened without redrawing a campaign, and the one width
    # here that is measured rather than assigned sat at its role default for
    # exactly that reason.
    now = np.asarray(parts["omega_0"], dtype=float)
    if "omega_0" in meta:
        was = np.asarray(meta["omega_0"], dtype=float)
        if was.shape != now.shape:
            raise SystemExit(
                f"{pool_dir} carries {was.size} omega_0 entries against this "
                f"run's {now.size}, so the parameter vector itself moved."
            )
        # 1e-9 absorbs the json round trip; anything real is orders above it.
        wider = np.flatnonzero(now > was * (1.0 + 1e-9))
        if wider.size:
            names = list(parts["param_names"])
            worst = wider[np.argmax((now / was)[wider])]
            shown = ", ".join(str(names[j]) for j in wider[:6])
            raise SystemExit(
                f"{pool_dir} was drawn with narrower widths than this run asks "
                f"for, on {wider.size} parameter(s): {shown}"
                f"{' ...' if wider.size > 6 else ''}. The worst is "
                f"{names[worst]} at "
                f"{now[worst]:.4g} against the pool's {was[worst]:.4g}. The "
                f"cloud would leave the region the emulator was trained over, so "
                f"redraw with campaign/make_pool.py. Narrowing a width needs no "
                f"redraw and is permitted."
            )
    else:
        # Pools drawn before omega_0 travelled as a vector can only be compared
        # as a block, so they keep the old contract rather than being trusted.
        got = hashlib.sha256(now.tobytes()).hexdigest()[:16]
        if meta["omega_0_sha"] != got:
            raise SystemExit(
                f"{pool_dir} predates omega_0 travelling as a vector, so its "
                f"widths can only be compared as a hash, and it was drawn under "
                f"a different one ({meta['omega_0_sha']} against {got}). Redraw "
                f"with campaign/make_pool.py, or add the pool's own omega_0 to "
                f"its pool_meta.json to have the change checked by direction."
            )

    # mu_0 is checked as a DISTANCE, not as a hash. It is a stage-1 posterior and
    # moves a little on every refit, so equality would fail on runs that are
    # perfectly fine and would be ignored within a week. What matters is whether a
    # coordinate has left the region the emulator was trained over.
    #
    # This is the check that was missing. On pool_2026-08c both hashes above
    # passed while k_PSC_to_iCAF sat 14 log units from the pool, 28 pool-sd, after
    # the CAF prior was refitted. The emulator was then read 226 training sd
    # off-support, returned species at 1e200, overflowed the derived sums in the
    # observables, and put NaN in the Jacobian. Every symptom was three steps from
    # its cause, and every existing guard passed.
    if "mu_0" in meta and "coverage_sd" in meta:
        mu_pool = np.asarray(meta["mu_0"], dtype=float)
        cover = np.asarray(meta["coverage_sd"], dtype=float)
        # plug_in, not a raw marginal median: it returns mu in the coordinate
        # apply_margins reads, which for a bounded parameter is the logit rather
        # than the log. make_pool records that same coordinate, so the two are
        # comparable by construction and a margin change cannot read as drift.
        mu_now = np.asarray(plug_in(parts)[0], dtype=float)
        gap = np.abs(mu_now - mu_pool) / np.maximum(cover, 1e-12)
        names_p = list(parts["param_names"])
        worst = int(np.argmax(gap))
        print(f"mu_0 against the pool   median {np.median(gap):.3f} pool-sd, "
              f"max {gap[worst]:.1f} ({names_p[worst]}), "
              f"{int((gap > 1).sum())} of {len(gap)} past 1")
        bad = np.flatnonzero(gap > mu_drift_max)
        if bad.size:
            lines = "\n  ".join(
                f"{names_p[i][:38]:<38} moved {mu_now[i] - mu_pool[i]:+8.3f} log, "
                f"{gap[i]:7.1f} pool-sd"
                for i in bad[np.argsort(-gap[bad])][:8])
            raise SystemExit(
                f"{bad.size} parameter(s) moved more than {mu_drift_max} "
                f"pool-sd since {pool_dir} was drawn:\n  {lines}\n\n"
                f"The emulator has no training rows there, and it does not "
                f"decline to answer: it extrapolates, and what it returns "
                f"overflows the arithmetic downstream rather than looking wrong. "
                f"Redraw the pool, or raise --mu-drift-max if you have a reason."
            )
    else:
        print(f"{pool_dir} predates the mu_0 record, so NOTHING checks that the "
              f"prior has not moved since it was drawn. Redraw to get the check.")
    width_of = np.asarray(meta["width_of_row"], dtype=float)

    # E_B measures the error on rows the net did NOT train on. The design block is
    # rows [0, n_design); the scoring block is the tail, drawn iid from the same
    # law. Without this the difference is a training residual and E_B is
    # optimistic -- at 32 components the design supplies 8192 of component 0's
    # rows against the scoring block's 512, so nearly all of it.
    n_design = meta.get("n_design")
    if n_design is None:
        raise SystemExit(
            f"{pool_dir} records no n_design, so E_B cannot be held out of the "
            f"emulator's training set."
        )

    frames, keep = {}, None
    for arm in parts["table"].arms():
        df = pd.read_parquet(pool_dir / f"train_{arm}.parquet").set_index("sample_index")
        cols = [c for c in df.columns if c.startswith("sp:")]
        ok = (df["status"].to_numpy() == 0) & np.isfinite(
            df[cols].to_numpy(dtype=float)).all(axis=1)
        good = set(df.index[ok])
        keep = good if keep is None else (keep & good)
        frames[arm] = df

    idx = np.array(sorted(i for i in keep
                          if width_of[i] == width and i >= n_design))
    if len(idx) < 200:
        raise SystemExit(
            f"only {len(idx)} held-out patients solved in every arm at width "
            f"x{width:g}; E_B would be noise. The scoring block is "
            f"{meta['n_total'] - n_design} rows before attrition, of which "
            f"1/{meta['n_components']} sit at this width.")

    # The parquet sorts its param columns; the prior uses the CSV's order, and
    # the emulator was reordered to match the prior, so the pool must be too.
    any_df = next(iter(frames.values()))
    p_cols = sorted(c for c in any_df.columns if c.startswith("param:"))
    at = {c[6:]: k for k, c in enumerate(p_cols)}
    perm = np.array([at[n] for n in parts["param_names"]])
    log_theta = jnp.asarray(
        np.log(any_df.loc[idx, p_cols].to_numpy(dtype=float))[:, perm])

    # The same checkpoints build_mechanism already loaded and permuted. Reloading
    # them from disk gave a second copy that could differ only by a bug.
    arms = parts["arms"]

    sim, emu = [], []
    for arm, t in parts["table"].scenarios:
        want = [f"sp:{s}@{t:g}" for s in parts["species"]]
        missing = [c for c in want if c not in frames[arm].columns]
        if missing:
            raise SystemExit(f"{arm} pool lacks {missing[:3]}; re-reduce it")
        sim.append(jnp.asarray(frames[arm].loc[idx, want].to_numpy(dtype=float)))
        y = arm_forward(arms[arm], log_theta)
        order = {n: i for i, n in enumerate(arms[arm]["target_names"])}
        emu.append(y[:, jnp.asarray([order[f"{s}@{t:g}"] for s in parts["species"]])])

    # The extra channel, each side from its own source: the emulator's head for
    # one, the pool's sp: column for the other. Sharing one of them here is what
    # made those rows' E a structural zero.
    extra = extra_sim = None
    if mech.extra_at:
        from qsp_inference.vpop.mechanism import build_extra_fn
        fn = build_extra_fn(arms, parts["table"].scenarios, mech.extra_at)
        extra, extra_sim = {}, {}
        for s, n in mech.extra_at:
            arm, t = parts["table"].scenarios[int(s)]
            col = f"sp:{n}@{t:g}"
            if col not in frames[arm].columns:
                raise SystemExit(
                    f"{arm} pool lacks {col}, so the precomposed readout {n} has "
                    f"no simulator side; re-reduce it")
            extra[(s, n)] = fn(log_theta, s, n)
            extra_sim[(s, n)] = jnp.asarray(
                frames[arm].loc[idx, col].to_numpy(dtype=float))

    log_R_0 = jnp.asarray(parts["log_R_0"]) if len(parts["aux_order"]) else None
    e_args = (log_R_0,) if extra is None else (log_R_0, extra)
    s_args = (log_R_0,) if extra_sim is None else (log_R_0, extra_sim)
    return (mech.h_fn(jnp.stack(emu), *e_args),
            mech.h_fn(jnp.stack(sim), *s_args),
            len(idx))


def _param_indices(parts, names, flag):
    """Parameter indices for ``flag``'s names, refusing one it cannot place."""
    if not names:
        return ()
    order = list(parts["param_names"])
    where = {n: j for j, n in enumerate(order)}
    missing = [n for n in names if n not in where]
    if missing:
        raise SystemExit(
            f"{flag} names {missing}, absent from the {len(order)} "
            f"parameters this fit carries"
        )
    return tuple(where[n] for n in names)


def build_prior(parts, mech, *, pinned: bool = False, pin_b=(0,), fix_omega=(),
                fix_mu=(), fix_s: bool = False, mu_basis=None):
    """eq:muprior through eq:auxprior for this corpus. Assembly, not specification.

    Every number here comes from the files or the constants the module docstring
    lists, and this function only reduces them: a marginal to its median and its
    sd, the copula to its Cholesky. That reduction is the one that makes ``mu``'s
    prior Gaussian, and it is why a fitted marginal's shape stops here.

    ``Sigma_1`` is the stage-1 composite covariance on the log scale, so
    ``L_sigma_1`` is the marginals' own log sds against the copula's correlation.
    Every width is assumed: the draft's nine measured ones are not yet declared,
    and claiming a width is measured when it is not would narrow ``omega``.
    """
    import jax.numpy as jnp

    from qsp_inference.vpop.fit import PopulationPrior
    from qsp_inference.vpop.predict import logit_median_coords

    marginals = parts["prior_pair"].prior._marginals
    mu_0 = np.array([m.ppf(0.5) for m in marginals])
    sd_1 = np.array([m.std() for m in marginals])
    # A logit-margin parameter's mu is the logit of its median, not the log, so
    # the marginal moves here. Doing it once, in the shared helper, is what keeps
    # the pool and the fit in one coordinate.
    mu_0, sd_1 = logit_median_coords(mu_0, sd_1, np.asarray(mech.logit))
    # The stage-1 copula's correlation, and the one place it belongs: eq:muprior
    # is epistemic, so "the same data constrained these jointly" is exactly the
    # right claim here. eq:crn takes its own R from the axis loadings instead.
    L_R = parts["L_R_prior"]

    if mu_basis is not None:
        # A basis is indexed by position, so a corpus edit that inserts or
        # reorders a parameter silently reassigns every direction. The names it
        # was built against travel beside it for exactly this check.
        want = list(parts["param_names"])
        B, got = mu_basis
        B = np.asarray(B, dtype=float)
        if list(got) != want:
            n_diff = sum(1 for a, b in zip(got, want) if a != b)
            raise SystemExit(
                f"the mu basis was built against a different parameter vector: "
                f"{len(got)} names against this run's {len(want)}, {n_diff} "
                f"differing in place. Rebuild it with "
                f"workflows/campaign/basis.py.")
        if B.shape[0] != len(want):
            raise SystemExit(
                f"the mu basis has {B.shape[0]} rows against this run's "
                f"{len(want)} parameters")
        mu_basis = B

    return PopulationPrior(
        mu_0=jnp.asarray(mu_0),
        L_sigma_1=jnp.asarray(sd_1[:, None] * np.asarray(L_R)),
        omega_0=jnp.asarray(parts["omega_0"]),
        tau_s=_K(parts)["TAU_S"], tau_u=_K(parts)["TAU_U"],
        sigma_a=_K(parts)["SIGMA_A"], sigma_b=_K(parts)["SIGMA_B"],
        tau_beta=_K(parts)["TAU_BETA"],
        mu_basis=mu_basis,
        dim_a=int(mech.Z_a.shape[1]),
        dim_b=int(mech.Z_b.shape[1]),
        n_beta=_K(parts)["N_BETA"],
        log_R_0=jnp.asarray(parts["log_R_0"]),
        sigma_R=jnp.asarray(parts["sigma_R"]),
        # total_to_free reads total = free + intracellular + bound, so the ratio
        # is at least 1 and log R at least 0. auxiliary_config says so in prose;
        # this is where it binds. Unbounded, the prior put 2.75% of its mass on a
        # free pool larger than the total tissue containing it, and chains went
        # there.
        log_R_low=(jnp.zeros_like(jnp.asarray(parts["log_R_0"]))
                   if len(parts["log_R_0"]) else None),
        pin_discrepancy=pinned, pin_aux=pinned,
        # Names, not indices, at the boundary: the parameter order is the CSV's
        # and a hard-coded index would silently point at a different parameter
        # the first time a row is added.
        fix_omega=tuple(sorted(_param_indices(parts, fix_omega, "--fix-omega"))),
        fix_mu=tuple(sorted(_param_indices(parts, fix_mu, "--fix-mu"))),
        fix_s=fix_s,
        # b_1 and s load identically on every width row, so only their sum is
        # identified and the two prior widths, not the data, decide the split.
        # Pinning the intercept asserts no GLOBAL assay
        # stretch, sending the measured width excess to s, which ships. The other
        # Z columns stay free, so per-assay stretch is still absorbed. Empty under
        # --pin, where the whole of b is already zero.
        pin_b_columns=() if pinned else pin_b,
    ), sd_1


def main() -> None:
    # The summary line only. The docstring's provenance sections are for a reader
    # of the file, and argparse would reflow them into unreadable help text.
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--root", type=Path, default=Path.cwd())
    ap.add_argument("--emulator-dir", type=Path, required=True,
                    help="directory of emulator_<arm>.pt, trained on THIS root's "
                         "parameter set. Required: the date-stamped directories "
                         "sit side by side and the param_names guard cannot tell "
                         "two of them apart, so a default silently picks one.")
    ap.add_argument("--stage",
                    choices=("mechanism", "problem", "identify", "map", "nuts"),
                    default="mechanism")
    # Which model, orthogonal to how far to run it. As a stage this could only
    # ever reach the MAP, and a point estimate cannot answer what the pinned arm
    # is for: whether mu had to move further than its prior allows once the
    # discrepancy has nowhere to hide is a statement about spread.
    ap.add_argument("--mu-basis", type=Path, default=None,
                    help="an .npz from workflows/campaign/basis.py. eq:muprior "
                         "then moves the centre only inside that span, which is "
                         "the reduction a corpus constraining DIRECTIONS asks "
                         "for: pdac's sensitivity matrix puts 90%% of its "
                         "variance in 12 of 271 directions, and selecting "
                         "coordinates cannot express a combination. Unlike "
                         "--fix-mu it keeps Sigma_1's correlation, so it is not "
                         "refused on a correlated parameter. Outside the span "
                         "the centre sits at mu_0, which is a modelling claim "
                         "and belongs in the write-up.")
    ap.add_argument("--pin", action="store_true",
                    help="eq:disc off: a = b = 0 and log R fixed, mu and s free. "
                         "The falsifiable baseline. Real assay bias then lands "
                         "on mu, so this diagnoses and does not ship.")
    ap.add_argument("--free-b-intercept", action="store_true",
                    help="leave b_1 free. Default pins it: b_1 and s load "
                         "identically on every width row, so only their sum is "
                         "identified and the prior widths, not the data, decide "
                         "the split. Pinning asserts no global assay stretch and "
                         "sends the whole excess to s, which ships.")
    ap.add_argument("--pin-b-column", type=int, nargs="*", default=None,
                    metavar="J",
                    help="additional columns of Z to hold b at zero, by index. "
                         "Diagnostic: eq:disc's kappa rescales the model's own "
                         "cloud about its pivot, so a negative b narrows the "
                         "predicted population instead of omega doing it. "
                         "Pinning the assay columns that carry the corpus asks "
                         "whether the width comes back as omega when the "
                         "measurement model cannot absorb it. Column 0 is "
                         "pinned anyway unless --free-b-intercept.")
    ap.add_argument("--map-steps", type=int, default=800)
    ap.add_argument("--map-lr", type=float, default=5e-2)
    ap.add_argument("--map-lr-final", type=float, default=None,
                    help="cosine-decay the MAP step to this. At a fixed step "
                         "the tail is an orbit of radius lr, so the point it "
                         "reports is not one the gradient vanishes at")
    ap.add_argument("--warmup", type=int, default=500,
                    help="NUTS warmup draws")
    ap.add_argument("--samples", type=int, default=500,
                    help="NUTS post-warmup draws per chain")
    ap.add_argument("--chains", type=int, default=2)
    ap.add_argument("--max-tree-depth", type=int, default=8,
                    help="every leapfrog step is a full emulator forward over "
                         "the cloud, so trajectory length is the dominant cost")
    ap.add_argument("--seed", type=int, default=0, help="NUTS seed")
    ap.add_argument("--eligibility", action="store_true",
                    help="eq:elig: weight each cloud member by P(ok) from the "
                         "status head, so the rows are expectations over the "
                         "population the design actually conditioned on. Costs "
                         "effective cloud size -- ESS/N is about 0.42 on "
                         "2026-08d -- so raise --n-cloud with it")
    ap.add_argument("--gate", type=Path, default=None,
                    help="a saved diameter-space gate to supply eq:elig's "
                         "weight in place of the status head. Needs "
                         "--eligibility. The status head carries the 120/7300 "
                         "day cutoff as a step in its weights; the gate reads "
                         "the same rule off the diameter axis, where the two "
                         "endpoints are smooth and the comparison is exact")
    ap.add_argument("--fix-omega", default=None,
                    help="comma-separated parameters whose width is held at "
                         "omega_0, outside s and outside u. For a parameter "
                         "that is not a population width at all: "
                         "initial_tumour_diameter is the stopping rule "
                         "evolve_to_diagnosis integrates each patient to, so it "
                         "sets WHEN a patient is observed and modulates its own "
                         "censoring through the gate")
    ap.add_argument("--drop-target", nargs="*", default=(),
                    help="glob over target_id; every row of a matching target "
                         "is left out of the fit. The build caches per drop "
                         "set, so arms do not collide.")
    ap.add_argument("--fix-s", action="store_true",
                    help="hold eq:omegaassumed's global width level at omega_0 "
                         "and let u carry the pattern alone. Linearised at the "
                         "prior with u and b free, the widths want s = -0.003 "
                         "at a one-prior-sd step while u reaches 1.04 and b "
                         "0.95, and s reduces the width residual by 1%%")
    ap.add_argument("--fix-mu", default=None,
                    help="comma-separated parameters whose centre is held at "
                         "mu_0, outside mu_raw. The companion to --fix-omega "
                         "and for the same parameter: a gate is a statement "
                         "about when a cohort was observed, so its distribution "
                         "is an input to the virtual population rather than "
                         "something the corpus infers. Left free it is the "
                         "cheapest absorber there is, moving every readout at "
                         "once with no observable anchoring it")
    ap.add_argument("--progress", choices=("auto", "on", "off"), default="auto",
                    help="NUTS progress bar. auto shows it on a terminal and "
                         "hides it in a file. One chain per array task makes the "
                         "per-chain reporting a single line, so a job that wants "
                         "to watch warmup advance sets on")
    ap.add_argument("--mass", choices=("laplace", "dense", "diag"),
                    default="laplace",
                    help="NUTS's metric. laplace computes G = prior precision + "
                         "J'V^-1 J at the plug-in; the other two ask warmup to "
                         "learn it from the draws")
    ap.add_argument("--mass-at", choices=("prior", "map"), default="prior",
                    help="where the Laplace metric is linearised. prior is the "
                         "default because it is measurably better here, not "
                         "because it is cheaper: see the comment at the metric")
    ap.add_argument("--adapt-mass", choices=("auto", "on", "off"), default="auto",
                    help="whether warmup may re-estimate the Laplace metric. "
                         "auto asks should_fix_mass, which compares numpyro's "
                         "own estimation window against the dimension")
    ap.add_argument("--init", choices=("median", "sample", "uniform"),
                    default="median",
                    help="where the chains start. numpyro's own default is "
                         "uniform, which is wrong for this model: see the "
                         "comment at the nuts stage")
    ap.add_argument("--out", type=Path, default=None,
                    help="write the posterior draws here as .npz")
    ap.add_argument("--mu-drift-max", type=float, default=MU_DRIFT_MAX,
                    help="refuse a pool whose mu_0 differs from the current "
                         "prior by more than this many pool-sd on any "
                         "parameter. The emulator extrapolates rather than "
                         "declining, so this is a raise and not a warning")
    ap.add_argument("--n-cloud", type=int, default=N_CLOUD)
    ap.add_argument("--n-boot", type=int, default=N_BOOT)
    ap.add_argument("--n-diff", type=int, default=N_DIFF)
    ap.add_argument("--pool-dir", type=Path, default=None,
                    help="the pool eq:Vsplit's E_B is measured on. Required "
                         "unless --no-E; no default, for the same reason as "
                         "--emulator-dir.")
    ap.add_argument("--pool-width", type=float, default=1.0,
                    help="which mixture component supplies E_B, as a multiplier "
                         "on omega_0. 1.0 is the component drawn at phi_0.")
    ap.add_argument("--pool-meta", type=Path, default=None,
                    help="pool_meta.json for the E_B pool; defaults to the one "
                         "beside the parquets, which is often not where it is")
    ap.add_argument("--no-E", action="store_true",
                    help="V = V^boot alone. Every error bar is then too small.")
    ap.add_argument("--zb", choices=("same", "denominator"), default="same",
                    help="eq:disc's spread design. Default reuses the offset's "
                         "crossed kind-by-assay one. 'denominator' indexes it "
                         "by what the row's denominator counts instead, which "
                         "is the more mechanistic story about what biases a "
                         "dispersion and measured worse.")
    ap.add_argument("--tau-eta", type=float, default=TAU_ETA,
                    help="eq:studyeff's scale, a shared level offset per study, "
                         "marginalised into V so it adds no sampled site. 0 is "
                         "off, and off is the V that shipped before it existed: "
                         "one study's 59 of 138 rows then count as 59 rather "
                         "than as the block they are. Asserted, not fitted.")
    args = ap.parse_args()
    fix_omega = tuple(n.strip() for n in (args.fix_omega or "").split(",")
                      if n.strip())
    fix_mu = tuple(n.strip() for n in (args.fix_mu or "").split(",")
                   if n.strip())
    # Column 0 unless it is explicitly freed, plus whatever --pin-b-column names.
    pin_b = tuple(sorted(set((() if args.free_b_intercept else (0,))
                             + tuple(args.pin_b_column or ()))))

    # eq:muprior on the subspace the corpus measures in. Checked against this
    # run's own parameter vector rather than trusted: a basis built before a
    # corpus edit has the right shape and the wrong meaning, and nothing
    # downstream would notice.
    mu_basis = None
    if args.mu_basis:
        d = np.load(args.mu_basis, allow_pickle=True)
        B = np.asarray(d["B"], dtype=float)
        mu_basis = (B, [str(n) for n in np.asarray(d["param_names"])])
        print(f"mu basis       {args.mu_basis}  {B.shape}, built at "
              f"{str(d['at'])}, "
              f"{float(d['cumulative_variance'][int(d['k']) - 1]):.4f} of the "
              f"sensitivity variance")

    # Before any array is made. The Beta kernel differences a CDF across cloud
    # members, so each mass is order 1/N and float32 loses it.
    import jax

    jax.config.update("jax_enable_x64", True)

    # XLA keeps compiled kernels in the process and nowhere else by default, so
    # every run of this script recompiles from cold: the emulator forward, the
    # row functionals, and NUTS's whole scanned trajectory. Point it at a
    # directory and the next run reuses them. The key covers the computation and
    # the backend, so a shape change (N_CLOUD, the row count, dim_z, --pin,
    # which columns of b are free) misses and recompiles, which is correct.
    # Rubric values are not shapes: TAU_U 0.085 -> 0.30 hits the same entry.
    #
    # Under the root rather than an absolute path, so the cache travels with the
    # project and no machine's layout is committed here. QSP_JAX_CACHE overrides
    # it, and setting it empty turns caching off.
    cache_dir = os.environ.get("QSP_JAX_CACHE", str(args.root / ".jax_cache"))
    if cache_dir:
        jax.config.update("jax_compilation_cache_dir", cache_dir)
        # Default is 1s. Everything worth keeping here is well above that, and a
        # floor stops the directory filling with trivial kernels.
        jax.config.update("jax_persistent_cache_min_compile_time_secs", 1.0)

    emulator_dir = args.emulator_dir
    print_inputs(args.root, resolve_inputs(args.root),
                 emulator_dir=emulator_dir, pool_dir=args.pool_dir)
    print_config(load_config(args.root))
    mech, parts = build_mechanism(args.root, emulator_dir,
                                  n_cloud=args.n_cloud,
                                  eligibility=args.eligibility,
                                  gate=args.gate, zb=args.zb)

    print(f"targets        {len(parts['targets'])}")
    print(f"readouts       {mech.n_readouts}")
    if parts["dropped"]:
        print(f"  DROPPED      {parts['dropped']} (trajectory functional, not fit)")
    print(f"parameters     {len(parts['param_names'])}")
    print(f"species        {mech.n_species}")
    print(f"scenarios      {mech.n_scenarios}  {list(parts['table'].scenarios)}")
    print(f"arms           {len(parts['table'].arms())}")
    # Z_a and Z_b print where they are built, in build_mechanism
    print(f"cloud          {tuple(mech.z.shape)}")
    print(f"auxiliary      {list(parts['aux_order'])}")
    print(f"precomposed    {list(mech.extra_at)}")

    # Named before anything is fitted. omega is what a virtual population is for,
    # and a width nobody settled is not visible in the number the fit uses.
    from omega_prior import elicitation_report

    for line in elicitation_report(list(parts["param_names"]),
                                   parts["omega_prov"],
                                   parts["inputs"].omega_votes):
        print(line)
    n_ax = int((np.abs(np.asarray(parts["R_bp"]) - np.eye(len(parts["param_names"])))
                > 1e-12).any(axis=1).sum())
    print(f"omega corr      {len(parts['bp_axes'])} axes, {n_ax} parameters load "
          f"on one, {len(parts['param_names']) - n_ax} independent by default")

    # A forward evaluation at the prior centre, which is the cheapest thing that
    # exercises g_fn, h_fn and the scenario indexing together.
    import jax.numpy as jnp

    from qsp_inference.vpop.predict import readout_cloud

    mu_0, omega, log_R = plug_in(parts)
    x = readout_cloud(mu_0, omega, jnp.zeros(0), mech, log_R=log_R)
    finite = np.isfinite(np.asarray(x))
    print(f"\nreadout cloud  {tuple(x.shape)}  finite {finite.mean():.1%}")
    bad = [parts["readouts"][j] for j in np.flatnonzero(~finite.all(axis=0))]
    if bad:
        print(f"  non-finite readouts ({len(bad)}): {bad[:8]}")

    # omega_priors.csv lists only the deviations, so a default is silent there and
    # a wrong one is invisible. Print the resolved table's non-default half and the
    # count that fell through, which is the number an audit has to accept on faith.
    prov = parts["omega_prov"]
    named = [e for e in prov if e.level != "global_default"]
    print(f"\nomega_0 (eq:crn), from the role table: {len(prov) - len(named)} of "
          f"{len(prov)} at the global default")
    for e in sorted(named, key=lambda e: -e.omega):
        print(f"  {e.name[:44]:<44} {e.omega:>5.2f}  {e.role} ({e.level})")

    if args.stage == "mechanism":
        return

    pool_dir = None if args.no_E else args.pool_dir
    if pool_dir is None and not args.no_E:
        raise SystemExit(
            "--pool-dir is required from --stage problem on: without it "
            "eq:Vsplit's E_B cannot be built and every error bar is too small. "
            "Pass the reduced parquets the emulator was trained on, or --no-E to "
            "proceed with V^boot alone and know that you have."
        )
    if pool_dir is not None and not pool_dir.exists():
        raise SystemExit(f"{pool_dir} does not exist")
    problem, cov, observed, specs, E_means, addends = build_problem(
        args.root, mech, parts, n_boot=args.n_boot, pool_dir=pool_dir,
        pool_width=args.pool_width, pool_meta=args.pool_meta,
        n_diff=args.n_diff, mu_drift_max=args.mu_drift_max,
        tau_eta=args.tau_eta, drop_targets=tuple(args.drop_target))

    # eq:muprior's variance along the directions a basis does not sample. Held
    # at mu_0 they would contribute nothing and the intervals would be those of
    # a model that knows them exactly; added to V they say instead that they
    # were never measured. Re-assembled from the cached addends, so the k sweep
    # pays one build rather than one per k.
    if mu_basis is not None:
        from qsp_inference.vpop.blocks import assemble_V, truncation_V
        d = np.load(args.mu_basis, allow_pickle=True)
        A = np.asarray(d["A"], dtype=float)
        # The basis was built on the whole corpus, so a drop set has to take the
        # same rows out of its Jacobian or the term is assembled against blocks
        # it does not describe.
        if args.drop_target:
            keep = kept_rows(args.root, parts, tuple(args.drop_target))
            print(f"  A: {int((~keep).sum())} of {A.shape[0]} Jacobian rows "
                  f"dropped with their targets")
            A = A[keep]
        # Held coordinates are asserted at mu_0, not dropped for economy, so
        # their prior variance is NOT carried into V. See truncation_V.
        held_names = [str(x) for x in np.asarray(d["held"])]
        names = list(parts["param_names"])
        held_ix = [names.index(h) for h in held_names]
        if held_names:
            print(f"  asserted at mu_0, excluded from the term: "
                  f"{', '.join(held_names)}")
        sizes = [len(t) for t in observed]
        before = np.concatenate([np.sqrt(np.diag(V)) for V in cov.V])
        cov = assemble_V(problem.plans, addends["v_boot"], addends["E"],
                         eta=addends["eta"],
                         trunc=truncation_V(A, mu_basis[0], sizes, held_ix))
        after = np.concatenate([np.sqrt(np.diag(V)) for V in cov.V])
        r = after / before
        print(f"\nV + truncation (the {mu_basis[0].shape[0] - mu_basis[0].shape[1]} "
              f"directions the basis drops): row sd x{np.median(r):.3f} median, "
              f"x{r.max():.3f} max, over x1.5 on {int((r > 1.5).sum())} of "
              f"{len(r)} rows")
    scale = sum(s.is_scale for s in specs)
    assumed = sum(not s.convention_recorded for s in specs if s.stat == "quantile")
    print(f"\nrows           {len(specs)}  ({scale} scale, {len(specs) - scale} location)")
    print(f"  order-statistic rows on an assumed convention: {assumed}")
    # eq:obs is a Gaussian on the row, so the scale is what the row asserts about
    # where the quantity can be. It is set from the target's quantity_kind and
    # nothing else, so print the tally rather than leave it to be read off code.
    by_scale = collections.Counter(s.scale for s in specs)
    print("  scale (eq:obs's coordinate), from each target's quantity_kind:")
    for name, k in sorted(by_scale.items(), key=lambda kv: -kv[1]):
        exact = sum(1 for s in specs if s.scale == name and s.commutes)
        print(f"    {name:<6} {k:3d} rows, {exact} exact under the expectation, "
              f"{k - exact} on the frozen design")
    print(f"cohorts        {len(problem.specs_by_cohort)} of "
          f"{len({s.cohort_id for s in specs})} reporting")
    print(f"blocks         {len(problem.plans)}")
    for plan, V in zip(problem.plans, cov.V):
        joint = sum(g.is_joint for g in plan.groups)
        print(f"  {V.shape[0]:3d}x{V.shape[0]:<3d} {'joint ' if joint else '      '}"
              f"{'+'.join(plan.cohort_ids)}")
    if cov.unhonoured:
        print(f"  UNHONOURED   {list(cov.unhonoured)} (shared patients, uncounted; "
              f"those off-diagonals are zero and V understates them)")
    print(f"designs        {len(problem.designs)} moment rows on a frozen design")

    if E_means is None:
        print("\nV = V^boot only; eq:Vsplit's E_B is NOT included, so every error "
              "bar below is too small")
    else:
        print("\nV = V^boot + E_B  (eq:Vsplit)")
    for i, (plan, V, T) in enumerate(zip(problem.plans, cov.V, observed)):
        sd = np.sqrt(np.diag(V))
        extra = ("" if E_means is None
                 else f"  |dbar| med {np.median(np.abs(E_means[i])):9.3g}")
        print(f"  {'+'.join(plan.cohort_ids)[:40]:40s} "
              f"sd med {np.median(sd):9.3g}  T-hat med {np.median(np.abs(T)):9.3g}"
              f"{extra}")

    if args.stage == "problem":
        return

    import time

    if args.stage == "identify":
        # What the rows determine, before a fit and without one. Every number
        # here comes off the same whitened Jacobian at the plug-in, so the whole
        # stage costs one forward-mode pass.
        from qsp_inference.vpop.reports import (
            conditioning_report, dbar_absorption, pivot_offsets,
            projection_report, row_jacobians, width_gate, z_cost)

        # Honours --pin: the conditioning of the pinned model is a different
        # question from the conditioning of the full one, and reporting the full
        # one beside a pinned fit would describe a model nobody ran.
        prior_id, _ = build_prior(parts, mech, pinned=args.pin,
                                  pin_b=pin_b,
                                  fix_omega=fix_omega, fix_mu=fix_mu,
                                  fix_s=args.fix_s, mu_basis=mu_basis)
        z_cols = list(parts["z_design"].columns)
        t0 = time.time()
        lines, site_names, blocks = conditioning_report(
            prior_id, problem, cov.chol)
        print("\n" + "\n".join(lines))
        print("\n" + "\n".join(z_cost(site_names, blocks, z_cols)))
        J = row_jacobians(prior_id, problem, cov.chol)
        species = [parts["species"][int(i)] for i in np.asarray(mech.beta_species)]
        print("\n" + "\n".join(projection_report(J, beta_names=species)))
        print("\n" + "\n".join(pivot_offsets(prior_id, problem, cov.chol)))
        print("\n" + "\n".join(width_gate(observed, prior_id, problem, cov.V)))
        if E_means is not None:
            _, lines = dbar_absorption(E_means, cov.chol, problem)
            print("\n" + "\n".join(lines))
        print(f"\n({time.time() - t0:.0f}s)")
        return

    from qsp_inference.vpop.fit import population_model, site_spec
    from qsp_inference.vpop.reports import map_estimate

    prior, sd_1 = build_prior(parts, mech, pinned=args.pin,
                              fix_omega=fix_omega, fix_mu=fix_mu,
                              pin_b=pin_b,
                              fix_s=args.fix_s, mu_basis=mu_basis)
    if args.pin:
        print("\nPINNED baseline: a = b = 0, log R fixed. Free: mu, s and u.")
        print("  eq:disc is off, so a mismatch has nowhere to hide. Real assay")
        print("  bias therefore lands on mu: this diagnoses, it does not ship.")
    print(f"\nMAP: {args.map_steps} Adam steps at lr {args.map_lr}, "
          f"from the prior mode")
    t0 = time.time()
    hat, neg_lp = map_estimate(population_model,
                               (prior, problem, cov.chol, observed),
                               steps=args.map_steps, lr=args.map_lr)
    print(f"  {time.time() - t0:.0f}s, -log p = {neg_lp:.1f}")

    # How far mu had to move, per parameter, in units of its own prior sd. This
    # is the mis-centring question in the metric that decides it: a shift the
    # prior already allows is not mis-centring, and one it does not is.
    shift = (np.asarray(hat["mu"]) - np.asarray(prior.mu_0)) / sd_1
    names = list(parts["param_names"])
    # A held centre sits at mu_0 by construction, so its shift is an exact zero
    # that says nothing. Leaving it in would pull the median and inflate the
    # denominator of the counts, the same way a held width's zero would in u.
    shift_names = names
    if prior.fix_mu:
        free_mu = np.asarray(prior.free_mu)
        shift = shift[free_mu]
        shift_names = [names[j] for j in free_mu]
    print(f"\n  mu shift, in prior sd:  median {np.median(np.abs(shift)):.2f}  "
          f"p90 {np.percentile(np.abs(shift), 90):.2f}  max {np.abs(shift).max():.2f}")
    print(f"  past 1 sd {int((np.abs(shift) > 1).sum())}, past 2 sd "
          f"{int((np.abs(shift) > 2).sum())}, of {len(shift)}")
    print("  largest movers:")
    for j in np.argsort(-np.abs(shift))[:10]:
        print(f"    {shift_names[j][:44]:<44} {shift[j]:+6.2f} sd")
    if prior.fix_mu:
        held = ", ".join(names[j] for j in prior.fix_mu)
        print(f"  centre held at mu_0, outside mu_raw: {held}")

    # What the discrepancy took. gamma competing with mu is the failure mode:
    # a soaks up a mechanism error and the answer looks fine.
    a, b = np.asarray(hat["a"]), np.asarray(hat["b"])
    cols = list(parts["z_design"].columns)
    if args.pin:
        print("\n  a = b = 0, pinned. Whatever the corpus disagrees with the "
              "model about is in the mu shift above and in omega below.")
    else:
        print(f"\n  a (gamma = Z a, log units), prior sd {prior.sigma_a}:")
        for j in np.argsort(-np.abs(a))[:5]:
            print(f"    {cols[j][:44]:<44} {a[j]:+6.2f}  = {np.exp(a[j]):5.2f}x")
        print(f"  b (log kappa = Z b), prior sd {prior.sigma_b}:")
        for j in np.argsort(-np.abs(b))[:3]:
            print(f"    {cols[j][:44]:<44} {b[j]:+6.2f}")
    om = np.asarray(hat["omega"])
    om0 = np.asarray(parts["omega_0"])
    print(f"\n  omega: median {np.median(om):.3f} against omega_0 median "
          f"{np.median(om0):.3f}  (x{np.median(om / om0):.2f} per parameter)")

    # How much of omega is the level and how much is the pattern. s is one number
    # the scale rows can speak to; u is one per parameter and mostly cannot be
    # identified, so a u that has not left zero is the expected reading and not a
    # failure. The honest statistic is the pooling factor, posterior sd of u_j
    # over tau_u, which needs samples: at the mode the displacement below is what
    # there is. Either way a width claim needs the parameter to appear here.
    # A held width has no u to report, so scatter the free ones back and centre
    # over those alone, exactly as build_omega does. Printing a full-length u
    # with zeros in it would put those zeros in the median and the count.
    if prior.fix_omega:
        free = np.asarray(prior.free_omega)
        u = np.asarray(hat["u_free"])
        u = u - u.mean()
        u_names = [names[j] for j in free]
    else:
        u = np.asarray(hat["u_raw"])
        u = u - u.mean()                   # as build_omega centres it
        u_names = list(names)
    # _K(parts) and not the module globals: a root may override either in
    # vpop_config.yaml, and the prior above was built from the overridden value.
    # Dividing by the module's number instead prints a pooling statistic against
    # a tau the fit never used.
    tau_s, tau_u = _K(parts)["TAU_S"], _K(parts)["TAU_U"]
    if "s" in hat:
        print(f"  s {float(hat['s']):+.3f} (prior sd {tau_s}), so the level moved "
              f"x{np.exp(float(hat['s'])):.2f}")
    else:
        print(f"  s held at 0 (--fix-s), so omega_0's level stands and u carries "
              f"the pattern alone")
    print(f"  u at the mode, in units of tau_u = {tau_u}: median "
          f"{np.median(np.abs(u)) / tau_u:.2f}, max {np.abs(u).max() / tau_u:.2f}, "
          f"past 1 {int((np.abs(u) > tau_u).sum())} of {len(u)}")
    for k in np.argsort(-np.abs(u))[:5]:
        print(f"    {u_names[k][:44]:<44} {u[k]:+6.3f}  "
              f"= x{np.exp(u[k]):4.2f} on its width")
    if prior.fix_omega:
        held = ", ".join(names[j] for j in prior.fix_omega)
        print(f"  width held at omega_0, outside s and u: {held}")

    if args.stage != "nuts":
        return

    # The mode answers none of the questions the fit is for. Which directions the
    # corpus determines, whether s and b_1 have split the width evidence or only
    # traded it, and whether a width claim is a posterior or a prior draw are all
    # statements about spread, and a point estimate has none.
    import numpyro
    from numpyro.infer import MCMC, NUTS

    # NOT numpyro's default init. init_to_uniform puts every unconstrained
    # coordinate in [-2, 2], which for this model is nowhere: at tau_u = 0.30,
    # 2.0 is 6.7 prior sd out on every one of 271 u_j at once, and it was 23 sd
    # when tau_u was 0.085. Widening tau_u softens this and does not remove it,
    # because the objection is to the joint point and not to any one coordinate.
    # Measured on the toy corpus at the old width,
    # the potential at such a point reaches 5e76 against 20 to 99 at the prior
    # median, and a chain started there adapts its step size to 4e-24 and never
    # moves -- with no divergence, because it never leaves either. The failure
    # reads as a corpus that cannot be sampled rather than as a bad init.
    from numpyro.infer.initialization import (
        init_to_median, init_to_sample, init_to_uniform)

    strategy = {"median": init_to_median, "sample": init_to_sample,
                "uniform": init_to_uniform}[args.init]
    numpyro.set_host_device_count(args.chains)
    print(f"\nNUTS: {args.chains} chains, {args.warmup} warmup + {args.samples} "
          f"draws, max tree depth {args.max_tree_depth}, init {args.init}")
    if args.init == "median":
        print("  chains start near the prior median, so they are barely "
              "dispersed and R-hat is the weaker half of the diagnosis; read "
              "the divergence count and n_eff first")
    # The metric. Adapting one is estimating a dim x dim covariance from the
    # warmup draws, and this posterior has a handful of very sharply determined
    # directions against a majority that return the prior; a metric learned from
    # a few hundred draws in that geometry is close to arbitrary, and NUTS then
    # spends its whole trajectory budget on it. The Laplace metric is the same
    # matrix computed instead, at the plug-in, from one forward-mode Jacobian.
    kw = {}
    if args.mass == "laplace":
        from qsp_inference.vpop.reports import (
            adaptation_window, laplace_inverse_mass, should_fix_mass)

        # Where to linearise. The plug-in is free but it is not where the chain
        # goes, and the two Gauss-Newtons differ by orders of magnitude in
        # conditioning, which NUTS pays for in trajectory length on every draw.
        at = None
        if args.mass_at == "map":
            from qsp_inference.vpop.reports import map_estimate

            t_map = time.time()
            at, f_map = map_estimate(population_model,
                                     (prior, problem, cov.chol, observed),
                                     steps=args.map_steps, lr=args.map_lr,
                                     lr_final=args.map_lr_final)
            # The gradient norm, because "MAP" is a claim about where the
            # gradient vanished and a fixed step count does not establish it.
            # A metric linearised at a point still descending is a metric for
            # somewhere the chain is not going.
            import jax
            import jax.numpy as jnp

            from qsp_inference.vpop.reports import potential_fn, unconstrain
            _g = jax.grad(potential_fn(population_model,
                                       (prior, problem, cov.chol, observed)))(
                unconstrain(population_model,
                            (prior, problem, cov.chol, observed), at))
            _gn = float(jnp.sqrt(sum(jnp.sum(jnp.asarray(v) ** 2)
                                     for v in _g.values())))
            print(f"  metric point: MAP in {time.time()-t_map:.0f}s, "
                  f"-log p = {f_map:.1f}, |grad| = {_gn:.3g}")

        t0 = time.time()
        inv_mass = laplace_inverse_mass(prior, problem, cov.chol, at=at)
        sites = next(iter(inv_mass))
        dim = int(next(iter(inv_mass.values())).shape[0])
        # Freezing it is not the safe default: numpyro's adaptation re-estimates
        # from scratch and throws the computed metric away, which is right when
        # the schedule can support the estimate and wrong when it cannot.
        fixed = {"auto": should_fix_mass(dim, args.warmup),
                 "on": False, "off": True}[args.adapt_mass]
        kw = dict(dense_mass=True, inverse_mass_matrix=inv_mass,
                  adapt_mass_matrix=not fixed)
        window = adaptation_window(args.warmup)
        print(f"  metric: Laplace at the {args.mass_at} over {dim} coordinates "
              f"in {time.time()-t0:.0f}s, sites {list(sites)}")
        print(f"  adaptation {'OFF, the computed metric stands' if fixed else 'ON'}"
              f" ({args.adapt_mass}): numpyro's largest estimation window is "
              f"{window} draws of the {args.warmup} warmup, against {dim} "
              f"coordinates")
    elif args.mass == "dense":
        kw = dict(dense_mass=True)
    kernel = NUTS(population_model, max_tree_depth=args.max_tree_depth,
                  init_strategy=strategy, **kw)
    # One chain at a time, in this loop rather than inside one MCMC, so the log
    # says something between "NUTS:" and the summary. The progress bar is off
    # whenever stdout is a file -- it rewrites its line thousands of times, which
    # a terminal collapses and a log does not -- and a cluster job then emitted
    # NOTHING for hours, with no way to tell a slow run from a wedged one. At
    # four chains this reports at 25% granularity, with the divergences that
    # chain found, which is the number that decides whether to wait or to kill it.
    import sys

    from numpyro.diagnostics import print_summary as print_diagnostics

    # ...except under vpop_fit_array.sbatch, where each task runs ONE chain, the
    # loop below has a single iteration and the 25% granularity is zero lines. So
    # the bar can be forced on: in a file tqdm writes each update on its own line
    # rather than rewriting one, which is a few hundred lines per chain and worth
    # it to see warmup advance.
    bar = sys.stdout.isatty() if args.progress == "auto" else args.progress == "on"
    t0 = time.time()
    per_chain = []
    for c in range(args.chains):
        mcmc = MCMC(kernel, num_warmup=args.warmup, num_samples=args.samples,
                    num_chains=1, progress_bar=bar)
        mcmc.run(jax.random.PRNGKey(args.seed + c), prior, problem, cov.chol,
                 observed, extra_fields=("diverging", "num_steps"))
        per_chain.append({k: np.asarray(v)
                          for k, v in mcmc.get_samples().items()})
        extra = mcmc.get_extra_fields()
        n_div = int(np.asarray(extra["diverging"]).sum())
        # Leapfrog steps per draw. This is what the run costs, and a value at
        # the 2^depth - 1 cap means trajectories are ending on the depth limit
        # rather than on a U-turn, which is a metric problem and not a budget one.
        steps = np.asarray(extra["num_steps"])
        cap = 2 ** args.max_tree_depth - 1
        print(f"  chain {c + 1}/{args.chains}: {time.time() - t0:.0f}s "
              f"cumulative, {n_div} divergences, {steps.mean():.0f} leapfrog "
              f"steps/draw ({(steps >= cap).mean():.0%} at the depth cap)")

    # (chains, draws, ...) for the diagnostics, which is what R-hat needs, and
    # flattened for everything else.
    by_chain = {k: np.stack([ch[k] for ch in per_chain]) for k in per_chain[0]}
    latent = [nm for nm, _, _ in site_spec(prior) if nm in by_chain]
    print(f"  {time.time() - t0:.0f}s total")

    # The draws, and everything needed to read them without this file: the labels,
    # and every prior width a component is scored against. A posterior sd means
    # nothing on its own -- what says whether a direction was determined is its
    # ratio to the prior sd -- so the prior travels with the draws.
    draws = {k: v.reshape(-1, *v.shape[2:]) for k, v in by_chain.items()}

    # mu holds the basis's complement at zero, which is the centre the likelihood
    # conditioned on and the wrong thing to quote: along the directions the basis
    # drops it reports a zero-width interval for something nobody measured.
    # mu_pop restores the complement from its untouched prior, so a reader who
    # wants the population's centre takes that and a reader who wants the fitted
    # coefficients takes mu. Both ship, named apart, rather than one silently
    # standing for the other.
    extra_draws = {}
    if mu_basis is not None and "mu_c" in draws:
        from qsp_inference.vpop.fit import centres_with_complement
        extra_draws["mu_pop"] = centres_with_complement(
            draws["mu_c"], prior, np.random.default_rng(args.seed))
        w = extra_draws["mu_pop"].std(axis=0) / np.maximum(
            draws["mu"].std(axis=0), 1e-12)
        print(f"\n  mu_pop: complement restored on "
              f"{prior.mu_basis.shape[0] - prior.mu_basis.shape[1]} directions, "
              f"per-parameter sd x{np.median(w):.2f} median, x{w.max():.1f} max")
    K = _K(parts)
    out = args.out or (args.root / "posterior_draws.npz")
    prov = provenance(
        args, emulator_dir=emulator_dir,
        pool_meta=args.pool_meta or (args.pool_dir / "pool_meta.json"
                                     if args.pool_dir else None))
    np.savez_compressed(
        out, provenance=np.array(json.dumps(prov, indent=2, default=str)),
        param_names=np.array(names, dtype=object),
        z_columns=np.array(cols, dtype=object),
        aux_order=np.array(list(parts["aux_order"]), dtype=object),
        prior_mu_0=np.asarray(prior.mu_0), prior_sd_1=np.asarray(sd_1),
        prior_omega_0=np.asarray(parts["omega_0"]),
        prior_log_R_0=np.asarray(parts["log_R_0"]),
        prior_sigma_R=np.asarray(parts["sigma_R"]),
        prior_tau_s=K["TAU_S"], prior_tau_u=K["TAU_U"],
        prior_sigma_a=K["SIGMA_A"], prior_sigma_b=K["SIGMA_B"],
        **extra_draws, **draws)
    print(f"\n  {len(next(iter(draws.values())))} draws -> {out}")
    print(f"  provenance: pdac-build {prov['git_pdac_build']}, "
          f"qsp-inference {prov['git_qsp_inference']}")

    # AFTER the save, and guarded. This is a summary print; the draws are the
    # run. numpyro's split R-hat asserts at least 4 draws per chain, so a short
    # probe used to reach here, raise, and take hours of sampling with it -- the
    # traceback named split_gelman_rubin, which says nothing about the fit. A
    # diagnostic that cannot be computed is a line of output, not a lost chain.
    try:
        print_diagnostics({k: by_chain[k] for k in latent}, prob=0.9,
                          group_by_chain=True)
    except Exception as exc:  # noqa: BLE001 -- the draws are already on disk
        n_draw = by_chain[latent[0]].shape[1] if latent else 0
        print(f"\n  summary skipped ({type(exc).__name__}: {exc}). "
              f"{len(per_chain)} chains x {n_draw} draws are saved above; "
              f"numpyro's split R-hat needs at least 4 draws a chain.")

    # The pooling factor, which is the honest reading of a width claim: 1 means
    # the row moved that parameter, 0 means the draw is the prior. Printed here
    # rather than left to a downstream script, because a u_j at its prior sd
    # looks exactly like an individuated width in every other summary.
    site = "u_free" if "u_free" in draws else "u_raw"
    if site in draws:
        pooled = 1.0 - draws[site].std(axis=0) / _K(parts)["TAU_U"]
        pool_names = ([names[j] for j in prior.free_omega]
                      if site == "u_free" else names)
        print(f"\n  u pooling factor (1 = the corpus moved it, 0 = prior): "
              f"median {np.median(pooled):.2f}  max {pooled.max():.2f}")
        for k in np.argsort(-pooled)[:5]:
            print(f"    {pool_names[k][:44]:<44} {pooled[k]:5.2f}")


if __name__ == "__main__":
    main()
