#!/usr/bin/env python3
"""Batched LLM elicitation of the population-spread prior: role bins and correlation axes.

Both halves of the omega prior are rubric calls over 271 parameters. Nothing in
this project measures between-patient spread, so the assignment is a judgement
about what kind of thing each parameter is, made once per parameter against a
written rubric. That is a classification task, and doing it in an interactive
session is slow, unlogged, and impossible to re-run when the rubric changes.

Tasks:

  pack              build the per-parameter context packs; no API call
  role              bin each parameter into the ROLE_OMEGA table (or `other`)
  drivers-discover  propose the patient-level axis list (run once, then curate)
  drivers-assign    load each parameter onto axes from a fixed, curated list
  build-matrix      turn the assignments into a correlation matrix

Context comes from the same place the extraction pipeline gets it: model_context.txt
for the model overview and model_structure.json through maple's
SubmodelTargetPromptBuilder for each parameter's reactions, rate laws, and network
neighbourhood. The .m declaration notes are carried alongside because they hold the
derivation provenance -- which paper, what n, tissue or dish -- and that is what
separates a quantity measured across patients from one measured across replicates.

Independence between passes comes from personas, following
scripts/generate_llm_elicitations.sh. A shared prompt sampled repeatedly gives
correlated errors; a pathologist and a biochemist disagree about which quantities
are patient traits, and that disagreement is the calibration signal. Each persona
names its own bias so the reconciliation can read a split rather than average it.

Correlation is elicited as a factor loading per parameter, not as a value per
pair. Three reasons, all load-bearing:

  * 271 parameters is 36,585 unique pairs. Batching rows does not reduce the
    number of judgements, only the number of requests.
  * Asked whether two quantities could covary across patients, a model says yes
    far more often than it should, because a story is always available. The
    result is a dense matrix of weak spurious correlation, which is worse than
    the identity: it survives every marginal check and still produces patients
    that cannot exist.
  * A pairwise-elicited matrix is essentially never positive definite, so it has
    to be projected, and the projection rewrites entries far from the violation.
    What you reviewed is then not what you shipped.

The factor form has none of that. In standardised units each parameter is
z_j = sum_k lambda_jk f_k + psi_j e_j with sum_k lambda_jk^2 + psi_j^2 = 1, so
Corr = Lambda Lambda^T + diag(psi^2) is positive definite by construction,
elicitation is O(n), and `none` is an available and expected answer.

Nothing here writes to parameters/omega_priors.csv. Output is a candidate file
plus a diff against what is committed.

Usage:
    .venv/bin/python workflows/elicit_omega.py pack
    .venv/bin/python workflows/elicit_omega.py role --limit 25      # smoke test
    .venv/bin/python workflows/elicit_omega.py role
    .venv/bin/python workflows/elicit_omega.py drivers-discover
    #  ... curate parameters/omega_axes.yaml by hand ...
    .venv/bin/python workflows/elicit_omega.py drivers-assign
    .venv/bin/python workflows/elicit_omega.py build-matrix
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import re
import sys
import textwrap
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import yaml
from openai import OpenAI

from maple.core.model_structure import ModelStructure
from maple.core.prompt_builder import SubmodelTargetPromptBuilder

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))

from workflows.omega_prior import (  # noqa: E402
    OMEGA_GLOBAL_DEFAULT,
    ROLE_OMEGA,
    load_omega_overrides,
)

PRIORS_CSV = REPO / "parameters" / "pdac_priors.csv"
OMEGA_CSV = REPO / "parameters" / "omega_priors.csv"
PARAMS_M = REPO / "parameters" / "parameters_PDAC.m"
MODEL_STRUCTURE = REPO / "model_structure.json"
MODEL_CONTEXT = REPO / "model_context.txt"
TARGETS_DIR = REPO / "calibration_targets" / "submodel_targets"
AXES_YAML = REPO / "parameters" / "omega_axes.yaml"
OUT_DIR = REPO / "parameters" / "elicitation"

# Loading magnitudes for the three strength bins. The squares are the share of a
# patient's variation in that parameter attributable to the axis: primary 64%,
# secondary 25%, weak 9%. Bins rather than free numbers because the elicitation
# cannot support three significant figures and pretending otherwise invites a
# reader to believe them.
STRENGTH = {"primary": 0.8, "secondary": 0.5, "weak": 0.3}

# Communality ceiling. Leaving at least 19% of each parameter's variance
# idiosyncratic keeps the matrix strictly positive definite rather than merely
# semidefinite, so a Cholesky of it cannot fail, and it encodes the claim that
# no modelled parameter is fully determined by the axes.
MAX_COMMUNALITY = 0.81

# Where maple's context block splits. The broader network is what makes a
# correlation judgement possible and what makes a role judgement longer without
# making it better, so the two tasks cut here.
_NETWORK_MARKER = "**Broader reaction network**"


# --------------------------------------------------------------------------
# personas
# --------------------------------------------------------------------------

# Following scripts/generate_llm_elicitations.sh: each persona states its own
# bias, so a split between passes can be read rather than averaged away. Ordered
# so that --samples 3 draws the three most differently-biased readers.
PERSONAS = [
    (
        "pathologist",
        "a senior GI pathologist with 20 years of experience reading PDAC resections. "
        "You have personally reviewed thousands of H&E and IHC-stained pancreatic tumour "
        "specimens, so you know from direct observation which tissue features differ "
        "wildly between one patient's slide and the next and which are essentially the "
        "same in every specimen. You are sceptical of variation claimed for quantities "
        "you have never seen measured in tissue.",
    ),
    (
        "biochemist",
        "a biochemist and enzymologist who works on receptor-ligand kinetics and cytokine "
        "signalling. You think of binding constants, catalytic rates, and molecular "
        "half-lives as properties of the molecules involved, essentially the same in every "
        "person, and you are alert to modellers treating a physical constant as though it "
        "were a patient trait. You tend to assign tighter spreads than clinicians do.",
    ),
    (
        "oncologist",
        "a clinical oncologist who treats PDAC and runs translational trials. Your "
        "perspective is shaped by how differently patients present and respond: tumour "
        "burden at diagnosis, degree of desmoplasia, immune infiltration, and performance "
        "status vary enormously across the patients in front of you. You tend to assign "
        "wider spreads than bench scientists because you see the tails of the distribution.",
    ),
    (
        "systems_modeller",
        "a computational systems biologist who builds QSP models of the tumour "
        "microenvironment. You think about which parameters are genuinely mechanistic and "
        "which are lumped effective quantities standing in for structure the model does not "
        "resolve, such as spatial gradients collapsed into a bulk half-saturation constant. "
        "You tend to flag effective parameters as more variable than their names suggest, "
        "and you are alert to shape exponents and bounded fractions being given spreads "
        "that carry them out of their meaningful range.",
    ),
    (
        "immunologist",
        "a tumour immunologist who studies T cell and myeloid biology in pancreatic cancer "
        "using flow cytometry and single-cell RNA-seq of patient tumours. You know immune "
        "infiltration in PDAC spans orders of magnitude across patients while the kinetics "
        "of individual immune cell processes are comparatively conserved, and you keep those "
        "two apart. You tend to see more variation in cell numbers than in cell behaviour.",
    ),
]


def persona_preamble(idx: int) -> str:
    name, text = PERSONAS[idx % len(PERSONAS)]
    return (
        f"You are {text}\n\n"
        "Apply the rubric below as written. Your expertise is what breaks ties the "
        "rubric leaves open; it does not license overriding it. State your reasons in "
        "your own terms.\n"
    )


# --------------------------------------------------------------------------
# context packs
# --------------------------------------------------------------------------


def parse_matlab_params(path: Path) -> dict[str, dict]:
    """Pull Value/Units/Notes/derivedFrom and the preceding comment block per name.

    model_structure.json carries a one-line description; the .m carries the
    derivation provenance (which paper, what n, tissue or dish), which is the part
    that says whether a number came from patients at all.
    """
    assign = re.compile(r"^params\.([A-Za-z_]\w*)\.(\w+)\s*=\s*(.*)$")
    out: dict[str, dict] = {}
    comment: list[str] = []
    pending: tuple[str, str, list[str]] | None = None

    for raw in path.read_text(errors="replace").splitlines():
        line = raw.rstrip()
        if pending is not None:
            name, field, buf = pending
            buf.append(line.strip())
            if line.rstrip().endswith(";"):
                out.setdefault(name, {})[field] = _clean_m_value(" ".join(buf))
                pending = None
            continue

        stripped = line.strip()
        if stripped.startswith("%"):
            comment.append(stripped.lstrip("% ").rstrip())
            continue

        m = assign.match(stripped)
        if m:
            name, field, rest = m.group(1), m.group(2), m.group(3)
            if name not in out:
                # First mention of this parameter owns the comment block above it.
                out[name] = {"comment": "\n".join(comment).strip()}
            if rest.rstrip().endswith(";"):
                out[name][field] = _clean_m_value(rest)
            else:
                pending = (name, field, [rest])
            comment = []
            continue

        if stripped:
            comment = []

    return out


def _clean_m_value(text: str) -> str:
    text = text.strip().rstrip(";").strip()
    if text.startswith("'") and text.endswith("'"):
        text = text[1:-1].replace("''", "'")
    return text.strip()


def index_targets(names: list[str]) -> dict[str, list[str]]:
    """Which submodel targets name each parameter, so a fitted quantity reads as fitted."""
    if not TARGETS_DIR.exists():
        return {}
    pattern = re.compile(r"\b(" + "|".join(re.escape(n) for n in names) + r")\b")
    out: dict[str, list[str]] = defaultdict(list)
    for path in sorted(TARGETS_DIR.glob("*.yaml")):
        text = path.read_text(errors="replace")
        for name in set(pattern.findall(text)):
            out[name].append(path.stem)
    return dict(out)


def p_above_one(median: float, omega: float) -> float | None:
    """Population mass above 1.0 at the given omega, for anything that might be a fraction."""
    if not (0.0 < median < 1.0):
        return None
    z = math.log(1.0 / median) / omega
    return 0.5 * math.erfc(z / math.sqrt(2.0))


def build_packs() -> list[dict]:
    rows = list(csv.DictReader(PRIORS_CSV.open()))
    names = [r["name"] for r in rows]
    mdata = parse_matlab_params(PARAMS_M)
    overrides = load_omega_overrides(OMEGA_CSV)
    targets = index_targets(names)

    structure = ModelStructure.from_json(MODEL_STRUCTURE)
    builder = SubmodelTargetPromptBuilder(REPO)

    packs = []
    for row in rows:
        name = row["name"]
        try:
            median = float(row["median"])
        except (TypeError, ValueError):
            median = float("nan")
        m = mdata.get(name, {})
        # load_omega_overrides gives (role, explicit_omega, scale); an explicit
        # omega was authored as a number and is not a bin, so it is shown as
        # itself. The scale is shown because a logit margin makes the
        # mass-above-1.0 screen moot for that parameter.
        role, explicit, scale = overrides.get(name, (None, None, "log"))
        packs.append(
            {
                "name": name,
                "median": median,
                "units": row.get("units") or m.get("Units") or "",
                "notes": m.get("Notes", ""),
                "comment": _truncate(m.get("comment", ""), 1200),
                "derived_from": m.get("derivedFrom", ""),
                "mechanism": builder.format_parameter_context(name, structure),
                "fitted_in": targets.get(name, [])[:4],
                "current_role": role,
                "current_omega": explicit,
                "current_scale": scale,
                "p_above_1_at_default": p_above_one(median, OMEGA_GLOBAL_DEFAULT),
            }
        )
    return packs


def _truncate(text: str, n: int) -> str:
    return text if len(text) <= n else text[:n] + " ...[truncated]"


def _subsumed(note: str, mechanism: str) -> bool:
    """True when the .m note adds nothing to maple's Description line."""
    m = re.search(r"^- \*\*Description:\*\* (.*)$", mechanism, re.M)
    if not m:
        return False
    norm = lambda s: re.sub(r"[^a-z0-9]+", " ", s.lower()).strip()  # noqa: E731
    return norm(note) in norm(m.group(1))


def render_pack(p: dict, network: bool = False) -> str:
    lines = [f"### {p['name']}"]
    lines.append(f"median = {p['median']:g} {p['units']}".rstrip())
    if p["derived_from"]:
        lines.append(f"derivedFrom: {p['derived_from']}")
    if p["fitted_in"]:
        lines.append(f"fitted in submodel targets: {', '.join(p['fitted_in'])}")
    if p["current_role"]:
        extra = f", explicit omega {p['current_omega']}" if p.get("current_omega") else ""
        lines.append(f"CURRENT ROLE (already assigned): {p['current_role']}{extra}")
    if p.get("elicited_role"):
        lines.append(f"WIDTH ROLE just assigned by the role pass: {p['elicited_role']}")
    if p["p_above_1_at_default"] is not None:
        if p.get("current_scale") == "logit":
            lines.append("margin: logit (bounded on (0,1); cannot leave the interval)")
        else:
            lines.append(
                f"at omega=0.35, {100 * p['p_above_1_at_default']:.0f}% of patients exceed 1.0"
            )
    # The .m note earns its place only where it says more than the one-line
    # description maple already prints; for many parameters they are the same
    # sentence, and repeating it reads as two sources agreeing.
    if p["notes"] and not _subsumed(p["notes"], p.get("mechanism", "")):
        lines.append(f"Provenance note: {p['notes']}")
    if p["comment"]:
        lines.append("Declaration comment:\n" + textwrap.indent(p["comment"], "  "))
    mech = p.get("mechanism", "")
    if mech and not network:
        mech = mech.split(_NETWORK_MARKER)[0].rstrip()
    if mech:
        # maple's block opens with its own "### Parameter: `name`" heading, which
        # would restate the one above it.
        body = mech.split("\n", 1)[1].strip() if mech.startswith("### Parameter:") else mech
        lines.append(body)
    return "\n".join(lines)


# --------------------------------------------------------------------------
# prompts
# --------------------------------------------------------------------------

ROLE_RUBRIC = f"""\
TASK
You are auditing a QSP model's between-patient variability prior.

WHAT omega IS, AND WHAT IT IS NOT
omega_j is the BETWEEN-PATIENT log-scale standard deviation of parameter j. The
virtual population draws log theta_ij = mu_j + omega_j * z_ij, so omega says how
much this parameter differs from one patient to the next.

It is NOT the width of the prior on the parameter. That width is epistemic:
uncertainty about where the population CENTRE sits. Conflating the two (SEM vs
SD) is the specific error this whole exercise exists to prevent. A wide prior is
therefore NOT evidence for a wide omega and you must never argue from it. Several
of those widths are known to be scale-degeneracy slack from a fitting run.

No data anywhere measures between-patient spread. omega is a RUBRIC: it is
assigned from what KIND of thing the parameter is. A literature claim counts only
if it is explicitly about variation across patients in tumour tissue. Variation
across donors in a dish, across replicates, or across published studies is
measurement and study heterogeneity, not patient heterogeneity. The provenance
note in each pack is there so you can tell those apart.

THE ROLE TABLE
Each role names the WARRANT for the width, not the width. Pick the role whose
argument you are actually making; two roles with similar numbers are still
different claims.

  patient_trait      {ROLE_OMEGA['patient_trait']}  clinically observed to vary a lot from patient to patient
  lumped             {ROLE_OMEGA['lumped']}  stands in for structure the model does not resolve, so what
                           varies is the coarseness, not something anyone measured
  default            {ROLE_OMEGA['default']}  a biological quantity with no reason to be special (~36% CV)
  packing_limit      {ROLE_OMEGA['packing_limit']}  a geometric ceiling (cell diameter, volume-fraction cap)
  material_constant  {ROLE_OMEGA['material_constant']}  a property of matter, the same in every person
  structural         {ROLE_OMEGA['structural']}  not a physical quantity at all: a numerical gate that exists
                           to make an equation behave, often one the model text calls
                           fixed, structural, or weakly identifiable. Do NOT file these
                           under material_constant: that asserts chemistry, and this
                           asserts only that we are not varying a modelling artifact.
  other                    none of the six fits; you must say in `reason` what you want
                           and why the table cannot express it

patient_trait vs lumped is the distinction to get right. Ask what makes it wide:
if a clinician sees this differ between patients, patient_trait; if it is wide
because the model collapsed spatial or mechanistic structure into one number,
lumped. A bulk-reference EC50 absorbing a gradient is lumped, not patient_trait.

YOUR JOB
For each parameter, give the role it should carry. THE DEFAULT IS CORRECT FOR
MOST OF THEM. A review that moves half its batch is useless. Move a parameter
only when you can state the reason in one sentence someone could disagree with.

Reasons that have proven load-bearing here, as calibration:

* A shape exponent is not a patient trait. A Hill coefficient at omega 0.35 gives
  a population spanning n = 0.5 to 2.0, that is, negative cooperativity through
  sigmoidal. That is a different response mechanism per patient, not a different
  patient.
* A bounded quantity can be pushed out of its range. Emax_Cy_Treg has median 0.80;
  at omega 0.35 that puts 26% of patients above 1.0, more than complete
  inhibition. Where the pack reports mass above 1.0, check it, and judge whether
  1.0 is even the right ceiling: some values that look like fractions are not.
* A width deliberately routed elsewhere. rho_collagen was pinned tight so the
  fibrosis spread would land on its companion phi_col_ref; leaving the companion
  at default silently discards the variation.
* A lumped effective parameter absorbs structure and therefore varies more.

BEWARE THE NAMES. A leading n_ is usually a Hill exponent but n_CD4_clones is a
count. A leading f_ is usually a fraction but f_IL6_iCAF has median 3.0 and so
cannot be one. K_* is sometimes a half-saturation constant and sometimes a
capacity. Judge from the rate law and the provenance note, not from the name.

BOUNDS, WHICH IS A SEPARATE QUESTION FROM THE ROLE
Also say what support the quantity has. This is a property of the QUANTITY and
has nothing to do with how much it varies, so decide it independently of the role
you just gave.

  unbounded      positive and unbounded above: a rate, a density, a concentration
  unit_interval  genuinely bounded on (0,1): a fraction, a probability, a maximum
                 fractional effect. These get a logit margin, under which no width
                 can push a patient outside the bound.
  other_bound    bounded by something that is not 1 (another parameter, a physical
                 ceiling). Say what in `bound_risk`; there is no margin for it yet.

Do NOT read this off the "% of patients exceed 1.0" line. That line says what a
lognormal margin does at the current median, not whether 1.0 is a real ceiling: a
rate with median 0.99 would show a huge number and is still unbounded, and a
fraction with median 0.02 shows nothing and is still bounded. Judge from what the
quantity IS. Where the pack says the margin is already logit, say whether you
agree.

Return one object per parameter in the batch, in the order given. Assign
`default` explicitly rather than omitting the parameter.
"""

ROLE_SCHEMA = {
    "type": "object",
    "additionalProperties": False,
    "required": ["assignments"],
    "properties": {
        "assignments": {
            "type": "array",
            "items": {
                "type": "object",
                "additionalProperties": False,
                "required": ["name", "role", "bounds", "confidence", "reason", "bound_risk"],
                "properties": {
                    "name": {"type": "string"},
                    "role": {
                        "type": "string",
                        "enum": ["patient_trait", "lumped", "default", "packing_limit",
                                 "material_constant", "structural", "other"],
                    },
                    "bounds": {
                        "type": "string",
                        "enum": ["unbounded", "unit_interval", "other_bound"],
                        "description": (
                            "The support of the quantity itself. `unit_interval` means "
                            "genuinely bounded on (0,1) and becomes a logit margin. "
                            "`other_bound` means bounded by something else; say what "
                            "in bound_risk."
                        ),
                    },
                    "confidence": {"type": "string", "enum": ["high", "medium", "low"]},
                    "reason": {
                        "type": "string",
                        "description": (
                            "One sentence someone could disagree with. Empty only if the "
                            "role is default AND bounds is unbounded; a margin change "
                            "needs its own justification."
                        ),
                    },
                    "bound_risk": {
                        "type": "string",
                        "description": (
                            "If omega 0.35 pushes population mass outside a valid range "
                            "for this quantity, state the range and the fraction. "
                            "Otherwise the empty string."
                        ),
                    },
                },
            },
        }
    },
}

DISCOVER_RUBRIC = """\
TASK
Propose the latent patient-level axes for a virtual population of pancreatic
cancer patients, built on the QSP model described above, whose parameters are
listed below.

An AXIS is a real, clinically recognisable way patients differ from one another,
which moves several model parameters together. "Patients with more desmoplasia
have a higher CAF-to-cancer-cell ratio AND stiffer tissue AND a higher reference
collagen fraction" is an axis. Anything that moves exactly one parameter is not
an axis, it is that parameter's own variability.

Propose between 5 and 10 axes. Fewer is better than more: each axis you add
imposes correlation on the population, and an axis that is really two things
imposes correlation that does not exist. For each, name it, say in one sentence
what a patient high on this axis looks like clinically, and list 3 to 8 example
parameters from the list that you would expect to load on it.

Do NOT propose axes for:
  * parameters that are duplicates or fixed ratios of each other; those are a
    model-structure problem and are handled separately
  * shared measurement provenance (two parameters fitted from the same paper);
    that is epistemic, not between-patient
"""

DISCOVER_SCHEMA = {
    "type": "object",
    "additionalProperties": False,
    "required": ["axes"],
    "properties": {
        "axes": {
            "type": "array",
            "items": {
                "type": "object",
                "additionalProperties": False,
                "required": ["name", "description", "example_parameters"],
                "properties": {
                    "name": {"type": "string", "description": "short snake_case identifier"},
                    "description": {
                        "type": "string",
                        "description": "one sentence: what a patient high on this axis looks like",
                    },
                    "example_parameters": {"type": "array", "items": {"type": "string"}},
                },
            },
        }
    },
}

ASSIGN_RUBRIC_TEMPLATE = """\
TASK
Load QSP model parameters onto a fixed list of latent patient axes, to build the
between-patient correlation structure of a virtual population.

THE AXES (fixed; do not invent others)
{axes}

MODEL
Each parameter's between-patient variation is split into axis-driven and
idiosyncratic parts. A loading says how much of that parameter's variation the
axis explains:

  primary    the axis is the dominant reason this parameter varies (~64%)
  secondary  the axis is a substantial but not dominant reason (~25%)
  weak       a real but minor tendency (~9%)

The sign says which direction: `+` means a patient high on the axis has a higher
value of this parameter, `-` means lower.

USE THE WIDTH ROLE
Each pack carries the role a separate pass assigned for how widely the parameter
varies between patients. It is evidence about whether a loading exists at all:

  patient_trait  someone judged this to vary because patients differ in an
                 observable way. That variation is ON some axis. Look hard for
                 which one before concluding none, and say so if you still find
                 none -- but the burden here runs the other way from the default.
  lumped         wide because the model is coarse, not because a patient trait
                 drives it. It may still load, if the unresolved structure is
                 itself axis-driven, but it does not have to.
  structural, material_constant, packing_limit
                 a numerical gate, a property of matter, a geometric ceiling.
                 These should essentially never load on a patient axis.

YOUR JOB
Give at most TWO loadings per parameter, and give NONE for most of them. An empty
loading list is the expected answer and is not a failure. Correlation you assert
without cause makes virtual patients that cannot exist, and unlike a wrong width
it is invisible in every marginal check, so the burden of proof is on the
loading, not on the empty list.

Load a parameter on an axis only if the causal story runs from the axis to the
parameter in a patient's biology. Do NOT load on the basis of:
  * two parameters appearing in the same rate law or reaction; sharing an
    equation is model structure, not patient covariation
  * two parameters coming from the same paper or the same fit (that is epistemic
    correlation, not between-patient correlation, and it does not belong here)
  * one parameter being defined as a fixed multiple of another (that is a model
    structure problem, handled separately)
  * a parameter being a physical or chemical constant; those do not track patient
    phenotype at all

Return one object per parameter in the batch, in the order given.
"""

ASSIGN_SCHEMA = {
    "type": "object",
    "additionalProperties": False,
    "required": ["assignments"],
    "properties": {
        "assignments": {
            "type": "array",
            "items": {
                "type": "object",
                "additionalProperties": False,
                "required": ["name", "loadings", "reason"],
                "properties": {
                    "name": {"type": "string"},
                    "loadings": {
                        "type": "array",
                        "maxItems": 2,
                        "items": {
                            "type": "object",
                            "additionalProperties": False,
                            "required": ["axis", "strength", "sign"],
                            "properties": {
                                "axis": {"type": "string"},
                                "strength": {
                                    "type": "string",
                                    "enum": ["primary", "secondary", "weak"],
                                },
                                "sign": {"type": "string", "enum": ["+", "-"]},
                            },
                        },
                    },
                    "reason": {
                        "type": "string",
                        "description": "Empty if there are no loadings.",
                    },
                },
            },
        }
    },
}


def system_prompt(persona_idx: int, rubric: str) -> str:
    """persona + the model overview the extraction pipeline uses + the task rubric."""
    return "\n\n".join(
        [
            persona_preamble(persona_idx),
            "=== THE MODEL ===\n\n" + MODEL_CONTEXT.read_text().strip(),
            "=== " + rubric,
        ]
    )


# --------------------------------------------------------------------------
# API
# --------------------------------------------------------------------------


def load_env_key(env_path: Path, key_name: str) -> str:
    """Minimal .env parser (no python-dotenv dependency)."""
    if not env_path.exists():
        sys.exit(f"error: {env_path} not found")
    for raw in env_path.read_text().splitlines():
        line = raw.strip()
        if not line or line.startswith("#") or "=" not in line:
            continue
        k, _, v = line.partition("=")
        if k.strip() == key_name:
            return v.strip().strip('"').strip("'")
    sys.exit(f"error: {key_name} not found in {env_path}")


def call_json(client, args, system: str, user: str, schema: dict, schema_name: str) -> dict:
    resp = client.responses.create(
        model=args.model,
        reasoning={"effort": args.reasoning_effort},
        input=[
            {"role": "developer", "content": system},
            {"role": "user", "content": user},
        ],
        text={
            "format": {
                "type": "json_schema",
                "name": schema_name,
                "schema": schema,
                "strict": True,
            }
        },
    )
    return json.loads(resp.output_text)


def run_batches(client, args, packs, rubric, schema, schema_name, raw_dir, network=False):
    """One pass per persona over `--batch-size` chunks; returns [pass][name] -> record."""
    raw_dir.mkdir(parents=True, exist_ok=True)
    jobs = []
    for sample in range(args.samples):
        for b in range(0, len(packs), args.batch_size):
            jobs.append((sample, b // args.batch_size, packs[b : b + args.batch_size]))

    results: list[dict[str, dict]] = [dict() for _ in range(args.samples)]

    def one(job):
        sample, bidx, batch = job
        persona = PERSONAS[sample % len(PERSONAS)][0]
        system = system_prompt(sample, rubric)
        user = "\n\n".join(render_pack(p, network=network) for p in batch)
        tag = f"{persona}_b{bidx:02d}"
        try:
            data = call_json(client, args, system, user, schema, schema_name)
        except Exception as exc:  # a dead batch must not kill the run
            print(f"  [{tag}] FAILED: {exc}", file=sys.stderr)
            return sample, tag, None
        (raw_dir / f"{tag}.json").write_text(json.dumps(data, indent=2))
        print(f"  [{tag}] {len(data.get('assignments', []))} of {len(batch)}", file=sys.stderr)
        return sample, tag, data

    with ThreadPoolExecutor(max_workers=args.concurrency) as pool:
        for sample, tag, data in pool.map(one, jobs):
            if data is None:
                continue
            for rec in data.get("assignments", []):
                results[sample][rec["name"]] = rec

    return results


# --------------------------------------------------------------------------
# reconciliation
# --------------------------------------------------------------------------


def reconcile_roles(packs, samples) -> list[dict]:
    out = []
    for p in packs:
        name = p["name"]
        recs = [(PERSONAS[i][0], s[name]) for i, s in enumerate(samples) if name in s]
        votes = Counter(r["role"] for _, r in recs)
        if not votes:
            out.append({"name": name, "role": None, "consensus": False, "votes": {}, "n": 0})
            continue
        top, count = votes.most_common(1)[0]
        # Consensus is a strict majority of the personas that answered. With three
        # passes a 2-1 split counts, a 1-1-1 split does not, and the split itself
        # is the review signal.
        consensus = count > len(recs) / 2
        picked = [r for _, r in recs if r["role"] == top]
        out.append(
            {
                "name": name,
                "role": top,
                "consensus": consensus,
                "votes": dict(votes),
                "by_persona": {who: r["role"] for who, r in recs},
                "n": len(recs),
                "current_role": p["current_role"] or "default",
                "confidence": Counter(r["confidence"] for r in picked).most_common(1)[0][0],
                "reason": max((r["reason"] for r in picked), key=len, default=""),
                "bound_risk": max((r.get("bound_risk", "") for _, r in recs), key=len, default=""),
                **_bounds_verdict(recs, p),
            }
        )
    return out


def _bounds_verdict(recs, pack) -> dict:
    """Majority on the support, independent of the majority on the role."""
    votes = Counter(r.get("bounds", "unbounded") for _, r in recs)
    top, count = votes.most_common(1)[0]
    current = "logit" if pack.get("current_scale") == "logit" else "log"
    proposed = "logit" if top == "unit_interval" else "log"
    return {
        "bounds": top,
        "bounds_consensus": count > len(recs) / 2,
        "bounds_votes": dict(votes),
        "bounds_by_persona": {who: r.get("bounds") for who, r in recs},
        "scale": proposed,
        # A parameter already marked logit that the personas now call unbounded is
        # a contradiction against something already committed, not a new proposal.
        "scale_contradicts_csv": proposed != current and current == "logit",
    }


def reconcile_loadings(packs, samples) -> list[dict]:
    """Keep an (axis, sign) pair only if a strict majority of personas named it."""
    out = []
    for p in packs:
        name = p["name"]
        recs = [s[name] for s in samples if name in s]
        if not recs:
            out.append({"name": name, "loadings": [], "n": 0, "votes": {}, "contested": False})
            continue
        votes: Counter = Counter()
        strengths: dict[tuple[str, str], list[str]] = defaultdict(list)
        for r in recs:
            for ld in r.get("loadings", []):
                key = (ld["axis"], ld["sign"])
                votes[key] += 1
                strengths[key].append(ld["strength"])
        kept = []
        for key, count in votes.most_common():
            if count <= len(recs) / 2:
                continue
            axis, sign = key
            kept.append(
                {
                    "axis": axis,
                    "sign": sign,
                    # The modal strength, then the weaker one on a tie: the
                    # conservative direction for a claim being asserted.
                    "strength": _modal_strength(strengths[key]),
                    "support": f"{count}/{len(recs)}",
                }
            )
        out.append(
            {
                "name": name,
                "loadings": kept[:2],
                "n": len(recs),
                "votes": {f"{a}{s}": c for (a, s), c in votes.items()},
                "reason": max((r.get("reason", "") for r in recs), key=len, default=""),
                "contested": bool(votes) and not kept,
            }
        )
    return out


def _modal_strength(values: list[str]) -> str:
    order = ["weak", "secondary", "primary"]
    counts = Counter(values)
    best = max(counts.values())
    return min((v for v, c in counts.items() if c == best), key=order.index)


# --------------------------------------------------------------------------
# matrix
# --------------------------------------------------------------------------


def build_matrix(names: list[str], loadings: dict[str, list[dict]], axes: list[str]):
    """Corr = Lambda Lambda^T + diag(psi^2); positive definite by construction."""
    lam = np.zeros((len(names), len(axes)))
    aidx = {a: i for i, a in enumerate(axes)}
    unknown = set()
    for i, name in enumerate(names):
        for ld in loadings.get(name, []):
            if ld["axis"] not in aidx:
                unknown.add(ld["axis"])
                continue
            sign = 1.0 if ld["sign"] == "+" else -1.0
            lam[i, aidx[ld["axis"]]] = sign * STRENGTH[ld["strength"]]

    comm = (lam**2).sum(axis=1)
    over = comm > MAX_COMMUNALITY
    if over.any():
        lam[over] *= np.sqrt(MAX_COMMUNALITY / comm[over])[:, None]
        comm = (lam**2).sum(axis=1)

    corr = lam @ lam.T + np.diag(1.0 - comm)
    np.fill_diagonal(corr, 1.0)
    return corr, lam, sorted(unknown)


# --------------------------------------------------------------------------
# tasks
# --------------------------------------------------------------------------


def load_packs(args) -> list[dict]:
    path = OUT_DIR / "packs.json"
    if not path.exists():
        sys.exit(f"error: {path} not found; run `pack` first")
    packs = json.loads(path.read_text())
    if args.only:
        wanted = set(args.only.split(","))
        packs = [p for p in packs if p["name"] in wanted]
    if args.limit:
        packs = packs[: args.limit]
    return packs


def task_pack(args):
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    packs = build_packs()
    (OUT_DIR / "packs.json").write_text(json.dumps(packs, indent=2))
    short = sum(len(render_pack(p)) for p in packs)
    full = sum(len(render_pack(p, network=True)) for p in packs)
    n_mech = sum(1 for p in packs if "Direct reactions" in p["mechanism"])
    n_notes = sum(1 for p in packs if p["notes"])
    print(f"{len(packs)} packs -> {OUT_DIR / 'packs.json'}")
    print(f"  with .m provenance notes: {n_notes}   with direct reactions: {n_mech}")
    print(f"  ~{short // 4000}k tokens per pass (role), ~{full // 4000}k with the network (drivers)")
    missing = [p["name"] for p in packs if "Direct reactions" not in p["mechanism"]]
    if missing:
        print(f"  no reactions in model_structure for {len(missing)}: {', '.join(missing[:10])}")


def _csv_scale(packs, name) -> str:
    for p in packs:
        if p["name"] == name:
            return "logit" if p.get("current_scale") == "logit" else "log"
    return "log"


def task_role(args):
    packs = load_packs(args)
    client = _client(args)
    raw = OUT_DIR / "role" / "raw"
    samples = run_batches(client, args, packs, ROLE_RUBRIC, ROLE_SCHEMA, "role_assignment", raw)
    verdicts = reconcile_roles(packs, samples)

    (OUT_DIR / "role" / "votes.json").write_text(json.dumps(verdicts, indent=2))

    changed = [v for v in verdicts if v["role"] and (
        v["role"] != v.get("current_role") or v.get("scale") != _csv_scale(packs, v["name"]))]
    cand = OUT_DIR / "role" / "candidates.csv"
    with cand.open("w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["name", "role", "omega", "scale", "rationale"])
        for v in sorted(changed, key=lambda v: v["name"]):
            if not v["consensus"] or v["role"] == "other":
                continue
            # Blank scale means `log`, matching omega_priors.csv, so only a
            # consensus unit_interval writes anything into that column.
            scale = v["scale"] if v.get("bounds_consensus") and v["scale"] == "logit" else ""
            # A margin-only change leaves `reason` empty under the rubric's own
            # instruction, so the bound note carries it instead. A row landing in
            # omega_priors.csv without a rationale is the thing this file exists
            # to prevent.
            why = v["reason"] or v.get("bound_risk") or (
                f"Bounded on (0,1); {v.get('bounds_votes')} personas agree." if scale else "")
            w.writerow([v["name"], v["role"], "", scale, why])

    review = OUT_DIR / "role" / "review.md"
    lines = ["# omega role elicitation: what needs a human", ""]
    personas = ", ".join(PERSONAS[i][0] for i in range(min(args.samples, len(PERSONAS))))
    lines.append(f"model {args.model}, {len(packs)} parameters, personas: {personas}\n")
    lines.append("## No consensus across personas\n")
    for v in verdicts:
        if v["role"] and not v["consensus"]:
            lines.append(f"- `{v['name']}` (now {v.get('current_role')}): "
                         f"{v.get('by_persona')} -- {v['reason']}")
    lines.append("\n## Returned `other` (the table could not express it)\n")
    for v in verdicts:
        if v["role"] == "other":
            lines.append(f"- `{v['name']}`: {v['reason']}")
    lines.append("\n## Margin changes: parameters the personas call bounded on (0,1)\n")
    for v in verdicts:
        if v.get("bounds") == "unit_interval" and _csv_scale(packs, v["name"]) == "log":
            mark = "" if v.get("bounds_consensus") else "  [NO MAJORITY] "
            lines.append(f"- `{v['name']}`{mark} {v.get('bounds_votes')} -- {v['bound_risk']}")
    lines.append("\n## Contradicts a committed `logit` row\n")
    for v in verdicts:
        if v.get("scale_contradicts_csv"):
            lines.append(f"- `{v['name']}`: personas say {v.get('bounds')} "
                         f"{v.get('bounds_by_persona')} -- {v['bound_risk']}")
    lines.append("\n## Bounded by something that is not 1\n")
    for v in verdicts:
        if v.get("bounds") == "other_bound":
            lines.append(f"- `{v['name']}`: {v['bound_risk']}")
    lines.append("\n## Bound risk flagged\n")
    for v in verdicts:
        if v.get("bound_risk"):
            lines.append(f"- `{v['name']}`: {v['bound_risk']}")
    lines.append("\n## Answered by no persona\n")
    for v in verdicts:
        if v["n"] == 0:
            lines.append(f"- `{v['name']}`")
    review.write_text("\n".join(lines) + "\n")

    n_move = sum(1 for v in changed if v["consensus"] and v["role"] != "other")
    n_split = sum(1 for v in verdicts if v["role"] and not v["consensus"])
    print(f"\n{len(packs)} parameters, {n_move} consensus moves off their current role, "
          f"{n_split} with no majority")
    print(f"  candidates: {cand}")
    print(f"  review:     {review}")
    print("Nothing was written to parameters/omega_priors.csv.")


def task_discover(args):
    packs = load_packs(args)
    client = _client(args)
    listing = "\n".join(
        f"- {p['name']} ({p['median']:g} {p['units']}): {_truncate(p['notes'], 160)}"
        for p in packs
    )
    out_dir = OUT_DIR / "drivers"
    out_dir.mkdir(parents=True, exist_ok=True)
    proposals = []
    for sample in range(args.samples):
        who = PERSONAS[sample % len(PERSONAS)][0]
        data = call_json(
            client, args, system_prompt(sample, DISCOVER_RUBRIC), listing,
            DISCOVER_SCHEMA, "axis_proposal",
        )
        (out_dir / f"discover_{who}.json").write_text(json.dumps(data, indent=2))
        proposals.append((who, data["axes"]))
        print(f"  [{who}] {len(data['axes'])} axes: "
              f"{', '.join(a['name'] for a in data['axes'])}", file=sys.stderr)

    draft = out_dir / "axes_draft.yaml"
    merged = {"axes": [{"name": a["name"], "description": a["description"],
                        "proposed_by": who, "examples": a["example_parameters"]}
                       for who, ax in proposals for a in ax]}
    draft.write_text(yaml.safe_dump(merged, sort_keys=False, width=88, allow_unicode=True))
    print(f"\n{sum(len(a) for _, a in proposals)} proposals across "
          f"{len(proposals)} personas -> {draft}")
    print(f"Merge and cut them by hand into {AXES_YAML}, then run drivers-assign.")


def task_assign(args):
    if not AXES_YAML.exists():
        sys.exit(f"error: {AXES_YAML} not found; curate it from drivers-discover output first")
    axes = yaml.safe_load(AXES_YAML.read_text())["axes"]
    axes_text = "\n".join(f"  {a['name']}: {a['description']}" for a in axes)
    rubric = ASSIGN_RUBRIC_TEMPLATE.format(axes=axes_text)

    packs = load_packs(args)
    # The two passes were blind to each other, and it showed: E_ref and
    # phi_col_ref came back with zero loadings while the fibrosis axis they
    # belong to was populated 5/5, because nothing told the assignment task that
    # a role pass had just called them patient traits.
    votes_path = OUT_DIR / "role" / "votes.json"
    if votes_path.exists():
        roles = {v["name"]: v["role"] for v in json.loads(votes_path.read_text())}
        n = 0
        for p in packs:
            if roles.get(p["name"]):
                p["elicited_role"] = roles[p["name"]]
                n += 1
        print(f"  carrying role verdicts for {n} of {len(packs)} parameters", file=sys.stderr)
    else:
        print("  warning: no role/votes.json; assignment runs blind to the roles",
              file=sys.stderr)

    client = _client(args)
    raw = OUT_DIR / "drivers" / "raw"
    samples = run_batches(client, args, packs, rubric, ASSIGN_SCHEMA, "axis_loading", raw,
                          network=True)
    verdicts = reconcile_loadings(packs, samples)

    out = OUT_DIR / "drivers"
    (out / "loadings.json").write_text(json.dumps(verdicts, indent=2))

    n_loaded = sum(1 for v in verdicts if v["loadings"])
    contested = [v for v in verdicts if v["contested"]]
    lines = ["# axis loadings: what needs a human", ""]
    lines.append(f"{n_loaded} of {len(verdicts)} parameters loaded on at least one axis.\n")
    lines.append("## Proposed by some personas, dropped for lack of majority\n")
    for v in contested:
        lines.append(f"- `{v['name']}`: {v['votes']} of {v['n']} personas -- {v['reason']}")
    lines.append("\n## Loaded\n")
    for v in verdicts:
        for ld in v["loadings"]:
            lines.append(
                f"- `{v['name']}` {ld['sign']}{ld['strength']} on **{ld['axis']}** "
                f"({ld['support']}) -- {v['reason']}"
            )
    (out / "review.md").write_text("\n".join(lines) + "\n")

    print(f"\n{n_loaded} of {len(verdicts)} parameters loaded, {len(contested)} contested")
    print(f"  loadings: {out / 'loadings.json'}")
    print(f"  review:   {out / 'review.md'}")
    print("Run build-matrix to turn these into a correlation matrix.")


def task_matrix(args):
    path = OUT_DIR / "drivers" / "loadings.json"
    if not path.exists():
        sys.exit(f"error: {path} not found; run drivers-assign first")
    verdicts = json.loads(path.read_text())
    axes = [a["name"] for a in yaml.safe_load(AXES_YAML.read_text())["axes"]]
    names = [r["name"] for r in csv.DictReader(PRIORS_CSV.open())]
    loadings = {v["name"]: v["loadings"] for v in verdicts}

    corr, lam, unknown = build_matrix(names, loadings, axes)
    if unknown:
        print(f"warning: dropped loadings on unlisted axes: {', '.join(unknown)}", file=sys.stderr)

    eig = np.linalg.eigvalsh(corr)
    off = corr[~np.eye(len(names), dtype=bool)]
    out = REPO / "parameters" / "omega_corr.csv"
    with out.open("w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow([""] + names)
        for i, n in enumerate(names):
            w.writerow([n] + [f"{v:.4f}" for v in corr[i]])

    np.savez(
        REPO / "parameters" / "omega_corr.npz",
        names=np.array(names), axes=np.array(axes), loadings=lam, corr=corr,
    )
    print(f"{len(names)} parameters, {len(axes)} axes -> {out}")
    print(f"  min eigenvalue {eig.min():.4f} (positive definite: {eig.min() > 0})")
    print(f"  parameters with any loading: {int((np.abs(lam) > 0).any(axis=1).sum())}")
    print(f"  nonzero off-diagonal entries: {int((np.abs(off) > 1e-9).sum())} of {off.size}")
    print(f"  max |off-diagonal|: {np.abs(off).max():.3f}")


def _client(args):
    key = load_env_key(REPO / ".env", args.key_name)
    personas = ", ".join(PERSONAS[i % len(PERSONAS)][0] for i in range(args.samples))
    print(f"Using {args.key_name}=***{key[-4:]} model={args.model} "
          f"effort={args.reasoning_effort} personas=[{personas}]", file=sys.stderr)
    return OpenAI(api_key=key, timeout=args.timeout, max_retries=args.max_retries)


TASKS = {
    "pack": task_pack,
    "role": task_role,
    "drivers-discover": task_discover,
    "drivers-assign": task_assign,
    "build-matrix": task_matrix,
}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("task", choices=sorted(TASKS))
    ap.add_argument("--model", default="gpt-5.5")
    ap.add_argument("--reasoning-effort", default="medium",
                    choices=["low", "medium", "high"])
    ap.add_argument("--samples", type=int, default=3,
                    help=f"personas to run and reconcile (max {len(PERSONAS)})")
    ap.add_argument("--batch-size", type=int, default=25)
    ap.add_argument("--concurrency", type=int, default=4)
    ap.add_argument("--limit", type=int, help="first N parameters only (smoke test)")
    ap.add_argument("--only", help="comma-separated parameter names")
    ap.add_argument("--key-name", default="OPENAI_API_KEY")
    ap.add_argument("--timeout", type=float, default=600.0)
    ap.add_argument("--max-retries", type=int, default=3)
    args = ap.parse_args()
    if args.samples > len(PERSONAS):
        sys.exit(f"error: only {len(PERSONAS)} personas defined")
    TASKS[args.task](args)


if __name__ == "__main__":
    main()
