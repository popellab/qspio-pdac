#!/usr/bin/env python3
"""A panel of independent models proposing mechanism fixes for the VPop misfit.

Same instrument as ``cross_model_audit.py`` and the same bundle -- one call per
lens instead of one call, and the misfit evidence carried alongside the code. The
lenses come from ``generate_llm_elicitations.sh``: eight substantive expert
framings rather than eight rephrasings, since a rephrasing returns the same
answer in a different order.

Every proposal has to predict which of the 132 corpus rows it moves and in which
direction. One that predicts nothing cannot be screened and is not worth reading;
one that names a parameter is scored against the Jacobian by
``workflows/campaign/recentre_screen.py`` in seconds, with no refit.

    python scripts/mechanism_fix_panel.py --evidence notes/.../evidence.md
    python scripts/mechanism_fix_panel.py --dry-run          # print, spend nothing
    python scripts/mechanism_fix_panel.py --lenses 0 3 5     # a subset
"""
from __future__ import annotations

import argparse
import datetime as _dt
import json
import re
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from cross_model_audit import (  # noqa: E402
    BUNDLE_FILES,
    build_bundle,
    load_env_key,
)

REPO = Path(__file__).resolve().parent.parent

# parameters_PDAC.m is deliberately NOT here. It carries SimBiology defaults, and
# 176 of the 271 parameters are shadowed by a stage-1 posterior before the model is
# ever run -- k_CD8_T_pro reads 0.05 there and 0.1196 live. Handing a reviewer the
# .m magnitudes to reason about would be handing them the wrong numbers. The
# composite table below is what the model is actually run at.
EXTRA_FILES = [
    "core/generated/observables.py",   # h_r: species -> readouts, the denominators
    # The rows the fit misses, so a reviewer can check what each source actually
    # reported against what the model composes for it. The four fold-change
    # targets that used to sit here were retired as a ratio pathology. What is
    # bundled instead is the pair the live question turns on: the rows whose
    # denominator is nucleated_total_T against the density rows that share their
    # numerator, plus the same-timepoint lineages that are NOT missed.
    "calibration_targets/baseline_no_treatment/cd8_pct_baseline_li2022_PDAC_deriv001.yaml",
    "calibration_targets/baseline_no_treatment/cd8gzmb_pct_baseline_li2022_PDAC_deriv001.yaml",
    "calibration_targets/baseline_no_treatment/treg_fraction_baseline_PDAC_deriv001.yaml",
    "calibration_targets/baseline_no_treatment/cd8_density_baseline_jansen2021_dog1neg.yaml",
    "calibration_targets/gvax_neoadjuvant/cd8_pct_nonLA_gvax_d21_PDAC_deriv001.yaml",
    "calibration_targets/gvax_neoadjuvant/treg_pct_nonLA_gvax_d21_PDAC_deriv001.yaml",
    "calibration_targets/gvax_neoadjuvant/cd4_pct_nonLA_gvax_d21_PDAC_deriv001.yaml",
]

BUNDLE = [f for f in BUNDLE_FILES if not f.endswith("parameters_PDAC.m")]

LENSES = [
    ("tcell", "a tumour immunologist who runs a wet lab on T cell biology in "
     "pancreatic cancer, working from flow cytometry and scRNA-seq of "
     "tumour-infiltrating lymphocytes. You think in phenotypes, activation "
     "states and exhaustion programmes, and you know what CD8 expansion after "
     "a vaccine actually looks like in a resection specimen."),
    ("treg", "a regulatory T cell specialist. You know the difference between "
     "thymic and peripherally induced Treg, what FOXP3 staining does and does "
     "not count, and how Treg fraction is defined differently across papers "
     "(of CD4, of CD3, of nucleated cells). You are alert to denominator "
     "errors above all else."),
    ("kinetics", "a pharmacometrician who thinks in timescales and turnover. "
     "You ask what the model's implied doubling time, half-life and time to "
     "steady state are for each compartment, and whether a 21-day readout is "
     "being taken before or after the transient the model actually produces."),
    ("stroma", "a stromal biologist specialising in CAFs and tumour ECM, expert "
     "in iCAF/myCAF/apCAF subtypes and collagen remodelling. You are alert to "
     "how stromal exclusion gates T cell infiltration and how a desmoplastic "
     "compartment can dominate a density denominator."),
    ("myeloid", "a myeloid cell biologist working on TAMs and MDSCs. You know "
     "macrophage polarisation and innate suppression in PDAC, and you are "
     "alert to myeloid compartments silently absorbing or releasing the "
     "cytokines that drive a T cell response."),
    ("trialist", "a clinical oncologist who ran neoadjuvant GVAX trials in "
     "PDAC and has read the correlative biopsy work first-hand. You know what "
     "these papers' mIHC panels actually counted, what 'percent of all "
     "nucleated cells' means on a real slide, how a resection specimen differs "
     "from an EUS-FNB biopsy, and how much of a reported change is real."),
    ("numerics", "a computational systems biologist who builds and debugs "
     "these ODE systems. You look for sign errors, wrong-compartment targets, "
     "double-counted fluxes, saturating terms operating far from their Hill "
     "midpoint, and comments that contradict the installed rate law."),
    ("identifiability", "a statistician working on identifiability in "
     "mechanistic models. You are sceptical that a misfit is a mechanism "
     "error at all; you look first for a structurally non-identified "
     "combination, a scale or denominator convention mismatch between model "
     "and datum, and parameters that trade off exactly."),
    ("scaling", "a comparative oncologist who works across mouse models, "
     "organoids and human tissue. You are alert to parameters carried over "
     "from murine studies without rescaling, and to per-cell rates that do "
     "not survive the change in tumour size and timescale."),
    ("skeptic", "a reviewer whose job is to falsify the owner's framing. You "
     "assume the stated diagnosis is wrong and look for the boring "
     "explanation: a unit error, a denominator mismatch, a quantile "
     "convention, a readout composed from the wrong species, or a target "
     "whose extracted value does not match its source paper."),
]

SYSTEM_PROMPT = (
    "You are a quantitative systems pharmacology modeller diagnosing why a "
    "PDAC immunotherapy model cannot reproduce its calibration corpus. You "
    "reason from the reaction-rate code and the supplied quantitative "
    "evidence, not from prose. You never fabricate citations. You would "
    "rather return three proposals that can be tested than ten that cannot."
)

PROMPT = """\
You are one of ten independent reviewers, each given the same evidence through a
different lens. Yours is: **you are {persona}**

Reason from your own expertise. Do not try to cover the other lenses' ground.

## The situation

A hierarchical virtual-population fit of a QSPIO-PDAC SimBiology model cannot
reproduce its own calibration corpus. The inference machinery has been cleared:
on data generated from the model's own prior, the fit recovers the true
parameters with 88% coverage of nominal 90% intervals and R-hat 1.00. The
surrogate has also been cleared: correcting for its measured
emulator-minus-simulator offset changes the total misfit by under 2%. On the
real corpus the fit misses by a factor of five to six against that null.

The misfit has a specific shape, and it is not what it was assumed to be. The
model's population **centres** are largely correct -- lymphocyte densities from
four independent studies come back at 0.95 to 1.19 of observed -- while its
population **spread** is two to three times wider than any study reports. The
dominant question is therefore not "why is the model in the wrong place" but
"why is the model's patient-to-patient variation so much larger than reality".
One lineage, CD8 measured against the model's all-nucleated-cells denominator,
is separately and much more wrong, and section 4 isolates it to the denominator.

So the mechanism is wrong. Your job is to say how.

{evidence}

## The bundled code

Each `addreaction(...)` / `set(reaction,'ReactionRate',...)` / `addrule(...)`
defines a mechanism. The C++ simulator that produced the data above is
auto-generated from this model via SBML, so this code is the ground truth and not
a description of it.

`core/generated/observables.py` holds `h_r`, which composes species into the
readouts the corpus rows are computed from. If a fraction is wrong while the
corresponding density is right, the answer is in there.

`prior_table.csv` is the operating point. **Do not read magnitudes off
`parameters_PDAC.m`** -- it is not bundled, because it carries SimBiology
defaults that 176 of the 271 parameters override before the model is run. The
`source` column says which layer set each number: `submodel_posterior` means a
stage-1 fit to external in-vitro data shadowed the base CSV value.

The failing targets' own YAMLs are bundled too, so you can check what each source
actually reported -- its assay, its denominator, its quantity kind -- against what
the model composes for it.

## You can run code

A Python sandbox is available. The most useful thing the previous investigation
did was write a small self-contained ODE of one subsystem and analyse it: that is
how the CD8 fixed point below was found. Do the same for whatever subsystem your
lens cares about. Transcribe the rate laws out of the bundled modules, put the
live values from `prior_table.csv` in, and find out what the subsystem does --
fixed points, stability, where a branch appears, how a readout responds across a
parameter's prior range. A claim you have run is worth more here than one you
have reasoned to, and a proposal you have tested in a reduction is the most
valuable thing you can return.

## What to return

Two kinds of proposal, and nothing that is neither.

**RE-CENTRING** -- a named parameter whose prior centre is wrong, with a
direction and a magnitude in prior standard deviations. These are screened
against the model's Jacobian in seconds, so propose freely, but name a real
parameter from `parameters_PDAC.m` and say which rows you expect to move.

**STRUCTURAL** -- a rate law, driver, compartment or missing term that is wrong.
Quote the offending expression.

Structural proposals split by cost, and saying which yours is makes it far more
likely to be acted on:

- A change to an **observable, denominator, aggregate or unit** -- anything in
  `aggregate_observables_module.m`, `observables.py`, or a target's own readout
  composition -- is testable in minutes, because the surrogate is unaffected.
- A change to a **rate law or species** invalidates the neural emulator and
  costs a full re-simulation and retraining campaign. These are batched, so
  propose them only if you would defend them, and say what evidence would
  falsify yours before that cost is paid.

For every proposal, state which of the named corpus rows it moves and in which
direction. **A proposal that predicts no row movement will be discarded unread.**
Say so explicitly if you believe a stated misfit is not a mechanism problem at
all -- a denominator, unit, or quantile-convention mismatch is a finding, and the
most valuable one if true, because it is cheap to check.

Write your reasoning as prose first. Then end with a single fenced ```json block,
and nothing after it:

```json
{{
  "lens": "{tag}",
  "recentre": [
    {{"parameter": "k_...", "step_prior_sd": -1.5,
      "rows": ["cd8_fc_nonLA_gvax_d21", "..."], "direction": "down",
      "why": "one sentence", "confidence": "high|medium|low"}}
  ],
  "structural": [
    {{"id": "S1", "file": "core/modules/...", "quote": "the rate expression",
      "defect": "what is wrong", "fix": "what to change",
      "rows": ["..."], "severity": "high|medium|low"}}
  ],
  "not_a_mechanism_problem": [
    {{"row": "...", "claim": "why this is a convention/unit/denominator issue",
      "how_to_check": "..."}}
  ]
}}
```

=== BUNDLED MODEL CODE ===

{bundle}
"""


def extract_json(text: str):
    """The last fenced json block, which is where the schema says it lives."""
    blocks = re.findall(r"```json\s*(.*?)```", text, re.S)
    for raw in reversed(blocks):
        try:
            return json.loads(raw)
        except json.JSONDecodeError:
            continue
    return None


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--evidence", type=Path, required=True,
                    help="markdown file of the misfit evidence, pasted verbatim")
    ap.add_argument("--out", type=Path,
                    default=REPO / "notes/model/mechanism_fix_panel")
    ap.add_argument("--model", default="gpt-5.5")
    ap.add_argument("--reasoning-effort", default="xhigh",
                    choices=["none", "minimal", "low", "medium", "high", "xhigh"])
    ap.add_argument("--key-name", default="OPENAI_API_KEY")
    ap.add_argument("--env", type=Path, default=REPO / ".env")
    ap.add_argument("--lenses", nargs="*", type=int, default=None,
                    help="indices into LENSES; default all")
    ap.add_argument("--poll", type=float, default=30.0)
    ap.add_argument("--max-wait", type=float, default=7200.0)
    ap.add_argument("--dry-run", action="store_true")
    a = ap.parse_args()

    if not a.evidence.exists():
        sys.exit(f"error: {a.evidence} not found")
    evidence = a.evidence.read_text()
    print(f"evidence: {len(evidence):,} bytes from {a.evidence}", file=sys.stderr)

    # The live prior, regenerated here rather than trusted from a stale copy.
    table = a.out.parent / "prior_table.csv"
    table.parent.mkdir(parents=True, exist_ok=True)
    import subprocess
    subprocess.run([sys.executable, str(REPO / "scripts/dump_prior_table.py"),
                    "--out", str(table)], check=True)
    bundle = build_bundle(BUNDLE + EXTRA_FILES
                          + [str(table.relative_to(REPO))])
    picked = LENSES if a.lenses is None else [LENSES[i] for i in a.lenses]
    prompts = {tag: PROMPT.format(persona=persona, evidence=evidence,
                                  bundle=bundle, tag=tag)
               for tag, persona in picked}

    stamp = _dt.datetime.now().strftime("%Y%m%d_%H%M%S")
    out = a.out / stamp
    out.mkdir(parents=True, exist_ok=True)
    for tag, text in prompts.items():
        (out / f"prompt_{tag}.md").write_text(text)
    print(f"{len(prompts)} prompts, {len(next(iter(prompts.values()))):,} bytes "
          f"each, written to {out}", file=sys.stderr)
    if a.dry_run:
        print("dry run, nothing sent", file=sys.stderr)
        return

    from openai import OpenAI

    client = OpenAI(api_key=load_env_key(a.env, a.key_name), timeout=600.0,
                    max_retries=2)

    # Submit every lens first, then poll. Server-side, so a client timeout or a
    # dead process loses nothing: the ids are on disk before the first poll.
    ids = {}
    for tag, text in prompts.items():
        resp = client.responses.create(
            model=a.model, background=True,
            reasoning={"effort": a.reasoning_effort},
            # So a reviewer can build and run its own reduction of the subsystem
            # it is reasoning about. The alternative was to bundle a toy we wrote,
            # which would have made our transcription of the rate laws everyone's
            # starting point, and our error if it were wrong.
            tools=[{"type": "code_interpreter", "container": {"type": "auto"}}],
            input=[{"role": "system", "content": SYSTEM_PROMPT},
                   {"role": "user", "content": text}])
        ids[tag] = resp.id
        print(f"  submitted {tag}: {resp.id}", file=sys.stderr)
    (out / "ids.json").write_text(json.dumps(ids, indent=2))

    pending, t0 = dict(ids), time.time()
    while pending and time.time() - t0 < a.max_wait:
        time.sleep(a.poll)
        for tag, rid in list(pending.items()):
            r = client.responses.retrieve(rid)
            if r.status in ("queued", "in_progress"):
                continue
            del pending[tag]
            if r.status != "completed":
                print(f"  {tag}: {r.status}", file=sys.stderr)
                (out / f"FAILED_{tag}.txt").write_text(str(r))
                continue
            (out / f"response_{tag}.md").write_text(r.output_text)
            parsed = extract_json(r.output_text)
            if parsed is None:
                print(f"  {tag}: completed but no parsable json block",
                      file=sys.stderr)
            else:
                (out / f"proposals_{tag}.json").write_text(
                    json.dumps(parsed, indent=2))
                print(f"  {tag}: {len(parsed.get('recentre', []))} re-centring, "
                      f"{len(parsed.get('structural', []))} structural, "
                      f"{len(parsed.get('not_a_mechanism_problem', []))} "
                      f"not-a-mechanism", file=sys.stderr)
            print(f"  {tag} done, {len(pending)} left "
                  f"({time.time() - t0:.0f}s)", file=sys.stderr)
    if pending:
        print(f"still pending after {a.max_wait:.0f}s: {list(pending)}. "
              f"The ids are in {out}/ids.json; re-poll rather than re-submit.",
              file=sys.stderr)

    # Every named parameter, ready to paste at recentre_screen.py --propose.
    props = []
    for f in sorted(out.glob("proposals_*.json")):
        for r in json.loads(f.read_text()).get("recentre", []):
            if r.get("parameter") and r.get("step_prior_sd") is not None:
                props.append(f"{r['parameter']}:{r['step_prior_sd']:+g}")
    if props:
        (out / "propose.txt").write_text(" ".join(sorted(set(props))))
        print(f"\n{len(set(props))} distinct re-centrings -> {out}/propose.txt",
              file=sys.stderr)


if __name__ == "__main__":
    main()
