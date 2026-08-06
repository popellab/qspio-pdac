#!/usr/bin/env python3
"""Second-opinion pass over submodel targets whose posterior predictive misses.

Sends each badly-fitting component's targets, its CSV priors and its per-observable
fit evidence to the API, and re-fits whatever comes back in an isolated directory
so the edit is accepted on a measurement rather than on the reviewer's say-so.

Nothing under calibration_targets/ is written. Accepted edits land in the work
directory for you to promote.

Usage:
    LOGFIRE_SEND_TO_LOGFIRE=false .venv/bin/python scripts/repair_submodel_targets.py --stage select
    LOGFIRE_SEND_TO_LOGFIRE=false .venv/bin/python scripts/repair_submodel_targets.py --stage review --limit 10
    LOGFIRE_SEND_TO_LOGFIRE=false .venv/bin/python scripts/repair_submodel_targets.py --stage validate
"""

from __future__ import annotations

import argparse
import asyncio
import csv
import inspect
import json
import sys
from dataclasses import asdict
from pathlib import Path

import yaml
from dotenv import load_dotenv

load_dotenv(override=True)

import logfire

logfire.configure()
logfire.instrument_pydantic_ai()

from pydantic import BaseModel, Field
from pydantic_ai import Agent

from maple.core.calibration.submodel_target import SubmodelTarget
from maple.core.model_structure import ModelStructure
from maple.extraction.pipeline import make_model, make_settings
from qsp_inference.submodel import utils as fm_utils
from qsp_inference.submodel.ppc_audit import (
    format_component,
    load_components,
    rank_by_miss,
)
from qsp_inference.submodel.refit_check import compare_edit

REPO = Path(__file__).resolve().parents[1]
SUBMODEL_DIR = REPO / "calibration_targets" / "submodel_targets"
CACHE_DIR = SUBMODEL_DIR / ".compare_cache"
CONFIG = SUBMODEL_DIR / "submodel_config.yaml"
PRIORS_CSV = REPO / "parameters" / "pdac_priors.csv"
MODEL_STRUCTURE = REPO / "model_structure.json"
WORK_DIR = REPO / "work" / "repair_submodel_targets"
GLOB = "*_PDAC_deriv*.yaml"

MODEL = "gpt-5.6"
MAX_RETRIES = 5
CONCURRENCY = 6


# ===========================================================================
# Output schema
# ===========================================================================
class TargetEdit(BaseModel):
    """One rewritten target file."""

    filename: str = Field(description="Target YAML filename, unchanged from the input.")
    what_changed: str = Field(description="The specific fields edited and why.")
    target: SubmodelTarget


class ComponentReview(BaseModel):
    """A reviewer's read of one jointly-fitted component."""

    findings: str = Field(
        description="What you think is going on. Say so plainly if nothing is wrong."
    )
    defect_found: bool
    edits: list[TargetEdit] = Field(
        default_factory=list,
        description="Empty unless you found a concrete defect in a target file.",
    )
    prior_notes: str = Field(
        default="",
        description="Anything about the CSV priors. Advisory only, not applied.",
    )


# ===========================================================================
# Prompt
# ===========================================================================
PROMPT = """\
You are reviewing one component of a Bayesian calibration for a quantitative
systems pharmacology model of pancreatic cancer.

A component is a set of model parameters fitted jointly by MCMC against the
observables of one or more submodel targets. This component's posterior
predictive does not reproduce its own observables well. The chains converged,
so this is not a sampling failure.

We do not have a diagnosis. You are a second pair of eyes. Read the evidence and
tell us what you think, then edit the target files only if you find something
concretely wrong. Plausible causes we have seen before include a forward model
whose asymptotes are assigned to the wrong ends of the curve, a unit conversion
that is off by a constant, an observation code that computes something other
than what the forward model predicts, an `x_input` pointing at the wrong dose,
and sources that genuinely disagree. It is also entirely possible that nothing
is wrong with the target and the data are simply sparse or the CSV prior is
mis-centred. Say so if that is what you conclude.

## How the forward model is evaluated

This is the exact source that turns a structured `forward_model` block into a
prediction. Read the arithmetic rather than the field names, since the names do
not all mean what they suggest.

```python
{forward_model_source}
```

## The targets

{targets}

## The CSV priors on this component's parameters

These are independent priors, mostly rubric defaults rather than derived
quantities. They are what the "prior" columns in the fit evidence were drawn
from.

```
{prior_rows}
```

## Fit evidence

```
{evidence}
```

## Constraints on what you return

- Return the complete target file for anything you edit, not a patch. Preserve
  `target_id`, provenance, source snippets and the rationale prose exactly as
  they are unless the defect is in them.
- Do not change an input's numeric value unless the defect is a unit error, and
  say so explicitly in `what_changed` when you do.
- Do not re-centre a CSV prior onto this target's own data. That data is already
  in the likelihood, and using it in the prior too would count it twice. Widening
  a prior is safe; put any such suggestion in `prior_notes`, which is advisory
  and is not applied automatically.
- If several sources in this component disagree with each other, say which and by
  how much rather than splitting the difference in the forward model.
- If you find no defect, set `defect_found` to false and return no edits.
"""


def forward_model_source() -> str:
    return (
        inspect.getsource(fm_utils._resolve_parameter_role)
        + "\n\n"
        + inspect.getsource(fm_utils._evaluate_structured_model)
    )


def prior_rows_for(params: list[str]) -> str:
    with open(PRIORS_CSV) as fh:
        reader = csv.DictReader(fh)
        header = reader.fieldnames or []
        rows = [r for r in reader if r["name"] in set(params)]
    out = [",".join(header)]
    out += [",".join((r.get(c) or "") for c in header) for r in rows]
    return "\n".join(out)


def targets_block(filenames: list[str]) -> str:
    blocks = []
    for fn in filenames:
        path = SUBMODEL_DIR / fn
        if not path.exists():
            continue
        blocks.append(f"### {fn}\n\n```yaml\n{path.read_text()}\n```")
    return "\n\n".join(blocks)


# ===========================================================================
# Stages
# ===========================================================================
def select(limit: int | None, only: set[str] | None) -> list:
    """Components whose posterior predictive misses at least one observable."""
    comps = load_components(CACHE_DIR, PRIORS_CSV)
    comps = [c for c in comps if c.coverage < 1.0]
    if only:
        comps = [c for c in comps if set(c.params) & only]
    comps = rank_by_miss(comps)
    return comps[:limit] if limit else comps


async def review(comp, agent: Agent, sem: asyncio.Semaphore) -> ComponentReview | None:
    out_dir = WORK_DIR / comp.component
    out_dir.mkdir(parents=True, exist_ok=True)
    cached = out_dir / "review.json"
    if cached.exists():
        print(f"  [{comp.component}] CACHED")
        return ComponentReview.model_validate(json.loads(cached.read_text()))

    prompt = PROMPT.format(
        forward_model_source=forward_model_source(),
        targets=targets_block(comp.targets),
        prior_rows=prior_rows_for(comp.params),
        evidence=format_component(comp),
    )
    (out_dir / "prompt.md").write_text(prompt)

    async with sem:
        try:
            result = await agent.run(prompt)
        except Exception as e:
            print(f"  [{comp.component}] ERROR {type(e).__name__}: {str(e)[:160]}")
            return None

    out = result.output
    cached.write_text(out.model_dump_json(indent=2))
    for edit in out.edits:
        (out_dir / edit.filename).write_text(
            yaml.safe_dump(
                edit.target.model_dump(mode="json", exclude_none=True),
                sort_keys=False,
                width=4096,
            )
        )
    verdict = f"{len(out.edits)} edit(s)" if out.defect_found else "no defect"
    print(f"  [{comp.component}] {', '.join(comp.params)[:44]}: {verdict}")
    return out


def validate(comp) -> dict | None:
    """Schema-check the edits, then re-fit with and without them.

    Both fits run in the same isolated directory over the same target set, so
    the only difference between them is the edit.
    """
    out_dir = WORK_DIR / comp.component
    review_path = out_dir / "review.json"
    if not review_path.exists():
        return None
    result = ComponentReview.model_validate(json.loads(review_path.read_text()))
    if not result.edits:
        return {"component": comp.component, "state": "no_edits"}

    ms = ModelStructure.from_json(MODEL_STRUCTURE)
    for edit in result.edits:
        edited = out_dir / edit.filename
        try:
            SubmodelTarget.model_validate(
                yaml.safe_load(edited.read_text()), context={"model_structure": ms}
            )
        except Exception as e:
            print(f"  [{comp.component}] schema FAIL on {edit.filename}: {str(e)[:200]}")
            return {"component": comp.component, "state": "schema_fail",
                    "error": str(e)[:2000]}

    cmp_ = compare_edit(
        target_dir=SUBMODEL_DIR,
        filenames=comp.targets,
        edits={e.filename: out_dir / e.filename for e in result.edits},
        priors_csv=PRIORS_CSV,
        config_path=CONFIG,
        params=set(comp.params),
        glob_pattern=GLOB,
    )
    before, after = asdict(cmp_.before), asdict(cmp_.after)
    record = {
        "component": comp.component,
        "params": comp.params,
        "targets": comp.targets,
        "state": "improved" if cmp_.improved else "not_improved",
        "before": before,
        "after": after,
        "target_set": cmp_.target_set,
        "files": [e.filename for e in result.edits],
    }
    (out_dir / "validation.json").write_text(json.dumps(record, indent=2))
    print(
        f"  [{comp.component}] {record['state']}: coverage "
        f"{before['coverage']:.2f} -> {after['coverage']:.2f}, worst "
        f"{before['worst_log10']:.2f} -> {after['worst_log10']:.2f} decades"
    )
    return record


# ===========================================================================
# Entry point
# ===========================================================================
async def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--stage", choices=("select", "review", "validate", "all"),
                    default="select")
    ap.add_argument("--limit", type=int, default=None,
                    help="Review only the N worst components.")
    ap.add_argument("--params", default=None,
                    help="Comma-separated parameter names to restrict to.")
    ap.add_argument("--model", default=MODEL)
    ap.add_argument("--concurrency", type=int, default=CONCURRENCY)
    args = ap.parse_args()

    only = set(args.params.split(",")) if args.params else None
    comps = select(args.limit, only)
    WORK_DIR.mkdir(parents=True, exist_ok=True)

    print(f"{len(comps)} components with an uncovered observable, worst first\n")
    print(f"{'component':<18} {'cov':>5} {'worst':>7}  parameters")
    for c in comps:
        print(f"{c.component:<18} {c.coverage:>5.2f} "
              f"{abs(c.worst.log10_ratio):>7.2f}  {', '.join(c.params)[:50]}")
    (WORK_DIR / "worklist.json").write_text(json.dumps(
        [{"component": c.component, "params": c.params, "targets": c.targets,
          "coverage": c.coverage, "worst_log10": abs(c.worst.log10_ratio)}
         for c in comps], indent=2))

    if args.stage == "select":
        return 0

    if args.stage in ("review", "all"):
        print(f"\nreviewing {len(comps)} components with {args.model}\n")
        agent = Agent(
            make_model(args.model),
            output_type=ComponentReview,
            model_settings=make_settings(),
            retries=MAX_RETRIES,
        )
        sem = asyncio.Semaphore(args.concurrency)
        await asyncio.gather(*(review(c, agent, sem) for c in comps))

    if args.stage in ("validate", "all"):
        # Refits are CPU bound and each one runs two MCMC passes, so they go
        # one at a time rather than alongside the API calls.
        print("\nvalidating\n")
        records = [r for r in (validate(c) for c in comps) if r]
        (WORK_DIR / "validation.json").write_text(json.dumps(records, indent=2))
        counts: dict[str, int] = {}
        for r in records:
            counts[r["state"]] = counts.get(r["state"], 0) + 1
        print("\n" + ", ".join(f"{k}={v}" for k, v in sorted(counts.items())))

    return 0


if __name__ == "__main__":
    sys.exit(asyncio.run(main()))
