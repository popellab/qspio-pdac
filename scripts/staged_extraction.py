# ruff: noqa
# pyrefly: ignore-all-errors
# pyright: reportGeneralIssues=false
#!/usr/bin/env python3
"""
Staged submodel target extraction pipeline.

Three-stage workflow with human touchpoints between stages:

  Stage 1 (lit-search):  Parameter info → web search → ranked DOIs per parameter
  Stage 2 (extract):     Paper PDFs → extracted inputs (or "needs digitization" flags)
  Stage 3 (complete):    Digitized data → finished SubmodelTarget YAMLs

Usage:
    python scripts/staged_extraction.py
"""

import asyncio
import csv
import json
import sys
from pathlib import Path
from functools import partial

import logfire

logfire.configure()
logfire.instrument_pydantic_ai()

from maple.extraction import (
    collect_missing_pdfs,
    make_agents,
    run_assess,
    run_complete,
    run_derivation_review,
    run_lit_search,
    run_plan_review,
    run_stage,
    run_validate,
    summarize_digitizations,
    write_assessment_report,
    write_dois_md,
)


# ===========================================================================
# Config — edit these paths before running
# ===========================================================================

TARGETS_CSV = Path("notes/targets.csv")
MODEL_STRUCTURE = Path("model_structure.json")
MODEL_CONTEXT = Path("model_context.txt")
WORK_DIR = Path("work/staged_extraction")
ZOTERO_STORAGE = Path("~/Zotero/storage").expanduser()
PRIORS_CSV = Path("parameters/pdac_priors.csv")
MODEL = "gpt-5.1"
MAX_RETRIES = 7
TARGET_RANGE = (0, 20)  # (start, end) indices from targets CSV — set end=None for all


# ===========================================================================
# 0. Setup
# ===========================================================================

if not Path.exists(TARGETS_CSV):
    print(f"Error: {TARGETS_CSV} not found", file=sys.stderr)
    sys.exit(1)

WORK_DIR.mkdir(parents=True, exist_ok=True)

model_context = MODEL_CONTEXT.read_text().strip()

all_targets = []
with open(TARGETS_CSV, encoding="utf-8") as f:
    for row in csv.DictReader(f):
        all_targets.append(row)

start, end = TARGET_RANGE
batch = all_targets[start:end]

targets = []
for i, row in enumerate(batch, start=start):
    t = {
        "idx": i,
        "target_id": row["target_id"],
        "parameters": row["parameters"],
        "notes": row.get("notes", ""),
        "cancer_type": row.get("cancer_type", ""),
    }
    t["dir"] = WORK_DIR / t["target_id"]
    t["dir"].mkdir(parents=True, exist_ok=True)
    targets.append(t)
    print(f"  [{i}] {t['target_id']} ({t['parameters']})")
print()

lit_search_agent, assess_agent, plan_review_agent, complete_agent, derivation_review_agent = make_agents(MODEL, MAX_RETRIES)


# ===========================================================================
# Run pipeline — stages in sequence, targets in parallel via as_completed
# ===========================================================================

# Stage 1: Literature search (parallel)
print("=" * 60)
print(f"Stage 1: Literature Search ({len(targets)} targets)")
print("=" * 60)

_lit_search = partial(run_lit_search, lit_search_agent=lit_search_agent, model_context=model_context, model_structure_path=MODEL_STRUCTURE)
await run_stage(_lit_search, targets, "lit search")

# Re-read from disk (as_completed returns in arbitrary order)
lit_results = []
for t in targets:
    with open(t["dir"] / "lit_search_results.json") as f:
        lit_results.append(json.load(f))

# Stage 1b: Write combined DOIs file
print("\n" + "=" * 60)
print("Stage 1b: DOIs for Zotero")
print("=" * 60)

write_dois_md(targets, lit_results, WORK_DIR / "dois.md")

# Stage 1c: Fetch PDFs from Zotero (interactive)
collect_missing_pdfs(targets, lit_results, ZOTERO_STORAGE)

# Stage 2: Assess papers (parallel)
print("\n" + "=" * 60)
print(f"Stage 2: Assess Papers ({len(targets)} targets)")
print("=" * 60)

_assess = partial(run_assess, assess_agent=assess_agent, model_context=model_context, model_structure_path=MODEL_STRUCTURE, priors_csv=PRIORS_CSV)
await run_stage(_assess, targets, "assess")

# Write assessment reports + digitization READMEs
for t in targets:
    ap = t["dir"] / "assessment.json"
    if ap.exists():
        with open(ap) as f:
            write_assessment_report(t, json.load(f))

# Stage 2b: Plan review (single call, all targets)
print("\n" + "=" * 60)
print("Stage 2b: Plan Review")
print("=" * 60)

await run_plan_review(targets, WORK_DIR, plan_review_agent, TARGETS_CSV)

# Regenerate digitization summary after any plan swaps
summarize_digitizations(WORK_DIR)

# Stage 3: Assemble SubmodelTarget YAMLs (parallel)
print("\n" + "=" * 60)
print(f"Stage 3: Assemble SubmodelTarget YAMLs ({len(targets)} targets)")
print("=" * 60)

_complete = partial(run_complete, complete_agent=complete_agent, model_context=model_context, model_structure_path=MODEL_STRUCTURE, priors_csv=PRIORS_CSV, work_dir=WORK_DIR)
await run_stage(_complete, targets, "complete")

# Stage 3b: Derivation review (single call, all targets)
print("\n" + "=" * 60)
print("Stage 3b: Derivation Review")
print("=" * 60)

await run_derivation_review(targets, WORK_DIR, derivation_review_agent)

# Stage 3c: Validate (sequential — MCMC is CPU-bound)
print("\n" + "=" * 60)
print("Stage 3c: Validate SubmodelTargets")
print("=" * 60)

for t in targets:
    run_validate(t, model_structure_path=MODEL_STRUCTURE, priors_csv=PRIORS_CSV)

print(f"\nDone. {len(targets)} targets processed.")
