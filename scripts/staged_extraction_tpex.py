# ruff: noqa
# pyrefly: ignore-all-errors
# pyright: reportGeneralIssues=false
#!/usr/bin/env python3
"""
Tpex / vicinity-effector submodel extraction (5 targets from notes/targets.csv).

A focused, phase-gated wrapper around the maple staged-extraction pipeline for the
open Tpex / CD137 / vicinity-effector cluster:

    phi_vic_kill, k_vic_decay, k_CD137_reinvig, k_pex_death, k_pex_diff

Differences from scripts/staged_extraction.py (which is currently configured for the
cal-targets expansion task and is left untouched):
  - submodel mode, hard-filtered to the 5 target_ids above
  - runs against a WORK-DIR COPY of the 5 rows so plan-review RERUN-note appends never
    mutate the master notes/targets.csv queue
  - OpenAI gpt-5.6 (maple routes all extraction through the OpenAI Responses API)
  - PHASE-GATED via the STAGE env var, with hard stops at the two human touchpoints:

        STAGE=litsearch  (default)  Stage 1 lit search + 1b DOIs, then STOP.
                                    -> YOU: import work/staged_extraction_tpex/dois.md
                                       into Zotero and download the PDFs.
        STAGE=assess                Stage 2 assess + 2b plan review + digitization
                                    summary, then STOP.
                                    -> YOU: digitize any figures flagged in
                                       work/staged_extraction_tpex/digitization_summary.md
                                       into work/staged_extraction_tpex/<target>/digitized/<tag>/<fig>.csv
        STAGE=extract               Stage 3 assemble + 3b deriv review + 3c validate,
                                    auto-promoting passers to
                                    calibration_targets/submodel_targets/.

  The interactive collect_missing_pdfs() step is intentionally skipped — the human does
  the PDF download from dois.md. Every stage caches to disk, so re-running a later STAGE
  transparently reuses the earlier stages' cached results.

Usage:
    .venv/bin/python scripts/staged_extraction_tpex.py                 # STAGE=litsearch
    STAGE=assess  .venv/bin/python scripts/staged_extraction_tpex.py
    STAGE=extract .venv/bin/python scripts/staged_extraction_tpex.py
"""

import asyncio
import csv
import json
import os
import sys
from functools import partial
from pathlib import Path

from dotenv import load_dotenv

load_dotenv(override=True)

import logfire

logfire.configure()
logfire.instrument_pydantic_ai()

from maple.extraction import (
    apply_lit_search_reruns,
    apply_plan_swaps,
    fetch_pdfs,
    make_agents,
    report_digitization_preflight,
    run_assess,
    run_complete,
    run_derivation_review,
    run_lit_search,
    run_plan_review,
    run_stage,
    run_validate_all,
    summarize_digitizations,
    write_assessment_report,
    write_dois_md,
)

# ===========================================================================
# Config
# ===========================================================================
TARGET_KIND = "submodel"
MASTER_CSV = Path("notes/targets.csv")
# Batch disposition (2026-07-15, after Phase 3 assemble + derivation review):
#   phi_vic_kill   -> PROMOTED, then REFORMULATED by hand (percent-ratio -> killing-
#                     hazard ratio, log-scale center/spread, timecourse->endpoint_pair).
#                     Done; excluded here so a re-run can't clobber the hand edits.
#   k_vic_decay    -> REJECTED (Ladell2008 DNA-label washout is process+state mismatched
#                     to CD8_vic phenotype reversion). Pulled from promoted dir.
#   k_CD137_reinvig-> Retargeted to `cd137_tpex_dynamics` in the CD137 fate-split WORKTREE
#                     (feature/cd137-tpex-refactor); handled there, not in this batch.
#   k_pex_death    -> NOT a submodel target. Absolute progenitor death is not identifiable
#                     from an Annexin snapshot (identifies only death*visibility-time, tau
#                     unmeasured); the joint `pex_lineage_dynamics` attempt was REJECTED 3x
#                     in derivation review. Set in parameters_PDAC.m as 0.27*k_CD8_exh_death
#                     (=0.041) from the Fig3f flow/odds ratio.
#   k_pex_diff     -> DONE. Hand-built effective-conversion-rate target from Miller Fig4e
#                     transfer (~0.094/day, 95% band 0.059-0.151 from DP allocation) after
#                     the joint/agent path over-reached. File k_pex_diff_PDAC_deriv001.yaml.
#
# BATCH COMPLETE. This runner is retained for provenance; nothing left to extract. Do NOT
# re-run STAGE=extract expecting new targets -- the two survivors (phi_vic_kill, k_pex_diff)
# are hand-maintained and would be clobbered by an agent regen if their work-dir YAMLs were
# removed. TARGET_IDS kept non-empty only so the module loads without error.
TARGET_IDS = [
    "cd137_tpex_dynamics",
]
WORK_DIR = Path("work/staged_extraction_tpex")
TARGETS_CSV = WORK_DIR / "tpex_targets.csv"  # work-dir copy of the 5 rows (isolated)
MODEL_STRUCTURE = Path("model_structure.json")
MODEL_CONTEXT = Path("model_context.txt")
ZOTERO_STORAGE = Path("~/Zotero/storage").expanduser()
PRIORS_CSV = Path("parameters/pdac_priors.csv")
MODEL = "gpt-5.6"
MAX_RETRIES = 7

STAGE = os.environ.get("STAGE", "litsearch").strip().lower()
_VALID_STAGES = ("litsearch", "assess", "extract")
if STAGE not in _VALID_STAGES:
    print(f"Error: STAGE must be one of {_VALID_STAGES}, got {STAGE!r}", file=sys.stderr)
    sys.exit(1)


# ===========================================================================
# 0. Setup — build the isolated 5-row CSV, load targets, create agents
# ===========================================================================
def build_targets_csv() -> None:
    if not MASTER_CSV.exists():
        print(f"Error: {MASTER_CSV} not found", file=sys.stderr)
        sys.exit(1)
    with open(MASTER_CSV, encoding="utf-8") as f:
        reader = csv.DictReader(f)
        fieldnames = reader.fieldnames
        by_id = {r["target_id"]: r for r in reader}
    missing = [tid for tid in TARGET_IDS if tid not in by_id]
    if missing:
        print(f"Error: target_ids not in {MASTER_CSV}: {missing}", file=sys.stderr)
        sys.exit(1)
    WORK_DIR.mkdir(parents=True, exist_ok=True)
    # Preserve any RERUN notes already appended to the work copy on a prior pass.
    if TARGETS_CSV.exists():
        with open(TARGETS_CSV, encoding="utf-8") as f:
            existing = {r["target_id"]: r for r in csv.DictReader(f)}
        for tid in TARGET_IDS:
            if tid in existing and existing[tid].get("notes"):
                by_id[tid]["notes"] = existing[tid]["notes"]
    with open(TARGETS_CSV, "w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        for tid in TARGET_IDS:
            writer.writerow(by_id[tid])


build_targets_csv()

model_context = MODEL_CONTEXT.read_text().strip()

targets = []
with open(TARGETS_CSV, encoding="utf-8") as f:
    for i, row in enumerate(csv.DictReader(f)):
        t = {**row, "idx": i}
        t["dir"] = WORK_DIR / t["target_id"]
        t["dir"].mkdir(parents=True, exist_ok=True)
        targets.append(t)
        print(f"  [{i}] {t['target_id']} ({t['parameters']})")
print()

lit_search_agent, assess_agent, plan_review_agent, complete_agent, derivation_review_agent = make_agents(
    MODEL, MAX_RETRIES, target_kind=TARGET_KIND
)

_AUXILIARY_CONFIG_PATH = Path("auxiliary_config.yaml")
_aux_kwargs = {"auxiliary_config_path": _AUXILIARY_CONFIG_PATH if _AUXILIARY_CONFIG_PATH.exists() else None}


async def main() -> None:
    # -----------------------------------------------------------------------
    # Stage 1: Literature search  (+ 1b: combine DOIs)
    # -----------------------------------------------------------------------
    print("=" * 60)
    print(f"Stage 1: Literature Search ({len(targets)} targets)  [model={MODEL}]")
    print("=" * 60)

    _lit_search = partial(
        run_lit_search,
        lit_search_agent=lit_search_agent,
        model_context=model_context,
        model_structure_path=MODEL_STRUCTURE,
        target_kind=TARGET_KIND,
        **_aux_kwargs,
    )
    await run_stage(_lit_search, targets, "lit search")

    lit_results = []
    for t in targets:
        with open(t["dir"] / "lit_search_results.json") as f:
            lit_results.append(json.load(f))

    print("\n" + "=" * 60)
    print("Stage 1b: DOIs for Zotero")
    print("=" * 60)
    write_dois_md(targets, lit_results, WORK_DIR / "dois.md")

    # Stage 1c (non-interactive): match PDFs from Zotero storage into each
    # target's papers/ dir. This is the part of collect_missing_pdfs() that
    # actually populates the papers assess reads — the interactive browser /
    # add-by-identifier loop is intentionally skipped (the human downloads the
    # PDFs from dois.md instead). Missing PDFs are reported, not fetched.
    print("\n" + "=" * 60)
    print("Stage 1c: Fetch PDFs from Zotero (non-interactive)")
    print("=" * 60)
    for t, lr in zip(targets, lit_results):
        missing = fetch_pdfs(lr.get("candidates", []), t["dir"] / "papers", ZOTERO_STORAGE)
        n_have = len(lr.get("candidates", [])) - len(missing)
        print(f"  [{t['target_id']}] {n_have} in Zotero, {len(missing)} missing")
        for c in missing:
            print(f"      missing: {c.get('title', '?')[:70]} ({c['doi']})")

    if STAGE == "litsearch":
        print("\n" + "#" * 60)
        print("# HUMAN CHECKPOINT 1 — paper download")
        print("#" * 60)
        print(f"# DOIs written to: {WORK_DIR / 'dois.md'}")
        print("# Import them into Zotero and download the PDFs, then re-run with")
        print("#   STAGE=assess .venv/bin/python scripts/staged_extraction_tpex.py")
        print("#" * 60)
        return

    # -----------------------------------------------------------------------
    # Stage 2: Assess papers
    # -----------------------------------------------------------------------
    print("\n" + "=" * 60)
    print(f"Stage 2: Assess Papers ({len(targets)} targets)")
    print("=" * 60)

    _assess = partial(
        run_assess,
        assess_agent=assess_agent,
        model_context=model_context,
        model_structure_path=MODEL_STRUCTURE,
        priors_csv=PRIORS_CSV,
        target_kind=TARGET_KIND,
        **_aux_kwargs,
    )
    await run_stage(_assess, targets, "assess")

    for t in targets:
        ap = t["dir"] / "assessment.json"
        if ap.exists():
            with open(ap) as f:
                write_assessment_report(t, json.load(f))

    # Stage 2b: Plan review (cross-target consistency; may swap plans / request reruns)
    print("\n" + "=" * 60)
    print("Stage 2b: Plan Review")
    print("=" * 60)
    plan_review_result = await run_plan_review(
        targets, WORK_DIR, plan_review_agent, TARGETS_CSV, target_kind=TARGET_KIND, **_aux_kwargs
    )
    if plan_review_result:
        apply_plan_swaps(plan_review_result.reviews, WORK_DIR)
        apply_lit_search_reruns(plan_review_result.reviews, WORK_DIR, TARGETS_CSV)

    # Digitization pre-flight (non-interactive) — always safe to run; reports
    # which targets have digitized CSVs on disk before assembly.
    report_digitization_preflight(targets)

    if STAGE == "assess":
        # summarize_digitizations() writes digitization_summary.md and then
        # prompts (maple's hard input()) to open the flagged PDFs in the browser.
        # It is the assess-checkpoint artifact, so it belongs ONLY on the assess
        # stop — never on extract, where it would EOF on piped stdin.
        summarize_digitizations(WORK_DIR, target_ids=[t["target_id"] for t in targets])
        print("\n" + "#" * 60)
        print("# HUMAN CHECKPOINT 2 — figure digitization")
        print("#" * 60)
        print(f"# Review: {WORK_DIR / 'digitization_summary.md'}")
        print(f"# Place digitized CSVs at: {WORK_DIR}/<target>/digitized/<source_tag>/<fig>.csv")
        print("# Then re-run with")
        print("#   STAGE=extract .venv/bin/python scripts/staged_extraction_tpex.py")
        print("#" * 60)
        return

    # -----------------------------------------------------------------------
    # Stage 3: Assemble SubmodelTarget YAMLs
    # -----------------------------------------------------------------------
    print("\n" + "=" * 60)
    print(f"Stage 3: Assemble SubmodelTarget YAMLs ({len(targets)} targets)")
    print("=" * 60)

    _complete = partial(
        run_complete,
        complete_agent=complete_agent,
        model_context=model_context,
        model_structure_path=MODEL_STRUCTURE,
        priors_csv=PRIORS_CSV,
        work_dir=WORK_DIR,
        target_kind=TARGET_KIND,
        **_aux_kwargs,
    )
    await run_stage(_complete, targets, "complete")

    # Stage 3b: Derivation review
    print("\n" + "=" * 60)
    print("Stage 3b: Derivation Review")
    print("=" * 60)
    await run_derivation_review(targets, WORK_DIR, derivation_review_agent)

    # Stage 3c: Validate + auto-promote to calibration_targets/submodel_targets/
    print("\n" + "=" * 60)
    print("Stage 3c: Validate SubmodelTargets")
    print("=" * 60)
    run_validate_all(targets, model_structure_path=MODEL_STRUCTURE, priors_csv=PRIORS_CSV, target_kind=TARGET_KIND)


if __name__ == "__main__":
    asyncio.run(main())
