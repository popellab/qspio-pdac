# ruff: noqa
# pyrefly: ignore-all-errors
# pyright: reportGeneralIssues=false
#!/usr/bin/env python3
"""
Open submodel-queue extraction ("unanchored 4" batch, 2026-07-15).

A focused, phase-gated wrapper around the maple staged-extraction pipeline for the
open, clean-forward-model submodel targets in notes/targets.csv that have NO existing
submodel anchor:

    APC_PDL1_base, k_CD4_death, k_Treg_act, k_APC_mat_cDC2

Deliberately EXCLUDED from this batch (see notes/targets.csv row notes):
  - k_M1_pol                  -> ALREADY ANCHORED (k_M1_pol_PDAC_deriv003, Liu2020 RNA-seq
                                 repolarization time-course); the csv row is stale (only knows
                                 the binned deriv001/deriv002 ratio attempts)
  - k_Cy_clear                -> ALREADY ANCHORED (deriv001, Kelley2013 PK t1/2)
  - cy_treg_recovery          -> ALREADY ANCHORED (deriv001, Noordam2018 Treg-% time-course)
  - phi_vic_kill, k_pex_diff  -> DONE (hand-built survivors of the tpex batch)
  - k_vic_decay               -> REJECTED (process/state mismatch)
  - k_CD137_reinvig           -> retargeted to cd137_tpex_dynamics in the CD137 worktree
  - HMGB1_50, HMGB1_50_ID     -> open molar->cell/day flux mapping; settle before committing
  - p1_II_50                  -> pMHC-II -> V_e.P1 molarity mapping possibly intractable
  - rho_pex_max               -> scale param, may add little beyond cd8_density anchors
  - k_pex_reflux              -> Bin-B; overlaps the live Tpex work in the other session

This is a COPY of scripts/staged_extraction_tpex.py with a DISTINCT WORK_DIR
(work/staged_extraction_submodel_batch) so it cannot clobber the CD137 run that is
mid-flight in work/staged_extraction_tpex/.

Phase-gated via the STAGE env var, with hard stops at the two human touchpoints:

    STAGE=litsearch  (default)  Stage 1 lit search + 1b DOIs, then STOP.
                                -> YOU: import work/staged_extraction_submodel_batch/dois.md
                                   into Zotero and download the PDFs.
    STAGE=assess                Stage 2 assess + 2b plan review + digitization
                                summary, then STOP.
                                -> YOU: digitize any figures flagged in
                                   work/staged_extraction_submodel_batch/digitization_summary.md
                                   into <target>/digitized/<tag>/<fig>.csv
    STAGE=extract               Stage 3 assemble + 3b deriv review + 3c validate,
                                auto-promoting passers to
                                calibration_targets/submodel_targets/.

Run from the repo root, and set LOGFIRE_SEND_TO_LOGFIRE=false to avoid the
interactive logfire prompt EOFing on piped stdin.

Usage:
    LOGFIRE_SEND_TO_LOGFIRE=false .venv/bin/python scripts/staged_extraction_submodel_batch.py                 # STAGE=litsearch
    STAGE=assess  LOGFIRE_SEND_TO_LOGFIRE=false .venv/bin/python scripts/staged_extraction_submodel_batch.py
    STAGE=extract LOGFIRE_SEND_TO_LOGFIRE=false .venv/bin/python scripts/staged_extraction_submodel_batch.py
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
TARGET_IDS = [
    "APC_PDL1_base",
    "k_CD4_death",
    "k_Treg_act",
    "k_APC_mat_cDC2",
]
WORK_DIR = Path("work/staged_extraction_submodel_batch")
TARGETS_CSV = WORK_DIR / "submodel_batch_targets.csv"  # work-dir copy of the rows (isolated)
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
# 0. Setup — build the isolated CSV, load targets, create agents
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
        print("#   STAGE=assess .venv/bin/python scripts/staged_extraction_submodel_batch.py")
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
        print("#   STAGE=extract .venv/bin/python scripts/staged_extraction_submodel_batch.py")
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
