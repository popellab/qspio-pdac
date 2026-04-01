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

import csv
import json
import re
import shutil
import sys
from pathlib import Path
from typing import Literal

import yaml

import logfire
from pydantic import BaseModel, Field, model_validator
from pydantic_ai import Agent, BinaryContent, WebSearchTool
from pydantic_ai.models.openai import OpenAIResponsesModel, OpenAIResponsesModelSettings

from maple.core.calibration.submodel_target import SubmodelTarget
from maple.core.model_structure import ModelStructure

logfire.configure()
logfire.instrument_pydantic_ai()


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
MAX_RETRIES = 3
TARGET_RANGE = (1, 2)  # (start, end) indices from targets CSV — set end=None for all


# ===========================================================================
# Output schemas
# ===========================================================================

# -- Stage 1: Literature Search --

class LitSearchCandidate(BaseModel):
    """Kept slim — web search only sees abstracts, not full text."""
    rank: int
    doi: str
    title: str
    year: int
    relevance_summary: str = Field(description="Why this paper is useful — what quantitative data does the abstract mention?")
    model_role_mapping: str = Field(description="How the paper's measurements map to the parameter's model role")
    mapping_clean: bool = Field(description="Whether the data maps cleanly to the model parameter")
    mapping_concerns: str = Field(default="", description="Any mismatch between paper measurements and model parameter")
    species: str = Field(default="")
    experimental_system: str = Field(default="", description="in_vitro_cell_line | in_vitro_primary | in_vivo_xenograft | ...")

    @model_validator(mode="after")
    def validate_doi_via_crossref(self) -> "LitSearchCandidate":
        """Verify DOI resolves via CrossRef and title matches."""
        from maple.core.calibration.validators import resolve_doi, fuzzy_match

        metadata = resolve_doi(self.doi)
        if metadata is None:
            raise ValueError(f"DOI does not resolve via CrossRef: {self.doi}")

        crossref_title = metadata.get("title", "")
        if crossref_title and not fuzzy_match(crossref_title, self.title, threshold=0.6):
            raise ValueError(
                f"DOI title mismatch for {self.doi}:\n"
                f"  LLM: '{self.title}'\n"
                f"  CrossRef: '{crossref_title}'"
            )

        crossref_year = metadata.get("year")
        if crossref_year and self.year != crossref_year:
            raise ValueError(
                f"DOI year mismatch for {self.doi}: "
                f"LLM says {self.year}, CrossRef says {crossref_year}"
            )

        return self


class LitSearchResult(BaseModel):
    candidates: list[LitSearchCandidate]
    parameters_analyzed: str = Field(description="Summary of what the parameter(s) represent mechanistically and what data is needed")
    derivation_strategy: str = Field(default="", description="For multi-paper derivations: explain the algebraic/steady-state relationship and what each paper contributes. Empty if a single paper suffices.")
    unmappable_notes: str = Field(default="", description="If data doesn't map to model parameterization, explain why")


# -- Stage 2: Extraction --

class DataAvailability(BaseModel):
    location: str = Field(description="Where in the paper (e.g., 'Table 2', 'Fig 3A', 'Results p.4')")
    data_type: Literal["table", "text", "figure"]
    description: str = Field(description="What quantitative data is available")
    needs_digitization: bool = Field(description="True if data is in a figure that needs digitizing")
    digitization_hints: str = Field(default="", description="What to digitize and how (axis labels, units, conditions)")


class PaperAssessment(BaseModel):
    doi: str
    source_tag: str = Field(description="Author2023 format")
    usable: bool = Field(description="Whether this paper has data that can constrain the parameter")
    summary: str = Field(description="1-2 sentence assessment of what data is available and how it maps to the parameter")
    mapping_concerns: str = Field(default="", description="Any mismatch between available data and model parameterization")
    data: list[DataAvailability] = Field(default_factory=list)
    forward_model_suggestion: str = Field(default="", description="Suggested forward model type: exponential_growth, first_order_decay, algebraic, direct_fit, ...")


class AssessmentResult(BaseModel):
    papers: list[PaperAssessment]
    best_paper: str = Field(description="DOI of the most promising paper for extraction")
    overall_notes: str = Field(default="", description="Any cross-paper observations or combined extraction strategy")



# ===========================================================================
# Helpers
# ===========================================================================

def pdf_to_binary(pdf_path: Path) -> BinaryContent:
    return BinaryContent(
        data=pdf_path.read_bytes(),
        media_type="application/pdf",
        identifier=pdf_path.name,
    )


def build_parameter_context(parameters: str) -> str:
    from maple.core.model_structure import ModelStructure
    from maple.core.prompt_builder import SubmodelTargetPromptBuilder

    model_structure = ModelStructure.from_json(MODEL_STRUCTURE)
    builder = SubmodelTargetPromptBuilder(base_dir=Path("."))
    return builder.format_parameter_context(parameters, model_structure)


def collect_papers(papers_dir: Path) -> tuple[list[BinaryContent], list[str]]:
    if not papers_dir.exists():
        return [], []

    file_parts = []
    for pdf in sorted(papers_dir.glob("**/*.pdf")):
        size_mb = pdf.stat().st_size / (1024 * 1024)
        if size_mb > 45:
            print(f"    Warning: {pdf.name} is {size_mb:.1f}MB, skipping (>45MB)")
            continue
        file_parts.append(pdf_to_binary(pdf))

    text_parts = []
    for ext in ("*.txt", "*.md"):
        for f in sorted(papers_dir.glob(ext)):
            text_parts.append(f"--- {f.name} ---\n{f.read_text()}\n")

    return file_parts, text_parts


WPD_FORMAT_HEADER = """\
## WPD Export Format
Columns: x, y, point_id, trace_type (mean or mean_plus_error)
mean_plus_error rows give the y-coordinate of the error bar tip, not the error magnitude.
For bar charts, x values cluster around discrete integers (category indices).
"""


def read_digitized_data(digitized_dir: Path) -> str:
    if not digitized_dir.exists():
        return ""
    parts = []
    # Walk source_tag subdirectories
    for subdir in sorted(digitized_dir.iterdir()):
        if not subdir.is_dir():
            continue
        tag = subdir.name
        # README first for context
        readme = subdir / "README.md"
        if readme.exists():
            parts.append(f"--- {tag}/README.md ---\n{readme.read_text()}\n")
        # Then CSVs
        for csv_file in sorted(subdir.glob("*.csv")):
            parts.append(f"--- {tag}/{csv_file.name} ---\n{csv_file.read_text()}\n")
    return "\n\n".join(parts) if parts else ""


def generate_digitization_readme(assessment: dict, digitized_dir: Path) -> None:
    """Generate per-source_tag README templates from assessment digitization hints."""
    digitized_dir.mkdir(parents=True, exist_ok=True)

    for p in assessment.get("papers", []):
        dig_items = [d for d in p.get("data", []) if d.get("needs_digitization")]
        if not dig_items:
            continue

        tag = p["source_tag"]
        tag_dir = digitized_dir / tag
        tag_dir.mkdir(exist_ok=True)

        readme_path = tag_dir / "README.md"
        if readme_path.exists():
            continue  # don't overwrite user edits

        lines = [f"# {tag}\n"]
        lines.append(WPD_FORMAT_HEADER)
        for d in dig_items:
            lines.append(f"## {d['location']}")
            lines.append(f"- {d['description']}")
            if d.get("digitization_hints"):
                lines.append(f"- {d['digitization_hints']}")
            lines.append("")

        readme_path.write_text("\n".join(lines))
        print(f"  wrote {readme_path}")


def validate_prior_derivation(yaml_path: Path, priors_csv: Path) -> tuple[bool, str]:
    """Run MCMC prior derivation on a SubmodelTarget YAML. Returns (success, report)."""
    from maple.core.calibration.yaml_to_prior import format_report, process_yaml

    results = process_yaml(yaml_path, priors_csv=priors_csv)
    errors = [r for r in results if "error" in r]
    successes = [r for r in results if "error" not in r]

    lines = []
    for result in results:
        lines.append(format_report(result))
    report = "\n".join(lines)

    return (len(errors) == 0 and len(successes) > 0), report


def validate_snippets(yaml_path: Path, papers_dir: Path | None) -> tuple[bool, str]:
    """Run snippet-in-paper validation. Returns (success, report)."""
    from maple.core.calibration.snippet_validator import validate_snippets_in_file

    success, errors, skipped, passed, manual_review = validate_snippets_in_file(
        yaml_path, papers_dir
    )

    lines = []
    for p in passed:
        lines.append(f"  OK: {p}")
    for s in skipped:
        lines.append(f"  SKIP: {s}")
    for e in errors:
        lines.append(f"  FAIL: {e}")
    for mr in manual_review:
        lines.append(f"  MANUAL: {mr}")

    return success, "\n".join(lines)


def show_dois(results_path: Path) -> list[dict]:
    """Read lit search results, return candidates."""
    with open(results_path) as f:
        data = json.load(f)
    return data.get("candidates", [])


def fetch_pdfs(candidates: list[dict], papers_dir: Path) -> None:
    """Copy PDFs from Zotero local storage into papers_dir, matching by author+year in filename."""
    papers_dir.mkdir(exist_ok=True)

    if not ZOTERO_STORAGE.exists():
        print(f"  Zotero storage not found at {ZOTERO_STORAGE}")
        return

    for c in candidates:
        doi = c["doi"]
        year = c.get("year", 0)
        # Extract first author from source_tag or title
        tag = c.get("source_tag", "")
        if tag:
            author = re.match(r"([A-Za-z]+)", tag).group(1).lower()
        else:
            author = c.get("title", "").split(",")[0].split()[0].lower()

        # Scan Zotero storage for matching PDF
        tag_dir = papers_dir / tag if tag else papers_dir
        tag_dir.mkdir(parents=True, exist_ok=True)
        found = False
        for key_dir in ZOTERO_STORAGE.iterdir():
            if not key_dir.is_dir():
                continue
            for pdf in key_dir.glob("*.pdf"):
                name_lower = pdf.name.lower()
                if author in name_lower and str(year) in name_lower:
                    dest = tag_dir / pdf.name
                    if not dest.exists():
                        shutil.copy2(pdf, dest)
                        print(f"  [{c['rank']}] COPIED: {tag}/{pdf.name}")
                    else:
                        print(f"  [{c['rank']}] SKIP: already have {tag}/{pdf.name}")
                    found = True
                    break
            if found:
                break

        if not found:
            print(f"  [{c['rank']}] NOT FOUND: {author} {year} ({doi})")


def make_model(model_name: str = MODEL) -> OpenAIResponsesModel:
    return OpenAIResponsesModel(model_name)


def make_settings() -> OpenAIResponsesModelSettings:
    return OpenAIResponsesModelSettings(
        openai_reasoning_summary="concise",
        openai_reasoning_effort="medium",
    )


# ===========================================================================
# Prompts
# ===========================================================================

LIT_SEARCH_PROMPT = """\
You are a scientific literature search assistant for quantitative systems pharmacology (QSP) model calibration.

## Task

Find peer-reviewed papers that contain **quantitative experimental data** suitable for calibrating the following QSP model parameter(s):

**Parameters:** {parameters}

## Model Context

{model_context}

## Parameter Context (from model structure)

{parameter_context}

{notes_section}

## Critical: Search for data that matches the parameter's MODEL ROLE

Before searching, analyze the parameter context above to understand:

1. **What the parameter represents mechanistically** — not just its name, but how it
   appears in reaction rate laws and equations
2. **What units it uses** — standard (nM, cell/mL, 1/day) or model-internal
   (dimensionless fractions, ratios)
3. **What the Hill function / equation input variable is** — e.g., a parameter like
   `DAMP_50` gates on tumor death rate (cell/day), not DAMP concentration (nM).
   Search for data on the gating variable, not the parameter name.
4. **How it interacts with other parameters** — e.g., if the parameter is a fraction
   of another parameter (`ECM_50_APC_mig = f_ECM_50_APC_mig * ECM_max`), you need
   data on the composite quantity, not the fraction in isolation

Search for data that **directly constrains the parameter in its model role**. A parameter
that uses death rate as its Hill input needs death rate data, not concentration data.
A dimensionless fraction needs different literature than an absolute concentration.

## Requirements

1. Search for papers with **quantitative measurements** (not just qualitative descriptions)
2. Prefer **in vitro** or **preclinical** studies with clear experimental conditions
3. Look for papers reporting:
   - Time-course data (proliferation rates, decay curves, dose-response)
   - Summary statistics (mean, SD/SEM, sample size)
   - Figures with scatter plots, bar charts with error bars, or dose-response curves
   - Scatter plots with individual data points are especially valuable
4. Prefer papers where the data is **directly measurable** (not derived from complex modeling)
5. Avoid reviews, meta-analyses, and computational-only papers
6. **Every value must be traceable** — prefer papers where numbers appear in text, tables,
   or figure legends (not buried in inaccessible supplementary material)

## Multi-paper derivations

If no single paper directly reports the parameter value, it is valid to propose a
**multi-paper derivation** where different papers each contribute one piece of data
to an algebraic or steady-state constraint. For example, a trafficking rate might be
derived from an exit rate (paper A) combined with compartment cell counts (paper B)
via a steady-state equation. When proposing this:
- Still prefer a single paper if one exists with all needed data
- Explain the derivation strategy in `parameters_analyzed`
- For each candidate, note what specific piece it contributes (in `model_role_mapping`)
- The downstream extraction will combine inputs from multiple papers into one
  SubmodelTarget using `primary_data_source` and `secondary_data_sources`, each
  with their own `source_relevance` assessment

## Important

If the literature data does not map cleanly to the model's parameterization, say so
explicitly. These parameters may need a different search strategy or may not be
extractable as direct submodel targets. Use the `unmappable_notes` field for this.

Begin with a brief analysis of what the parameter(s) represent mechanistically and
what data would constrain them, in the `parameters_analyzed` field.

Return 3-5 candidates.
"""


ASSESS_PROMPT = """\
You are a scientific data assessment assistant for QSP model calibration.

## Task

Assess whether the attached paper(s) contain quantitative data suitable for calibrating these parameter(s):

**Parameters:** {parameters}
**Cancer type:** {cancer_type}

## Model Context

{model_context}

## Parameter Context

{parameter_context}

{paper_text_section}

## Instructions

For each paper, determine:

1. **Does it have usable quantitative data?** (values, dose-response curves, time courses, etc.)
2. **Where is the data?** (table, text, or figure — be specific)
3. **Does the data map to the model parameter?** Flag any mismatch between what the paper
   measures and what the parameter represents in the model.
4. **Does any data need digitization?** Figures with scatter plots, dose-response curves, or
   time courses are more valuable than text-reported summaries — flag these with hints on
   what to digitize (axis labels, units, conditions).
5. **What forward model would fit?** (exponential_growth, first_order_decay, algebraic, direct_fit, etc.)

Pick the best paper for extraction in `best_paper`.
"""


def build_complete_prompt(
    parameters: str,
    cancer_type: str,
    target_id: str,
    model_context: str,
    parameter_context: str,
    assessment_json: str,
    digitized_data_section: str,
) -> str:
    """Build stage 3 prompt using the canonical maple submodel target prompt."""
    from maple.core.prompts import build_submodel_target_prompt

    # Use maple's canonical extraction prompt as the base
    base_prompt = build_submodel_target_prompt(
        parameters=parameters,
        model_context=model_context,
        parameter_context=parameter_context,
        notes=f"Target ID: {target_id}\nCancer type: {cancer_type}",
    )

    # Append assessment and digitized data as additional context
    extra = f"\n\n## Paper Assessment (from prior stage)\n\n{assessment_json}"
    if digitized_data_section:
        extra += f"\n{digitized_data_section}"

    return base_prompt + extra


# ===========================================================================
# 0. Setup
# ===========================================================================

import asyncio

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
print(f"Batch: {len(batch)} targets (indices {start}–{(end or len(all_targets)) - 1})")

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


# ===========================================================================
# Agents (created once, reused across targets)
# ===========================================================================

openai_model = make_model()
settings = make_settings()

lit_search_agent = Agent(
    openai_model,
    output_type=LitSearchResult,
    model_settings=settings,
    builtin_tools=[WebSearchTool()],
    retries=MAX_RETRIES,
)

assess_agent = Agent(
    openai_model,
    output_type=AssessmentResult,
    model_settings=settings,
    retries=MAX_RETRIES,
)

complete_agent = Agent(
    openai_model,
    output_type=SubmodelTarget,
    model_settings=settings,
    retries=MAX_RETRIES,
)


# ===========================================================================
# Stage functions (one target each)
# ===========================================================================

async def run_lit_search(t: dict) -> dict:
    """Stage 1: Literature search for one target."""
    target_dir = t["dir"]
    lit_search_path = target_dir / "lit_search_results.json"

    if lit_search_path.exists():
        print(f"  [{t['target_id']}] CACHED lit search")
        with open(lit_search_path) as f:
            return json.load(f)

    parameter_context = build_parameter_context(t["parameters"])
    notes_section = f"## Additional Notes\n\n{t['notes']}" if t["notes"] else ""

    prompt = LIT_SEARCH_PROMPT.format(
        parameters=t["parameters"],
        model_context=model_context,
        parameter_context=parameter_context,
        notes_section=notes_section,
    )

    result = await lit_search_agent.run(prompt)
    result_dict = result.output.model_dump()

    with open(lit_search_path, "w") as f:
        json.dump(result_dict, f, indent=2)

    n = len(result_dict.get("candidates", []))
    print(f"  [{t['target_id']}] {n} candidates")
    return result_dict


async def run_assess(t: dict) -> dict | None:
    """Stage 2: Assess papers for one target."""
    target_dir = t["dir"]
    assessment_path = target_dir / "assessment.json"

    if assessment_path.exists():
        print(f"  [{t['target_id']}] CACHED assessment")
        with open(assessment_path) as f:
            return json.load(f)

    file_parts, text_parts = collect_papers(target_dir / "papers")
    if not file_parts and not text_parts:
        print(f"  [{t['target_id']}] no papers, skipping")
        return None

    parameter_context = build_parameter_context(t["parameters"])
    paper_text_section = ""
    if text_parts:
        paper_text_section = "## Paper Content (text)\n\n" + "\n\n".join(text_parts)

    prompt = ASSESS_PROMPT.format(
        parameters=t["parameters"],
        cancer_type=t["cancer_type"],
        model_context=model_context,
        parameter_context=parameter_context,
        paper_text_section=paper_text_section,
    )

    user_prompt: list = list(file_parts) + [prompt]
    result = await assess_agent.run(user_prompt)
    assessment = result.output.model_dump()

    with open(assessment_path, "w") as f:
        json.dump(assessment, f, indent=2)

    print(f"  [{t['target_id']}] assessed {len(assessment.get('papers', []))} papers")
    return assessment


async def run_complete(t: dict) -> Path | None:
    """Stage 3: Assemble SubmodelTarget YAML."""
    target_dir = t["dir"]
    output_file = target_dir / f"{t['target_id']}_{t['cancer_type']}_deriv001.yaml"
    assessment_path = target_dir / "assessment.json"

    if output_file.exists():
        print(f"  [{t['target_id']}] CACHED deriv YAML")
        return output_file
    if not assessment_path.exists():
        print(f"  [{t['target_id']}] no assessment, skipping")
        return None

    with open(assessment_path) as f:
        assessment_data = json.load(f)

    parameter_context = build_parameter_context(t["parameters"])

    digitized_data = read_digitized_data(target_dir / "digitized")
    digitized_section = f"\n## Digitized Figure Data\n\n{digitized_data}" if digitized_data else ""

    file_parts, text_parts = collect_papers(target_dir / "papers")
    paper_text_section = ""
    if text_parts:
        paper_text_section = "\n## Paper Content (text)\n\n" + "\n\n".join(text_parts)

    prompt = build_complete_prompt(
        parameters=t["parameters"],
        cancer_type=t["cancer_type"],
        target_id=t["target_id"],
        model_context=model_context,
        parameter_context=parameter_context,
        assessment_json=json.dumps(assessment_data, indent=2),
        digitized_data_section=digitized_section + paper_text_section,
    )

    user_prompt: list = list(file_parts) + [prompt]
    result = await complete_agent.run(user_prompt)

    target_data = result.output.model_dump(mode="json", exclude_none=True)
    ms = ModelStructure.from_json(MODEL_STRUCTURE)
    SubmodelTarget.model_validate(target_data, context={"model_structure": ms})

    with open(output_file, "w") as f:
        yaml.dump(target_data, f, default_flow_style=False, sort_keys=False)

    print(f"  [{t['target_id']}] -> {output_file.name}")
    return output_file


def run_validate(t: dict) -> None:
    """Stage 3b: Validate a completed SubmodelTarget (synchronous — MCMC is CPU-bound)."""
    target_dir = t["dir"]
    output_file = target_dir / f"{t['target_id']}_{t['cancer_type']}_deriv001.yaml"

    if not output_file.exists():
        return

    # Unit validation
    try:
        ms = ModelStructure.from_json(MODEL_STRUCTURE)
        with open(output_file) as f:
            data = yaml.safe_load(f)
        SubmodelTarget.model_validate(data, context={"model_structure": ms})
        unit_ok = True
    except Exception as e:
        print(f"  [{t['target_id']}] Unit FAIL: {e}")
        unit_ok = False

    # Prior derivation
    try:
        prior_ok, prior_report = validate_prior_derivation(output_file, PRIORS_CSV)
    except Exception as e:
        print(f"  [{t['target_id']}] Prior ERROR: {e}")
        prior_ok, prior_report = False, str(e)

    # Snippet validation
    try:
        snippet_ok, snippet_report = validate_snippets(output_file, target_dir / "papers")
    except Exception as e:
        print(f"  [{t['target_id']}] Snippet ERROR: {e}")
        snippet_ok, snippet_report = False, str(e)

    status = "PASS" if (unit_ok and prior_ok and snippet_ok) else "FAIL"
    print(f"  [{t['target_id']}] {status} (unit={'OK' if unit_ok else 'FAIL'} prior={'OK' if prior_ok else 'FAIL'} snippet={'OK' if snippet_ok else 'FAIL'})")

    val_report = target_dir / "validation_report.txt"
    with open(val_report, "w") as f:
        f.write(f"Target: {t['target_id']}\nOutput: {output_file}\n\n")
        f.write(f"Unit validation: {'PASS' if unit_ok else 'FAIL'}\n\n")
        f.write(f"Prior derivation: {'PASS' if prior_ok else 'FAIL'}\n{prior_report}\n\n")
        f.write(f"Snippet validation: {'PASS' if snippet_ok else 'FAIL'}\n{snippet_report}\n")


def write_assessment_report(t: dict, assessment: dict) -> None:
    """Write assessment.md and digitization READMEs for one target."""
    target_dir = t["dir"]
    lines = [f"# Paper Assessment: {t['target_id']}\n"]
    for p in assessment["papers"]:
        status = "USABLE" if p["usable"] else "SKIP"
        lines.append(f"## [{status}] {p['source_tag']}")
        lines.append(f"- DOI: {p['doi']}")
        lines.append(f"- {p['summary']}")
        if p.get("mapping_concerns"):
            lines.append(f"- **Concerns:** {p['mapping_concerns']}")
        if p.get("forward_model_suggestion"):
            lines.append(f"- **Forward model:** {p['forward_model_suggestion']}")
        for d in p.get("data", []):
            if d.get("needs_digitization"):
                lines.append(f"- **DIGITIZE {d['location']}:** {d['description']}")
                if d.get("digitization_hints"):
                    lines.append(f"  - {d['digitization_hints']}")
            else:
                lines.append(f"- {d['location']} ({d['data_type']}): {d['description']}")
        lines.append("")
    lines.append(f"**Best paper:** {assessment['best_paper']}")
    if assessment.get("overall_notes"):
        lines.append(f"\n{assessment['overall_notes']}")
    (target_dir / "assessment.md").write_text("\n".join(lines))
    generate_digitization_readme(assessment, target_dir / "digitized")


# ===========================================================================
# Run pipeline — stages in sequence, targets in parallel via as_completed
# ===========================================================================

async def run_stage(stage_fn, targets_list, label):
    """Run an async stage function across targets using as_completed."""
    tasks = [stage_fn(t) for t in targets_list]
    results = []
    for coro in asyncio.as_completed(tasks):
        results.append(await coro)
    return results


# Stage 1: Literature search (parallel)
print("=" * 60)
print(f"Stage 1: Literature Search ({len(targets)} targets)")
print("=" * 60)

lit_results_unordered = await run_stage(run_lit_search, targets, "lit search")

# as_completed returns in completion order — re-associate by re-reading from disk
lit_results = []
for t in targets:
    with open(t["dir"] / "lit_search_results.json") as f:
        lit_results.append(json.load(f))

# Stage 1b: Write combined DOIs file
print("\n" + "=" * 60)
print("Stage 1b: DOIs for Zotero")
print("=" * 60)

doi_lines = ["# Lit Search Results\n"]
for t, lr in zip(targets, lit_results):
    doi_lines.append(f"## {t['target_id']}\n")
    for c in lr.get("candidates", []):
        clean = "clean" if c.get("mapping_clean") else "needs mapping"
        doi_lines.append(f"- [{c['title']}](https://doi.org/{c['doi']}) ({clean})")
        if c.get("mapping_concerns"):
            doi_lines.append(f"  - {c['mapping_concerns']}")
    doi_lines.append("")

dois_md = WORK_DIR / "dois.md"
dois_md.write_text("\n".join(doi_lines))
print(f"  wrote {dois_md}")

# Stage 1c: Fetch PDFs from Zotero
print("\n" + "=" * 60)
print("Stage 1c: Fetch PDFs from Zotero")
print("=" * 60)

for t, lr in zip(targets, lit_results):
    fetch_pdfs(lr.get("candidates", []), t["dir"] / "papers")

# Stage 2: Assess papers (parallel)
print("\n" + "=" * 60)
print(f"Stage 2: Assess Papers ({len(targets)} targets)")
print("=" * 60)

await run_stage(run_assess, targets, "assess")

# Write assessment reports + digitization READMEs
for t in targets:
    ap = t["dir"] / "assessment.json"
    if ap.exists():
        with open(ap) as f:
            write_assessment_report(t, json.load(f))

# Stage 3: Assemble SubmodelTarget YAMLs (parallel)
print("\n" + "=" * 60)
print(f"Stage 3: Assemble SubmodelTarget YAMLs ({len(targets)} targets)")
print("=" * 60)

await run_stage(run_complete, targets, "complete")

# Stage 3b: Validate (sequential — MCMC is CPU-bound)
print("\n" + "=" * 60)
print("Stage 3b: Validate SubmodelTargets")
print("=" * 60)

for t in targets:
    run_validate(t)

print(f"\nDone. {len(targets)} targets processed.")
