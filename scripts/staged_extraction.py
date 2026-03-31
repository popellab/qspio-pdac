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

import logfire
from pydantic import BaseModel, Field, model_validator
from pydantic_ai import Agent, BinaryContent, WebSearchTool
from pydantic_ai.models.openai import OpenAIResponsesModel, OpenAIResponsesModelSettings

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
OUTPUT_DIR = WORK_DIR / "output"
MODEL = "gpt-5.1"
MAX_RETRIES = 3
TARGET_IDX = 0  # Which row from targets CSV to process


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


# -- Stage 3: Completion --

class CompletedYaml(BaseModel):
    yaml_content: str = Field(description="Complete SubmodelTarget YAML content (no code fences)")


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
    for pdf in sorted(papers_dir.glob("*.pdf")):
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


def read_digitized_data(digitized_dir: Path) -> str:
    if not digitized_dir.exists():
        return ""
    parts = []
    for csv_file in sorted(digitized_dir.glob("*.csv")):
        parts.append(f"--- Digitized: {csv_file.name} ---\n{csv_file.read_text()}\n")
    return "\n\n".join(parts) if parts else ""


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
        found = False
        for key_dir in ZOTERO_STORAGE.iterdir():
            if not key_dir.is_dir():
                continue
            for pdf in key_dir.glob("*.pdf"):
                name_lower = pdf.name.lower()
                if author in name_lower and str(year) in name_lower:
                    dest = papers_dir / pdf.name
                    if not dest.exists():
                        shutil.copy2(pdf, dest)
                        print(f"  [{c['rank']}] COPIED: {pdf.name}")
                    else:
                        print(f"  [{c['rank']}] SKIP: already have {pdf.name}")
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


COMPLETE_PROMPT = """\
You are a QSP model calibration expert. Convert extracted data into a complete SubmodelTarget YAML.

## Task

Using the extracted inputs and paper metadata below, produce a complete SubmodelTarget YAML file.

**Parameters:** {parameters}
**Cancer type:** {cancer_type}
**Target ID:** {target_id}

## Model Context

{model_context}

## Parameter Context

{parameter_context}

## Extracted Data

{extraction_json}
{digitized_data_section}

## SubmodelTarget Schema Requirements

The YAML must follow this structure:

```yaml
study_interpretation: |
  <1-2 paragraph narrative of what was measured and how it constrains the parameter>

key_assumptions:
  - <assumption 1>
  - <assumption 2>

key_study_limitations:
  - <limitation 1>

inputs:
  - name: <snake_case>
    value: <number>
    units: <valid Pint units>
    input_type: direct_measurement
    input_role: <target | initial_condition | fixed_parameter | auxiliary>
    source_ref: <Author2023>
    source_location: "<Table 2>"
    value_snippet: "<exact quote>"
    rationale: "<why relevant>"

calibration:
  parameters:
    - name: <param_name>
      units: <units>

  forward_model:
    type: <exponential_growth | first_order_decay | algebraic | ...>
    # type-specific fields

  error_model:
    - name: <observable_name>
      units: <units>
      uses_inputs: [<input names used>]
      sample_size_input: <n_samples input name>
      observation_code: |
        def derive_observation(inputs, sample_size, rng, n_bootstrap):
            import numpy as np
            mean = inputs['obs_mean']
            sd = inputs['obs_sd']
            return rng.lognormal(np.log(mean), sd / np.sqrt(sample_size), n_bootstrap)

primary_data_source:
  doi: "<doi>"
  title: "<title>"
  year: <year>
  source_tag: "<Author2023>"

source_relevance:
  indication_match: <exact | related | proxy | unrelated>
  indication_match_justification: "<why>"
  species_source: <human | mouse | rat>
  species_target: human
  source_quality: <primary_human_clinical | primary_animal_in_vivo | primary_animal_in_vitro | ...>
  perturbation_type: <physiological_baseline | pathological_state | pharmacological | genetic | ...>
  tme_compatibility: <high | moderate | low>
  tme_compatibility_notes: "<notes>"
  measurement_directness: <direct | derived_simple | proxy_observable>
  temporal_resolution: <time_course | endpoint_pair | single_snapshot>
  experimental_system: <in_vitro_cell_line | in_vitro_primary | in_vivo_xenograft | ex_vivo_tissue | clinical_sample>
```

## Key Rules

- observation_code must use ONLY numpy (no scipy, no ureg, no branching on params)
- observation_code must return a 1D numpy array of `n_bootstrap` samples
- All input references in uses_inputs, sample_size_input must match input names
- Forward model code must use only np.* functions (mapped to jax.numpy at inference time)
- No invented uncertainties — every numeric value in observation_code must trace to a named input
- The only allowed bare constants are: 0, 1, 2, 1.96
- source_ref must match a source_tag from primary_data_source or secondary_data_sources

Return the complete YAML in the `yaml_content` field (no code fences, no commentary).
"""


# ===========================================================================
# 0. Setup
# ===========================================================================

if not Path.exists(TARGETS_CSV):
    print(f"Error: {TARGETS_CSV} not found", file=sys.stderr)
    sys.exit(1)

WORK_DIR.mkdir(parents=True, exist_ok=True)
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

model_context = MODEL_CONTEXT.read_text().strip()

all_targets = []
with open(TARGETS_CSV, encoding="utf-8") as f:
    for row in csv.DictReader(f):
        all_targets.append(row)

row = all_targets[TARGET_IDX]
target_id = row["target_id"]
parameters = row["parameters"]
notes = row.get("notes", "")
cancer_type = row.get("cancer_type", "")

target_dir = WORK_DIR / target_id
target_dir.mkdir(parents=True, exist_ok=True)

print(f"Target {TARGET_IDX}/{len(all_targets)}: {target_id} ({parameters})\n")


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
    output_type=CompletedYaml,
    model_settings=settings,
    retries=MAX_RETRIES,
)


# ===========================================================================
# 1. Literature Search
# ===========================================================================

print("=" * 60)
print("Stage 1: Literature Search")
print("=" * 60)

parameter_context = build_parameter_context(parameters)
notes_section = f"## Additional Notes\n\n{notes}" if notes else ""

prompt = LIT_SEARCH_PROMPT.format(
    parameters=parameters,
    model_context=model_context,
    parameter_context=parameter_context,
    notes_section=notes_section,
)

result = await lit_search_agent.run(prompt)
result_dict = result.output.model_dump()

with open(target_dir / "lit_search_results.json", "w") as f:
    json.dump(result_dict, f, indent=2)

print(f"  found {len(result_dict.get('candidates', []))} candidates\n")


# ===========================================================================
# 1b. Show DOIs — click to add to Zotero
# ===========================================================================

print("=" * 60)
print("Stage 1b: DOIs for Zotero")
print("=" * 60)

candidates = show_dois(target_dir / "lit_search_results.json")
lines = [f"# Lit Search Results\n"]
for c in candidates:
    clean = "clean" if c.get("mapping_clean") else "needs mapping"
    lines.append(f"- [{c['title']}](https://doi.org/{c['doi']}) ({clean})")
    if c.get("mapping_concerns"):
        lines.append(f"  - {c['mapping_concerns']}")

dois_md = WORK_DIR / "dois.md"
dois_md.write_text("\n".join(lines))
print(f"  wrote {dois_md} ({len(candidates)} candidates)")
print()


# ===========================================================================
# 1c. Fetch PDFs from Zotero storage
# ===========================================================================

print("=" * 60)
print("Stage 1c: Fetch PDFs from Zotero")
print("=" * 60)

fetch_pdfs(candidates, target_dir / "papers")
print()


# ===========================================================================
# 2. Extract from Papers
# ===========================================================================

print("=" * 60)
print("Stage 2: Assess Papers")
print("=" * 60)

file_parts, text_parts = collect_papers(target_dir / "papers")
print(f"  {len(file_parts)} PDFs, {len(text_parts)} text files")

parameter_context = build_parameter_context(parameters)

paper_text_section = ""
if text_parts:
    paper_text_section = "## Paper Content (text)\n\n" + "\n\n".join(text_parts)

prompt = ASSESS_PROMPT.format(
    parameters=parameters,
    cancer_type=cancer_type,
    model_context=model_context,
    parameter_context=parameter_context,
    paper_text_section=paper_text_section,
)

user_prompt: list = list(file_parts) + [prompt]

result = await assess_agent.run(user_prompt)
assessment = result.output.model_dump()

with open(target_dir / "assessment.json", "w") as f:
    json.dump(assessment, f, indent=2)

for p in assessment["papers"]:
    status = "USABLE" if p["usable"] else "SKIP"
    dig_count = sum(1 for d in p.get("data", []) if d.get("needs_digitization"))
    print(f"  [{status}] {p['source_tag']}: {p['summary']}", end="")
    if dig_count:
        print(f" ({dig_count} figure(s) to digitize)")
    else:
        print()

print(f"  Best paper: {assessment['best_paper']}")

print()


# ===========================================================================
# 3. Complete — Assemble SubmodelTarget YAMLs
# ===========================================================================

print("=" * 60)
print("Stage 3: Assemble SubmodelTarget YAMLs")
print("=" * 60)

extraction_path = target_dir / "extraction.json"
if not extraction_path.exists():
    print(f"  no extraction.json found, skipping")
else:
    with open(extraction_path) as f:
        extraction = json.load(f)

    parameter_context = build_parameter_context(parameters)

    digitized_data = read_digitized_data(target_dir / "digitized")
    digitized_section = f"\n## Digitized Figure Data\n\n{digitized_data}" if digitized_data else ""

    prompt = COMPLETE_PROMPT.format(
        parameters=parameters,
        cancer_type=cancer_type,
        target_id=target_id,
        model_context=model_context,
        parameter_context=parameter_context,
        extraction_json=json.dumps(extraction, indent=2),
        digitized_data_section=digitized_section,
    )

    result = await complete_agent.run(prompt)
    output_file = OUTPUT_DIR / f"{target_id}_{cancer_type}_deriv001.yaml"
    output_file.write_text(result.output.yaml_content)
    print(f"  -> {output_file}")

print(f"\nDone. Output in {OUTPUT_DIR}/")
