"""Pydantic model and loader for qualitative biological bounds.

A qualitative bound encodes a literature-backed threshold or range for an
observable PDAC TME property. These are the "structural sanity checks" that
the QSP model must satisfy — if the model violates any of these, no amount
of calibration will fix it.

The provenance sub-models (Source, SecondarySource, EstimateInput,
SourceRelevanceAssessment) are reused from qsp-llm-workflows so that
qualitative bounds carry the same provenance standard as calibration targets.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Optional

import time

import pint
import requests
import yaml
from pydantic import BaseModel, Field, model_validator

from qsp_llm_workflows.core.calibration.shared_models import (
    EstimateInput,
    SecondarySource,
    Source,
    SourceRelevanceAssessment,
)
from qsp_llm_workflows.core.calibration.validators import (
    fuzzy_match,
    resolve_doi,
)

_UREG = pint.UnitRegistry()


def resolve_pmid(pmid: str) -> Optional[dict]:
    """Resolve a PubMed ID via NCBI E-utilities and return metadata.

    Mirrors :func:`resolve_doi` return shape: ``{"title", "first_author", "year", "pmid"}``.
    Returns *None* on any failure (network, parse, missing record).

    No API key required (rate limit: 3 requests/sec).
    """
    if not pmid:
        return None
    pmid_clean = str(pmid).strip()
    url = (
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"
        f"?db=pubmed&id={pmid_clean}&retmode=json"
    )
    # Retry with backoff for NCBI rate limiting (3 req/s without API key).
    for attempt in range(3):
        try:
            resp = requests.get(url, timeout=10)
            if resp.status_code == 429:
                time.sleep(0.5 * (attempt + 1))
                continue
            if resp.status_code != 200:
                return None
            data = resp.json()
            result_entry = data.get("result", {}).get(pmid_clean)
            if result_entry is None:
                if attempt < 2:
                    time.sleep(0.5)
                    continue
                return None
            title = result_entry.get("title", "")
            authors = result_entry.get("authors", [])
            # NCBI format: "LastName Initials" (e.g. "Walenta S")
            first_author = authors[0].get("name", "").split()[0] if authors else None
            pub_date = result_entry.get("pubdate", "")
            year = int(pub_date[:4]) if pub_date and pub_date[:4].isdigit() else None
            return {
                "title": title,
                "first_author": first_author,
                "year": year,
                "pmid": pmid_clean,
            }
        except Exception:
            if attempt < 2:
                time.sleep(0.5)
                continue
            return None
    return None


@dataclass
class ProvenanceResult:
    """Result of a single bound's provenance validation."""

    bound_id: str
    ok: bool
    errors: list[str] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)

# Default YAML location (relative to repo root).
_DEFAULT_YAML = Path(__file__).resolve().parent.parent / "scenarios" / "qualitative_bounds.yaml"


class QualitativeBound(BaseModel):
    """A literature-backed qualitative bound on a PDAC TME observable."""

    bound_id: str = Field(description="Unique identifier, e.g. 'cd8_exhaustion_min_diagnosis'")
    description: str = Field(description="What this bound represents biologically")
    cancer_type: str = Field(default="PDAC")

    # --- Value specification (unified: single bound OR range) ---
    lower: Optional[float] = Field(default=None, description="Lower bound (inclusive)")
    upper: Optional[float] = Field(default=None, description="Upper bound (inclusive)")
    units: str = Field(description="Pint-parseable units (e.g. 'mmHg', 'dimensionless', 'uM')")

    # --- Provenance ---
    rationale: str = Field(description="Why this value/range was chosen")
    pmid: Optional[str] = Field(default=None, description="PubMed ID (fallback when DOI is null)")
    evidence_snippet: str = Field(
        description="Verbatim quote from source supporting the threshold",
    )
    inputs: list[EstimateInput] = Field(default_factory=list)
    primary_data_source: Optional[Source] = None
    secondary_data_sources: list[SecondarySource] = Field(default_factory=list)
    source_relevance: Optional[SourceRelevanceAssessment] = None

    # --- Category ---
    category: str = Field(
        description="Grouping key: baseline_tme, clinical_range, cell_composition, "
        "temporal_dynamics, treatment_response, qss_consistency"
    )
    tags: list[str] = Field(default_factory=list)

    # --- Validators ---

    @model_validator(mode="after")
    def _at_least_one_bound(self) -> "QualitativeBound":
        if self.lower is None and self.upper is None:
            raise ValueError(f"Bound '{self.bound_id}': at least one of lower/upper must be set")
        return self

    @model_validator(mode="after")
    def _units_parseable(self) -> "QualitativeBound":
        try:
            _UREG.parse_expression(self.units)
        except pint.UndefinedUnitError as exc:
            raise ValueError(f"Bound '{self.bound_id}': units '{self.units}' not Pint-parseable") from exc
        return self

    # --- Lazy provenance validation (requires network) ---

    def validate_provenance(self) -> ProvenanceResult:
        """Validate provenance by resolving DOIs and checking metadata.

        Requires network access (CrossRef API, ~1s per DOI).
        Call explicitly — not triggered at construction time.

        Checks:
            - primary_data_source present (unless qss_consistency category)
            - DOI resolves via CrossRef
            - CrossRef year matches YAML year
            - CrossRef first_author fuzzy-matches YAML first_author
            - secondary_data_sources DOIs resolve (if present)
        """
        errors: list[str] = []
        warnings: list[str] = []

        src = self.primary_data_source

        # Check source exists for biology bounds
        if src is None:
            if self.category != "qss_consistency":
                errors.append("missing primary_data_source")
            return ProvenanceResult(self.bound_id, ok=not errors, errors=errors, warnings=warnings)

        # Resolve via DOI (primary) or PMID (fallback)
        if src.doi is not None:
            meta = resolve_doi(src.doi)
            if meta is None:
                errors.append(f"DOI '{src.doi}' did not resolve via CrossRef")
                return ProvenanceResult(self.bound_id, ok=False, errors=errors, warnings=warnings)
        elif self.pmid is not None:
            meta = resolve_pmid(self.pmid)
            if meta is None:
                errors.append(f"PMID '{self.pmid}' did not resolve via NCBI")
                return ProvenanceResult(self.bound_id, ok=False, errors=errors, warnings=warnings)
        else:
            warnings.append(f"no DOI or PMID for {src.source_tag} — cannot validate resolution")
            return ProvenanceResult(self.bound_id, ok=True, errors=errors, warnings=warnings)

        # Year
        if meta.get("year") != src.year:
            errors.append(
                f"year mismatch: YAML={src.year}, CrossRef={meta.get('year')}"
            )

        # First author (fuzzy — handles accents, transliteration)
        cr_author = meta.get("first_author", "")
        if not fuzzy_match(cr_author, src.first_author, threshold=0.7):
            errors.append(
                f"author mismatch: YAML='{src.first_author}', CrossRef='{cr_author}'"
            )

        # Title (warning only — titles can differ between preprint and published)
        cr_title = meta.get("title", "")
        if cr_title and not fuzzy_match(cr_title, src.title, threshold=0.6):
            warnings.append(
                f"title may not match: YAML='{src.title[:60]}...', "
                f"CrossRef='{cr_title[:60]}...'"
            )

        # Secondary sources
        for ss in self.secondary_data_sources:
            doi_or_url = ss.doi_or_url
            if doi_or_url and doi_or_url.startswith("10."):
                ss_meta = resolve_doi(doi_or_url)
                if ss_meta is None:
                    warnings.append(
                        f"secondary source '{ss.source_tag}' DOI did not resolve"
                    )

        return ProvenanceResult(
            self.bound_id, ok=not errors, errors=errors, warnings=warnings
        )


class QualitativeBoundsFile(BaseModel):
    """Top-level wrapper for the YAML file."""

    bounds: list[QualitativeBound]


def validate_all_provenance(
    bounds: dict[str, QualitativeBound],
) -> list[ProvenanceResult]:
    """Validate provenance for all bounds. Requires network.

    Returns list of ProvenanceResult (one per bound).
    """
    return [b.validate_provenance() for b in bounds.values()]


def load_bounds(path: Path | str | None = None) -> dict[str, QualitativeBound]:
    """Load and validate qualitative bounds from YAML.

    Returns:
        Dict keyed by ``bound_id``.

    Raises:
        FileNotFoundError: If the YAML file does not exist.
        pydantic.ValidationError: If any bound fails validation.
    """
    p = Path(path) if path is not None else _DEFAULT_YAML
    if not p.exists():
        raise FileNotFoundError(f"Qualitative bounds YAML not found: {p}")

    with open(p) as f:
        raw = yaml.safe_load(f)

    parsed = QualitativeBoundsFile.model_validate(raw)

    result: dict[str, QualitativeBound] = {}
    for b in parsed.bounds:
        if b.bound_id in result:
            raise ValueError(f"Duplicate bound_id: {b.bound_id}")
        result[b.bound_id] = b
    return result
