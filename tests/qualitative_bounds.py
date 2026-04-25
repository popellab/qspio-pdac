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

import math
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable, Optional

import time

import pint
import requests
import yaml
from pydantic import BaseModel, Field, model_validator

from maple.core.calibration.shared_models import (
    EstimateInput,
    SecondarySource,
    Source,
)
from maple.core.calibration.validators import (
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
_DEFAULT_YAML = Path(__file__).resolve().parent / "qualitative_bounds.yaml"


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
    # source_relevance now lives inside primary_data_source / secondary_data_sources

    # --- Category ---
    category: str = Field(
        description="Grouping key: baseline_tme, clinical_range, cell_composition, "
        "temporal_dynamics, treatment_response, qss_consistency"
    )
    tags: list[str] = Field(default_factory=list)

    # --- Coverage-style testing (gh #57) ---
    coverage_threshold: Optional[float] = Field(
        default=None,
        description="Fraction of valid posterior/prior draws that must satisfy this "
        "bound for the test to pass. None → use the suite default. Tighter (0.95) "
        "for hard structural constraints; looser (0.7) for soft literature ranges.",
    )
    kind: Optional[str] = Field(
        default=None,
        description="'structural' = relational/perturbation/monotonicity bound that "
        "no single experiment quantifies (genuinely complementary to cal targets). "
        "'quantitative-analogue' = could in principle become a calibration target "
        "given the right extracted experiment.",
    )

    # --- Validators ---

    @model_validator(mode="after")
    def _at_least_one_bound(self) -> "QualitativeBound":
        if self.lower is None and self.upper is None:
            raise ValueError(f"Bound '{self.bound_id}': at least one of lower/upper must be set")
        return self

    @model_validator(mode="after")
    def _coverage_threshold_in_range(self) -> "QualitativeBound":
        ct = self.coverage_threshold
        if ct is not None and not (0.0 < ct <= 1.0):
            raise ValueError(
                f"Bound '{self.bound_id}': coverage_threshold must be in (0, 1]; got {ct}"
            )
        return self

    @model_validator(mode="after")
    def _kind_known(self) -> "QualitativeBound":
        if self.kind is not None and self.kind not in {"structural", "quantitative-analogue"}:
            raise ValueError(
                f"Bound '{self.bound_id}': kind must be 'structural' or "
                f"'quantitative-analogue'; got {self.kind!r}"
            )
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


# ===========================================================================
# Snapshot bounds checker
# ===========================================================================

#: Default cancer cell volume in mL (from parameters_PDAC.m: vol_cell)
VOL_CELL_ML = 2.57e-9


def _get(s: dict, key: str) -> float:
    """Get a species value, returning NaN if missing."""
    v = s.get(key)
    if v is None:
        return float("nan")
    return float(v)


# --- Observable computation functions ---
# Each takes a species dict and returns a float (or NaN if required species
# are missing). Shared across overlapping bound_ids.


def _compute_cd8_exh_fraction(s: dict, vol_cell_mL: float = VOL_CELL_ML) -> float:
    cd8, exh = _get(s, "CD8"), _get(s, "CD8_exh")
    total = cd8 + exh
    return exh / total if total > 0 else float("nan")


def _compute_cd8_treg_ratio(s: dict, vol_cell_mL: float = VOL_CELL_ML) -> float:
    cd8, treg = _get(s, "CD8"), _get(s, "Treg")
    return cd8 / treg if treg > 0 else float("nan")


def _compute_stromal_fraction(s: dict, vol_cell_mL: float = VOL_CELL_ML) -> float:
    c1, v_t = _get(s, "C1"), _get(s, "V_T")
    if v_t <= 0:
        return float("nan")
    return 1.0 - c1 * vol_cell_mL / v_t


#: Normal pancreas ECM concentration (mg/mL, wet-tissue basis).
#: = 5.0 µg/mg dry (Imamura 1995) × 0.22 dry fraction × 1.04 g/mL density
_NORMAL_ECM_CONC_MG_ML = 5.0e-3 * 0.22 * 1.04 * 1e3  # ≈ 1.144 mg/mL


def _compute_ecm_fold_change(s: dict, vol_cell_mL: float = VOL_CELL_ML) -> float:
    ecm = _get(s, "collagen")  # total collagen mass in mg
    v_t = _get(s, "V_T")  # tumor volume in mL
    if v_t <= 0:
        return float("nan")
    ecm_level = ecm / v_t  # mg/mL
    return ecm_level / _NORMAL_ECM_CONC_MG_ML


def _compute_apc_maturation(s: dict, vol_cell_mL: float = VOL_CELL_ML) -> float:
    cdc1 = _get(s, "cDC1")
    cdc2 = _get(s, "cDC2")
    mcdc1 = _get(s, "mcDC1")
    mcdc2 = _get(s, "mcDC2")
    mature = mcdc1 + mcdc2
    total = cdc1 + cdc2 + mcdc1 + mcdc2
    return mature / total if total > 0 else float("nan")


def _compute_VEGF(s: dict, vol_cell_mL: float = VOL_CELL_ML) -> float:
    return _get(s, "VEGF")


def _compute_caf_cancer_ratio(s: dict, vol_cell_mL: float = VOL_CELL_ML) -> float:
    apsc = _get(s, "aPSC_total")
    c_total = _get(s, "C_total")
    return apsc / c_total if c_total > 0 else float("nan")


def _compute_mycaf_fraction(s: dict, vol_cell_mL: float = VOL_CELL_ML) -> float:
    mycaf = _get(s, "myCAF")
    apsc = _get(s, "aPSC_total")
    return mycaf / apsc if apsc > 0 else float("nan")


def _compute_icaf_fraction(s: dict, vol_cell_mL: float = VOL_CELL_ML) -> float:
    icaf = _get(s, "iCAF")
    mycaf = _get(s, "myCAF")
    total = icaf + mycaf
    return icaf / total if total > 0 else float("nan")


def _compute_apcaf_fraction(s: dict, vol_cell_mL: float = VOL_CELL_ML) -> float:
    apcaf = _get(s, "apCAF")
    apsc = _get(s, "aPSC_total")
    return apcaf / apsc if apsc > 0 else float("nan")


def _compute_m2_m1_ratio(s: dict, vol_cell_mL: float = VOL_CELL_ML) -> float:
    m1 = _get(s, "Mac_M1")
    m2 = _get(s, "Mac_M2")
    return m2 / m1 if m1 > 0 else float("nan")


def _compute_treg_fraction(s: dict, vol_cell_mL: float = VOL_CELL_ML) -> float:
    treg = _get(s, "Treg")
    t_total = _get(s, "T_total")
    return treg / t_total if t_total > 0 else float("nan")


def _compute_tumor_diameter(s: dict, vol_cell_mL: float = VOL_CELL_ML) -> float:
    v_t = _get(s, "V_T")
    if math.isnan(v_t) or v_t <= 0:
        return float("nan")
    return 2.0 * (3.0 * v_t / (4.0 * math.pi)) ** (1.0 / 3.0)


#: Species required by each observable computation (for skip-on-missing logic).
_REQUIRED_SPECIES: dict[str, list[str]] = {
    "cd8_exhaustion_fraction_min_diagnosis": ["CD8", "CD8_exh"],
    "cd8_treg_ratio_max_diagnosis": ["CD8", "Treg"],
    "stromal_fraction_min_diagnosis": ["C1", "V_T"],
    "ecm_fold_change_range_diagnosis": ["collagen", "V_T"],
    "apc_maturation_max_diagnosis": ["cDC1", "cDC2", "mcDC1", "mcDC2"],
    "apc_maturation_min_diagnosis": ["cDC1", "cDC2", "mcDC1", "mcDC2"],
    "clinical_vegf_range": ["VEGF"],
    "caf_cancer_ratio_range": ["aPSC_total", "C_total"],
    "mycaf_fraction_min": ["myCAF", "aPSC_total"],
    "icaf_fraction_range": ["iCAF", "myCAF"],
    "apcaf_fraction_max": ["apCAF", "aPSC_total"],
    "m2_m1_ratio_range": ["Mac_M1", "Mac_M2"],
    "cd8_exhaustion_fraction_range": ["CD8", "CD8_exh"],
    "treg_fraction_min": ["Treg", "T_total"],
    "treg_fraction_max_diagnosis": ["Treg", "T_total"],
    "tumor_diameter_range": ["V_T"],
}

#: Maps snapshot-checkable bound_id -> observable computation function.
#: Each function has signature (species_dict, vol_cell_mL) -> float.
SNAPSHOT_OBSERVABLES: dict[str, Callable[[dict, float], float]] = {
    "cd8_exhaustion_fraction_min_diagnosis": _compute_cd8_exh_fraction,
    "cd8_treg_ratio_max_diagnosis": _compute_cd8_treg_ratio,
    "stromal_fraction_min_diagnosis": _compute_stromal_fraction,
    "ecm_fold_change_range_diagnosis": _compute_ecm_fold_change,
    "apc_maturation_max_diagnosis": _compute_apc_maturation,
    "apc_maturation_min_diagnosis": _compute_apc_maturation,
    "clinical_vegf_range": _compute_VEGF,
    "caf_cancer_ratio_range": _compute_caf_cancer_ratio,
    "mycaf_fraction_min": _compute_mycaf_fraction,
    "icaf_fraction_range": _compute_icaf_fraction,
    "apcaf_fraction_max": _compute_apcaf_fraction,
    "m2_m1_ratio_range": _compute_m2_m1_ratio,
    "cd8_exhaustion_fraction_range": _compute_cd8_exh_fraction,
    "treg_fraction_min": _compute_treg_fraction,
    "treg_fraction_max_diagnosis": _compute_treg_fraction,
    "tumor_diameter_range": _compute_tumor_diameter,
}


@dataclass
class BoundCheckResult:
    """Result of checking a single snapshot bound."""

    bound_id: str
    value: float
    lower: float | None
    upper: float | None
    passed: bool
    message: str


def _check_one_bound(
    bound_id: str,
    species_dict: dict,
    bound: QualitativeBound,
    vol_cell_mL: float,
) -> BoundCheckResult:
    """Evaluate a single snapshot bound against a species dict."""
    compute_fn = SNAPSHOT_OBSERVABLES.get(bound_id)
    if compute_fn is None:
        return BoundCheckResult(
            bound_id=bound_id,
            value=float("nan"),
            lower=bound.lower,
            upper=bound.upper,
            passed=True,
            message="not a snapshot-checkable bound (skipped)",
        )

    # Check required species are present
    required = _REQUIRED_SPECIES.get(bound_id, [])
    missing = [sp for sp in required if sp not in species_dict]
    if missing:
        return BoundCheckResult(
            bound_id=bound_id,
            value=float("nan"),
            lower=bound.lower,
            upper=bound.upper,
            passed=True,
            message=f"missing species {missing} (skipped)",
        )

    value = compute_fn(species_dict, vol_cell_mL)

    if math.isnan(value):
        return BoundCheckResult(
            bound_id=bound_id,
            value=value,
            lower=bound.lower,
            upper=bound.upper,
            passed=True,
            message="computed value is NaN (skipped)",
        )

    # Check bounds
    lo_ok = bound.lower is None or value >= bound.lower
    hi_ok = bound.upper is None or value <= bound.upper
    passed = lo_ok and hi_ok

    if passed:
        msg = "OK"
    else:
        parts = []
        if not lo_ok:
            parts.append(f"{value:.4g} < lower bound {bound.lower}")
        if not hi_ok:
            parts.append(f"{value:.4g} > upper bound {bound.upper}")
        msg = "; ".join(parts)

    return BoundCheckResult(
        bound_id=bound_id,
        value=value,
        lower=bound.lower,
        upper=bound.upper,
        passed=passed,
        message=msg,
    )


def check_snapshot_bounds(
    species_dict: dict,
    bounds: dict[str, QualitativeBound] | None = None,
    vol_cell_mL: float = VOL_CELL_ML,
) -> list[BoundCheckResult]:
    """Evaluate all snapshot bounds against a species dict.

    Args:
        species_dict: Maps species name -> numeric value (e.g. from sim_outputs["base"]).
        bounds: Pre-loaded bounds dict. If None, loads from default YAML.
        vol_cell_mL: Cancer cell volume in mL (for stromal fraction computation).

    Returns:
        List of BoundCheckResult, one per snapshot-checkable bound.
        Bounds where required species are missing return passed=True with a skip note.
    """
    if bounds is None:
        bounds = load_bounds()

    results = []
    for bound_id in SNAPSHOT_OBSERVABLES:
        bound = bounds.get(bound_id)
        if bound is None:
            continue
        results.append(_check_one_bound(bound_id, species_dict, bound, vol_cell_mL))
    return results


def is_valid_snapshot(
    species_dict: dict,
    bounds: dict[str, QualitativeBound] | None = None,
    vol_cell_mL: float = VOL_CELL_ML,
) -> bool:
    """Fast boolean: True if ALL snapshot bounds pass.

    Short-circuits on first failure for performance in SBI filtering loops.
    """
    if bounds is None:
        bounds = load_bounds()

    for bound_id in SNAPSHOT_OBSERVABLES:
        bound = bounds.get(bound_id)
        if bound is None:
            continue
        result = _check_one_bound(bound_id, species_dict, bound, vol_cell_mL)
        if not result.passed:
            return False
    return True


def filter_valid_snapshots(
    species_dicts: list[dict],
    bounds: dict[str, QualitativeBound] | None = None,
    vol_cell_mL: float = VOL_CELL_ML,
) -> list[int]:
    """Return indices of species dicts that pass all snapshot bounds.

    Args:
        species_dicts: List of species dicts (one per simulation).
        bounds: Pre-loaded bounds dict. If None, loads from default YAML.
        vol_cell_mL: Cancer cell volume in mL.

    Returns:
        List of indices into species_dicts for valid simulations.
    """
    if bounds is None:
        bounds = load_bounds()
    return [
        i for i, sd in enumerate(species_dicts)
        if is_valid_snapshot(sd, bounds=bounds, vol_cell_mL=vol_cell_mL)
    ]
