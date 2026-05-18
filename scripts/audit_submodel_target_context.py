"""Surface submodel-target context / known-mismatch flags for a parameter.

When the misspec audit flags a target as MECHANISM_MISSING with a submodel-
anchored driver, the FIRST move should be to check whether the submodel
target itself has a context mismatch with the realized calibration target
(marker definition, in vitro vs in vivo, cross-species, cell-line vs
primary). This script dumps the relevant YAML metadata and pattern-matches
for known mismatch tags, so you don't have to grep five fields by hand.

Usage:
    python scripts/audit_submodel_target_context.py k_M1_pol
    python scripts/audit_submodel_target_context.py --realized-target calibration_targets/baseline_no_treatment/m1_m2_ratio_PDAC_deriv001.yaml k_M1_pol

When --realized-target is given, the script also extracts marker/method
references from the realized target's `study_interpretation` and flags
divergences from the submodel target's markers.

Exit code 0 always; this is informational, not pass/fail.
"""
from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

import yaml

REPO = Path(__file__).resolve().parent.parent
SUBMODEL_DIR = REPO / "calibration_targets" / "submodel_targets"

# Pattern dictionaries for known mismatch flags.
MARKER_TOKENS = [
    "CD86", "CD80", "CD163", "CD206", "CD68", "iNOS", "NOS2", "Arg1", "Arginase",
    "IRF5", "IRF4", "HLA-DR", "MHC", "MRC1", "MARCO",
    "FoxP3", "CD25", "CD127", "CTLA4", "PD-1", "PD1", "PD-L1", "PDL1",
    "CD8", "CD4", "CD3", "Granzyme", "GzmB", "TIM3", "LAG3",
    "FAP", "alpha-SMA", "αSMA", "PDGFRa", "PDGFRb", "CD90", "Thy-1",
    "CXCR3", "CCR2", "CCR5", "CXCR4",
]

IN_VITRO_TOKENS = [
    "in vitro", "monolayer", "2D culture", "2-D culture", "transwell",
    "co-culture", "cell line", "cell-line", "primary cell line",
    "PBMC", "BMDM", "BMDC", "MDM", "isolated", "ex vivo",
    "FACS-sorted", "flow-sorted", "tissue dissociation",
]

CROSS_SPECIES_TOKENS = [
    "mouse", "murine", "rat", "rodent", "transgenic", "OT1", "OT-1", "OT2", "OT-2",
    "C57BL", "BALB/c", "B6", "NOD/SCID", "PDX", "xenograft",
    "KPC", "KrasG12D", "Pdx1-Cre",
]

CELL_LINE_TOKENS = [
    "MIA PaCa", "MiaPaCa", "Panc-1", "PANC1", "Panc1", "AsPC-1", "AsPC1",
    "BxPC-3", "BxPC3", "Capan", "HPAF", "HPAC", "PaTu", "S2-013",
    "L3.6pl", "SUIT-2", "T3M4",
]


def _load_yaml(path: Path) -> dict:
    return yaml.safe_load(path.read_text())


def _yaml_has_param(d: dict, param_name: str) -> bool:
    """Schema: parameters live at calibration.parameters."""
    if not isinstance(d, dict):
        return False
    params = d.get("calibration", {}).get("parameters", []) or []
    return any(p.get("name") == param_name for p in params)


def _find_submodel_targets_for_param(param_name: str, *, include_excluded: bool = False) -> list[Path]:
    """Find submodel target YAMLs whose calibration.parameters contains param_name."""
    matches = []
    pattern = "*.yaml"
    yamls = list(SUBMODEL_DIR.glob(pattern))
    if include_excluded:
        yamls += list((SUBMODEL_DIR / "excluded").glob(pattern))
    for yml in yamls:
        try:
            if _yaml_has_param(_load_yaml(yml), param_name):
                matches.append(yml)
        except Exception:
            continue
    return matches


def _scan_tokens(text: str, tokens: list[str]) -> list[str]:
    """Case-insensitive whole-word(-ish) scan."""
    if not text:
        return []
    found = []
    low = text.lower()
    for tok in tokens:
        # Use word boundary where possible; fall back to substring for hyphenated tokens.
        if "-" in tok or "/" in tok or "." in tok:
            if tok.lower() in low and tok not in found:
                found.append(tok)
        else:
            if re.search(rf"\b{re.escape(tok.lower())}\b", low) and tok not in found:
                found.append(tok)
    return found


def _summarize_yaml(path: Path) -> dict:
    """Extract the metadata fields we care about for a context audit."""
    d = _load_yaml(path)
    path = path.resolve()
    try:
        display_path = path.relative_to(REPO)
    except ValueError:
        display_path = path
    out = {
        "path": display_path,
        "target_id": d.get("target_id"),
        "tags": d.get("tags", []),
        "study_interpretation": d.get("study_interpretation", "") or "",
        "key_assumptions": d.get("key_assumptions", []) or [],
        "key_study_limitations": d.get("key_study_limitations", []) or [],
        "primary_data_source": d.get("primary_data_source", {}) or {},
    }
    haystack = " ".join([
        out["study_interpretation"],
        " ".join(out["key_assumptions"]),
        " ".join(out["key_study_limitations"]),
    ])
    out["_haystack"] = haystack
    out["markers"] = _scan_tokens(haystack, MARKER_TOKENS)
    out["in_vitro"] = _scan_tokens(haystack, IN_VITRO_TOKENS)
    out["cross_species"] = _scan_tokens(haystack, CROSS_SPECIES_TOKENS)
    out["cell_lines"] = _scan_tokens(haystack, CELL_LINE_TOKENS)
    return out


def _print_summary(s: dict, indent: str = "  ") -> None:
    print(f"{indent}path:         {s['path']}")
    print(f"{indent}target_id:    {s['target_id']}")
    if s["tags"]:
        print(f"{indent}tags:         {s['tags']}")
    pds = s["primary_data_source"]
    if pds:
        print(f"{indent}source_tag:   {pds.get('source_tag', '?')}")
        if pds.get("doi"):
            print(f"{indent}doi:          {pds['doi']}")
        elif pds.get("pmid"):
            print(f"{indent}pmid:         {pds['pmid']}")
    print(f"{indent}markers:      {s['markers'] or '(none detected)'}")
    if s["in_vitro"]:
        print(f"{indent}in vitro:     {s['in_vitro']}")
    if s["cross_species"]:
        print(f"{indent}cross-species:{s['cross_species']}")
    if s["cell_lines"]:
        print(f"{indent}cell lines:   {s['cell_lines']}")
    if s["key_study_limitations"]:
        print(f"{indent}limitations:")
        for lim in s["key_study_limitations"]:
            text = " ".join(str(lim).split())
            print(f"{indent}  - {text[:160]}{'...' if len(text) > 160 else ''}")


def _compare_markers(submodel_markers: list[str], realized_markers: list[str]) -> list[str]:
    """Return list of marker tokens that appear in only one side (potential mismatch)."""
    sm_only = set(submodel_markers) - set(realized_markers)
    rl_only = set(realized_markers) - set(submodel_markers)
    flags = []
    if sm_only:
        flags.append(f"submodel-only markers: {sorted(sm_only)}")
    if rl_only:
        flags.append(f"realized-only markers: {sorted(rl_only)}")
    return flags


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("param", help="QSP parameter name to look up (e.g., k_M1_pol)")
    ap.add_argument("--realized-target", type=Path, default=None,
                    help="Optional path to realized calibration target YAML "
                         "to cross-check marker references against.")
    args = ap.parse_args()

    submodel_yamls = _find_submodel_targets_for_param(args.param)
    if not submodel_yamls:
        excluded_match = [
            yml for yml in (SUBMODEL_DIR / "excluded").glob("*.yaml")
            if _yaml_has_param(_load_yaml(yml), args.param)
        ]
        if excluded_match:
            print(f"No ACTIVE submodel targets for `{args.param}`.")
            print(f"Found {len(excluded_match)} in excluded/ (preserved for provenance):")
            for yml in excluded_match:
                print(f"  - {yml.relative_to(REPO)}")
            print(f"\nParameter is CSV-only — see parameters/pdac_priors.csv")
            return 0
        print(f"No submodel targets (active or excluded) reference `{args.param}`.")
        print(f"Parameter is CSV-only — see parameters/pdac_priors.csv")
        return 0

    print(f"=== Submodel context audit for `{args.param}` ===")
    print(f"Found {len(submodel_yamls)} active target(s).\n")

    summaries = []
    for yml in submodel_yamls:
        s = _summarize_yaml(yml)
        summaries.append(s)
        print(f"[{yml.name}]")
        _print_summary(s)
        print()

    if args.realized_target is not None:
        if not args.realized_target.exists():
            print(f"Realized target not found: {args.realized_target}", file=sys.stderr)
            return 1
        print(f"=== Cross-check: realized target `{args.realized_target.name}` ===")
        r = _summarize_yaml(args.realized_target)
        _print_summary(r)
        print()
        for s in summaries:
            flags = _compare_markers(s["markers"], r["markers"])
            if flags:
                print(f"[mismatch flag: {s['path'].name}]")
                for f in flags:
                    print(f"  ⚠  {f}")
                print()

    # Aggregate mismatch warnings across all submodel targets.
    print("=== Aggregate mismatch flags ===")
    any_flag = False
    for s in summaries:
        flags = []
        if s["in_vitro"]:
            flags.append(f"in-vitro context ({', '.join(s['in_vitro'][:3])})")
        if s["cross_species"]:
            flags.append(f"cross-species ({', '.join(s['cross_species'][:3])})")
        if s["cell_lines"]:
            flags.append(f"cell-line model ({', '.join(s['cell_lines'][:3])})")
        if flags:
            any_flag = True
            print(f"  {s['path'].name}: {'; '.join(flags)}")
    if not any_flag:
        print("  (none detected from pattern scan)")

    return 0


if __name__ == "__main__":
    sys.exit(main())
