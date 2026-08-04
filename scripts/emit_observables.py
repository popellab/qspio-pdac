#!/usr/bin/env python
"""Emit the Python observables module from the SBML, for the live targets only.

The symbol list is derived from the calibration targets rather than kept by hand,
so a target that starts naming a new aggregate widens the closure and the
simulator's output contract with it instead of failing at fit time.

Live means the five arm directories. ``cross_scenario``, ``mechanistic`` and
``excluded`` are not fit against, and including them pulls eight extra species
into the closure that no readout uses.
"""
from __future__ import annotations

import argparse
import glob
from pathlib import Path

import yaml

ARMS = [
    "baseline_no_treatment",
    "clinical_progression",
    "gvax_neoadjuvant",
    "gvax_nivo_neoadjuvant",
    "gvax_nivo_urelumab_neoadjuvant",
]


def live_symbols(root: Path) -> tuple[list[str], int]:
    symbols: set[str] = set()
    n = 0
    for arm in ARMS:
        for path in glob.glob(str(root / "calibration_targets" / arm / "**" / "*.yaml"),
                              recursive=True):
            if "/excluded/" in path:
                continue
            doc = yaml.safe_load(Path(path).read_text())
            if not isinstance(doc, dict):
                continue
            obs = doc.get("observable")
            if isinstance(obs, dict) and obs.get("species"):
                symbols.update(obs["species"])
                n += 1
    return sorted(symbols), n


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root", type=Path, default=Path.cwd())
    ap.add_argument("--sbml", type=Path, default=None)
    ap.add_argument("--out", type=Path, default=None)
    args = ap.parse_args()

    sbml = args.sbml or args.root / "PDAC_model.sbml"
    out = args.out or args.root / "core/generated/observables.py"

    from qsp_codegen.codegen import SBMLModel
    from qsp_codegen.observables import emit, resolve

    symbols, n_targets = live_symbols(args.root)
    closure = resolve(SBMLModel(str(sbml)), symbols)

    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(emit(closure, source=sbml.name))
    (out.parent / "observables_symbols.txt").write_text("\n".join(symbols) + "\n")

    print(f"{n_targets} live targets -> {len(symbols)} symbols")
    print(f"{out}: {len(closure.states)} states, {len(closure.constants)} constants, "
          f"{len(closure.order)} rules")
    print("states:")
    for name in closure.states:
        print(f"  {name}")


if __name__ == "__main__":
    main()
