"""Emit the VPop marginal fit targets as an editable CSV.

The point of this file is that the thing we are fitting to should be a visible,
hand-editable artifact -- not something assembled inside a loader. One row per
across-patient observable.

The ``kind`` column is the important one. ``real`` means the row's quantiles come
from genuinely digitized per-patient values (n=6-16, and the raw values are kept
in ``values``). ``synthesized`` means the calibration target's ``distribution_code``
fitted a parametric family to a published median + CI95 and drew 1e5-1e6 Monte
Carlo samples -- so the row's *shape* is our own assumption and only its center
and spread carry information. Of 49 rows, 21 are real and 28 synthesized; the
only real baseline observations are the two Fig 2F pre-treatment levels.

Reads nothing but the calibration-target YAMLs -- no simulation pool -- so the
fit-target definition can always be regenerated, including while the pool is
stale or mid-re-simulation.

    python -m workflows.make_marginal_targets
    python -m workflows.make_marginal_targets --out somewhere/else.csv
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

import yaml

from workflows.run_config import DEFAULT_SCENARIOS as SCENARIOS

OUT = Path("calibration_targets/vpop_marginal_targets.csv")

# Same id -> yaml rule as observation_bootstrap.build_bootstrap_samples.
CAL_DIRS = [
    "calibration_targets/baseline_no_treatment",
    "calibration_targets/gvax_neoadjuvant",
    "calibration_targets/gvax_nivo_neoadjuvant",
    "calibration_targets/gvax_nivo_urelumab_neoadjuvant",
    "calibration_targets/clinical_progression",
]


def _yaml_by_id() -> dict[str, dict]:
    out: dict[str, dict] = {}
    for d in CAL_DIRS:
        for yp in Path(d).glob("*.yaml"):
            try:
                data = yaml.safe_load(yp.read_text()) or {}
            except yaml.YAMLError:
                continue
            tid = data.get("calibration_target_id") or data.get("test_statistic_id") or yp.stem
            data["_path"] = str(yp)
            out[tid] = data
    return out


def _first(x):
    """empirical_data median/ci95 are wrapped in lists; unwrap one level."""
    if isinstance(x, (list, tuple)) and x:
        return x[0]
    return x


def _observed_targets(scenarios):
    """The across-patient targets and their observed samples, per scenario.

    Deliberately does NOT load the simulation pool. Everything this file emits
    comes from the calibration-target YAMLs -- the pool contributes nothing but
    a 30k-row read and, worse, a dependency: routing through
    ``run_vpop.select_observables`` meant the fit-target definition could not be
    regenerated whenever the pool was stale or mid-re-simulation, which is
    exactly when you want to look at what you are fitting to.

    Mirrors ``select_observables``'s filtering (drop cross ``::role`` inputs and
    ``center_only`` targets, require >= 4 finite samples) so the row set matches
    what the VPop fit actually uses.
    """
    from workflows.emulator import scenario_observable_map
    from workflows.observation_bootstrap import build_bootstrap_samples
    from workflows.run_config import DEFAULT_SCENARIOS as SCEN_CFG

    names: list[str] = []
    observed: dict[str, np.ndarray] = {}
    n_obs: dict[str, int] = {}
    skipped = {"cross": 0, "center_only": 0, "no_samples": 0}

    for scen in scenarios:
        cal_dirs = SCEN_CFG[scen].get("calibration_targets", [])
        cross_dirs = SCEN_CFG[scen].get("cross_scenario_targets", [])
        omap = scenario_observable_map(scen, cal_dirs, cross_dirs)
        ids = [r.test_statistic_id for r in omap.itertuples() if not r.is_cross]
        by_id = dict(zip(ids, build_bootstrap_samples(ids, list(cal_dirs), verbose=False)))

        for row in omap.itertuples():
            if row.is_cross:
                skipped["cross"] += 1
                continue
            if row.center_only:
                skipped["center_only"] += 1
                continue
            s = by_id.get(row.test_statistic_id)
            if s is None or np.isfinite(np.asarray(s, dtype=float)).sum() < 4:
                skipped["no_samples"] += 1
                continue
            key = f"{scen}/{row.test_statistic_id}"
            names.append(key)
            observed[key] = np.asarray(s, dtype=np.float64)
            n_obs[key] = max(int(row.sample_size), 1)

    print(
        f"Across-patient targets: {len(names)} "
        f"(skipped {skipped['center_only']} center_only, {skipped['cross']} cross, "
        f"{skipped['no_samples']} without samples)"
    )
    return names, observed, n_obs

# A sample array whose unique-value count is far below its length is a tiled set
# of real per-patient values; one where every draw is distinct is Monte Carlo.
REAL_UNIQUE_FRAC = 0.5


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", default=str(OUT))
    args = ap.parse_args()

    scenarios = list(SCENARIOS)
    obs_names, observed, n_obs = _observed_targets(scenarios)

    ydocs = _yaml_by_id()

    rows = []
    input_rows = []
    for name in obs_names:
        arr = np.asarray(observed[name], float)
        arr = arr[np.isfinite(arr)]
        uniq = np.unique(arr)
        is_real = uniq.size < arr.size * REAL_UNIQUE_FRAC
        scen, obs_id = name.split("/", 1)
        q = np.percentile(arr, [10, 25, 50, 75, 90])

        # What the YAML *declares* as the target summary, and what the paper
        # actually reported. For synthesized rows the declared median/ci95 is
        # the whole of the real information -- everything else in the row's
        # shape is the parametric family the distribution_code chose.
        doc = ydocs.get(obs_id, {})
        ed = doc.get("empirical_data", {}) or {}
        ci = _first(ed.get("ci95")) or [None, None]
        for inp in ed.get("inputs", []) or []:
            input_rows.append(
                {
                    "scenario": scen,
                    "observable": obs_id,
                    "kind": "real" if is_real else "synthesized",
                    "input": inp.get("name"),
                    "value": inp.get("value"),
                    "units": inp.get("units"),
                    "description": inp.get("description"),
                    "source_ref": inp.get("source_ref"),
                    "value_location": inp.get("value_location"),
                    "value_snippet": inp.get("value_snippet"),
                }
            )

        rows.append(
            {
                "scenario": scen,
                "observable": obs_id,
                "kind": "real" if is_real else "synthesized",
                "n_published": n_obs[name] if isinstance(n_obs, dict) else "",
                # Distinct values behind the row. For `real` rows this is the
                # digitized patient count and should equal n_published (it does
                # everywhere except cd8_pct_nonLA_gvax_nivo_d21, where two
                # patients digitize to the same value). Blank for `synthesized`
                # rows, where it would only report the Monte Carlo draw count.
                "n_unique": uniq.size if is_real else "",
                "q10": q[0],
                "q25": q[1],
                "median": q[2],
                "q75": q[3],
                "q90": q[4],
                "iqr": q[3] - q[1],
                # The YAML's declared summary. For synthesized rows compare
                # `median` (Monte Carlo) against `rep_median` (declared) -- they
                # should agree; a gap means the distribution_code's fitted family
                # does not reproduce the summary it was fitted to.
                "rep_median": _first(ed.get("median")),
                "rep_ci95_lo": ci[0],
                "rep_ci95_hi": ci[1],
                "units": ed.get("units"),
                "n_inputs": len(ed.get("inputs", []) or []),
                # Raw per-patient values, semicolon-joined -- populated only for
                # `real` rows, where there are 6-10 of them. These are ORDER
                # STATISTICS: val k is the k-th smallest value, not patient k.
                # Do not join across observables by index; that manufactures a
                # perfect rank correlation out of digitization order.
                "values": ";".join(f"{v:.6g}" for v in uniq) if is_real else "",
            }
        )

    df = pd.DataFrame(rows).sort_values(["kind", "scenario", "observable"])
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(out, index=False)

    # Companion long file: every reported number behind every row, with the
    # verbatim snippet it was read from. This is the raw data of record.
    inp = pd.DataFrame(input_rows).sort_values(["kind", "scenario", "observable", "input"])
    inp_path = out.with_name(out.stem + "_inputs.csv")
    inp.to_csv(inp_path, index=False)

    n_real = int((df["kind"] == "real").sum())
    print(f"Wrote {len(df)} rows -> {out}   ({n_real} real, {len(df) - n_real} synthesized)")
    print(f"Wrote {len(inp)} reported inputs -> {inp_path}")


if __name__ == "__main__":
    main()
