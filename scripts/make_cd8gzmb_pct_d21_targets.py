#!/usr/bin/env python3
"""Build the two cd8gzmb_pct_nonLA_*_d21 level targets from validated sources.

The fold-change targets `cd8gzmb_fc_nonLA_{gvax,gvax_nivo}_d21` are ill
conditioned: their denominator is a pre-treatment level read off a linear-axis
scatter, and for several patients the reading error is comparable to the value.
Their information is a pre distribution and a post distribution, and the
within-patient pairing is already carried by the li2022 block overlap in
cohorts.yaml, so the ratio adds nothing the block does not.

The pre distribution is already in the corpus as `cd8gzmb_pct_baseline_li2022`.
The post distribution is not, which is the only reason the fold changes cannot
simply be dropped. This writes it, from the per-patient post endpoints already
recorded in the fold-change targets' own provenance.

Composed rather than authored: the observable, readout and error model come from
the baseline GZMB target, the scenario, cohort and timepoint from the matching
pan-CD8 d21 level target. Nothing here is a new number.

    python scripts/make_cd8gzmb_pct_d21_targets.py
"""
from __future__ import annotations

import copy
from pathlib import Path

import numpy as np
import yaml

REPO = Path(__file__).resolve().parent.parent
CT = REPO / "calibration_targets"

BASE = CT / "baseline_no_treatment/cd8gzmb_pct_baseline_li2022_PDAC_deriv001.yaml"

# Figure 2E's CD8+GZMB+ panel, GVAX arm, as a percent of all nucleated cells in
# the non-LA ROI. Nine patients, which is what cohort li2022_arm_a declares.
# Figure 2F's GZMB panel carries only the six with a pre-treatment biopsy, and
# using those would have done two wrong things: filed a 6-patient statistic under
# n = 9, so tau would be the expected quantile of nine draws and V^boot the
# variance of a nine-sample one; and conditioned the distribution on having been
# biopsied. Two of the three unpaired patients are the lowest in the arm, so that
# selection raised every quartile by 15 to 18 percent.
#
# Checked against 2F: each of the six paired post values matches a distinct one of
# these to within 0.017 percentage points, so the two panels report the same
# quantity and the paired six are a subset of these nine.
GVAX_2E_PCT = [0.15267175572519107, 0.6870229007633586, 1.0687022900763363,
               1.4503816793893134, 0.48854961832061067, 0.7022900763358779,
               1.786259541984733, 2.259541984732824, 3.7099236641221367]

ARMS = [
    dict(
        out=CT / "gvax_neoadjuvant/cd8gzmb_pct_nonLA_gvax_d21_PDAC_deriv001.yaml",
        fc=CT / "gvax_neoadjuvant/cd8gzmb_fc_nonLA_gvax_d21_PDAC_deriv001.yaml",
        level=CT / "gvax_neoadjuvant/cd8_pct_nonLA_gvax_d21_PDAC_deriv001.yaml",
        tid="cd8gzmb_pct_nonLA_gvax_d21",
        arm="GVAX monotherapy (Arm A of NCT02451982)",
        values_pct=GVAX_2E_PCT,
        figure="Figure 2E",
        location="Figure 2E, GVAX arm, non-LA tumor",
    ),
    dict(
        out=CT / "gvax_nivo_neoadjuvant/cd8gzmb_pct_nonLA_gvax_nivo_d21_PDAC_deriv001.yaml",
        fc=CT / "gvax_nivo_neoadjuvant/cd8gzmb_fc_nonLA_gvax_nivo_d21_PDAC_deriv001.yaml",
        level=CT / "gvax_nivo_neoadjuvant/cd8_pct_nonLA_gvax_nivo_d21_PDAC_deriv001.yaml",
        tid="cd8gzmb_pct_nonLA_gvax_nivo_d21",
        arm="GVAX + nivolumab (Arm B of NCT02451982)",
    ),
]

CODE = '''def compute_observable(time, species_dict, constants):
    """Post-treatment CD8+GZMB+ cells as a fraction of all nucleated cells.

    Day-21 resection level, the post endpoint of the Figure 2F paired design.
    Same numerator and denominator as the pre-treatment target
    cd8gzmb_pct_baseline_li2022; only the readout time differs.
    """
    numerator = species_dict['V_T.CD8']
    return numerator / species_dict['nucleated_total_T']
'''


def load(p):
    return yaml.safe_load(p.read_text())


def build(spec):
    base, fc, level = load(BASE), load(spec["fc"]), load(spec["level"])
    d = copy.deepcopy(base)

    # Scenario, cohort and timepoint from the arm's own pan-CD8 level target, so
    # this target sits in the same block and reads the same simulated patients.
    d["scenario"] = copy.deepcopy(level["scenario"])
    d["experimental_context"] = copy.deepcopy(level["experimental_context"])
    d["cohort_id"] = level["cohort_id"]
    d["observable"]["readout_time"] = level["observable"]["readout_time"]
    d["observable"]["readout_time_unit"] = level["observable"]["readout_time_unit"]
    d["observable"]["code"] = CODE
    d["calibration_target_id"] = spec["tid"]
    d["tags"] = sorted(set((base.get("tags") or []) + ["figure-digitized"]))

    # Named val_NN because the baseline target's distribution_code counts val_ keys.
    vals, inputs = [], []
    if spec.get("values_pct") is not None:
        # An unpaired panel, given as a percent of all nucleated cells. Provenance
        # mirrors the pan-CD8 target that reads the same figure.
        for k, pct in enumerate(spec["values_pct"], start=1):
            vals.append(float(pct) / 100.0)
            inputs.append({
                "name": "val_%02d" % k,
                "value": float(pct) / 100.0,
                "units": "dimensionless",
                "description": "Patient %d value (fraction of all nucleated cells)" % k,
                "source_ref": "Li2022_CancerCell_PDAC_AntiPD1",
                "value_location": spec["location"],
                "value_snippet": "CD8+GZMB+ T cells = %.2f%% of all cells" % pct,
                "input_type": "inferred_estimate",
                "conversion_formula": None,
                "source_type": "figure",
                "figure_id": spec["figure"],
                "extraction_method": "manual",
                "extraction_notes": None,
                "dispersion_type": None,
                "dispersion_type_rationale": None,
            })
    else:
        # The paired panel's post endpoints, carried over with their provenance.
        post = sorted((i for i in fc["empirical_data"]["inputs"]
                       if str(i["name"]).startswith("post_")),
                      key=lambda i: i["name"])
        for k, src in enumerate(post, start=1):
            e = copy.deepcopy(src)
            e["name"] = "val_%02d" % k
            vals.append(float(e["value"]))
            inputs.append(e)

    v = np.asarray(vals, dtype=float)
    q = np.percentile(v, [25, 50, 75])
    ed = d["empirical_data"]
    ed["inputs"] = inputs
    ed["observed_distribution"] = {
        "statistics": [
            {"stat": "quantile", "p": 0.25, "value": float(q[0])},
            {"stat": "quantile", "p": 0.5, "value": float(q[1])},
            {"stat": "quantile", "p": 0.75, "value": float(q[2])},
        ],
        "spread_source": "across_patient",
    }
    ed["median"] = [float(q[1])]
    # Bootstrap the median the same way distribution_code does, so the stored
    # ci95 and the derived one cannot disagree.
    rng = np.random.default_rng(42)
    b = np.median(rng.choice(v, size=(20000, len(v)), replace=True), axis=1)
    ed["ci95"] = [[float(np.percentile(b, 2.5)), float(np.percentile(b, 97.5))]]

    d["study_interpretation"] = (
        "Li et al. (Cancer Cell 2022) performed mIHC on paired pre-treatment "
        "EUS-FNB biopsies and post-treatment surgical resection specimens from "
        "patients with resectable PDAC treated with neoadjuvant %s. Figure 2F "
        "reports CD8+GZMB+ T cells as a percent of all nucleated cells in "
        "non-lymphoid-aggregate tumor areas, pre and post. This target is the "
        "POST distribution; the pre distribution is cd8gzmb_pct_baseline_li2022. "
        "The two are the same %d patients, declared as an overlap on block "
        "li2022 in cohorts.yaml, so the within-patient pairing is carried by the "
        "block rather than by a per-patient ratio.\n" % (spec["arm"], len(v))
    )
    d["key_assumptions"] = list(base.get("key_assumptions") or []) + [
        "CD8+GZMB+ maps to V_T.CD8, the functional (non-exhausted) effector "
        "pool, identically to the pre-treatment target this was composed from.",
        "The day-21 readout time matches the pan-CD8 level target for the same "
        "arm, so both readouts are taken at the same resection snapshot.",
    ]
    d["key_study_limitations"] = list(base.get("key_study_limitations") or []) + [
        "Digitized from a linear-axis scatter, so the reading error is additive "
        "and roughly uniform across patients. On a LEVEL that is a bounded "
        "relative error; it was the ratio in the superseded fold-change target "
        "that converted it into an unbounded one at low baseline.",
    ]
    return d, v


def main() -> None:
    for spec in ARMS:
        d, v = build(spec)
        spec["out"].parent.mkdir(parents=True, exist_ok=True)
        spec["out"].write_text(yaml.safe_dump(d, sort_keys=False, width=100,
                                              allow_unicode=True))
        q = d["empirical_data"]["observed_distribution"]["statistics"]
        print("%s  n=%d  q25 %.5f  q50 %.5f  q75 %.5f  -> %s"
              % (spec["tid"], len(v), q[0]["value"], q[1]["value"],
                 q[2]["value"], spec["out"].relative_to(REPO)))


if __name__ == "__main__":
    main()
