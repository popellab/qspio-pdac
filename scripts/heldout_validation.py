"""Held-out cross-validation for the SBI calibration — an overtuning check.

The iterative calibration loop selects each "new best" on the same calibration
targets it scores against, with no held-out set. This script measures the
generalization gap directly: drop a group of targets from what the NPE
*conditions on* (via ``sbi_runner --drop-observables``, which reuses the cached
simulation pool — no new MATLAB/C++ sims), then score the held-out group under
that drop-trained posterior. The underlying simulator still writes ALL
observables to the predictive parquet, so the held-out targets are still scored.

Comparison per target:
  - in_sample_W : W under the FULL posterior (all targets conditioned) = the
    promoted run column in wasserstein_history.csv.
  - heldout_W   : W under the posterior that did NOT condition on this target's
    group.
  - gap = heldout_W - in_sample_W.

Interpretation:
  gap ~ 0      -> the model genuinely PREDICTS this target without being told it
                  (real structure; not overfit).
  gap >> 0     -> the target was being FIT; the posterior leaned on it (overfit).

Three granularities (--level), each a different question:
  scenario   -> does the calibration transfer across treatment arms? (strongest)
  cluster    -> does a mechanism prop up its own targets? (tests the structural edits)
  observable -> is any single target individually overfit? (finest, most runs)

Usage:
  python scripts/heldout_validation.py --level scenario
  python scripts/heldout_validation.py --level cluster
  python scripts/heldout_validation.py --level observable --only cd8_pct,cd4_pct,treg_density

Writes results/heldout_validation/<level>.csv incrementally (resumable-ish:
groups already in the CSV are skipped unless --force).
"""
from __future__ import annotations
import argparse
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO / "scripts"))
from ppc_wasserstein_diff import wasserstein_for_parquet, discover_runs_per_scenario  # noqa: E402

CACHE = REPO / "cache" / "sbi_simulations"
SCENARIOS = [
    "baseline_no_treatment",
    "clinical_progression",
    "gvax_neoadjuvant_zheng2022",
    "gvax_nivo_neoadjuvant_zheng2022",
    "gvax_nivo_urelumab_neoadjuvant_heumann2023",
]
IN_SAMPLE_COL = "v29_cd8fc_il2cap"  # the promoted full-posterior reference

# Mechanism clusters: regex matched (re.search) against the FULL target name.
CLUSTERS = {
    "cd8_abundance": r"cd8_pct|cd8_density|cd8exh|cd8_treg_ratio|cd8_exhausted_fraction|cd8_intla|exhaustion_worsens",
    "cd8_function": r"cd8_fc|cd8gzmb|cd8cd137|checkpoint_release",
    "cd4_composition": r"cd4_pct|cd4_helper|th_exhausted|treg_pct|treg_fraction|treg_density|treg_cd8_ratio|treg_fraction_baseline",
    "macrophage": r"m1tam|m2tam|m1_m2_ratio|tam_density|mdsc",
    "dc": r"cdc1|cdc2|apc_maturation",
    "ecm_caf": r"collagen|icaf_fraction|mycaf_fraction|apcaf_fraction|caf_no_resolution|ecm_concentration|stromal_fraction",
    "cytokine": r"IL10|IL6|ifng|ccl2|vegf",
    "tumor": r"tumor_fold|tumor_doubling|tumor_no_regression|nk_fraction|total_til",
}


def score_all() -> dict[tuple[str, str], float]:
    """W for every target under the CURRENT newest predictive parquet per scenario."""
    runs = discover_runs_per_scenario(CACHE, 1, allowed=set(SCENARIOS))
    out: dict[tuple[str, str], float] = {}
    for scen, pqs in runs.items():
        for tgt, w in wasserstein_for_parquet(pqs[0], scen, REPO).items():
            out[(scen, tgt)] = w
    return out


def run_drop(patterns: list[str]) -> int:
    cmd = [
        str(REPO / ".venv/bin/python"), "-m", "workflows.sbi_runner",
        "--scenarios", ",".join(SCENARIOS),
        "--cpp-branch", "feature/tla-compartment",
        "--with-submodel-sync", "--num-total-simulations", "5000",
        "--drop-observables", *patterns,
    ]
    log = REPO / "results" / "heldout_validation" / "_last_run.log"
    log.parent.mkdir(parents=True, exist_ok=True)
    with open(log, "w") as fh:
        proc = subprocess.run(cmd, cwd=REPO, stdout=fh, stderr=subprocess.STDOUT)
    return proc.returncode


def groups_for_level(level: str, only: list[str] | None) -> list[tuple[str, str, str]]:
    """Return [(group_label, drop_regex, membership_regex), ...]."""
    if level == "scenario":
        return [(s, rf"^{s}/", rf"^{s}/") for s in SCENARIOS]
    if level == "cluster":
        items = CLUSTERS.items()
        if only:
            items = [(k, v) for k, v in CLUSTERS.items() if k in only]
        return [(name, rx, rx) for name, rx in items]
    if level == "observable":
        hist = pd.read_csv(REPO / "notes/calibration/wasserstein_history.csv")
        tgts = hist["target"].tolist()
        if only:
            tgts = [t for t in tgts if any(o in t for o in only)]
        # exact-match drop (anchored) so we hold out exactly one observable
        return [(t, rf"/{t}$|^{t}$", rf"^{t}$") for t in tgts]
    raise SystemExit(f"unknown level {level}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--level", required=True, choices=["scenario", "cluster", "observable"])
    ap.add_argument("--only", default=None, help="comma list to restrict groups")
    ap.add_argument("--force", action="store_true", help="re-run groups already in the CSV")
    args = ap.parse_args()
    only = args.only.split(",") if args.only else None

    out_csv = REPO / "results" / "heldout_validation" / f"{args.level}.csv"
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    done = set()
    if out_csv.exists() and not args.force:
        done = set(pd.read_csv(out_csv)["group"].unique())

    hist = pd.read_csv(REPO / "notes/calibration/wasserstein_history.csv")
    insample = {(r.scenario, r.target): getattr(r, IN_SAMPLE_COL)
                for r in hist.itertuples() if not pd.isna(getattr(r, IN_SAMPLE_COL))}

    import re
    groups = groups_for_level(args.level, only)
    # Seed `rows` with any existing groups we are NOT re-running, so incremental
    # writes never clobber prior folds (the --only/--force re-run bug).
    rows = []
    if out_csv.exists():
        prior = pd.read_csv(out_csv)
        rerun = {lbl for lbl, _, _ in groups}
        rows = prior[~prior.group.isin(rerun)].to_dict("records")
    for label, drop_rx, mem_rx in groups:
        if label in done:
            print(f"[skip] {label} (already in {out_csv.name})")
            continue
        print(f"\n===== HOLD OUT [{args.level}] {label}  (drop /{drop_rx}/) =====", flush=True)
        rc = run_drop([drop_rx])
        if rc != 0:
            print(f"  !! drop run failed (rc={rc}); see _last_run.log")
            continue
        scored = score_all()
        mem = re.compile(mem_rx)
        n_held = 0
        for (scen, tgt), w_held in scored.items():
            if not mem.search(tgt) and not mem.search(f"{scen}/{tgt}"):
                continue
            w_in = insample.get((scen, tgt), np.nan)
            rows.append({"group": label, "scenario": scen, "target": tgt,
                         "in_sample_W": w_in, "heldout_W": w_held,
                         "gap": w_held - w_in})
            n_held += 1
        pd.DataFrame(rows).to_csv(out_csv, index=False) if rows else None
        # also append-merge with any prior content
        if out_csv.exists() and not rows:
            pass
        sub = pd.DataFrame([r for r in rows if r["group"] == label])
        print(f"  held-out {n_held} targets | in-sample mean {sub.in_sample_W.mean():.2f} "
              f"-> held-out mean {sub.heldout_W.mean():.2f}  (gap {sub.gap.mean():+.2f})", flush=True)

    if rows:
        # merge with existing
        full = pd.DataFrame(rows)
        if out_csv.exists():
            prior = pd.read_csv(out_csv)
            full = pd.concat([prior[~prior.group.isin(full.group.unique())], full], ignore_index=True)
        full.to_csv(out_csv, index=False)
        print(f"\nWROTE {out_csv}")
        print(f"OVERALL: in-sample mean {full.in_sample_W.mean():.3f} | "
              f"held-out mean {full.heldout_W.mean():.3f} | mean gap {full.gap.mean():+.3f}")


if __name__ == "__main__":
    main()
