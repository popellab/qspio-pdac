#!/usr/bin/env python
"""Train and persist the restriction classifier used to reject evolve-to-diagnosis
failures before simulation.

Loads (theta, valid_mask) from the 4 scenario test_stats parquets, fits the
classifier via qsp_inference.inference.train_restriction_classifier, saves to
``cache/restriction_classifier/``.
"""
from __future__ import annotations

import glob
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.ensemble import HistGradientBoostingClassifier

from qsp_inference.inference import train_restriction_classifier

ROOT = Path(__file__).resolve().parent.parent
OUT_DIR = ROOT / "cache" / "restriction_classifier"

# 2026-06-16: baseline retrain for the CD8 Tpex-reservoir cycle — 5 new
# progenitor-exhausted reservoir params (rho_pex_max, p_pex_renew, k_pex_diff,
# k_pex_death, k_pex_reflux) added to the prior (theta 250->255) plus the gateway
# exhaustion topology + CD8_total_T aggregate, which shift the evolve-to-diagnosis
# validity boundary. The classifier gates evolve-to-diagnosis success — the baseline
# gate shared by all scenarios — so it must train on the current-structure baseline
# pool. Updated 2026-06-17 to the v9 Treg/Th-niche pool (config hash 2a2d5e0c, after
# the rho_Treg_max re-scope + binding-cap Treg/Th fixes): 5k baseline run,
# 2704/5000 = 54.1% all-obs-finite. Earlier v8_tpex hash 225584f5 (Tpex features,
# 10k) is now stale w.r.t. the binding-cap Treg/Th structure.
# Updated 2026-06-30 to the post-merge TLA + cd8_fc param space (config hash
# a7b8fee3, model_version multi_scenario_v5_qual_migration): the feature/tla-compartment
# merge added the TLA module params (k_TLA_form/decay/egress, CD137_50, V_niche,
# CXCL13/CXCL9 secretion+EC50s) and split f_epitope_spread -> f_epitope_spread_CD4/CD8,
# taking the sampled baseline theta 255 -> 262. The 5k/255-feature fixture is now
# param-stale, so retrain on this 10k pool. (R_total_to_free_IL10 is an IL-10
# observation-transform aux, not a simulation param, so it is correctly absent here.)
POOLS = {
    "baseline_no_treatment": "cache/sbi_simulations/multi_scenario_v5_qual_migration_a7b8fee3_baseline_no_treatment/test_stats/*/test_stats.parquet",
}


def load_theta_and_valid_mask():
    theta = None
    valid = None
    names = None
    for scen, pattern in POOLS.items():
        paths = glob.glob(str(ROOT / pattern))
        df = pd.read_parquet(paths[0]).sort_values("sample_index").reset_index(drop=True)
        param_cols = [c for c in df.columns if c.startswith("param:")]
        x_cols = [c for c in df.columns if c != "sample_index" and not c.startswith("param:")]
        if theta is None:
            theta = df[param_cols].to_numpy()
            names = [c[len("param:"):] for c in param_cols]
        v = np.all(np.isfinite(df[x_cols].to_numpy()), axis=1)
        valid = v if valid is None else (valid & v)
    return theta, valid, names


def main() -> None:
    theta, valid, names = load_theta_and_valid_mask()
    print(f"Pool: {theta.shape[0]} theta × {theta.shape[1]} params")
    print(f"Joint survival: {valid.sum()}/{len(valid)} ({valid.mean():.1%})")

    # Low-capacity config for the 5k pool (Issue #192 cycle, 2026-05-20).
    # The 50k-tuned config (max_iter=1000, max_depth=8, l2=1.0) memorizes a
    # 5k x 216 pool outright: in-sample AUC 1.0, CV AUC 0.81, degenerate
    # threshold curve. Shallow trees + strong L2 + large min_samples_leaf +
    # early stopping keep generalization honest on the small pool. Revert to
    # the deeper config when retraining on a 50k pool.
    model = HistGradientBoostingClassifier(
        max_iter=800, max_depth=4, learning_rate=0.05,
        l2_regularization=10.0, min_samples_leaf=60,
        early_stopping=True, validation_fraction=0.2, n_iter_no_change=30,
        random_state=0,
    )
    clf = train_restriction_classifier(
        theta=theta, valid_mask=valid, feature_order=names,
        input_transform="log", default_threshold=0.5, cv_folds=5, model=model,
    )
    print(f"5-fold CV AUC: {clf.cv_auc:.4f}")
    print(f"In-sample AUC: {clf.in_sample_auc:.4f}")
    print(f"Threshold curve: {clf.threshold_curve}")

    clf.save(OUT_DIR)
    print(f"\nSaved to {OUT_DIR}/")


if __name__ == "__main__":
    main()
