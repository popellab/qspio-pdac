#!/usr/bin/env python
"""Known-answer controls for the VPop weighting solver.

Run this BEFORE believing any ESS collapse. Is the solver broken, or is the driver
misconfigured? (2026-07-14: it was the driver — see
notes/diagnostics/what_our_diagnostics_actually_measure.md)

Falsification strategy: run the solver on cases where the answer is known a priori.
  A. perfect model, EXACT self-target (p_hat == p_model by construction) -> must give ESS = N
  B. perfect model, real sample sizes, NO shrinkage (what run_vpop does today)
  C. perfect model, real sample sizes, WITH shrinkage (what the library asks for)
  D. REAL data, no shrinkage  (the 0.2% we reported)
  E. REAL data, with shrinkage
  F. genuinely displaced model, with shrinkage -> must STILL collapse (else shrinkage blinds us)

If B ~ D, the "collapse" is an estimator artifact and carries no information about our model.
If F stays high, shrinkage is a whitewash and we cannot use it.
"""
import os
import sys
import numpy as np
import pandas as pd

sys.path.insert(0, ".")
from workflows.run_vpop import load_cloud, select_observables, SCENARIOS, DEFAULT_CLASSIFIER, MODEL_VERSION
from workflows.emulator import scenario_observable_map, newest_pool_hash
from qsp_inference.legacy.weighting import fit_prevalence_weights
from qsp_inference.legacy.diagnostics import self_target_control, perfect_model_null

scenarios = list(SCENARIOS)
_anchor = os.environ.get("VPOP_ANCHOR") or newest_pool_hash("baseline_no_treatment", MODEL_VERSION)
print(f"[vpop_solver_control] anchor θ-hash: {_anchor}")
theta, param_names, obs_frames = load_cloud(scenarios, anchor_theta_hash=_anchor)
sim_obs, obs_names, observed = select_observables(scenarios, obs_frames)

# ---- collect the REAL published sample size per observable (run_vpop drops this) ----
n_obs = {}
for scen in scenarios:
    cal_dirs = SCENARIOS[scen].get("calibration_targets", [])
    cross_dirs = SCENARIOS[scen].get("cross_scenario_targets", [])
    omap = scenario_observable_map(scen, cal_dirs, cross_dirs)
    for row in omap.itertuples():
        key = f"{scen}/{row.test_statistic_id}"
        if key in observed:
            n_obs[key] = int(row.sample_size)
missing = [n for n in obs_names if n not in n_obs]
assert not missing, f"no sample_size for {missing[:3]}"

finite = np.isfinite(sim_obs).all(axis=1)
keep = finite.copy()
from qsp_inference.inference.restriction import RestrictionClassifier
clf = RestrictionClassifier.load(DEFAULT_CLASSIFIER)
keep &= np.asarray(clf.accept_named(theta, param_names, threshold=0.5), dtype=bool)
sim_c = sim_obs[keep]
N = len(sim_c)

ns = np.array([n_obs[n] for n in obs_names])
print(f"\n{'='*74}")
print(f"cloud N = {N}   observables = {len(obs_names)}   constraints ~ {len(obs_names)*4}")
print(f"published sample sizes: min={ns.min()}  median={int(np.median(ns))}  max={ns.max()}")
print(f"{'='*74}\n")

kw = dict(n_bins=5, ridge=1e-3)


def ess(res):
    return f"ESS {res.ess:8.1f} / {N}  ({res.ess/N:6.2%})   tau2={res.tau2:.4f}"


# --- A. solver soundness: EXACT self-target. p_hat == p_model. Answer must be ESS = N. ---
exact_self = {n: sim_c[:, k] for k, n in enumerate(obs_names)}
rA = fit_prevalence_weights(sim_c, exact_self, obs_names, **kw)
print(f"A. perfect model, EXACT self-target (no sampling noise at all)")
print(f"   {ess(rA)}      <- MUST be ~100% if the solver is sound\n")

# --- B. perfect model, real n, NO shrinkage  == exactly what run_vpop.py does today ---
nullB = perfect_model_null(sim_c, obs_names, n_obs, reps=7, seed=0, **kw)
print(f"B. PERFECT model, real published n, NO shrinkage  [= run_vpop.py today]")
print(f"   ESS {np.median(nullB):8.1f} / {N}  ({np.median(nullB)/N:6.2%})   "
      f"(range {nullB.min():.0f}-{nullB.max():.0f})\n")

# --- C. perfect model, real n, WITH shrinkage ---
# perfect_model_null() takes n_obs positionally AND forwards **kw, so it cannot pass
# n_obs through to the fit. Inline the same loop with shrinkage on.
_rng = np.random.default_rng(0)
nullC = np.array([
    fit_prevalence_weights(
        sim_c,
        {nm: sim_c[_rng.choice(N, size=int(n_obs[nm]), replace=True), k]
         for k, nm in enumerate(obs_names)},
        obs_names, n_obs=n_obs, **kw,
    ).ess
    for _ in range(7)
])
print(f"C. PERFECT model, real published n, WITH shrinkage [= the library's instruction]")
print(f"   ESS {np.median(nullC):8.1f} / {N}  ({np.median(nullC)/N:6.2%})   "
      f"(range {nullC.min():.0f}-{nullC.max():.0f})\n")

# --- D / E. REAL observed data ---
rD = fit_prevalence_weights(sim_c, observed, obs_names, **kw)
print(f"D. REAL data, NO shrinkage   [= the 0.2% we reported]")
print(f"   {ess(rD)}\n")

rE = fit_prevalence_weights(sim_c, observed, obs_names, n_obs=n_obs, **kw)
print(f"E. REAL data, WITH shrinkage")
print(f"   {ess(rE)}\n")

# --- F. GENUINELY displaced model: shift every observed sample by +2 cloud SDs. ---
#     Shrinkage must NOT rescue this, or it is a whitewash.
displaced = {}
for k, n in enumerate(obs_names):
    sd = np.std(sim_c[:, k])
    displaced[n] = np.asarray(observed[n], dtype=float) + 2.0 * sd
rF = fit_prevalence_weights(sim_c, displaced, obs_names, n_obs=n_obs, **kw)
print(f"F. DISPLACED model (+2 SD on every observable), WITH shrinkage")
print(f"   {ess(rF)}      <- MUST still collapse, else shrinkage is a whitewash\n")

# --- self-target control, both ways ---
cA = self_target_control(sim_c, obs_names, **kw)
cB = self_target_control(sim_c, obs_names, n_obs=n_obs, **kw)
print(f"self-target control  no shrinkage = {cA:6.1%}   [what --diagnose prints; 'LOW' if <40%]")
print(f"self-target control  w/ shrinkage = {cB:6.1%}")

print(f"\n{'='*74}")
print("VERDICT")
print(f"{'='*74}")
d2 = lambda e: N / e - 1.0
print(f"  D2 real (no shrink)    = {d2(rD.ess):9.1f}")
print(f"  D2 perfect (no shrink) = {d2(np.median(nullB)):9.1f}")
print(f"  misspecification ratio = {d2(rD.ess)/d2(np.median(nullB)):9.2f}   "
      f"(~1 = indistinguishable from a PERFECT model)")
