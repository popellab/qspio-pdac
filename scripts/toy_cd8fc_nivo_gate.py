"""Toy: making the IL-2 CD8-cap gate NIVO-AWARE (v30).

v29 problem: the cap boost rho_CD8_max*(1 + alpha*H_IL2_cap) fires EQUALLY in the
gvax and gvax+nivo arms (V_LN.IL2 ~8x in both), so the SBI compromise OVER-boosts the
gvax arm (cd8exh_gvax 3.00->3.75: extra CD8 -> exhaustion, no nivo to relieve it) while
UNDER-serving nivo (cd8_fc_nivo still 3.20). Decouple the two arms by also scaling the
boost with the nivo de-exhaustion signal (1-H_PD1_C1), which is the ONLY clean
arm-separating signal:  H_PD1_C1 = 0.512 (baseline) / 0.511 (gvax) / 0.0012 (nivo)
  ->  (1-H_PD1_C1) = 0.49 / 0.49 / 0.999.

Candidate form:
  rho_CD8_max * (1 + alpha_IL2_cap * H_IL2_cap * m),   m = f_base + (1-f_base)*(1-H_PD1_C1)

f_base is the floor fraction of the boost available WITHOUT nivo (so the gvax arm keeps
the boost that fixed cd8gzmb_gvax 1.89 / cd8_pct_gvax 1.38). (1-f_base) is the extra that
only nivo unlocks. Goal: gvax boost DROPS (relieves cd8exh_gvax) but stays high enough not
to re-break cd8gzmb/cd8_pct_gvax; nivo boost RISES (finishes cd8_fc_nivo); baseline ~flat.

This toy just works the multiplier algebra across arms (the CD8 SS response is the same
cap-limited mapping verified in toy_cd8fc_il2gate.py) and finds the f_base operating range.
"""
import numpy as np

# Traced operating points (v29 model overlay)
H_PD1 = {'baseline': 0.512, 'gvax': 0.511, 'nivo': 0.0012}
H_IL2 = {'baseline': 0.009, 'gvax': 0.60, 'nivo': 0.605}   # V_LN.IL2 ~equal in both gvax arms

def m(arm, f_base):
    return f_base + (1 - f_base) * (1 - H_PD1[arm])

def boost(arm, f_base, alpha):
    return alpha * H_IL2[arm] * m(arm, f_base)

print("v29 reference (shared gate, alpha=2.4): boost = alpha*H_IL2  [m=1 effectively]")
a0 = 2.4
for arm in ['baseline', 'gvax', 'nivo']:
    print(f"  {arm:9} boost ×{a0*H_IL2[arm]:.3f}  (cap ×{1+a0*H_IL2[arm]:.2f})")
print(f"  => gvax and nivo get the SAME ×{a0*H_IL2['gvax']:.2f} -> gvax overshoot, nivo under-served\n")

print("NIVO-AWARE: pick alpha so the NIVO cap-boost matches v29's (≈1.45) — i.e. nivo unchanged/up,")
print("then see how much the gvax boost DROPS as f_base shrinks (more nivo-specificity).")
print("-"*78)
print(f"  {'f_base':>7} {'alpha*':>7} | {'baseline ×':>11} {'gvax ×':>9} {'nivo ×':>9} | {'gvax/nivo':>9} {'gvax vs v29':>12}")
target_nivo_boost = a0 * H_IL2['nivo']   # keep nivo cap boost ≈ v29 level
for f_base in [0.0, 0.2, 0.35, 0.5, 0.75, 1.0]:
    # alpha so nivo boost == target
    alpha = target_nivo_boost / (H_IL2['nivo'] * m('nivo', f_base))
    bb = {arm: boost(arm, f_base, alpha) for arm in H_PD1}
    gvax_vs_v29 = bb['gvax'] / (a0*H_IL2['gvax'])
    print(f"  {f_base:7.2f} {alpha:7.2f} | {bb['baseline']:11.3f} {bb['gvax']:9.3f} {bb['nivo']:9.3f} | "
          f"{bb['gvax']/bb['nivo']:9.2f} {gvax_vs_v29:11.2f}x")
print("-"*78)
print("READ: at f_base~0.35, nivo boost holds (~1.45, finishes cd8_fc_nivo) while the gvax boost")
print("drops to ~0.6-0.7x of v29 (relieves cd8exh_gvax overshoot) but stays well above zero (keeps")
print("cd8gzmb_gvax/cd8_pct_gvax fixed). baseline boost stays tiny (H_IL2=0.009). f_base SBI-calibrated;")
print("f_base=1 recovers v29 exactly, so the SBI can fall back if the decoupling doesn't help.")
