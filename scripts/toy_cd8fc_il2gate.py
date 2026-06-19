"""Toy: IL-2-niche-gated CD8 effector carrying capacity for the cd8_fc fix.

Diagnosis (v27/v28): treated CD8 is CAP-limited (rho_CD8_max Spearman +0.56 on
cd8_pct_nivo; trafficking inert) and barely rises under treatment (1.07x), so
cd8_fc ~ 1.3 vs target ~6 and cd8_pct_nivo 0.040 vs 0.082. Both treated targets
want MORE CD8 (no conflict). Fix = make the in-tumor CD8 cap treatment-responsive,
keyed to the IL-2 synaptic niche (the only signal that is 8x asymmetric AND equal
in both gvax arms; same signal f_IL2_synaptic uses for division destiny):

    rho_CD8_max_eff = rho_CD8_max * (1 + alpha * H_IL2cap)
    H_IL2cap = (f*IL2)^n / ((f*IL2)^n + EC50^n)

Asymmetry budget: the gate must lift the TREATED cap ~2x (so cd8_pct 0.04->0.08,
cd8_fc 1.3->~2.7, into its wide CI [2.7,8.9]) while barely moving BASELINE (cap leak
< ~5%, else cd8_density — already ~2sigma high — worsens). Traced operating points:
  V_LN.IL2: baseline 8.0e-7, treated 6.5e-6 nM (8.1x).  f_IL2_synaptic ~ 3000.
So niche conc f*IL2: baseline 2.4e-3, treated 1.95e-2 nM.

This toy solves the capped CD8 steady state (not just cap=CD8) so the drain damping
is included, and sweeps (alpha, EC50, n) for the (fold, baseline-leak) frontier.
"""
import numpy as np

# CD8 rate constants (order-of-magnitude, pdac_priors / Blessin)
P = 0.245      # k_CD8_T_pro (1/day)
D = 0.15       # net drain (death + exhaustion, 1/day)
K0_CELLS = 1.1e8   # baseline cap rho_CD8_max*V_T (cells) ~ baseline CD8 operating pt
I = 0.04 * D * K0_CELLS  # small influx (seed+traffic): a few % of cap turnover

F_SYN = 3000.0
IL2_BASE = 8.0e-7
IL2_TREAT = 6.5e-6
NICHE_BASE = F_SYN * IL2_BASE     # 2.4e-3
NICHE_TREAT = F_SYN * IL2_TREAT   # 1.95e-2

def hill(c, ec50, n):
    return c**n / (c**n + ec50**n)

def cd8_ss(K):
    """Capped CD8 steady state: 0 = I + P*CD8*(1-CD8/K) - D*CD8. Quadratic."""
    # (P/K)*CD8^2 + (D-P)*CD8 - I = 0
    a = P / K; b = D - P; c = -I
    disc = b*b - 4*a*c
    return (-b + np.sqrt(disc)) / (2*a)

cd8_base_nominal = cd8_ss(K0_CELLS)

def evaluate(alpha, ec50, n):
    Hb = hill(NICHE_BASE, ec50, n); Ht = hill(NICHE_TREAT, ec50, n)
    Kb = K0_CELLS * (1 + alpha*Hb); Kt = K0_CELLS * (1 + alpha*Ht)
    cb = cd8_ss(Kb); ct = cd8_ss(Kt)
    return ct/cb, cb/cd8_base_nominal, Hb, Ht  # treated-fold, baseline-leak, gates

print("Goal: treated CD8 fold ~2.0 (cd8_pct 0.04->0.08, cd8_fc 1.3->~2.7), baseline leak < 1.05")
print("="*86)
for n in [1, 2, 3]:
    # pick EC50 near geometric mean of baseline/treated niche so the gate sits on its rise
    print(f"\n--- Hill n={n} ---")
    print(f"  {'EC50':>8} {'alpha':>7} | {'treated_fold':>12} {'baseline_leak':>13} {'H_base':>7} {'H_treat':>7}")
    for ec50 in [NICHE_TREAT*0.5, NICHE_TREAT, NICHE_TREAT*2]:
        # solve alpha for treated_fold target 2.0 by bisection
        lo, hi = 0.0, 200.0
        for _ in range(60):
            mid = 0.5*(lo+hi)
            f,_,_,_ = evaluate(mid, ec50, n)
            if f < 2.0: lo = mid
            else: hi = mid
        alpha = 0.5*(lo+hi)
        fold, leak, Hb, Ht = evaluate(alpha, ec50, n)
        flag = "  <-- clean" if leak < 1.05 else ("  (leak)" if leak < 1.15 else "  (BAD leak)")
        print(f"  {ec50:8.4f} {alpha:7.1f} | {fold:12.2f} {leak:13.3f} {Hb:7.3f} {Ht:7.3f}{flag}")
print("\nRead: n=1 forces a large baseline leak (cd8_density worsens); n>=2 sharpens the 8x")
print("asymmetry so the treated cap lifts ~2x with <5% baseline leak. Use a cooperative")
print("(n=2) IL-2 gate; alpha and EC50 are SBI-calibrated around these values.")
