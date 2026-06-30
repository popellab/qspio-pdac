"""Toy steady-state model for the macrophage niche carrying-cap proposal.

Question (from the v26 trace, d21 gvax): the model gives total TAM ~3.2x too
abundant AND M2/M1 ~11.5 vs observed ~1.4. Does a single density-dependent
recruitment cap (rho_Mac_max) fix BOTH, or do we also need a polarization lever?

Two analytical facts drive the toy:

1. ABUNDANCE is cap-controlled and split-independent. Summing the two macrophage
   ODEs (death k_d common, eradication clearance ~0 at d21 since C_total is large),
   the M1<->M2 polarization terms cancel:
       d(m1+m2)/dt = R - k_d (m1+m2)      [R = total recruitment density rate]
   so total TAM = R/k_d regardless of the split. With a logistic recruitment cap
   R -> R (1 - M/rho),  M_ss = R*rho/(k_d*rho + R). To cut total 3.2x set rho ~ M*/3.2.

2. SPLIT is set by the balance of entry-skew + M1->M2 (phi) vs M2->M1 (g), and phi
   feeds back on m2 (M2 secretes TGFb + IL-10 which raise phi). We bracket the
   M2-secreted fraction f_fb of the phi drive (the running k_Mac_rec sweep measures
   the true value): f_fb=0 -> phi exogenous, cap can't help the split; f_fb high ->
   cutting M2 unwinds phi and the cap fixes the split too.

Units are normalized so the uncapped total TAM density M* = R/k_d = 1; rho is then
expressed as a fraction of the current total (rho=0.31 == a 3.2x cut). Real rate
constants k_M2_pol=0.1, k_M1_pol=0.045, k_Mac_death=0.05 (pdac_priors.csv). The
repolarization gate g is held constant (conservative: ignores the stabilizing
M1->IL-12->repol loop, which would help the split further).
"""
import numpy as np
from scipy.optimize import brentq, fsolve

K_D = 0.05      # k_Mac_death
K_M2POL = 0.1   # k_M2_pol  (M1->M2, x phi)
K_M1POL = 0.045 # k_M1_pol  (M2->M1, x g)

R_UNCAPPED = K_D * 1.0   # so M* = R/k_d = 1 (normalized)

TARGET_RATIO = 1.4       # observed M2/M1 (m1tam/m2tam targets)
UNCAPPED_RATIO = 11.5    # v26 model M2/M1 at d21 gvax

def hill(x, k):  # saturating, x and k same units
    return x / (x + k)

def phi_of_m2(m2, f_fb, phi_star, m2_star):
    """phi drive as a function of M2 density, with M2-secreted fraction f_fb.
    Calibrated so phi(m2_star)=phi_star. Models phi = saturating in (a*m2 + b),
    where a*m2_star/(a*m2_star+b) = f_fb sets how much of the signal is from M2."""
    if f_fb <= 1e-9:
        return phi_star                      # phi fully exogenous: no feedback
    # signal s = a*m2 + b; choose EC50=1 in signal units; calibrate so
    # phi_star = s*/(s*+1)  and  a*m2_star/s* = f_fb.
    s_star = phi_star / (1.0 - phi_star)     # invert hill at the operating point
    a = f_fb * s_star / m2_star
    b = (1.0 - f_fb) * s_star
    s = a * m2 + b
    return s / (s + 1.0)

def steady_state(rho, f_fb, g):
    """Solve (m1,m2) SS with recruitment cap rho (fraction of M*) and repol gate g.
    Returns (m1, m2, total, ratio, phi)."""
    # First calibrate phi_star + g jointly are NOT both free; g is passed in, and
    # phi_star is whatever reproduces UNCAPPED_RATIO at the uncapped fixed point.
    # We solve the coupled system; phi_star/m2_star come from the uncapped solve.
    def resid(x, rho_, phi_star_, m2_star_):
        m1, m2 = np.maximum(x, 1e-12)
        M = m1 + m2
        R = R_UNCAPPED * max(0.0, 1.0 - M / rho_) if np.isfinite(rho_) else R_UNCAPPED
        phi = phi_of_m2(m2, f_fb, phi_star_, m2_star_)
        f1 = R * (1 - phi) - K_M2POL * phi * m1 + K_M1POL * g * m2 - K_D * m1
        f2 = R * phi       + K_M2POL * phi * m1 - K_M1POL * g * m2 - K_D * m2
        return [f1, f2]
    # uncapped operating point: total=1, ratio=UNCAPPED_RATIO
    m1_star = 1.0 / (1 + UNCAPPED_RATIO)
    m2_star = UNCAPPED_RATIO / (1 + UNCAPPED_RATIO)
    # find phi_star (with this g) that makes the uncapped system sit at that ratio
    def ratio_err(phi_star_):
        sol = fsolve(resid, [m1_star, m2_star], args=(np.inf, phi_star_, m2_star),
                     full_output=False)
        m1, m2 = np.maximum(sol, 1e-12)
        return m2 / m1 - UNCAPPED_RATIO
    phi_star = brentq(ratio_err, 1e-4, 1 - 1e-6)
    # now solve at the requested cap
    sol = fsolve(resid, [m1_star, m2_star], args=(rho, phi_star, m2_star))
    m1, m2 = np.maximum(sol, 1e-12)
    return m1, m2, m1 + m2, m2 / m1, phi_of_m2(m2, f_fb, phi_star, m2_star)

# Calibrate g so the uncapped ratio is reproducible across f_fb (g sets the
# achievable floor of the split). Use a single g; report sensitivity to f_fb.
G = 0.15  # repolarization gate (cold tumor: low IL-12/IFNg -> weak M2->M1)

print("="*78)
print("ABUNDANCE (split-independent):  M_ss = R*rho/(k_d*rho + R),  M* = 1")
print("-"*78)
for rho in [np.inf, 1.0, 0.5, 0.31, 0.2]:
    M = 1.0 if not np.isfinite(rho) else R_UNCAPPED*rho/(K_D*rho + R_UNCAPPED)
    lbl = "uncapped" if not np.isfinite(rho) else f"rho={rho:.2f}*M*"
    print(f"  {lbl:14s} -> total TAM = {M:.3f}*M*   ({1/M:.2f}x reduction)")
print("  => to cut total 3.2x, cap ceiling rho ~ 0.31*M* (then M_ss ~ 0.31*M*).")

print("="*78)
print(f"SPLIT vs cap, bracketing M2-secreted phi fraction f_fb  (g={G}, target r={TARGET_RATIO})")
print("-"*78)
print(f"  {'cap rho':>10} | " + " | ".join(f"f_fb={f:.1f}" for f in [0.0,0.3,0.6,0.9]))
for rho in [np.inf, 1.0, 0.5, 0.31, 0.2]:
    cells = []
    for f_fb in [0.0, 0.3, 0.6, 0.9]:
        _, _, _, r, _ = steady_state(rho, f_fb, G)
        cells.append(f"r={r:5.2f}")
    lbl = "uncapped" if not np.isfinite(rho) else f"{rho:.2f}*M*"
    print(f"  {lbl:>10} | " + " | ".join(cells))
print("-"*78)
print("READ: f_fb=0 column flat at 11.5 (cap doesn't touch split -> need polarization")
print("lever too). Higher f_fb -> cap alone pulls r down toward target. The running")
print("k_Mac_rec sweep measures the TRUE f_fb (does phi/TGFb/IL10 fall as M2 falls).")
