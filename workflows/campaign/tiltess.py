"""Would tilting the diameter draw fix eq:elig's effective cloud size?

eq:elig samples the untilted population and corrects with ``w``, so the proposal
is F while the target is w.F. With ``w`` at median 0.027 the correction carries
everything and ESS/N is about a quarter, which is what sets both the 1/sqrt(ESS)
roughness and the O(1) gap between adjacent members' masses.

``load_gate`` shows the gate is separable: the trunk reads ``vartheta[:, keep]``,
which excludes the diameter, so

    w(theta) = A(theta_-d) * p_win(ld ; m_lo, m_hi, sigma)

with A independent of ld. p_win is a uniform on [m_lo, m_hi] convolved with
N(0, sigma^2), so the eligibility-tilted conditional of ld is available in closed
form, and drawing ld from it leaves the residual weight

    w~ = A(theta_-d) * Z(theta_-d),
    Z  = Phi((m_hi - m0)/sqrt(s0^2+sigma^2)) - Phi((m_lo - m0)/sqrt(s0^2+sigma^2))

where (m0, s0) is ld's Gaussian conditional under F given the member's other
coordinates. The diameter leaves the weight: instead of asking whether a member's
drawn diameter landed in its window, w~ asks what fraction of that member's
diameter distribution lies in it.

This computes both weights on the same cloud and compares their ESS. Nothing is
drawn from the tilt here and nothing is integrated -- if ESS does not move, the
rest of the design is not worth building.

Measured at the FITTED phi as well as at the plug-in. eq:elig's ESS 0.24 was
recorded at the fitted phi, where the population's diameters have moved off their
windows; at the plug-in the weights are already near uniform and there is little
to fix. The gap the tilt closes is between p_win at one drawn ld and Z, its
integral over that member's diameter, and that gap is largest exactly where the
drawn ld sits in a tail.

The weight here is the diameter GATE, not the status head. Only the gate
separates, so only the gate admits the tilt; the status head is an MLP over all
271 coordinates including the diameter and does not factor.
"""
from __future__ import annotations

import sys
from pathlib import Path

import jax
import jax.numpy as jnp
import numpy as np
from jax.scipy.stats import norm

sys.path.insert(0, str(Path(__file__).resolve().parent))
import probe  # noqa: E402
from residuals import _phi_hat  # noqa: E402

GATE = probe.VPOP / "gates" / "gate_08d_wd1e-3.npz"


def _gate_parts(path):
    """The pieces ``load_gate`` closes over, exposed rather than baked into w_fn."""
    d = np.load(path, allow_pickle=True)
    keep = np.asarray(d["keep"])
    parts = dict(keep=jnp.asarray(keep),
                 gate_idx=int(d["gate_idx"]),
                 x_mu=jnp.asarray(d["x_mu"][keep]),
                 x_sd=jnp.asarray(d["x_sd"][keep]),
                 sigma=float(d["sigma"]),
                 names=[str(x) for x in np.asarray(d["param_names"])])
    for tag in ("cut", "fail"):
        parts[tag] = [(jnp.asarray(d[f"{tag}_W{i}"]), jnp.asarray(d[f"{tag}_b{i}"]))
                      for i in range(int(d[f"{tag}_n"]))]
    return parts


def _fwd(ls, h):
    for i, (W, b) in enumerate(ls):
        h = h @ W + b
        if i < len(ls) - 1:
            h = jnp.tanh(h)
    return h


def _A_window(g, vartheta):
    """``(A, m_lo, m_hi)``. A is the non-failure factor, free of the diameter."""
    h = (vartheta[:, g["keep"]] - g["x_mu"]) / g["x_sd"]
    o = _fwd(g["cut"], h)
    m_lo = o[:, 0]
    m_hi = m_lo + jax.nn.softplus(o[:, 1])
    A = 1.0 - jax.nn.sigmoid(_fwd(g["fail"], h)[:, 0])
    return A, m_lo, m_hi


def _conditional_ld(mech, mu, omega, gate_idx):
    """``(m0, s0)`` per member: ld's Gaussian conditional under F given the
    member's other coordinates.

    Through the precision of R rather than a solve against R[-d,-d]: the
    conditional variance is 1/Lambda_dd and the mean reads one row of Lambda.
    """
    L = np.asarray(mech.L_R, dtype=float)
    R = L @ L.T
    Lam = np.linalg.inv(R)
    d = gate_idx
    lam_dd = float(Lam[d, d])
    zL = np.asarray(mech.zL, dtype=float)                    # (N, P), frozen
    off = Lam[d].copy()
    off[d] = 0.0
    z_cond_mean = -(zL @ off) / lam_dd                       # (N,)
    z_cond_sd = float(np.sqrt(1.0 / lam_dd))
    mu = np.asarray(mu, dtype=float)
    omega = np.asarray(omega, dtype=float)
    m0 = mu[d] + omega[d] * z_cond_mean
    s0 = omega[d] * z_cond_sd
    return jnp.asarray(m0), float(s0)


def _ess(w):
    w = np.asarray(w, dtype=float)
    return float(w.sum() ** 2 / np.sum(w ** 2))


def run(p, at, label):
    """``at`` is ``None`` for the plug-in, else ``(mu, omega)`` from a fit."""
    g = _gate_parts(GATE)
    names = list(p.parts["param_names"])
    if g["names"] != names:
        raise SystemExit("gate was trained on a different parameter vector")
    d = g["gate_idx"]
    print(f"  gate coordinate {d}: {names[d]}   sigma {g['sigma']:.4f}")
    print(f"  trunk sees {int(np.asarray(g['keep']).size)} of {len(names)}")

    if at is None:
        mu = jnp.asarray(p.prior.mu_0)
        omega = jnp.asarray(p.prior.omega_0)
    else:
        mu, omega = jnp.asarray(at[0]), jnp.asarray(at[1])
    print(f"\n  --- {label}")
    from qsp_inference.vpop.predict import patient_cloud
    vartheta = patient_cloud(mu, omega, p.mech)

    w_now = p.mech.w_fn(vartheta)
    A, m_lo, m_hi = _A_window(g, vartheta)
    m0, s0 = _conditional_ld(p.mech, mu, omega, d)
    tot = float(np.sqrt(s0 ** 2 + g["sigma"] ** 2))
    Z = norm.cdf((m_hi - m0) / tot) - norm.cdf((m_lo - m0) / tot)
    w_tilt = A * jnp.clip(Z, 1e-12, 1.0)

    ld = vartheta[:, d]
    p_win = (norm.cdf((ld - m_lo) / g["sigma"])
             - norm.cdf((ld - m_hi) / g["sigma"]))
    # w_fn clips at 1e-8, so reproduce it before claiming the factorisation holds
    check = jnp.clip(A * jnp.clip(p_win, 0.0, 1.0), 1e-8, 1.0)
    err = float(jnp.max(jnp.abs(check - w_now)))
    print(f"\n  factorisation A*p_win against w_fn: max |diff| {err:.3g}")
    if err > 1e-8:
        raise SystemExit("the gate does not factorise the way the tilt assumes, "
                         "so w~ = A*Z is not the residual weight")

    n = w_now.size
    print(f"\n  N = {n}")
    for tag, w in (("w        (today, F as proposal)", w_now),
                   ("w~ = A.Z (tilted diameter)    ", w_tilt)):
        wn = np.asarray(w, dtype=float)
        print(f"    {tag}  mean {wn.mean():.4f}  median {np.median(wn):.4f}  "
              f"ESS {_ess(wn):8.1f}  ESS/N {_ess(wn) / n:.3f}")

    a = np.asarray(A, dtype=float)
    zz = np.asarray(Z, dtype=float)
    print(f"\n    of which A alone: ESS/N {_ess(a) / n:.3f}   "
          f"Z alone: ESS/N {_ess(zz) / n:.3f}")
    print(f"    p_win at the drawn ld: median {float(np.median(np.asarray(p_win))):.4f}"
          f"   Z: median {float(np.median(zz)):.4f}")
    return None


def _fitted(p, fit):
    import glob
    cs = {i: np.load(q, allow_pickle=True) for i, q in
          enumerate(sorted(glob.glob(str(fit / "chain_*.npz"))))}
    if not cs:
        raise SystemExit("no chains in %s" % fit)
    mu, omega, _a, _b, _bf, _lr = _phi_hat(p.prior, cs, sorted(cs))
    return mu, omega


if __name__ == "__main__":
    import argparse

    ap = argparse.ArgumentParser()
    ap.add_argument("--n-cloud", type=int, default=1000)
    ap.add_argument("--fit", default="levels_08e_122")
    ap.add_argument("--mu-basis", default="basis_w_k16_122.npz")
    a = ap.parse_args()
    # The prior shaping eliggap uses, so the fitted phi lands in the same space
    # it was sampled in, plus the gate that makes the tilt available at all.
    kw = dict(pinned=False, fix_s=True,
              fix_omega=("initial_tumour_diameter",),
              mu_basis=probe.VPOP / a.mu_basis, eligibility=True, gate=GATE)
    fit = probe.VPOP / a.fit

    print("######## smoke")
    ps = probe.load(n_cloud=probe.SMOKE_CLOUD, **kw)
    run(ps, None, "plug-in (mu_0, omega_0)")
    run(ps, _fitted(ps, fit), "fitted phi")

    print(f"\n######## real, n_cloud {a.n_cloud}")
    pr = probe.load(n_cloud=a.n_cloud, **kw)
    run(pr, None, "plug-in (mu_0, omega_0)")
    run(pr, _fitted(pr, fit), "fitted phi")
    print("\n### TILTESS DONE")
