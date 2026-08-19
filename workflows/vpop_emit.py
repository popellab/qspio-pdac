"""eq:vpop: the virtual population, emitted as an ensemble.

One population per posterior draw of phi, never pooled, so that between-patient
variability and uncertainty about phi stay separable in whatever is computed
downstream. That is the draft's own reason and it is the whole point of emitting
S x N rather than S*N.

Three things this deliberately does NOT do.

eq:disc is not applied. ``a`` and ``b`` say how an assay reads, not how a patient
is, so a virtual patient is mu and Omega alone. Carrying them in would produce
numbers that stay plausible and are not patients.

The frozen common random numbers are not reused. eq:crn freezes z so that tau is
smooth in phi for the fit's gradient; a population drawn on the same 250 z is 250
distinct patients repeated. Fresh z per draw, through the same
``apply_margins`` so the logit margins are handled by the one expression the pool
and the fit both use.

The rows are not the deliverable. A statistic over n_c patients is not the
population functional it came from, and the draft is explicit that the functional
is read off here and never off a row.

GATING. The corpus is diagnosed PDAC: a patient is simulated to the diameter at
which they present and one that never reaches it produces no state to read, so
the training set is conditioned on an event eq:pop does not represent. eq:elig
gives w_i = P(diagnosed | theta_i) from the status head, calibrated to ECE 0.021
on the 2026-08d scoring block.

  --gate reject   keep patient i with probability w_i. The population of
                  patients who would present, which is what the corpus is.
  --gate weight   keep everyone and carry w as a sample weight.
  --gate none     the unconditioned population of eq:pop.

``--gate`` says which population comes out. Whether the FIT accounted for
selection is a separate question, it is a property of the chains, and the two
compose:

  fit gated      eq:pop is the population BEFORE selection. --gate none emits
                 it, --gate reject/weight emits the diagnosed subset. Both are
                 the model as fitted.
  fit ungated    eq:pop is ALREADY the diagnosed population, selection fused in
                 and unnamed. Gating here applies a correction the fit did not,
                 defensible for a deliverable but not the posterior predictive,
                 and --gate none does NOT recover the population before
                 selection.

Read off ``used_eligibility`` in the chains, which alt_sampler records. Chains
written before it did say "unknown" and are not guessed at: a gated and an
ungated fit have identical latent spaces, so nothing else in the file
distinguishes them.

    python vpop_emit.py --fit wnfull_diam --mu-basis basis_w_k16_122.npz \
        --draws 200 --patients 500 --gate reject --out vpop_122
"""
from __future__ import annotations

import argparse
import glob
import json

import numpy as np

import probe


def _fresh_cloud(p, mu, omega, z):
    """``(N, P)`` log theta on fresh z, through the fit's own margin expression."""
    import jax.numpy as jnp

    from qsp_inference.vpop.predict import apply_margins

    L_R = np.asarray(p.mech.L_R, dtype=float)
    zL = jnp.asarray(z @ L_R.T)
    return np.asarray(apply_margins(jnp.asarray(mu), jnp.asarray(omega), zL,
                                    p.mech.logit), dtype=float)


def _used_eligibility(fit) -> bool | None:
    """Did the FIT run with eq:elig on? ``None`` when the chains do not say.

    Not recoverable from the sites: a gated and an ungated fit have identical
    latent spaces, so this is only knowable if the sampler recorded it.
    alt_sampler writes ``used_eligibility``; chains from before that do not
    carry it and get an honest "unknown" rather than a guess.
    """
    ps = sorted(glob.glob(str(fit / "chain_*.npz")))
    if not ps:
        return None
    d = np.load(ps[0], allow_pickle=True)
    if "used_eligibility" not in d.files:
        return None
    return bool(np.asarray(d["used_eligibility"]).item())


def run(p, fit, n_draws, n_pat, gate, seed, out, scenarios):
    import dataclasses

    import jax.numpy as jnp

    from qsp_inference.vpop.fit import phi_from_sites, site_spec
    from qsp_inference.vpop.mechanism import arm_p_ok
    from qsp_inference.vpop.predict import natural_cloud, readout_cloud

    cs = [np.load(q, allow_pickle=True)
          for q in sorted(glob.glob(str(fit / "chain_*.npz")))]
    if not cs:
        raise SystemExit("no chains in %s" % fit)
    names = [n for n, _, _ in site_spec(p.prior)]
    pooled = {n: np.concatenate([np.asarray(c[n], float) for c in cs])
              for n in names if n in cs[0].files}
    total = len(next(iter(pooled.values())))
    ix = np.linspace(0, total - 1, min(n_draws, total)).astype(int)
    S, P = len(ix), len(p.parts["param_names"])
    print("  %d chains, %d pooled draws, %d populations of %d patients"
          % (len(cs), total, S, n_pat))

    rng = np.random.default_rng(seed)
    theta = np.empty((S, n_pat, P))
    w = np.empty((S, n_pat))
    keep = np.zeros((S, n_pat), bool)
    mu_s = np.empty((S, P))
    om_s = np.empty((S, P))

    # The arm build_elig_fn reads, and for its reason: evolve_to_diagnosis runs
    # once per theta BEFORE the arms split, so the rejection codes are identical
    # across arms and only the first is consulted. Taken from the same table
    # rather than picked, so this cannot drift from the fit's own gate.
    arm_name = p.parts["table"].scenarios[0][0]
    arm = p.parts["arms"][arm_name]
    print("  eq:elig status head from arm %r" % arm_name)
    used = _used_eligibility(fit)
    print("  fit used eq:elig: %s"
          % ("unknown, the chains do not record it" if used is None else used))

    for j, i in enumerate(ix):
        sites = {k: jnp.asarray(v[i]) for k, v in pooled.items()}
        mu, omega, a, b, beta_free, log_R = phi_from_sites(sites, p.prior)
        mu_s[j] = np.asarray(mu, float)
        om_s[j] = np.asarray(omega, float)
        z = rng.standard_normal((n_pat, P))
        lt = _fresh_cloud(p, mu, omega, z)
        theta[j] = lt
        w[j] = np.asarray(arm_p_ok(arm, jnp.asarray(lt)), dtype=float)
        if gate == "reject":
            keep[j] = rng.random(n_pat) < w[j]
        else:
            keep[j] = True
        if (j + 1) % 25 == 0:
            print("    %d/%d populations" % (j + 1, S), flush=True)

    print("\n  eq:elig weight over %d x %d patients: median %.3f  "
          "p5 %.3f  p95 %.3f" % (S, n_pat, np.median(w),
                                 np.percentile(w, 5), np.percentile(w, 95)))
    if gate == "reject":
        print("  gate reject: %.1f%% of drawn patients present at diagnosis "
              "(%d of %d), per-population %.0f to %.0f kept"
              % (100.0 * keep.mean(), int(keep.sum()), keep.size,
                 keep.sum(axis=1).min(), keep.sum(axis=1).max()))
    elif gate == "weight":
        ess = w.sum(axis=1) ** 2 / np.maximum((w ** 2).sum(axis=1), 1e-30)
        print("  gate weight: effective size per population, median %.0f of %d"
              % (np.median(ess), n_pat))
    else:
        print("  gate none: the unconditioned population of eq:pop")

    # a few marginals in natural units, so the file can be eyeballed
    nm = list(p.parts["param_names"])
    lg = p.mech.logit
    nat = np.exp(theta) if lg is None else np.where(
        np.asarray(lg)[None, None, :], 1.0 / (1.0 + np.exp(-theta)),
        np.exp(theta))
    sel = keep if gate == "reject" else np.ones_like(keep, bool)
    print("\n  %-34s %11s %11s %11s" % ("parameter", "p25", "p50", "p75"))
    for k in ("k_CD8_T_pro", "rho_Treg_max", "initial_tumour_diameter",
              "f_stroma_max", "k_C1_growth"):
        if k not in nm:
            continue
        v = nat[:, :, nm.index(k)][sel]
        print("  %-34s %11.4g %11.4g %11.4g"
              % (k, *np.percentile(v, [25, 50, 75])))

    if out is not None:
        np.savez_compressed(
            str(out) + ".npz", log_theta=theta, natural=nat, w=w, keep=keep,
            mu=mu_s, omega=om_s, draw_index=ix,
            param_names=np.array(nm, dtype=object),
            logit=np.array([] if lg is None else np.asarray(lg)),
            gate=gate, seed=seed, n_patients=n_pat)
        meta = {"fit": str(fit), "draws": int(S), "patients": int(n_pat),
                "gate": gate, "seed": int(seed),
                "eq": "vpop; eq:disc NOT applied; fresh z, not the frozen CRN",
                "fit_used_eligibility": used}
        open(str(out) + ".json", "w").write(json.dumps(meta, indent=2))
        print("\n  wrote %s.npz and %s.json" % (out, out))

    # Which of these applies is a property of the FIT, not of --gate, and the
    # two are easy to confuse: --gate says which population is emitted, this
    # says whether the posterior already accounted for selection.
    if used is None:
        print("\n  CAVEAT these chains do not record whether the fit used "
              "--eligibility, so it is UNKNOWN which of the two cases below "
              "applies. Refit, or read the job that produced them, before "
              "publishing anything from this file.")
    elif used:
        print("\n  The fit ran WITH --eligibility, so the posterior already "
              "treats each cohort as conditioned on diagnosis and eq:pop is the "
              "population before selection. --gate none emits that population, "
              "--gate reject/weight emits the diagnosed subset. Both are the "
              "model as fitted.")
    else:
        print("\n  CAVEAT the fit ran WITHOUT --eligibility, so the posterior "
              "treated each cohort as unconditioned and eq:pop is already the "
              "diagnosed population. Gating here applies a correction the fit "
              "did not: defensible for a deliverable, not the posterior "
              "predictive of the model as fitted, and --gate none does NOT "
              "recover the population before selection.")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fit", default="levels_08e_122")
    ap.add_argument("--mu-basis", default="basis_w_k16_122.npz")
    ap.add_argument("--draws", type=int, default=200)
    ap.add_argument("--patients", type=int, default=500)
    ap.add_argument("--gate", choices=("reject", "weight", "none"),
                    default="reject")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--n-cloud", type=int, default=250)
    ap.add_argument("--out", default=None)
    ap.add_argument("--scenario", nargs="*", default=())
    a = ap.parse_args()
    kw = dict(pinned=False, fix_s=True, fix_omega=("initial_tumour_diameter",),
              mu_basis=probe.VPOP / a.mu_basis)
    fit = probe.VPOP / a.fit
    out = None if a.out is None else (probe.VPOP / a.out)
    print("######## smoke, n_cloud=%d" % probe.SMOKE_CLOUD)
    try:
        run(probe.load(n_cloud=probe.SMOKE_CLOUD, **kw), fit, 3, 40, a.gate,
            a.seed, None, tuple(a.scenario))
    except Exception as exc:
        raise SystemExit("smoke pass failed at n_cloud=%d: %s: %s"
                         % (probe.SMOKE_CLOUD, type(exc).__name__, exc))
    print("\n######## real, n_cloud=%d" % a.n_cloud)
    run(probe.load(n_cloud=a.n_cloud, **kw), fit, a.draws, a.patients, a.gate,
        a.seed, out, tuple(a.scenario))


if __name__ == "__main__":
    main()
