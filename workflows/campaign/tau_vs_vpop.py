#!/usr/bin/env python
"""Does `vpop` compute the same `tau` as `qsp-inference`, on the real corpus?

One number-for-number comparison that validates the whole forward chain before
any sampling is paid for: the margins, the correlated cloud, the scenarios, the
readout map, eq:disc, eq:elig's weights, and every row functional. If these agree
the fit will reproduce; if they do not, this says which rows and in seconds.

Both sides are evaluated at the SAME point (mu_0, omega_0, a = b = 0, log R at
its centre) through the SAME closures: the vpop mechanism is built by wrapping
`p.mech`'s own `g_fn`, `h_fn` and `w_fn` rather than by rebuilding them, so the
only thing under test is vpop's own model code -- predict, rows, quantiles,
scales -- and not the corpus adapter, which does not exist yet.

Two structural differences are deliberate and are the compatibility shims. In
`qsp-inference` the surrogate emits one column per TARGET, so `Z` is indexed by
readout and target index equals readout index. vpop splits the two, so a target
names a readout and `readout_col` maps between them; mirrored here that map is
the identity. And a precomposed readout reaches `h_fn` as a third argument there
and as a scenario's own trailing column here, so `build_vpop_mechanism` moves it
between the two.

Runs on the cluster, where the emulator and the problem cache live. Under
sbatch, never on the login node:

    sbatch --time=30 --mem=32G --wrap "python workflows/campaign/tau_vs_vpop.py"
"""
from __future__ import annotations

import argparse

import numpy as np

import probe


def build_vpop_mechanism(p):
    """Mirror `p.mech` into vpop's three-part Mechanism, same closures."""
    import jax.numpy as jnp

    from vpop.model import (FunctionSurrogate, Measurement, Mechanism,
                            Population)

    m = p.mech
    # A precomposed readout is a trajectory-derived quantity, so it is not a
    # function of the species at the readout times and no h_fn can compose it.
    # The two packages carry it in different places: qsp keeps it out of g_fn's
    # rectangular block and passes it to h_fn as a third argument, vpop lets a
    # scenario emit columns the others do not. Both resolve to the same column of
    # the same arm, so this is a change of calling convention and not of value.
    extra_names: dict[int, tuple[str, ...]] = {}
    for s, name in m.extra_at:
        extra_names[int(s)] = extra_names.get(int(s), ()) + (name,)

    def g_fn(vartheta, s):
        y = m.g_fn(vartheta, s)
        names = extra_names.get(int(s), ())
        if not names:
            return y
        return jnp.concatenate(
            [y] + [m.extra_fn(vartheta, int(s), n)[:, None] for n in names],
            axis=1)

    def h_fn(species, log_R=None):
        # vpop hands a tuple, which is what lets the scenarios differ in width;
        # qsp's h_fn was written against the stack, so the shared block goes back
        # to a stack here and the extras go back to the dict keyed (s, name).
        shared = jnp.stack([ys[:, :m.n_species] for ys in species])
        if not m.extra_at:
            return m.h_fn(shared, log_R)
        extra = {(s, n): species[s][:, m.n_species + k]
                 for s, names in extra_names.items()
                 for k, n in enumerate(names)}
        return m.h_fn(shared, log_R, extra)

    surrogate = FunctionSurrogate(
        # Names are not used by tau, only the index g_fn receives.
        scenarios=tuple(f"s{i}" for i in range(m.n_scenarios)),
        readouts=tuple(m.readouts),
        n_species=int(m.n_species),
        g_fn=g_fn,
        h_fn=h_fn,
        logit_readout=m.logit_readout,
        w_fn=m.w_fn,
    )
    population = Population(L_R=jnp.asarray(m.L_R), z=jnp.asarray(m.z),
                            logit=None if m.logit is None
                            else jnp.asarray(m.logit))
    # The shim: one Z row per readout on that side, so target index IS readout
    # index and the map between them is the identity.
    measurement = Measurement(
        Z_a=jnp.asarray(m.Z_a), Z_b=jnp.asarray(m.Z_b),
        targets=tuple(m.readouts),
        readout_col=np.arange(len(m.readouts), dtype=int),
        beta_species=np.asarray(m.beta_species, dtype=int))
    return Mechanism(surrogate=surrogate, population=population,
                     measurement=measurement)


def to_vpop_specs(specs_by_cohort):
    """qsp `RowSpec` to vpop `RowSpec`, row for row.

    `readout`, `quantity_kind` and `assay` are carried for completeness and do
    not enter `tau`: they are read by `Measurement.of` and `build_Z`, both of
    which are bypassed here. Everything `tau_row` actually reads (stat, p, n,
    convention, scale, scale_ref) is copied across unchanged.
    """
    from vpop.corpus import RowSpec, StatKind

    out = {}
    for cohort, rows in specs_by_cohort.items():
        out[cohort] = [
            RowSpec(target_id=r.target_id, cohort_id=r.cohort_id,
                    stat=StatKind(str(r.stat)), value=float(r.value), n=int(r.n),
                    readout=r.target_id, quantity_kind="count", assay=None,
                    scale=r.scale, scale_ref=float(r.scale_ref),
                    p=None if r.p is None else float(r.p),
                    convention=r.convention,
                    convention_recorded=r.convention_recorded)
            for r in rows]
    return out


def compare(p, atol: float, top: int):
    import jax.numpy as jnp

    from vpop.model.predict import tau_all as vpop_tau_all

    tau_qsp = np.asarray(p.tau(p.prior.mu_0, p.prior.omega_0), dtype=float)

    mech = build_vpop_mechanism(p)
    specs = to_vpop_specs(p.problem.specs_by_cohort)
    tau_vpop = np.asarray(jnp.concatenate([
        jnp.atleast_1d(t) for t in vpop_tau_all(
            jnp.asarray(p.prior.mu_0), jnp.asarray(p.prior.omega_0),
            jnp.zeros(p.prior.dim_a), jnp.zeros(p.prior.dim_b),
            jnp.zeros(len(p.mech.beta_species)),
            p.problem.plans, specs, p.problem.refs, mech,
            log_R=jnp.asarray(p.prior.log_R_0),
            designs=p.problem.designs, mass_table=p.problem.mass_table)]),
        dtype=float)

    if tau_qsp.shape != tau_vpop.shape:
        raise SystemExit(f"qsp gives {tau_qsp.shape} rows against vpop's "
                         f"{tau_vpop.shape}; the two are not the same corpus")

    d = np.abs(tau_vpop - tau_qsp)
    # Relative to the row's own sampling sd, which is the scale a disagreement
    # matters on: tau is compared against T-hat through V, so a difference far
    # below sd(row) cannot move a posterior whatever it looks like in absolute
    # terms.
    rel = d / np.maximum(np.asarray(p.sd, dtype=float), 1e-300)

    print(f"\n  {len(d)} rows, evaluated at (mu_0, omega_0, a = b = 0)")
    print(f"  max |vpop - qsp|              {d.max():.3e}")
    print(f"  max in units of the row's sd  {rel.max():.3e}")
    print(f"  rows over {atol:g} sd                 {(rel > atol).sum()}")

    if (rel > atol).any():
        print(f"\n  the {top} rows that disagree most")
        print(f"  {'row':<48} {'qsp':>12} {'vpop':>12} {'d/sd':>9}")
        for i in np.argsort(-rel)[:top]:
            print(f"  {str(p.labels[i])[:48]:<48} {tau_qsp[i]:12.5g} "
                  f"{tau_vpop[i]:12.5g} {rel[i]:9.2e}")
        raise SystemExit(1)
    print("\n  agree: vpop's forward chain reproduces qsp-inference's on this "
          "corpus.")


def toy():
    """The same comparison on a model small enough to run anywhere.

    Verifies this script's own translation without the cluster's artifacts, and
    is a real cross-check besides: four row kinds at once, including a moment row
    with no closed form, a bounded-margin readout on the logit channel, a
    precomposed readout that only one scenario carries, and eq:elig's weights.
    Measured agreement is exact, not approximate.
    """
    import jax
    import jax.numpy as jnp

    P, M, N = 6, 2, 200
    rng = np.random.default_rng(0)

    # ------------------------------------------------------------------ the model
    def g_fn(log_theta, s):
        return jnp.exp(log_theta[:, :2])

    def extra_fn(vartheta, s, name):
        # What the reduce composed off the trajectory: a function of the patient,
        # not of the species at the readout times, so h_fn cannot form it.
        # Positive, like the doubling time it stands in for, and vartheta is on
        # the log scale here, which is why g_fn exponentiates too.
        return jnp.exp(vartheta[:, 2]) * 1.5

    def h_fn(y, log_R=None, extra=None):
        return jnp.stack([jnp.log(y[0][:, 0]),
                          jnp.log(extra[(0, "dt")])], axis=-1)

    def w_fn(vartheta):
        return jax.nn.sigmoid(vartheta[:, 0] * 2.0)

    C = np.full((P, P), 0.4) + np.eye(P) * 0.6
    L_R = np.linalg.cholesky(C)
    z = rng.normal(size=(N, P))
    Z_a = np.ones((M, 3))
    Z_b = np.ones((M, 2))

    # --------------------------------------------------------- the qsp-inference side
    from qsp_inference.vpop.predict import Mechanism as QMechanism
    from qsp_inference.vpop.predict import readout_cloud as q_readout_cloud
    from qsp_inference.vpop.predict import patient_cloud as q_patient_cloud
    from qsp_inference.vpop.predict import tau_from_readouts as q_tau_from_readouts
    from qsp_inference.vpop.rows import RowSpec as QRowSpec
    from qsp_inference.vpop.mechanism import ScenarioTable  # noqa: F401  (import check)

    qmech = QMechanism(
        L_R=jnp.asarray(L_R), z=jnp.asarray(z), Z_a=jnp.asarray(Z_a),
        Z_b=jnp.asarray(Z_b), readouts=("r0", "r1"), n_species=2, n_scenarios=1,
        beta_species=jnp.zeros(0, dtype=int), g_fn=g_fn, h_fn=h_fn,
        extra_fn=extra_fn, extra_at=((0, "dt"),),
        logit=None, logit_readout=np.array([False, True]), w_fn=w_fn)

    def qspec(tid, stat, p=None, scale="log"):
        return QRowSpec(target_id=tid, cohort_id="c", stat=stat, value=0.0, n=17,
                        p=p, scale=scale, scale_ref=1.0)

    qspecs = {"c": [qspec("r0", "quantile", 0.5), qspec("r0", "iqr"),
                    qspec("r1", "quantile", 0.25), qspec("r1", "mean")]}

    class Plan:
        cohort_ids = ("c",)

    plans = [Plan()]
    refs = jnp.zeros(M)

    from qsp_inference.vpop.rows import bootstrap_design as q_bootstrap_design
    designs = {"r0/iqr": q_bootstrap_design(jax.random.PRNGKey(0), 17),
               "r1/mean": q_bootstrap_design(jax.random.PRNGKey(1), 17)}

    mu0 = jnp.asarray(np.log(np.linspace(1.0, 2.0, P)))
    om0 = jnp.full(P, 0.4)

    x_q = q_readout_cloud(mu0, om0, jnp.zeros(0), qmech, None)
    w_q = qmech.w_fn(q_patient_cloud(mu0, om0, qmech))
    tau_q = np.asarray(jnp.concatenate(q_tau_from_readouts(
        x_q, jnp.zeros(3), jnp.zeros(2), plans, qspecs, refs, qmech, w=w_q,
        designs=designs, mass_table=None)), dtype=float)

    # ---------------------------------------------------------------- the vpop side
    from tau_vs_vpop import build_vpop_mechanism, to_vpop_specs
    from vpop.model.predict import tau_all as v_tau_all


    class FakeProbe:
        mech = qmech


    vmech = build_vpop_mechanism(FakeProbe())
    vspecs = to_vpop_specs(qspecs)
    tau_v = np.asarray(jnp.concatenate([jnp.atleast_1d(t) for t in v_tau_all(
        mu0, om0, jnp.zeros(3), jnp.zeros(2), jnp.zeros(0), plans, vspecs, refs,
        vmech, log_R=None, designs=designs, mass_table=None)]), dtype=float)

    labels = [f"{r.target_id}/{r.stat}" + (f"@{r.p}" if r.p else "")
              for r in qspecs["c"]]
    print(f"  {'row':<18} {'qsp':>14} {'vpop':>14} {'|d|':>11}")
    for lab, x, y in zip(labels, tau_q, tau_v):
        print(f"  {lab:<18} {x:14.9f} {y:14.9f} {abs(x - y):11.3e}")
    d = float(np.abs(tau_q - tau_v).max())
    print(f"\n  max |vpop - qsp| = {d:.3e}   "
          f"{'AGREE' if d < 1e-9 else 'DISAGREE'}")
    if d >= 1e-9:
        raise SystemExit(1)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--n-cloud", type=int, default=250)
    ap.add_argument("--emulator", default="small")
    ap.add_argument("--eligibility", action="store_true",
                    help="compare with eq:elig's weights on, which is the "
                         "configuration that ships")
    ap.add_argument("--gate", default=None)
    ap.add_argument("--atol", type=float, default=1e-6,
                    help="tolerance in units of the row's own sampling sd")
    ap.add_argument("--top", type=int, default=15)
    ap.add_argument("--toy", action="store_true",
                    help="run the built-in cross-check instead, which needs no "
                         "emulator, no pool and no cluster")
    a = ap.parse_args()

    if a.toy:
        return toy()

    from pathlib import Path
    kw = dict(emulator=a.emulator, eligibility=a.eligibility,
              gate=None if a.gate is None else Path(a.gate))
    # The smoke pass by hand rather than through probe.smoke, which fixes
    # n_cloud itself and so cannot be given one.
    print(f"######## smoke, n_cloud={probe.SMOKE_CLOUD}")
    try:
        compare(probe.load(n_cloud=probe.SMOKE_CLOUD, **kw), a.atol, a.top)
    except SystemExit:
        raise
    except Exception as exc:
        raise SystemExit(f"smoke pass failed at n_cloud={probe.SMOKE_CLOUD}: "
                         f"{type(exc).__name__}: {exc}") from exc
    print(f"\n######## real, n_cloud={a.n_cloud}")
    compare(probe.load(n_cloud=a.n_cloud, **kw), a.atol, a.top)


if __name__ == "__main__":
    main()
