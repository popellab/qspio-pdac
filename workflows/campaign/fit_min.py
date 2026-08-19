"""docs/model-draft.tex as one numpyro model, reading the corpus from CSV.

eq:muprior     mu    = mu_0 + L_sigma_1 (B mu_c),   mu_c ~ N(0, I)
eq:omegaassumed omega = omega_0 exp(u - mean u),    u    ~ N(0, tau_u)
eq:disc        a, b  ~ N(0, sigma_a), N(0, sigma_b)   assay location and width
eq:auxprior    log_R ~ N(log_R_0, sigma_R) on (0, inf)
eq:smoothq     tau_B = the model's expectation of the summary each source printed
eq:post        y_B   ~ MVN(tau_B, V_B)

The only thing not written out here is tau_B itself: it draws a cloud of
patients from F(theta | mu, omega), pushes each through the ODE emulator, and
takes a smooth quantile. That is an emulator and a per-observable expression,
so it is imported rather than inlined.

    python dump_corpus.py --out corpus_min --mu-basis .../basis_w_k16.npz \\
        --fix-omega initial_tumour_diameter
    python fit_min.py --corpus corpus_min --warmup 1000 --samples 2000
"""
import argparse
from functools import partial
from pathlib import Path

import numpy as np
import pandas as pd

import jax
import jax.numpy as jnp
import numpyro
import numpyro.distributions as dist
from numpyro.infer import MCMC, NUTS

jax.config.update("jax_enable_x64", True)   # the Beta kernel in eq:smoothq needs it

import probe                                # only for the forward map
from qsp_inference.vpop.predict import tau_all


def load_corpus(d: Path):
    """``(y, L, prior)``: observations per block, their Cholesky, the prior."""
    rows = pd.read_csv(d / "rows.csv")
    vch = pd.read_csv(d / "vchol.csv")
    pr = dict(np.load(d / "prior.npz", allow_pickle=True))

    y, L = [], []
    for b, (_, g) in enumerate(rows.groupby("block", sort=False)):
        y.append(jnp.asarray(g["observed"].to_numpy(float)))
        v = vch[vch["block"] == b]
        M = np.zeros((len(g), len(g)))
        M[v["i"].to_numpy(int), v["j"].to_numpy(int)] = v["L"].to_numpy(float)
        L.append(jnp.asarray(M))
    print("%d rows in %d blocks, %d parameters"
          % (len(rows), len(y), len(pr["mu_0"])))
    return y, L, pr


def model(pr, fwd, L, y=None):
    """One draw of phi, its predicted rows, and the corpus against them."""
    B = jnp.asarray(pr["mu_basis"])
    P = len(pr["mu_0"])

    # eq:muprior. The basis restricts mu to the directions the corpus reaches;
    # the rest are asserted at mu_0 rather than sampled.
    mu_c = numpyro.sample("mu_c", dist.Normal(0., 1.).expand([B.shape[1]]).to_event(1))
    mu = numpyro.deterministic("mu", jnp.asarray(pr["mu_0"])
                               + jnp.asarray(pr["L_sigma_1"]) @ (B @ mu_c))

    # eq:omegaassumed. u is centred so the global width level is not identified
    # against the per-parameter pattern, and s is held at zero here.
    free = np.asarray(pr["free_omega"], int)
    u_free = numpyro.sample("u_free",
                            dist.Normal(0., float(pr["tau_u"]))
                            .expand([len(free)]).to_event(1))
    u = jnp.zeros(P).at[free].set(u_free)
    keep = jnp.zeros(P, bool).at[free].set(True)
    u = jnp.where(keep, u - jnp.sum(u) / len(free), 0.0)
    omega = numpyro.deterministic("omega", jnp.asarray(pr["omega_0"]) * jnp.exp(u))

    # eq:disc. What an assay does to a reported number: a shifts the location,
    # b stretches the width. Column 0 of b is pinned, so no GLOBAL stretch.
    a = numpyro.sample("a", dist.Normal(0., float(pr["sigma_a"]))
                       .expand([int(pr["dim_a"])]).to_event(1))
    bf = np.asarray(pr["free_b_columns"], int)
    b_free = numpyro.sample("b_free", dist.Normal(0., float(pr["sigma_b"]))
                            .expand([len(bf)]).to_event(1))
    b = jnp.zeros(int(pr["dim_b"])).at[bf].set(b_free)

    # eq:auxprior. total = free + intracellular + bound, so the ratio is >= 1.
    log_R = None
    if len(pr["log_R_0"]):
        log_R = numpyro.sample(
            "log_R", dist.TruncatedNormal(jnp.asarray(pr["log_R_0"]),
                                          jnp.asarray(pr["sigma_R"]),
                                          low=0.0).to_event(1))

    # eq:smoothq. phi -> patients -> species -> readouts -> measurement map ->
    # one number per row, in the same order as rows.csv.
    taus = fwd(mu, omega, a, b, log_R)

    # eq:post. V_B carries the sampling error of the printed summary and the
    # emulator's own error, already assembled.
    for i, t in enumerate(taus):
        numpyro.sample("y_%d" % i, dist.MultivariateNormal(t, scale_tril=L[i]),
                       obs=None if y is None else y[i])


def forward(p):
    """``(mu, omega, a, b, log_R) -> [rows per block]``, from the built problem."""
    q = p.problem
    return lambda mu, omega, a, b, log_R: tau_all(
        mu, omega, a, b, jnp.zeros(0), q.plans, q.specs_by_cohort, q.refs,
        q.mech, log_R=log_R, designs=q.designs, mass_table=q.mass_table)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--corpus", required=True)
    ap.add_argument("--mu-basis", type=Path, default=None)
    ap.add_argument("--fix-omega", nargs="*", default=("initial_tumour_diameter",))
    ap.add_argument("--n-cloud", type=int, default=250)
    ap.add_argument("--warmup", type=int, default=1000)
    ap.add_argument("--samples", type=int, default=2000)
    ap.add_argument("--chains", type=int, default=4)
    ap.add_argument("--seed", type=int, default=0)
    a = ap.parse_args()

    y, L, pr = load_corpus(probe.VPOP / a.corpus)
    p = probe.load(n_cloud=a.n_cloud, pinned=False, fix_s=True,
                   mu_basis=a.mu_basis, fix_omega=tuple(a.fix_omega))
    fwd = forward(p)

    # The metric matters more than usual here: 300-odd coordinates against a
    # 500-draw adaptation window is not an estimate numpyro can make, so the
    # Gauss-Newton one is computed and frozen.
    from qsp_inference.vpop.fit import population_model
    from qsp_inference.vpop.reports import laplace_inverse_mass, map_estimate
    at, f = map_estimate(population_model,
                         (p.prior, p.problem, p.cov.chol, p.observed),
                         steps=4000, lr=0.05, lr_final=1e-4)
    print("MAP: -log p = %.2f" % f)
    inv = laplace_inverse_mass(p.prior, p.problem, p.cov.chol, at=at)

    # partial, not model args: numpyro traces whatever mcmc.run is given, and
    # the prior dict has to stay concrete for float() and len() on its entries.
    mcmc = MCMC(NUTS(partial(model, pr, fwd, L), max_tree_depth=8,
                     dense_mass=True, inverse_mass_matrix=inv,
                     adapt_mass_matrix=False),
                num_warmup=a.warmup, num_samples=a.samples,
                num_chains=a.chains, progress_bar=False)
    mcmc.run(jax.random.PRNGKey(a.seed), y)
    mcmc.print_summary(exclude_deterministic=True)
