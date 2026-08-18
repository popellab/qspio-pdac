"""Stage 8. The directions this corpus can determine.

122 rows do not measure 271 parameters. Fitting as though they do is not only
wasteful: the unidentified components of ``u`` sit at their prior and print a
width profile that looks individuated when the individuation is a prior draw. A
basis says which directions those are instead of shrinking all of them, and
:func:`~vpop.model.blocks.truncation_V` puts the dropped directions' prior
variance back into ``V`` so the reduced fit reports intervals for a model that
never measured them rather than for one that knows them exactly.

The arithmetic is :func:`vpop.model.basis.truncated_basis`, and the reasons it
takes ``V``'s Cholesky rather than the row sds are written there. This stage
supplies the three things that are this project's: the point the sensitivity is
taken at, which parameters are held out of the span, and the report.

**Holding ``initial_tumour_diameter``.** Sensitivity alone selects the cheapest
absorber first, because leverage is exactly what makes a parameter a good one.
This parameter gates enrolment and moves every patient's readout time, nothing in
the corpus measures tumour size, and an unheld fit made it the 4th most
identified of 271. eq:pop carries no truncation term, so a fit handed a cloud
conditioned on surviving that gate is not told, and the cheapest way to recover
the spread the censoring removed is to widen the parameter that moves every
readout time -- x3.55 on its own width while every other parameter contracted to
x0.43-0.50. Holding it does not fix the misfit; it denies it its cheapest
absorber so it has to surface somewhere a reader can see.

**The basis is taken at the PRIOR centre, and it is only valid gated.** eq:elig
reweights the cloud, so it changes ``d tau / d phi`` and therefore this subspace.
A basis decomposed ungated and handed to a gated fit selects directions under a
model that is not the one being sampled. The mechanism stage always builds a
gate, so both sides agree here by construction rather than by a flag.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np

from campaign.config import Config
from vpop.ladder import (read_meta, sha256_array, sha256_config, stage_dir,
                         write_meta)
from campaign.stages import problem as problem_stage

__all__ = ["build", "load", "run"]


def _hold_indices(cfg: Config, spec, names, asserted) -> list[int]:
    """The parameters kept out of the span, checked against ``Sigma_1``.

    ``asserted`` is :attr:`vpop.prior.Prior.asserted` -- the parameters whose
    marginal this project STATES rather than elicits -- and it is the whole of
    what is held. There is no separate `fit.hold` any more: a coordinate the
    corpus is not entitled to infer and a coordinate nobody elicited are the
    same claim, and stating it twice is a disagreement waiting to happen with
    every number still plausible on both sides.

    Zeroing a row of ``mu_raw`` is holding ``mu_j`` at ``mu_0[j]`` only when
    ``Sigma_1`` leaves that row uncorrelated -- otherwise the coordinate still
    moves, through its correlations, and the hold is a fiction. vpop delegates
    this deliberately: whether a correlated hold is acceptable is a modelling
    question, and here the answer is no.
    """
    want = tuple(asserted)
    unknown = sorted(set(want) - set(names))
    if unknown:
        raise SystemExit(
            f"the prior asserts {unknown}, which are not among its own "
            f"parameter names. A hold that matches nothing is a name that moved.")
    index = {n: i for i, n in enumerate(names)}
    held = sorted(index[n] for n in want)

    L = np.asarray(spec.L_sigma_1, dtype=float)
    C = L @ L.T
    for j in held:
        off = float(np.abs(np.delete(C[j], j)).max(initial=0.0))
        if off > 1e-10 * abs(C[j, j]):
            raise SystemExit(
                f"{names[j]} is correlated in Sigma_1 (largest off-diagonal "
                f"{off:.3g} against variance {C[j, j]:.3g}), so zeroing its "
                f"mu_raw row does not hold its centre -- it still moves through "
                f"the copula. Hold it through the corpus instead.")
    return held


def build(cfg: Config):
    """``(B, parts)``: the span, its spectrum, and what was held out of it."""
    from vpop.model.basis import row_sensitivity, truncated_basis

    problem, cov, _observed, parts = problem_stage.load(cfg)
    # WITHOUT a basis: this is the fit whose sensitivity is being decomposed, and
    # a spec already carrying one would decompose a map restricted to the answer.
    spec = problem_stage.fit_spec(cfg, parts)
    names = list(parts["prior"].names)
    k = int(cfg.fit["basis_rank"])

    held = _hold_indices(cfg, spec, names, parts["prior"].asserted)
    # A is d tau / d mu_raw in the ROWS' own units, which is what truncation_V
    # adds to V; truncated_basis whitens it by V and decomposes that.
    #
    # cov here is V without truncation_V, which is the only V it may be:
    # whitening by a matrix that already holds the term this determines would be
    # circular.
    A = row_sensitivity(spec, problem, "mu_raw")
    B, sv, cumulative = truncated_basis(A, cov.chol, k, hold=held)

    # The WIDTHS get the same treatment, and for the reason FitSpec gives: the
    # corpus constrains directions in the width block too, and holding
    # coordinates there is the wrong axis for the same reason it was wrong for
    # the centre. Until this the campaign reduced mu to 16 directions and left
    # omega at all 271, which is 89% of the sampled space carrying whatever the
    # rows could not say.
    #
    # Centred over the free coordinates BEFORE the decomposition, so every
    # column of B_u sums to zero. build_omega centres u, so a component along
    # the all-ones direction maps to nothing and the global level lives in s
    # alone; FitSpec refuses a basis carrying one. Centred here rather than
    # projected afterwards because projecting would put weight back on the held
    # coordinate and undo the hold.
    k_u = int(cfg.fit["u_basis_rank"])
    A_u = np.array(row_sensitivity(spec, problem, "u_raw"), dtype=float)
    free = [j for j in range(A_u.shape[1]) if j not in set(held)]
    A_u[:, free] -= A_u[:, free].mean(axis=1, keepdims=True)
    B_u, sv_u, cumulative_u = truncated_basis(A_u, cov.chol, k_u, hold=held)

    # How much of each parameter the span can move. Nothing downstream reads it;
    # it is what lets a reader see which coordinates are effectively frozen even
    # though only one is named.
    reach = np.sqrt((B ** 2).sum(axis=1))
    return B, {**parts, "A": A, "sv": sv, "cumulative": cumulative,
               "held": held, "names": names, "reach": reach, "k": k,
               "B_u": B_u, "A_u": A_u, "sv_u": sv_u,
               "cumulative_u": cumulative_u, "k_u": k_u,
               "reach_u": np.sqrt((B_u ** 2).sum(axis=1)),
               "problem": problem, "cov": cov, "spec": spec}


def run(cfg: Config) -> Path:
    """Build the span, freeze it, and print what it keeps and what it drops."""
    B, parts = build(cfg)
    out = stage_dir(cfg, "basis")
    names, sv, cum, k = parts["names"], parts["sv"], parts["cumulative"], parts["k"]
    from vpop.checks import z_cost
    from vpop.model.basis import Basis, save_basis

    held, reach = parts["held"], parts["reach"]

    # eq:zcost, the draft's third check. Asking whether the mechanism CAN
    # imitate a column of Z is vacuous at P >> K -- the Jacobian spans row
    # space, so every column passes -- so price it instead: the smallest
    # mechanism move reproducing the column's row effect, in prior sd.
    #
    # Large means eq:disc is identified against the mechanism. Small means the
    # two are confounded and the priors decide the split, which is the qualifier
    # on stage 7's eq:absorbfrac: a cheap column hands an absorbed emulator
    # offset straight back to mu.
    problem, cov, spec = parts["problem"], parts["cov"], parts["spec"]
    mech = problem.mech
    zc = z_cost(spec, problem, cov.chol, mech.measurement.Z_a,
                mech.measurement.Z_b,
                {r: i for i, r in enumerate(mech.surrogate.readouts)})

    save_basis(out / "basis.npz", Basis(
        B=B, A=parts["A"], singular_values=sv, cumulative=cum,
        names=tuple(names), held=tuple(held), reach=reach))
    save_basis(out / "basis_u.npz", Basis(
        B=parts["B_u"], A=parts["A_u"], singular_values=parts["sv_u"],
        cumulative=parts["cumulative_u"], names=tuple(names),
        held=tuple(held), reach=parts["reach_u"]))

    order = sorted(zc["cost"], key=lambda c: zc["cost"][c])
    print(f"  eq:zcost     mechanism move to imitate a Z column, in prior sd "
          f"(J rank {zc['rank']} of {zc['n_rows']} rows)")
    for c in order[:3]:
        print(f"    cheapest   {c:<12}{zc['cost'][c]:>9.3f}")
    for c in order[-2:]:
        print(f"    dearest    {c:<12}{zc['cost'][c]:>9.3f}")

    write_meta(cfg, "basis", {
        "fingerprint": sha256_array(B),
        "z_cost": zc["cost"], "z_cost_jacobian_rank": zc["rank"],
        "reads": {"stage:problem": read_meta(cfg, "problem")["fingerprint"],
                  "config:fit": sha256_config(cfg, "fit",
                                              ("basis_rank", "u_basis_rank")),
                  "config:prior": sha256_config(cfg, "prior")},
        "k": k, "n_params": len(names), "n_rows": int(parts["A"].shape[0]),
        "held": [names[j] for j in held],
        "variance_captured": float(cum[k - 1]),
        "variance_dropped": float(1.0 - cum[k - 1]),
        "directions_for": {f"{c:.0%}": int(np.searchsorted(cum, c) + 1)
                           for c in (0.90, 0.95, 0.99)},
        "sigma_1": float(sv[0]), "sigma_k": float(sv[k - 1]),
        "reach_median": float(np.median(reach)),
        "n_reach_below_0.05": int((reach < 0.05).sum()),
        # The basis is only valid for the model it was decomposed under, and
        # eq:elig changes d tau / d phi. Recorded so a fit cannot be paired with
        # a basis taken under the other one.
        "gated": parts["problem"].mech.surrogate.p_ok is not None,
    })

    print(f"basis          k = {k} of {len(names)} parameters, from "
          f"{parts['A'].shape[0]} rows")
    if held:
        print(f"  held         {', '.join(names[j] for j in held)}"
              f"   (asserted, so out of both spans)")
    print(f"  spectrum     sigma_1 {sv[0]:.4g}, sigma_k {sv[k - 1]:.4g}, "
          f"ratio {sv[k - 1] / sv[0]:.3e}")
    print("  directions   " + ", ".join(
        f"{int(np.searchsorted(cum, c) + 1)} for {c:.0%}"
        for c in (0.90, 0.95, 0.99)))
    print(f"  k = {k} captures {cum[k - 1]:.4f}; truncation_V carries the "
          f"remaining {1 - cum[k - 1]:.4f} into V")
    print(f"\n  {'dir':<5}{'sigma':>10}  heaviest parameters")
    for j in range(min(8, k)):
        top = np.argsort(-np.abs(B[:, j]))[:4]
        print(f"  {j + 1:<5}{sv[j]:>10.4g}  " + ", ".join(
            f"{names[t][:22]} {B[t, j]:+.2f}" for t in top))
    order = np.argsort(-reach)
    print("\n  best covered by the span:")
    for t in order[:6]:
        print(f"    {names[t][:44]:<44} {reach[t]:.3f}")
    print(f"  median reach {np.median(reach):.3f}, below 0.05 for "
          f"{int((reach < 0.05).sum())} of {len(reach)}")

    cum_u, k_u, sv_u = parts["cumulative_u"], parts["k_u"], parts["sv_u"]
    print(f"\n  widths       u basis, {k_u} of {len(names)} directions")
    print(f"    spectrum   sigma_1 {sv_u[0]:.4g}, sigma_k {sv_u[k_u - 1]:.4g}, "
          f"ratio {sv_u[k_u - 1] / sv_u[0]:.3e}")
    print("    directions " + ", ".join(
        f"{int(np.searchsorted(cum_u, f) + 1)} for {f:.0%}"
        for f in (0.90, 0.95, 0.99)))
    print(f"    k = {k_u} captures {cum_u[k_u - 1]:.4f}; truncation_V carries "
          f"the remaining {1 - cum_u[k_u - 1]:.4f} into V")
    reach_u = parts["reach_u"]
    order_u = np.argsort(-reach_u)
    print("    best covered: " + ", ".join(
        f"{names[t][:24]} {reach_u[t]:.2f}" for t in order_u[:4]))
    print(f"    median reach {np.median(reach_u):.3f}, below 0.05 for "
          f"{int((reach_u < 0.05).sum())} of {len(reach_u)}")
    print(f"  -> {out}")
    return out


def load(cfg: Config):
    """``(centre, widths, held)``: the two frozen spans and what they hold.

    Each span is ``(B, A)``. ``A`` travels with ``B`` because
    :func:`~vpop.model.blocks.truncation_V` needs both, and recomputing it means
    another Jacobian over the whole corpus.

    ``held`` is shared: a coordinate the corpus is not entitled to infer is not
    entitled to a width either, which is the asymmetry this pair removed.
    """
    from vpop.model.basis import read_basis

    read_meta(cfg, "basis")
    b = read_basis(cfg.out / "basis" / "basis.npz")
    u = read_basis(cfg.out / "basis" / "basis_u.npz")
    return (b.B, b.A), (u.B, u.A), list(b.held)
