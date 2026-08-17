"""Stage 10. eq:vpop: the virtual populations. The deliverable.

The fit returns a posterior over ``F(theta | mu, Omega)``; this draws patients
from it. :func:`vpop.population.virtual_populations` is all of the arithmetic,
including the three things it deliberately does not do -- eq:disc is not applied,
the frozen common random numbers are not reused, and the rows are not the
deliverable. Read those in :mod:`vpop.population`; they are the model's claims
rather than this project's.

What is left here is the wiring and the report. The wiring is one line, because
everything the draw needs travels in the posterior: ``mu_pop`` and ``omega`` are
its own variables, and eq:crn's ``L_R`` and the bounded-margin mask were written
into ``constant_data`` at fit time precisely so a population could be emitted
from the file alone.

**Except the gate.** ``gate: weight`` and ``gate: reject`` both read eq:elig's
``p_ok``, which lives in the surrogate's status head and not in the posterior, so
the mechanism is rebuilt to supply it. That is the one reason this stage depends
on stage 6 rather than on stage 9 alone.

**``gate`` and whether the FIT was gated are different questions**, and the
answer is not recoverable from the arrays. ``VirtualPopulations.caveat`` says
which case holds, and it is written into the artifact rather than only printed:
a file read six months later carries its own interpretation or it does not have
one.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from campaign.config import Config
from campaign.stages import fit as fit_stage
from campaign.stages import mechanism as mechanism_stage
from vpop.ladder import read_meta, sha256_config, stage_dir, write_meta

__all__ = ["build", "load", "run"]


def build(cfg: Config):
    """``(VirtualPopulations, prior)``. The whole stage, minus the writing."""
    from vpop.population import virtual_populations

    idata = fit_stage.load(cfg)
    gate = str(cfg.emit["gate"])
    # Only for p_ok. An ungated emit needs no surrogate, so it needs no arms and
    # no observable bodies either, and saying so keeps `gate: none` runnable on a
    # machine that has the posterior and nothing else.
    surrogate = None
    if gate != "none":
        mech, _ = mechanism_stage.build(cfg)
        surrogate = mech.surrogate

    populations = virtual_populations(
        idata, n_patients=int(cfg.emit["n_patients"]), surrogate=surrogate,
        gate=gate, draws=int(cfg.emit["draws"]), seed=int(cfg.emit["seed"]))
    from campaign.stages import prior as prior_stage
    return populations, prior_stage.load(cfg)


def run(cfg: Config) -> Path:
    """Draw the populations, freeze them, and say what they are."""
    vp, prior = build(cfg)
    out = stage_dir(cfg, "emit")
    S, N, P = vp.log_theta.shape

    # LOG parameters, which is what eq:pop is stated in and what `natural` maps
    # out of. The natural array is not stored beside it: it is one line from
    # this, and at S x N x P it would double a file already in the hundreds of
    # megabytes.
    np.savez_compressed(
        out / "populations.npz", log_theta=vp.log_theta, mu=vp.mu,
        omega=vp.omega, names=np.array(vp.names, dtype="U"),
        weight=np.zeros(0) if vp.weight is None else vp.weight,
        keep=np.zeros(0, bool) if vp.keep is None else vp.keep,
        logit=np.zeros(0) if prior.logit is None else prior.logit,
        gate=vp.gate, caveat=vp.caveat)

    summary = {
        "gate": vp.gate, "fit_was_gated": vp.fit_was_gated,
        "caveat": vp.caveat,
        "n_populations": S, "n_patients": N, "n_params": P,
        "seed": int(cfg.emit["seed"]),
    }
    if vp.weight is not None:
        w = vp.weight
        summary["eligibility"] = {
            "median": float(np.median(w)),
            "p5": float(np.percentile(w, 5)),
            "p95": float(np.percentile(w, 95)),
        }
        if vp.gate == "reject":
            summary["kept"] = {
                "fraction": float(vp.keep.mean()),
                "per_population_min": int(vp.keep.sum(axis=1).min()),
                "per_population_max": int(vp.keep.sum(axis=1).max()),
            }
        else:
            # What the weights are worth, since 'weight' keeps every patient and
            # a reader counting rows would take N as the sample size.
            ess = w.sum(axis=1) ** 2 / np.maximum((w ** 2).sum(axis=1), 1e-30)
            summary["effective_size"] = {
                "median": float(np.median(ess)), "of": N}

    (out / "summary.json").write_text(json.dumps(summary, indent=2))
    write_meta(cfg, "emit", {
        "fingerprint": f"{S}x{N}",
        "reads": {"stage:fit": read_meta(cfg, "fit")["fingerprint"],
                  "config:emit": sha256_config(cfg, "emit")},
        **summary,
    })

    print(f"emit           {S} populations of {N} patients, {P} parameters, "
          f"gate {vp.gate!r}")
    if vp.weight is not None:
        w = vp.weight
        print(f"  eq:elig      P(eligible) median {np.median(w):.3f}, "
              f"p5 {np.percentile(w, 5):.3f}, p95 {np.percentile(w, 95):.3f}")
    if vp.gate == "reject":
        print(f"  kept         {100 * vp.keep.mean():.1f}% "
              f"({int(vp.keep.sum())} of {vp.keep.size}), per population "
              f"{vp.keep.sum(axis=1).min()} to {vp.keep.sum(axis=1).max()}")
    elif vp.gate == "weight":
        e = summary["effective_size"]
        print(f"  weights      effective size per population, median "
              f"{e['median']:.0f} of {N}")

    # A handful of marginals in natural units, so the file can be eyeballed
    # before anything is computed from it.
    natural = vp.natural(prior.logit)
    sel = vp.keep if vp.gate == "reject" else np.ones((S, N), bool)
    names = list(vp.names)
    print(f"\n  {'parameter':<34}{'p25':>12}{'p50':>12}{'p75':>12}")
    for k in (cfg.emit["show"] or ()):
        if k not in names:
            # Named in config rather than here, so this rung carries no
            # parameter of this project's. Absent is not an error: a config
            # outliving a rename should print less, not stop a deliverable that
            # is already written.
            print(f"  {k:<34}{'(not a parameter of this prior)':>36}")
            continue
        v = natural[:, :, names.index(k)][sel]
        print(f"  {k:<34}" + "".join(f"{q:>12.4g}"
                                     for q in np.percentile(v, [25, 50, 75])))

    print(f"\n  {vp.caveat}")
    print(f"  -> {out}")
    return out


def load(cfg: Config):
    """The frozen populations, as :class:`~vpop.population.VirtualPopulations`."""
    from vpop.population import VirtualPopulations

    meta = read_meta(cfg, "emit")
    z = np.load(cfg.out / "emit" / "populations.npz", allow_pickle=False)
    return VirtualPopulations(
        log_theta=z["log_theta"], mu=z["mu"], omega=z["omega"],
        names=tuple(str(s) for s in z["names"]), gate=str(z["gate"]),
        weight=None if z["weight"].size == 0 else z["weight"],
        keep=None if z["keep"].size == 0 else z["keep"],
        fit_was_gated=meta.get("fit_was_gated"))
