"""``h_r``: this project's observable bodies, compiled to jax.

vpop asks a model for exactly one function. ``Surrogate.readouts_of(y, log_R)``
takes the species of every scenario and returns one log-channel column per
readout, and if you know what your published quantities are you write it
directly::

    def readouts_of(y, log_R=None):
        cd8, v_t, treg = y[0][:, 0], y[0][:, 1], y[0][:, 2]
        return jnp.stack([jnp.log(cd8 / v_t),                    # a density
                          logit_link(treg / (treg + cd8), jnp)], # a fraction
                         axis=-1)

Then call :func:`vpop.model.mechanism.check_per_patient` on it. That is the whole
interface, and everything below is that same function for 48 readouts.

Where the 99 code lines of this module go, since the honest question is whether
they are earned:

===============================================  ====  ===================
piece                                            code  needed by
===============================================  ====  ===================
``build_h_fn``                                     40  any model
``shim_module`` and what feeds it                  37  source-string readouts
``load_observables``                               10  qsp-codegen
imports, ``SHIM_NAMES``                            12  --
===============================================  ====  ===================

So 40 lines are the ``jnp.stack`` above, written once over a corpus rather than
once per readout, and 47 exist for one reason: OUR definitions arrive as Python
source. Each calibration target carries a ``compute_observable`` body written
against numpy by an extraction pipeline, and 47 of them have to run inside a NUTS
gradient. That is a fact about how this corpus is built, not about population
fitting, and a model whose readouts are functions pays none of it.

It is also less than it was. The same job took 187 code lines in the driver being
replaced; 32 of those became vpop's ``check_per_patient`` and the rest went.
``target_constants`` went because stage 5 resolves constants into
``readouts.json``; ``declared_reference`` and the multi-scenario stacking went
because a readout reads one scenario and nothing in this corpus declares a
reference; the separate ``extra`` channel went because vpop's ``extra_outputs``
carries a precomposed readout as an ordinary column.

**numpy has to become jax.** The bodies say ``import numpy as np``, so they are
executed in globals where that name binds a shim over ``jax.numpy``
(:func:`shim_module`). The shim carries exactly the eight names the corpus
actually uses; a body reaching for a ninth fails at build with an
``AttributeError`` naming it, which is the right moment.

**A body may not be traceable, and the failure is silent.** Python control flow
over a traced array does not raise -- it takes a branch on the abstract value and
bakes it in. So :func:`build_h_fn` ends by calling vpop's
:func:`~vpop.model.mechanism.check_per_patient`, which probes the built map and
refuses the two failures that return the right shape holding the wrong numbers.
That check is vpop's rather than ours because it is about eq:readout's contract
and not about where the function came from: a hand-written ``readouts_of`` can
reduce over the patient axis just as easily as a generated one.

**Some readouts are not functions of the species at a readout time.** The tumour
volume doubling time reads each patient's first and last timepoint, and the last
is patient-dependent -- 52% of solved ``clinical_progression`` runs stop before
day 30 -- so no fixed readout time expresses it. The reduce computes it while the
trajectory is still in hand and the surrogate emits it as a column of its own.
Nothing here composes it; it arrives already made and only takes its channel.
That is ``precomposed`` in ``campaign.yaml``, and vpop's ``extra_outputs`` is what
carries it, so no arm has to emit a column it has no rows for.

The channel is vpop's ``logit_link``, imported rather than rewritten. eq:disc acts
on the channel and ``natural_cloud`` inverts it, so a second copy able to disagree
with the inverse is the one thing this must not have.
"""
from __future__ import annotations

import types
from collections.abc import Callable, Mapping, Sequence
from pathlib import Path

import jax.numpy as jnp
import numpy as np

from vpop.model.mechanism import check_per_patient
from vpop.model.scales import logit_link

__all__ = ["UntraceableReadout", "SHIM_NAMES", "shim_module",
           "compile_observable", "load_observables", "build_h_fn"]

#: Every numpy name the observable bodies use. Deliberately not the whole module:
#: the shim is the list of operations we have checked survive tracing, and a body
#: reaching past it should stop the build rather than find a real numpy function.
SHIM_NAMES = ("any", "asarray", "divide", "full_like", "log", "nan", "where",
              "zeros_like")


class UntraceableReadout(ValueError):
    """Observable code that cannot run under tracing."""


def _divide(a, b, out=None, where=None, **_):
    """``np.divide``, including the ``out=``/``where=`` form the corpus uses.

    Substitutes the denominator BEFORE dividing. ``jnp.where`` evaluates both
    branches, so a zero the mask discards would still reach the reverse pass and
    put a NaN in the gradient of a row whose value is perfectly finite.
    """
    a, b = jnp.asarray(a), jnp.asarray(b)
    if where is None:
        return a / b
    fill = jnp.zeros_like(a) if out is None else jnp.asarray(out)
    return jnp.where(where, a / jnp.where(where, b, 1.0), fill)


def shim_module() -> types.SimpleNamespace:
    """A stand-in for ``numpy`` backed by ``jax.numpy``."""
    return types.SimpleNamespace(
        any=jnp.any,
        asarray=lambda x, dtype=None: jnp.asarray(x, dtype=dtype),
        divide=_divide,
        full_like=jnp.full_like,
        log=jnp.log,
        nan=jnp.nan,
        where=jnp.where,
        zeros_like=jnp.zeros_like,
    )


def _exec_globals() -> dict:
    """Globals in which ``import numpy as np`` binds the shim."""
    shim = shim_module()
    builtins = (dict(__builtins__) if isinstance(__builtins__, dict)
                else dict(vars(__builtins__)))
    real_import = builtins["__import__"]

    def _import(name, *args, **kwargs):
        return shim if name == "numpy" else real_import(name, *args, **kwargs)

    builtins["__import__"] = _import
    return {"__builtins__": builtins, "np": shim, "jnp": jnp}


def compile_observable(code: str, *, label: str = "<observable>") -> Callable:
    """Exec one target's ``code`` and return its ``compute_observable``."""
    namespace = _exec_globals()
    try:
        exec(compile(code, label, "exec"), namespace)
    except SyntaxError as exc:
        raise UntraceableReadout(f"{label}: {exc}") from exc
    fn = namespace.get("compute_observable")
    if fn is None:
        raise UntraceableReadout(f"{label}: defines no compute_observable")
    return fn


def load_observables(path: Path | str):
    """qsp-codegen's generated module, imported by path rather than installed.

    It turns raw species into the derived symbols the bodies name -- and applies
    the unit conversions, so ``CD8_total_T`` and ``V_T`` come back in the units
    the corpus states. A body reads nothing else.
    """
    import importlib.util

    path = Path(path)
    if not path.exists():
        raise SystemExit(
            f"{path} missing; run `make refresh-observables` in pdac-build")
    spec = importlib.util.spec_from_file_location("pdac_observables", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def build_h_fn(specs: Mapping[str, Mapping], order: Sequence[str],
               states: Sequence[str], observables_fn: Callable, *,
               scenario_of: Mapping[str, int],
               precomposed_col: Mapping[str, int],
               widths: Sequence[int],
               aux_order: Sequence[str] = ()) -> Callable:
    """``h_r`` for every readout at once. ``(y, log_R) -> (N, M)`` on the channel.

    ``y`` is one array per scenario, ``(N, Q_s)``, which is what
    :func:`~vpop.model.predict.readout_cloud` passes: the shared species block
    first, then that scenario's own extra columns. ``specs`` is the
    ``readouts.json`` stage 5 wrote, ``order`` fixes the column order, and
    ``scenario_of`` says which scenario each readout reads.

    One scenario per readout, not a stack. eq:readout gives one value per patient
    per readout, and a target belongs to one cohort, which belongs to one
    scenario. A readout taken against a declared reference timepoint would need
    two and is refused above rather than evaluated against the wrong one; nothing
    in this corpus declares a reference.

    ``aux_order`` fixes which entry of ``log R`` is which auxiliary parameter.
    They are inferred conversions rather than fixed constants, so they reach a
    body through the same ``constants`` mapping and it cannot tell them apart --
    which is the point, since the body should not know what is being estimated.
    """
    order = tuple(order)
    live = sorted({int(scenario_of[r]) for r in order})
    compiled = {r: compile_observable(specs[r]["code"], label=r)
                for r in order if r not in precomposed_col}
    times = {r: float(specs[r]["time"]) for r in order}
    logit = np.array([bool(specs[r]["logit"]) for r in order])
    aux_index = {n: i for i, n in enumerate(aux_order)}

    def h_fn(y, log_R=None):
        aux = ({} if log_R is None else
               {n: jnp.exp(jnp.asarray(log_R)[i]) for n, i in aux_index.items()})
        # Once per live scenario, on the shared block. The extra columns are not
        # species and are not passed through the generated module.
        derived = {s: observables_fn({n: y[s][..., i]
                                      for i, n in enumerate(states)})
                   for s in live}

        columns = []
        for k, r in enumerate(order):
            s = int(scenario_of[r])
            if r in precomposed_col:
                # Already the readout. It rides beside the species block and so is
                # untouched by beta, which is right for a log-ratio of one species
                # at two times: a per-species bias cancels identically there and
                # beta could never have reached it.
                out = y[s][:, precomposed_col[r]]
            else:
                constants = dict(specs[r]["constants"])
                for name in specs[r]["auxiliary"]:
                    if name not in aux:
                        raise UntraceableReadout(
                            f"{r}: no value supplied for auxiliary {name!r}")
                    constants[name] = aux[name]
                out = compiled[r](jnp.asarray(times[r]),
                                  {sym: derived[s][sym]
                                   for sym in specs[r]["species"]},
                                  constants)
            columns.append(logit_link(out, jnp) if logit[k] else jnp.log(out))
        return jnp.stack(columns, axis=-1)

    check_per_patient(h_fn, order, tuple(widths), len(aux_index))
    # Read off the built function rather than re-derived by the caller, so the
    # mask vpop inverts with cannot disagree with the channel that was applied.
    h_fn.logit_readout = logit
    return h_fn
