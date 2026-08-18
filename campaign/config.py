"""What THIS campaign reads, and what its config may say.

One of the two files a different project rewrites; :mod:`campaign.ladder` is the
half it copies unchanged. Everything below is pdac: eleven paths and seven
sections of ``campaign.yaml``.

**Every knob that is not in ``campaign.yaml`` is settled, not missing.** The
driver this folder replaces carried 35 flags, 19 of which were experiments that
had already been decided; each of those now sits in code with the measurement
that settled it written beside it. A number that belongs in the YAML is one a
reader of the paper could reasonably want to change: how big the pool is, how
long the chain runs, how wide the priors are. A number that does not is one where
a different value is simply wrong, and the comment says why.
"""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any

from vpop.ladder import (Inputs, load_yaml, resolve_inputs,
                             validate_sections)

__all__ = ["ROOT_INPUTS", "SCHEMA", "Config", "load_config"]


#: The whole dependency surface on the checkout, resolved at once. A stage reads
#: these, the target YAMLs, and the artifacts of the stages before it -- nothing
#: else, and none of them falls back to a default.
ROOT_INPUTS = (
    # -- stage 0, the prior
    ("priors_csv", "parameters/pdac_priors.csv", True),
    ("submodel_priors", "notes/calibration/submodel_priors.yaml", True),
    ("derived_priors", "parameters/derived_priors.yaml", True),
    ("omega_roles", "parameters/omega_priors.csv", True),
    ("omega_axes", "parameters/omega_axes.yaml", True),
    ("omega_loadings", "parameters/elicitation/drivers/loadings.json", True),
    ("omega_votes", "parameters/elicitation/role/votes.json", False),
    # -- stages 5-6, the corpus and what reads it
    ("auxiliary_config", "auxiliary_config.yaml", True),
    ("observables", "core/generated/observables.py", True),
    ("cohorts", "calibration_targets/cohorts.yaml", True),
    ("targets_dir", "calibration_targets", True),
)

#: Every section ``campaign.yaml`` may declare, and the keys inside it. Unknown
#: keys are refused rather than ignored; see :func:`~campaign.ladder.validate_sections`.
SCHEMA = {
    "pool": ("n_design", "n_score", "seed"),
    # The two cluster rungs are not run from here, but WHICH campaign they wrote
    # is a number this driver reads: `tag` decides the five directories the
    # simulator fills and the reduce then looks in, and pointing at a different
    # one is as much a change of input as editing a widths file. Without it here
    # neither rung could record what it consumed, so neither could ever be
    # skipped and the ladder would re-print its barrier forever.
    "simulate": ("tag", "pool_root"),
    "surrogate": ("min_r2", "reject_codes", "max_epochs"),
    "corpus": ("precomposed",),
    "mechanism": ("arms", "gate"),
    "fit": ("n_cloud", "n_boot", "n_diff", "basis_rank", "u_basis_rank",
            "hold", "chains", "warmup", "samples", "seed", "max_doublings",
            "jitter"),
    "prior": ("tau_s", "tau_u", "sigma_a", "sigma_b", "tau_beta", "tau_eta"),
    "emit": ("n_patients", "draws", "gate", "seed", "show"),
}


@dataclass(frozen=True)
class Config:
    """``campaign.yaml``, resolved. Paths are absolute by the time you see them."""

    root: Path
    out: Path
    pool: dict[str, Any]
    simulate: dict[str, Any]
    surrogate: dict[str, Any]
    corpus: dict[str, Any]
    mechanism: dict[str, Any]
    fit: dict[str, Any]
    prior: dict[str, Any]
    emit: dict[str, Any]
    #: The sections as written, for the run log and the artifact meta. A run has
    #: to be able to say what it was configured with, not only what it did.
    raw: dict[str, Any]

    @property
    def inputs(self) -> Inputs:
        return resolve_inputs(self.root, ROOT_INPUTS)


def load_config(path: Path | str) -> Config:
    """Read and validate ``campaign.yaml``.

    ``root`` and ``out`` are resolved relative to the config FILE, so a campaign
    runs the same from anywhere and still names its checkout the same way.
    """
    path = Path(path).resolve()
    raw = load_yaml(path)
    validate_sections(path, raw, SCHEMA, free=("root", "out"))
    base = path.parent
    return Config(
        root=(base / raw.get("root", ".")).resolve(),
        out=(base / raw["out"]).expanduser().resolve() if "out" in raw
            else (base / "artifacts").resolve(),
        raw=raw, **{s: dict(raw[s]) for s in SCHEMA},
    )
