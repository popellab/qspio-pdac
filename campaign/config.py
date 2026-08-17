"""What a campaign run reads, and where it puts what it makes.

One YAML of about fifteen keys, the ten root-relative files every stage resolves
against, and the artifact convention the ladder in :mod:`campaign.run` depends
on. Nothing here computes anything.

**Every knob that is not here is settled, not missing.** The driver this folder
replaces carried 35 flags, 19 of which were experiments that had already been
decided; each of those now sits in code with the measurement that settled it
written beside it. A number that belongs in ``campaign.yaml`` is one a reader of
the paper could reasonably want to change: how big the pool is, how long the
chain runs, how wide the priors are. A number that does not is one where a
different value is simply wrong, and the comment says why.

**Artifacts carry a fingerprint of their inputs, not a timestamp.** A stage is a
deterministic function of the files it read, so re-running it must either
reproduce its artifact or say which input moved. The failure this prevents is the
one that cannot be seen: a pool drawn under one omega served from cache to a fit
running another, where every number stays plausible on both sides and no
downstream check can tell. Hence file CONTENT rather than paths -- two checkouts
hold the same file at different paths, and one checkout holds different files at
the same path over time, and only the first of those is harmless. It is why
``omega_0_sha`` and ``R_bp_sha`` were added to ``pool_meta.json`` mid-campaign.
"""
from __future__ import annotations

import hashlib
import json
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import yaml

__all__ = ["ROOT_INPUTS", "Inputs", "Config", "load_config", "resolve_inputs",
           "sha256_file", "write_meta", "read_meta", "stage_dir"]


#: The whole dependency surface on the checkout, resolved at once. A stage reads
#: these, the target YAMLs, and the artifacts of the stages before it -- nothing
#: else, and none of them falls back to a default. Finding the second missing
#: file only after fixing the first is what makes a corpus tedious to stand up,
#: so :func:`resolve_inputs` names all of them together.
ROOT_INPUTS = (
    # -- stage 0, the prior
    ("priors_csv", "parameters/pdac_priors.csv", True),
    ("submodel_priors", "notes/calibration/submodel_priors.yaml", True),
    ("derived_priors", "parameters/derived_priors.yaml", True),
    ("omega_roles", "parameters/omega_priors.csv", True),
    ("omega_axes", "parameters/omega_axes.yaml", True),
    ("omega_loadings", "parameters/elicitation/drivers/loadings.json", True),
    ("omega_votes", "parameters/elicitation/role/votes.json", False),
    # -- stage 5, the corpus and what reads it
    ("auxiliary_config", "auxiliary_config.yaml", True),
    ("observables", "core/generated/observables.py", True),
    ("cohorts", "calibration_targets/cohorts.yaml", True),
    ("targets_dir", "calibration_targets", True),
)


class Inputs(dict):
    """Resolved paths, reachable as attributes so a typo fails at the lookup."""

    def __getattr__(self, k):
        try:
            return self[k]
        except KeyError:
            raise AttributeError(k) from None


def resolve_inputs(root: Path) -> Inputs:
    """Every root-relative input, or a refusal naming all the missing ones."""
    out, missing = Inputs(), []
    for name, rel, required in ROOT_INPUTS:
        path = Path(root) / rel
        out[name] = path
        if required and not path.exists():
            missing.append(rel)
    if missing:
        raise SystemExit(
            f"{Path(root).resolve()} is missing {len(missing)} required "
            f"input(s):\n  " + "\n  ".join(missing)
            + f"\n\nA campaign reads these {len(ROOT_INPUTS)} paths plus the "
              "target YAMLs under calibration_targets/, and nothing here falls "
              "back to a default."
        )
    return out


@dataclass(frozen=True)
class Config:
    """``campaign.yaml``, resolved. Paths are absolute by the time you see them."""

    root: Path
    out: Path
    pool: dict[str, Any]
    surrogate: dict[str, Any]
    fit: dict[str, Any]
    prior: dict[str, Any]
    emit: dict[str, Any]
    #: The sections as written, for the run log and the artifact meta. A run has
    #: to be able to say what it was configured with, not only what it did.
    raw: dict[str, Any]

    @property
    def inputs(self) -> Inputs:
        return resolve_inputs(self.root)


#: Every section a config may declare, and the keys inside it. Unknown keys are
#: refused rather than ignored: a misspelt key that falls back to a default is a
#: run configured differently from how it reads, which is the failure mode the
#: whole fingerprinting convention exists to prevent.
SCHEMA = {
    "pool": ("n_design", "n_score", "seed"),
    "surrogate": ("min_r2", "reject_codes", "max_epochs"),
    "fit": ("n_cloud", "n_boot", "n_diff", "basis_rank", "chains", "warmup",
            "samples", "seed", "max_tree_depth"),
    "prior": ("tau_s", "tau_u", "sigma_a", "sigma_b", "tau_beta", "tau_eta"),
    "emit": ("n_patients", "draws", "gate"),
}


def load_config(path: Path | str) -> Config:
    """Read and validate ``campaign.yaml``.

    ``root`` and ``out`` are resolved relative to the config file, so a campaign
    can be run from anywhere and still name its checkout the same way.
    """
    path = Path(path).resolve()
    raw = yaml.safe_load(path.read_text()) or {}

    unknown = set(raw) - set(SCHEMA) - {"root", "out"}
    if unknown:
        raise SystemExit(f"{path} declares unknown section(s) {sorted(unknown)}; "
                         f"known: {sorted(set(SCHEMA) | {'root', 'out'})}")
    for section, keys in SCHEMA.items():
        got = raw.get(section) or {}
        extra = set(got) - set(keys)
        if extra:
            raise SystemExit(f"{path}: section {section!r} has unknown key(s) "
                             f"{sorted(extra)}; known: {sorted(keys)}")
        missing = set(keys) - set(got)
        if missing:
            raise SystemExit(f"{path}: section {section!r} is missing "
                             f"{sorted(missing)}. Nothing here has a default.")

    base = path.parent
    return Config(
        root=(base / raw.get("root", ".")).resolve(),
        out=(base / raw["out"]).expanduser().resolve() if "out" in raw
            else (base / "artifacts").resolve(),
        pool=dict(raw["pool"]), surrogate=dict(raw["surrogate"]),
        fit=dict(raw["fit"]), prior=dict(raw["prior"]), emit=dict(raw["emit"]),
        raw=raw,
    )


# ------------------------------------------------------------------- artifacts

def sha256_file(path: Path | str) -> str:
    """Content hash, 16 hex chars. Content and not the path: two checkouts hold
    the same file at different paths, and one checkout holds different files at
    the same path over time. Only the first of those is harmless."""
    h = hashlib.sha256(Path(path).read_bytes())
    return h.hexdigest()[:16]


def sha256_array(a) -> str:
    """Content hash of a numeric array, for the arrays a stage passes on rather
    than the files it read. ``omega_0`` and ``R_bp`` reach the pool through a
    computation, so hashing their source files would not catch a change in the
    code between."""
    import numpy as np

    return hashlib.sha256(
        np.ascontiguousarray(np.asarray(a, dtype=float)).tobytes()
    ).hexdigest()[:16]


def stage_dir(cfg: Config, stage: str) -> Path:
    """Where a stage writes. Created on demand."""
    d = cfg.out / stage
    d.mkdir(parents=True, exist_ok=True)
    return d


def write_meta(cfg: Config, stage: str, meta: dict) -> Path:
    """``meta.json`` beside a stage's payload.

    ``fingerprint`` is the stage's own; ``reads`` names the fingerprints it
    consumed. Together they are what lets a later stage refuse an input that
    moved rather than reading it and producing a plausible wrong answer.
    """
    path = stage_dir(cfg, stage) / "meta.json"
    path.write_text(json.dumps({"stage": stage, **meta}, indent=2, default=str))
    return path


def read_meta(cfg: Config, stage: str) -> dict:
    """A previous stage's ``meta.json``, or a refusal naming the stage to run."""
    path = cfg.out / stage / "meta.json"
    if not path.exists():
        raise SystemExit(
            f"stage {stage!r} has not run: no {path}. Run it first "
            f"(`python -m campaign.run {stage}`), or point `out:` at the "
            f"directory where it did run."
        )
    return json.loads(path.read_text())
