"""Stage 5. The published summaries, as a vpop corpus.

This project's calibration targets are extraction records: one YAML per measured
quantity carrying the source, the reading, the assumptions behind it, the code
that derives a patient-level distribution, and the observable body that says what
the model must compute. A fit reads a small part of that. This stage is the
adapter, and it is the ONLY stage that opens ``calibration_targets/``.

That containment is the same rule stage 0 follows. :mod:`vpop.corpus` is a schema
and says so -- a target is an id, a cohort, a readout, a kind, an assay and the
statistics a source printed -- so *how a project arrives at one is its own
business*. Everything downstream reads ``corpus.yaml``, which is a vpop
:class:`~vpop.corpus.Corpus` and nothing else. It is also the corpus table of the
paper, which is why it is written out rather than held in memory.

Almost every check a corpus needs is already in vpop and is not repeated here: a
duplicate target id, a quantity kind with no scale, a statistic with no
evaluator, a target naming a cohort the registry does not have, an ``n`` above
its cohort's ``n_c``, a quantile with no ``p``. Two checks are this project's and
so live here, and both are about a stale declaration rather than a malformed one.

**The cohort registry is the gate, and the asymmetry is deliberate.** A target
with no ``cohort_id`` is skipped in silence: this corpus holds 22 mechanistic
checks and 36 predictions that are deliberately not evidence, and they say so by
naming no patients. A target that names a cohort the registry does not have is
REFUSED, because that is a misspelling or a registry edit, and skipping it would
drop a published row and reweight the fit with nothing to see. 48 targets pass
today and every target outside the five fit directories names no cohort, so the
rule needs no directory list -- which is what retires the arm-to-directory table
the driver this replaces carried.

**A readout is not a target.** vpop lets two cohorts reporting one quantity read
one column of the surrogate; this project happens not to use that, so a target's
readout is its own id. The exception is ``precomposed`` in ``campaign.yaml``,
where a target reads a column the reduce composed rather than a body compiled
from species. In vpop that distinction is only a name, which is why it is a
two-line mapping here and not a mechanism.
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import yaml

from campaign.config import Config
from vpop.ladder import sha256_config, sha256_file, stage_dir, write_meta

__all__ = ["build", "load", "run"]

#: Path components under ``calibration_targets/`` a fit never reads. Not config:
#: a target under ``excluded/`` was excluded for a reason recorded beside it, and
#: one under ``to-review/`` has not been read by anyone yet. Neither is a number
#: a reader of the paper would want to change.
SKIP = frozenset({"excluded", "to-review"})


def _documents(root: Path):
    """Every calibration target on disk, as ``(path, doc)``, in a stable order.

    A file is a target when it carries an ``observable``. The rest of the tree is
    cohort registries, reference tables and source PDFs.
    """
    base = root / "calibration_targets"
    for path in sorted(base.rglob("*.yaml")):
        if SKIP & set(path.relative_to(base).parts):
            continue
        doc = yaml.safe_load(path.read_text())
        if isinstance(doc, dict) and isinstance(doc.get("observable"), dict):
            yield path, doc


def _auxiliary(cfg: Config, declared: dict[str, str]) -> dict:
    """eq:auxprior, for the groups a live readout actually references.

    Membership is declared on the target and the prior on the group, so both are
    read rather than listed. Only live groups are returned: the config carries
    parked ones whose targets are excluded, and a prior on a parameter no row
    reads is a coordinate the posterior cannot move.
    """
    groups = (yaml.safe_load(cfg.inputs.auxiliary_config.read_text())
              or {}).get("groups") or {}
    names, log_R_0, sigma_R = [], [], []
    for name in sorted(declared):
        group = declared[name]
        if group not in groups:
            raise SystemExit(
                f"a target declares auxiliary {name!r} in group {group!r}, which "
                f"{cfg.inputs.auxiliary_config} does not define. Known: "
                f"{sorted(groups)}")
        base = groups[group]["base_prior"]
        if base.get("distribution") != "lognormal":
            raise SystemExit(
                f"{name}: eq:auxprior is normal on log R, so the group's base "
                f"prior must be lognormal, not {base.get('distribution')!r}")
        names.append(name)
        log_R_0.append(float(base["mu"]))
        sigma_R.append(float(base["sigma"]))
    return {"names": names, "log_R_0": log_R_0, "sigma_R": sigma_R}


def build(cfg: Config):
    """The corpus and the observable specs. Returns ``(Corpus, readouts, aux)``."""
    from vpop.corpus import Corpus, Statistic, Target, load_cohorts

    registry = load_cohorts(cfg.inputs.cohorts)
    known = set(registry.as_dict())
    precomposed = dict(cfg.corpus["precomposed"] or {})

    targets: list[Target] = []
    readouts: dict[str, dict] = {}
    aux_group: dict[str, str] = {}
    orphans: list[str] = []

    for path, doc in _documents(cfg.root):
        cohort = doc.get("cohort_id")
        if cohort is None:
            continue                       # not a cohort summary; see the docstring
        if cohort not in known:
            orphans.append(f"{path.name}: {cohort}")
            continue

        obs, ed = doc["observable"], doc["empirical_data"]
        spec = obs.get("readout") or {}
        printed = (ed.get("observed_distribution") or {})
        # The id the FILE declares, not its name. Both are unique over the live
        # 48, and the driver this replaces used the stem, so this renames 42 of
        # them -- ``apc_maturation_ratio`` for ``apc_maturation_ratio_PDAC_deriv
        # 001``. The declared id survives a file being moved or renamed, and the
        # ``_derivNNN`` suffix is the extraction pipeline's provenance rather than
        # anything about the measurement, so it does not belong in the corpus
        # table of a paper.
        tid = doc.get("calibration_target_id") or path.stem
        readout = precomposed.get(tid, tid)

        target = Target(
            target_id=tid,
            cohort_id=cohort,
            readout=readout,
            quantity_kind=spec.get("quantity_kind"),
            units=ed["units"],
            # eq:disc is indexed by assay, so rows sharing one share a
            # coefficient. None where the extraction did not say, which build_Z
            # reads as its own level rather than as the reference.
            assay=spec.get("assay_modality"),
            # Patients behind THESE statistics where a study says so; V^boot
            # reads it directly. No live target declares one, so all 48 fall
            # through to their cohort's n_c.
            n=ed.get("n_evaluable"),
            quantile_convention=printed.get("quantile_convention"),
            statistics=[Statistic(stat=e["stat"], value=float(e["value"]),
                                  p=e.get("p"))
                        for e in (printed.get("statistics") or ())],
        )
        targets.append(target)

        if readout in readouts:
            raise SystemExit(
                f"{tid} and {readouts[readout]['target_id']} both read "
                f"{readout!r}. vpop allows that -- two cohorts reporting one "
                f"quantity are two rows of Z reading one column of the cloud -- "
                f"but then one observable body has to define it, and this loader "
                f"has no rule for choosing between two.")
        readouts[readout] = {
            "target_id": tid,
            # A precomposed readout arrives as a surrogate column, so there is no
            # body to compile and no species to gather.
            "precomposed": tid in precomposed,
            # The channel this travels on, from the same declared kind that fixes
            # its comparison scale. Read off the target rather than from the
            # observable's `support`, so it cannot disagree with the scale.
            "logit": target.is_logit_channel,
            "time": float(obs.get("readout_time") or 0.0),
            "species": list(obs.get("species") or ()),
            "constants": {c["name"]: c["value"]
                          for c in (obs.get("constants") or ())},
            "auxiliary": [p["name"] for p in (obs.get("auxiliary_parameters") or ())],
            "code": None if tid in precomposed else obs["code"],
        }
        for p in (obs.get("auxiliary_parameters") or ()):
            if aux_group.setdefault(p["name"], p.get("group")) != p.get("group"):
                raise SystemExit(f"auxiliary {p['name']!r} declared in two groups")

    if orphans:
        raise SystemExit(
            f"{len(orphans)} target(s) name a cohort {cfg.inputs.cohorts} does "
            f"not declare:\n  " + "\n  ".join(sorted(orphans))
            + "\n\nA target with NO cohort_id is skipped as not being evidence, "
              "which is how the mechanistic checks and the predictions stay out. "
              "One that names a cohort is claiming to be evidence, so a name the "
              "registry cannot resolve is a typo or a registry edit, and dropping "
              "it would reweight the fit with nothing to see.")

    stale = sorted(set(precomposed) - {t.target_id for t in targets})
    if stale:
        raise SystemExit(
            f"campaign.yaml precomposes {stale}, which no live target is. The "
            f"target was renamed or excluded, and the reason recorded beside the "
            f"entry no longer applies to anything.")

    return Corpus(targets=targets, cohorts=registry), readouts, _auxiliary(
        cfg, aux_group)


def run(cfg: Config) -> Path:
    """Write the corpus, the observable specs, and what they add up to."""
    corpus, readouts, aux = build(cfg)
    out = stage_dir(cfg, "corpus")

    # The whole schema, round-trippable: `load` below reads it back through
    # vpop's own loader, so every stage after this one revalidates it.
    text = yaml.safe_dump(corpus.model_dump(mode="json", exclude_none=True),
                          sort_keys=False, width=88)
    (out / "corpus.yaml").write_text(text)
    (out / "readouts.json").write_text(json.dumps(
        {"readouts": readouts, "auxiliary": aux}, indent=2))

    rows = corpus.rows
    stats: dict[str, int] = {}
    for r in rows:
        stats[r.stat.value] = stats.get(r.stat.value, 0) + 1
    scenarios = sorted({s for c in corpus.cohorts.cohorts for s in c.scenarios})
    assumed = sum(not r.convention_recorded
                  for r in rows if r.stat.value == "quantile")

    write_meta(cfg, "corpus", {
        # The corpus itself, so a downstream artifact is stale exactly when the
        # rows it was built on changed -- not when a target's prose did.
        "fingerprint": hashlib.sha256(text.encode()).hexdigest()[:16],
        "reads": {**{f"file:{k}": sha256_file(cfg.inputs[k])
                     for k in ("targets_dir", "cohorts", "auxiliary_config")},
                  "config:corpus": sha256_config(cfg, "corpus")},
        "n_targets": len(corpus.targets), "n_rows": len(rows),
        "n_cohorts": len(corpus.cohorts.cohorts),
        "scenarios": scenarios,
        "statistics": stats,
        "quantile_conventions_assumed": assumed,
        "precomposed": dict(cfg.corpus["precomposed"] or {}),
        "auxiliary": aux["names"],
    })

    print(f"corpus         {len(corpus.targets)} targets, {len(rows)} rows, "
          f"{len(corpus.cohorts.cohorts)} cohorts")
    print("  statistics   " + ", ".join(f"{k} {v}" for k, v in sorted(stats.items())))
    print(f"  scenarios    {scenarios}")
    # Every quantile row in this corpus assumes an estimator convention, because
    # no paper records one. Printed rather than left implicit: it is a corpus-wide
    # assumption of eq:smoothq and the count is the size of it.
    print(f"  conventions  {assumed} of {stats.get('quantile', 0)} quantile rows "
          f"assume {corpus.default_convention}")
    uncounted = corpus.cohorts.uncounted_blocks
    if uncounted:
        print(f"  overlaps     {len(uncounted)} declared but uncounted: "
              f"{[b.block_id for b in uncounted]}; V draws their cohorts apart")
    print(f"  -> {out}")
    return out


def load(cfg: Config):
    """The frozen corpus. Every stage after 5 comes through here."""
    from vpop.corpus import load_corpus

    from vpop.ladder import read_meta

    read_meta(cfg, "corpus")               # refuses with the stage to run
    return load_corpus(cfg.out / "corpus" / "corpus.yaml")


def load_readouts(cfg: Config) -> dict:
    """The observable specs, which the mechanism stage compiles."""
    from vpop.ladder import read_meta

    read_meta(cfg, "corpus")
    return json.loads((cfg.out / "corpus" / "readouts.json").read_text())
