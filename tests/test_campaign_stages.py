"""The campaign's silent-skip failures, pinned.

Every test here is a bug that shipped on 2026-08-17 and that had no symptom: a
rung reported current when it was not, a gate that did not apply on the second
attempt, a surplus reported as a shortage. None of them raises anything on its
own, and all of them end in a posterior that is merely uninformative -- which
costs a campaign to discover.

The rule these earn their place under is vpop's: a test asserts an invariant
that has a reason to be true and could fail for a reason we have actually seen.
These are the second half of that sentence.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("vpop")

from campaign.config import load_config  # noqa: E402

P, N_DESIGN, N_SCORE = 6, 32, 8

CONFIG = """
root: .
out: ./artifacts
pool:
  n_design: {n_design}
  n_score: {n_score}
  seed: 7
simulate:
  tag: test_tag
  pool_root: {pool_root}
surrogate:
  min_r2: {min_r2}
  reject_below: [4, 6]
  reject_above: [5]
  max_epochs: 5
corpus:
  precomposed: {{}}
mechanism:
  gate: false
  arms:
    only_arm: only_arm
fit:
  n_cloud: 8
  n_boot: 8
  n_diff: 4
  basis_rank: 2
  u_basis_rank: 2
  chains: 1
  jitter: 0.5
  warmup: 2
  samples: 2
  seed: 0
  max_doublings: 3
gate:
  hidden: [8]
  max_epochs: 5
prior:
  tau_s: 0.3
  tau_u: 0.3
  sigma_a: 0.29
  sigma_b: 0.29
  tau_beta: 0.15
  tau_eta: 0.0
emit:
  n_patients: 4
  draws: 2
  gate: none
  seed: 0
  show: []
"""


def _write_config(root: Path, *, n_design=N_DESIGN, min_r2=0.9) -> Path:
    path = root / "campaign.yaml"
    path.write_text(CONFIG.format(n_design=n_design, n_score=N_SCORE,
                                  min_r2=min_r2, pool_root=root / "sims"))
    return path


def _tiny_prior():
    from vpop.prior import Prior

    rng = np.random.default_rng(0)
    A = rng.normal(size=(P, P)) * 0.2
    return Prior(names=tuple(f"k{i}" for i in range(P)),
                 mu_0=np.linspace(-1.0, 1.0, P),
                 L_sigma_1=np.linalg.cholesky(A @ A.T + np.eye(P)),
                 omega_0=np.full(P, 0.4), L_R=np.eye(P))


def _prior_meta() -> dict:
    """What the pool stage reads off stage 0, which is more than a fingerprint."""
    return {"fingerprint": "priorfp", "omega_0_sha": "omegasha",
            "R_bp_sha": "rbpsha", "n_params": P}


@pytest.fixture
def campaign(tmp_path, monkeypatch):
    """A config, and a prior artifact for the stages that read one."""
    from vpop.ladder import write_meta
    from vpop.prior import save_prior

    cfg = load_config(_write_config(tmp_path))
    prior_dir = cfg.out / "prior"
    prior_dir.mkdir(parents=True)
    save_prior(prior_dir / "prior.npz", _tiny_prior())
    write_meta(cfg, "prior", _prior_meta())

    from campaign.stages import prior as prior_stage
    monkeypatch.setattr(prior_stage, "load", lambda _c: _tiny_prior())
    return cfg


# ----------------------------------------------------------------- stage 1

def test_the_pool_fingerprints_the_rows_it_drew_not_the_prior(tmp_path,
                                                              monkeypatch):
    """The prior's fingerprint does not move when n_design does.

    simulate, reduce and train all record ``stage:pool``, so a pool redrawn at
    twice the size under the prior's fingerprint left all three reading
    'skip: current' against chunks for a pool that no longer existed. Every
    array the right shape, every value plausible, the surrogate trained on half
    a design and nothing anywhere to see.
    """
    from campaign.stages import pool as pool_stage
    from campaign.stages import prior as prior_stage
    from vpop.ladder import read_meta, write_meta

    monkeypatch.setattr(prior_stage, "load", lambda _c: _tiny_prior())

    def fingerprint_at(n_design):
        cfg = load_config(_write_config(tmp_path, n_design=n_design))
        (cfg.out / "prior").mkdir(parents=True, exist_ok=True)
        write_meta(cfg, "prior", _prior_meta())
        pool_stage.run(cfg)
        return read_meta(cfg, "pool")["fingerprint"]

    small = fingerprint_at(N_DESIGN)
    again = fingerprint_at(N_DESIGN)
    big = fingerprint_at(N_DESIGN * 2)

    assert small == again, "the same design must fingerprint the same"
    assert small != big, (
        "a pool drawn at twice the size kept its fingerprint, so every stage "
        "reading stage:pool would skip against the wrong chunks")


def test_the_pool_round_trips_through_vpop_in_log_units(campaign):
    """theta.csv is natural units for the simulator and log for everyone else,
    and the conversion is vpop's. Training on the natural column cost a
    campaign: median R2 0.66 against 0.94, with x_sd spanning 0.0 to 2.4e8."""
    from campaign.stages import pool as pool_stage
    from vpop.pool import read_pool

    pool_stage.run(campaign)
    log_theta, names, idx = read_pool(campaign.out / "pool" / "theta.csv")

    assert log_theta.shape == (N_DESIGN + N_SCORE, P)
    assert names == _tiny_prior().names
    assert np.array_equal(idx, np.arange(N_DESIGN + N_SCORE))
    # log units: a natural draw is positive, so its log straddles zero
    assert (log_theta < 0).any() and np.isfinite(log_theta).all()


# ----------------------------------------------------------------- stage 3

def test_a_surplus_of_draws_is_not_a_shortage_of_them():
    """Reducing 74240 rows against 73728 reported '0 draws absent' and advised
    --allow-incomplete, which would have accepted 512 duplicated draws. A smoke
    run and the full array had shared a tag."""
    pd = pytest.importorskip("pandas")
    from workflows.campaign.reduce_species import check_complete

    ok = pd.Series(range(10))
    check_complete("arm", ok, 10)                      # exact: silent

    dup = pd.Series(list(range(10)) + [0, 1])
    with pytest.raises(SystemExit, match="duplicated draws"):
        check_complete("arm", dup, 10)

    # ...and --allow-incomplete does NOT cover it, because a draw counted twice
    # reweights the training set rather than shortening it
    with pytest.raises(SystemExit, match="duplicated draws"):
        check_complete("arm", dup, 10, allow_incomplete=True)


def test_a_gap_names_the_absent_draws_and_can_be_accepted_deliberately():
    """The opposite fault: a held or failed array task, which leaves no trace
    but a shorter table."""
    pd = pytest.importorskip("pandas")
    from workflows.campaign.reduce_species import check_complete

    short = pd.Series([0, 1, 2, 5, 6])
    with pytest.raises(SystemExit, match="2 draws absent"):
        check_complete("arm", short, 7)
    check_complete("arm", short, 7, allow_incomplete=True)     # deliberate


# ----------------------------------------------------------------- stage 5

def _reduced_table(path: Path, n_rows: int, n_targets: int = 2):
    pd = pytest.importorskip("pandas")
    rng = np.random.default_rng(1)
    cols = {"sample_index": np.arange(n_rows),
            "status": np.zeros(n_rows, dtype=int)}
    for j in range(n_targets):
        cols[f"sp:s{j}@30"] = rng.lognormal(size=n_rows)
    pd.DataFrame(cols).to_parquet(path, index=False)


def _prepare_train(campaign):
    """A pool, a reduce meta, and one arm's reduced table."""
    from campaign.stages import pool as pool_stage
    from vpop.ladder import write_meta

    pool_stage.run(campaign)
    write_meta(campaign, "reduce", {"fingerprint": "reducefp"})
    reduced = campaign.out / "reduced"
    reduced.mkdir(parents=True, exist_ok=True)
    _reduced_table(reduced / "train_only_arm.parquet", N_DESIGN + N_SCORE)


class _Stub:
    """A trained arm that scores far below any gate, without paying to train."""

    scores = {"species_independent": {"r2": [0.1, 0.2]},
              "species_operating": {"r2": [0.1, 0.2]},
              "species_hedge": {"r2": [0.05, 0.1]},
              "status_independent": {"balanced_accuracy": 0.3},
              "n_train": 10, "n_train_species": 4, "epochs": 1,
              "epochs_status": 1, "status_codes": [0]}
    reject_codes = ()


def test_train_refuses_to_gate_an_arm_that_has_not_been_trained(campaign):
    """The arms train one per array task, so the rung that gates them has to
    check they all landed. Gating four of five would apply min_r2 to a campaign
    that does not exist yet and record the rung as done."""
    from vpop.ladder import Barrier
    from campaign.stages import train as train_stage

    _prepare_train(campaign)
    with pytest.raises(Barrier, match="1 of 1 arms have no score yet"):
        train_stage.run(campaign)
    assert not (campaign.out / "train" / "meta.json").exists()


def test_a_refused_surrogate_does_not_leave_a_current_artifact(campaign,
                                                               monkeypatch):
    """write_meta ran before the gate, so a failed climb wrote the meta.json
    that makes a rung current and the NEXT climb printed 'train  skip: current'
    over a surrogate it had just refused -- then handed it to mechanism. A gate
    the second attempt does not apply is not a gate.
    """
    pytest.importorskip("pandas")
    from campaign.stages import train as train_stage

    _prepare_train(campaign)
    monkeypatch.setattr("vpop.surrogate.train.train_arm",
                        lambda *a, **k: _Stub())
    monkeypatch.setattr("vpop.surrogate.train.save_arm",
                        lambda p, arm: Path(p).write_text(""))

    train_stage.train_one(campaign, "only_arm")          # the array task
    with pytest.raises(SystemExit, match="does not clear the gate"):
        train_stage.run(campaign)                        # the gate

    assert not (campaign.out / "train" / "meta.json").exists(), (
        "a refused surrogate left a meta.json, so the next climb skips the "
        "gate entirely")
    # ...but the scores are kept, since they are how you decide what to do
    scores = json.loads((campaign.out / "train" / "scores.json").read_text())
    assert scores["only_arm"]["species_r2_median"] == pytest.approx(0.15)


def test_an_array_task_resolves_its_arm_from_the_same_list_the_gate_reads(
        campaign, monkeypatch):
    """The task gets a NUMBER from slurm and the gate reads NAMES off the
    reduce. If those two orderings ever disagreed, an arm would be trained under
    another arm's name and the checkpoint would be read for the wrong scenario
    -- with every shape right, since the arms share a parameter vector."""
    pytest.importorskip("pandas")
    from campaign.stages import train as train_stage

    _prepare_train(campaign)
    monkeypatch.setattr("vpop.surrogate.train.train_arm",
                        lambda *a, **k: _Stub())
    monkeypatch.setattr("vpop.surrogate.train.save_arm",
                        lambda p, arm: Path(p).write_text(""))

    cfgfile = campaign.root / "campaign.yaml"
    train_stage.main(["--config", str(cfgfile), "--index", "0"])
    assert (campaign.out / "train" / "score_only_arm.json").exists()

    with pytest.raises(SystemExit, match="--index 5 against 1 arms"):
        train_stage.main(["--config", str(cfgfile), "--index", "5"])
    with pytest.raises(SystemExit, match="unknown arm"):
        train_stage.main(["--config", str(cfgfile), "--arm", "nope"])


def test_a_surrogate_that_clears_the_gate_records_the_rung(campaign, monkeypatch):
    """The PASSING path, which nothing exercised.

    Every earlier test here stops at a refusal, and a refusal raises before
    write_meta -- so a NameError sitting in the success branch survived a full
    test run and only surfaced on the cluster, after five arms had trained.
    """
    pytest.importorskip("pandas")
    from campaign.stages import train as train_stage
    from vpop.ladder import read_meta

    _prepare_train(campaign)

    class _Good(_Stub):
        scores = dict(_Stub.scores,
                      species_operating={"r2": [0.97, 0.95]},
                      species_hedge={"r2": [0.88, 0.86]},
                      species_independent={"r2": [0.92, 0.90]})
        reject_codes = (4, 5)

    monkeypatch.setattr("vpop.surrogate.train.train_arm", lambda *a, **k: _Good())
    monkeypatch.setattr("vpop.surrogate.train.save_arm",
                        lambda p, arm: Path(p).write_text(""))

    train_stage.train_one(campaign, "only_arm")
    train_stage.run(campaign)

    meta = read_meta(campaign, "train")
    assert meta["arms"] == ["only_arm"]
    assert meta["reject_codes"] == [4, 5]
    # gated on the operating point, not the blend: 0.96 rather than 0.91
    assert meta["gated_on"] == "operating"
    assert meta["scores"]["only_arm"]["species_r2_median"] == pytest.approx(0.96)
    assert meta["fingerprint"] and len(meta["fingerprint"]) == 16


def test_a_run_the_solver_lost_is_enrolled_and_an_unsided_code_is_refused(tmp_path):
    """The gate's labels, where the campaign's own claim about them lives.

    Selection happens at initialisation, before any integration, so a draw the
    integrator later lost was ENROLLED. Folded in with the rejections instead,
    eq:elig weights the population by whether our ODE converged -- which names
    no population and biases the widths down, with every number finite.

    And a rejection whose side nobody can name is refused rather than assigned
    one. `STATUS_INIT_REJECTED` (3) is the hook's unrecognised-reason code; put
    quietly on the lower end it would fit that end against draws that may have
    failed at the upper one, and the window would come back plausible.
    """
    import numpy as np
    import pytest

    from campaign.config import load_config
    from campaign.stages.gate import sides
    from vpop.surrogate.train import ABOVE, BELOW, INSIDE

    cfg = load_config(_write_config(tmp_path))
    got = sides(cfg, [0, 1, 2, 4, 5, 6])
    assert list(got) == [INSIDE, INSIDE, INSIDE, BELOW, ABOVE, BELOW]

    with pytest.raises(SystemExit, match="in neither reject_below"):
        sides(cfg, [0, 3, 4, 5])
