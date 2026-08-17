"""Layered population-spread (omega) prior source."""

from __future__ import annotations

import csv

import numpy as np
import pytest

from workflows.omega_prior import (
    OMEGA_GLOBAL_DEFAULT,
    ROLE_OMEGA,
    build_omega_center,
    load_omega_overrides,
    load_population_n,
    write_provenance,
)

# The shrinkage math itself (shrink_toward_prior monotonicity / uninformative-n)
# is tested in qsp-inference (tests/unit/test_targets_omega.py); here we test the
# pdac binding: the ROLE_OMEGA map, the real priors/targets, and provenance.


@pytest.fixture
def overrides_csv(tmp_path):
    p = tmp_path / "omega_priors.csv"
    p.write_text(
        "# a comment line, skipped\n"
        "name,role,omega,rationale\n"
        "rho_CD8_max,packing_limit,,packing geometry\n"
        "rho_collagen,material_constant,,fibril density\n"
        "k_special,default,0.9,authored belief\n"
    )
    return p


def test_unlisted_param_gets_global_default(overrides_csv):
    omega, prov = build_omega_center(["k_whatever"], overrides_path=overrides_csv)
    assert omega[0] == pytest.approx(OMEGA_GLOBAL_DEFAULT)
    assert prov[0].level == "global_default"


def test_role_and_explicit_layers(overrides_csv):
    names = ["rho_CD8_max", "rho_collagen", "k_special"]
    omega, prov = build_omega_center(names, overrides_path=overrides_csv)
    assert omega[0] == pytest.approx(ROLE_OMEGA["packing_limit"])
    assert omega[1] == pytest.approx(ROLE_OMEGA["material_constant"])
    assert omega[2] == pytest.approx(0.9)  # explicit beats role
    assert [e.level for e in prov] == ["role", "role", "explicit"]


def test_packing_limits_are_tighter_than_default(overrides_csv):
    """The whole point: rho_CD8_max's flat-SBI sigma=1.5 must not become a 180% CV."""
    omega, _ = build_omega_center(["rho_CD8_max", "k_whatever"], overrides_path=overrides_csv)
    assert omega[0] < omega[1] < 1.5


def test_missing_overrides_file_is_not_an_error(tmp_path):
    omega, prov = build_omega_center(["k_a"], overrides_path=tmp_path / "nope.csv")
    assert omega[0] == pytest.approx(OMEGA_GLOBAL_DEFAULT)
    assert prov[0].level == "global_default"


def test_unknown_role_rejected(tmp_path):
    p = tmp_path / "bad.csv"
    p.write_text("name,role,omega,rationale\nk_a,not_a_role,,x\n")
    with pytest.raises(ValueError, match="unknown role"):
        load_omega_overrides(p)


def test_implausible_explicit_omega_rejected(tmp_path):
    p = tmp_path / "bad.csv"
    p.write_text("name,role,omega,rationale\nk_a,default,50,x\n")
    with pytest.raises(ValueError, match="implausible omega"):
        load_omega_overrides(p)


# --- level 4: data shrinkage (MBMA), not substitution -----------------------


def test_data_pulls_omega_but_small_n_does_not_pin_it(overrides_csv):
    """A 6-donor SD is ~30% uncertain — it must PULL omega, not replace it."""
    omega, prov = build_omega_center(
        ["k_whatever"],
        overrides_path=overrides_csv,
        population_sigma={"k_whatever": 1.0},
        population_n={"k_whatever": 6},
    )
    assert prov[0].level == "data_shrunk"
    # strictly between the prior (0.35) and the raw data (1.0)
    assert OMEGA_GLOBAL_DEFAULT < omega[0] < 1.0


def test_large_n_lets_data_dominate(overrides_csv):
    omega, _ = build_omega_center(
        ["k_whatever"],
        overrides_path=overrides_csv,
        population_sigma={"k_whatever": 1.0},
        population_n={"k_whatever": 500},
    )
    assert omega[0] == pytest.approx(1.0, rel=0.05)


def test_data_cannot_smuggle_past_a_tight_role(overrides_csv):
    """A tight role still shrinks a wide sample SD — the class prior has teeth."""
    omega, _ = build_omega_center(
        ["rho_CD8_max"],
        overrides_path=overrides_csv,
        population_sigma={"rho_CD8_max": 1.5},
        population_n={"rho_CD8_max": 4},
    )
    assert omega[0] < 1.0


# --- integration with the real repo files -----------------------------------


def test_real_priors_are_no_longer_over_dispersed():
    """Every real parameter must come out with a defensible omega, not a flat-SBI width."""
    names = [r["name"] for r in csv.DictReader(open("parameters/pdac_priors.csv"))]
    omega, prov = build_omega_center(names, population_n=load_population_n())
    assert len(omega) == len(names)
    # Nothing rides a 150%+ CV any more. The bound is the widest declared role
    # rather than a fixed number: a wide omega is fine when a role asserted it and
    # never when it leaked in from a flat-SBI marginal, and that is the difference
    # the test is for.
    assert omega.max() <= max(ROLE_OMEGA.values()), f"omega too wide: {omega.max()}"
    assert omega.min() >= min(ROLE_OMEGA.values())
    assert {e.level for e in prov} <= {"global_default", "role", "explicit", "data_shrunk"}


def test_real_packing_limits_are_tight():
    names = ["rho_CD8_max", "rho_Mac_max", "rho_collagen", "phi_col_max"]
    omega, _ = build_omega_center(names)
    assert np.all(omega < OMEGA_GLOBAL_DEFAULT)


def test_genuine_drivers_are_wide():
    """Guards the curation call: these LOOK like constants but are real patient axes.

    They sat at the global default while the file's own prose called them the
    largest sources of patient variation, because no role went wider than default.
    Landing on ``patient_trait`` by role, not by fallback, is what the test holds --
    and on that role rather than ``lumped``, since the warrant here is that a
    clinician observes the variation, not that the model is coarse.
    """
    names = ["f_stroma_max", "E_ref", "K_stiff_niche"]
    omega, prov = build_omega_center(names)
    assert np.all(omega == pytest.approx(ROLE_OMEGA["patient_trait"]))
    assert all(e.level == "role" and e.role == "patient_trait" for e in prov)


def test_the_gate_width_is_the_derived_one_and_not_its_role():
    """``initial_tumour_diameter`` left the list above when it stopped being inferred.

    It is the diameter ``evolve_to_diagnosis`` integrates to, so it says when a
    patient was observed rather than how they behave, and the fit holds both its
    centre and its width. That makes it the one width here that is measured
    rather than assigned, and it now ships at the measurement: 0.40 from the
    presentation-size literature, against a ``patient_trait`` role value of 0.70
    that asserted a 95% range of 0.8-12.6 cm.

    The column stood empty while ``omega_0`` was hashed into pool_meta.json and
    the pool guard refused a moved hash in EITHER direction, which stranded a
    tightening as surely as a widening. That guard reads direction now, so this
    asserts the value rather than the reason it could not be written.
    """
    omega, prov = build_omega_center(["initial_tumour_diameter"])
    assert prov[0].role == "patient_trait"
    # Explicit, not roled: the number is the derivation's, and does not move if
    # somebody retunes what a patient_trait is worth.
    assert prov[0].level == "explicit"
    assert omega[0] == pytest.approx(0.40)
    assert omega[0] < ROLE_OMEGA["patient_trait"]


def test_the_role_table_spans_both_directions():
    """A table that can only tighten under-disperses the axes that separate patients."""
    assert max(ROLE_OMEGA.values()) > OMEGA_GLOBAL_DEFAULT
    assert min(ROLE_OMEGA.values()) < OMEGA_GLOBAL_DEFAULT


def test_provenance_roundtrips(tmp_path):
    names = ["rho_CD8_max", "k_whatever"]
    _, prov = build_omega_center(names, population_n=load_population_n())
    out = tmp_path / "prov.csv"
    write_provenance(prov, out)
    rows = list(csv.DictReader(out.open()))
    assert [r["name"] for r in rows] == names
    assert rows[0]["level"] == "role"


def test_every_role_states_a_warrant_not_a_width():
    """``high`` named the width and so collected two incompatible arguments."""
    assert "high" not in ROLE_OMEGA
    assert {"patient_trait", "lumped", "structural"} <= set(ROLE_OMEGA)


def test_lumped_sits_at_the_log_midpoint_of_its_neighbours():
    """0.50 is derived, not picked, so neither neighbour is privileged."""
    mid = np.sqrt(ROLE_OMEGA["default"] * ROLE_OMEGA["patient_trait"])
    assert ROLE_OMEGA["lumped"] == pytest.approx(mid, abs=0.01)


def test_structural_is_tighter_than_a_material_constant():
    """A numerical gate is not a physical quantity, so it does not even get one's spread."""
    assert ROLE_OMEGA["structural"] < ROLE_OMEGA["material_constant"]


def test_tau_u_still_leaves_four_sd_to_the_nearest_role_boundary():
    """u must not carry a parameter across a role gap; vpop_fit derives TAU_U here."""
    from workflows.vpop_fit import TAU_U

    gaps = np.diff(np.log(sorted(ROLE_OMEGA.values())))
    assert TAU_U == pytest.approx(round(gaps.min() / 4, 3), abs=0.002)
