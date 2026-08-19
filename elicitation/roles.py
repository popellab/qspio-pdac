"""pdac's own inputs to the omega layering: the global default, the role map,
and how much the class prior is trusted.

Levels 1 and 2 of :mod:`elicitation.omega`, which is generic over exactly these.
They sit in their own module because the layering is an algorithm and these are
claims about pdac's parameters, and because everything that reads them should be
able to do so without importing a driver.
"""
from __future__ import annotations

from pathlib import Path

__all__ = ["OMEGA_GLOBAL_DEFAULT", "ROLE_OMEGA", "CLASS_PRIOR_TAU",
           "DEFAULT_OMEGA_CSV"]

OMEGA_GLOBAL_DEFAULT = 0.35

# Per-class defaults. Every name states the WARRANT for the width rather than the
# width itself, because the same number gets claimed for incompatible reasons and
# a reader has to be able to tell which claim is being made from the role alone.
# That is why there is no ``high``: it named the width, and it was carrying two
# different arguments at once (a clinician observes this vary / the model is
# coarse here), which is the confusion the split removes.
#
#   patient_trait      clinically observed to vary a lot from patient to patient
#   lumped             stands in for structure the model does not resolve, so its
#                      spread is the coarseness varying and not an observation
#   default            a biological quantity with no reason to be special (~36% CV)
#   packing_limit      a geometric ceiling (cell diameter, volume-fraction cap)
#   material_constant  a property of matter, the same in every person
#   structural         not a physical quantity at all: a numerical gate that exists
#                      to make an equation behave. Tightest on purpose, because
#                      varying it across patients has no meaning, whereas a
#                      material constant at least has real measurement spread.
#                      Kept apart from material_constant so this file does not
#                      assert chemistry a reviewer could check and falsify.
#
# 0.50 is not picked: sqrt(0.35 * 0.70) = 0.495 is the log-midpoint of its two
# neighbours, so it privileges neither.
#
# A role says how wide. It never says on what scale -- that is the `scale` column
# in omega_priors.csv, and the two are orthogonal (phi_col_max is a packing_limit
# on a logit margin).
#
# The gaps between these are load-bearing, not just their values: TAU_U in
# workflows/vpop_fit.py is derived from the narrowest one so that the fitted
# pattern cannot move a parameter out of the role it was assigned. Changing a
# number here changes that derivation.
ROLE_OMEGA = {
    "patient_trait": 0.70,
    "lumped": 0.50,
    "default": OMEGA_GLOBAL_DEFAULT,
    "packing_limit": 0.15,
    "material_constant": 0.10,
    "structural": 0.05,
}

# How much we trust the class prior, as a log-sd. tau=0.5 puts the data/prior
# crossover at n~3, so a 6-donor panel already leads (~71%).
CLASS_PRIOR_TAU = 0.5

DEFAULT_OMEGA_CSV = (Path(__file__).resolve().parents[1]
                     / "parameters" / "omega_priors.csv")
