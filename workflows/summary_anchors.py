"""pdac wrapper over the qsp-inference quantile-anchor summary contract.

The generic logic (``anchors_from_sources`` / ``cohort_quantiles`` /
``ObservedAnchors``) lives in :mod:`qsp_inference.targets` — the maple
target-data contract. This module is the thin pdac-bound adapter: it fetches the
across-patient population ``samples`` for a set of observable-space
``test_statistic_id``s from pdac calibration-target dirs, then hands them to the
generic core.

``observed_distribution`` is not surfaced by the observable-space loader today,
so the live branches are ``samples`` and the ci95 fallback; the seam is in place
for when observable targets carry it.
"""
from __future__ import annotations

from typing import Sequence

import numpy as np

# Re-export the contract types so callers can import from one place.
from qsp_inference.targets import (  # noqa: F401
    ObservedAnchors,
    anchors_from_sources,
    cohort_quantiles,
)


def observed_anchors(
    obs_names: Sequence[str],
    cal_dirs,
    medians: np.ndarray,
    ci95_lo: np.ndarray,
    ci95_hi: np.ndarray,
    *,
    n=None,
    quantiles: Sequence[float] = (0.25, 0.5, 0.75),
    seed: int = 0,
) -> tuple[list, int]:
    """Observed quantile anchors per observable, reading pdac maple targets.

    Fetches the across-patient population ``samples`` via
    :func:`workflows.observation_bootstrap.build_bootstrap_samples` and assembles
    the anchors through :func:`qsp_inference.targets.anchors_from_sources`.

    ``n`` is the real biological sample size per observable (the count the summary
    being compared against was computed at): it makes the observed anchor an
    ``n``-subsample of the reconstructed population (matching the training /
    VPC-null finite-sample law) and clips the grid to what ``n`` can resolve. The
    caller passes the ``n`` that matches its summary — the training cohort size
    (``N_COHORT`` fused / per-target-n emulated) or the VPC null size.

    Returns ``(anchors, n_from_samples)`` — a list of ``ObservedAnchors`` aligned
    to ``obs_names``, and the count sourced from population samples.
    """
    from workflows.observation_bootstrap import build_bootstrap_samples

    samples = build_bootstrap_samples(obs_names, cal_dirs, verbose=False)
    return anchors_from_sources(
        obs_names,
        samples,
        np.asarray(medians, dtype=np.float64),
        np.asarray(ci95_lo, dtype=np.float64),
        np.asarray(ci95_hi, dtype=np.float64),
        n=n,
        quantiles=quantiles,
        seed=seed,
    )
