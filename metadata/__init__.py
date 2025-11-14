#!/usr/bin/env python3
"""
Metadata Utilities for QSPIO PDAC

This package provides utilities for simulation-based inference (SBI), data processing,
and QSP model integration. The package is organized into the following submodules:

- sbi: SBI-specific inference tools (diagnostics, posterior plots, transformations)
- simulation: QSP simulation core (simulator, pooling, species extraction)
- data: Data processing and analysis utilities
- priors: Prior generation and loading
- model: Model metadata and exports
- cache: Cache management utilities
- cli: Command-line utilities

For backward compatibility, commonly used functions are re-exported below.
New code should import directly from submodules for clarity:

    # Preferred (new code):
    from metadata.simulation.qsp_simulator import qsp_simulator
    from metadata.sbi.diagnostics import sbi_recovery

    # Backward compatible (existing code):
    from metadata.qsp_simulator import qsp_simulator
    from metadata.sbi_diagnostics import sbi_recovery
"""

# Backward compatibility re-exports
# SBI (now provided by qsp-sbi package)
from qsp_sbi.inference import (
    sbi_recovery,
    sbi_z_score_contraction,
    sbi_calibration_ecdf,
    plot_posterior_marginals,
    plot_posterior_pairs,
    generate_posterior_predictive_checks,
    generate_posterior_predictive_simulations,
    plot_ppc_histograms,
    plot_posterior_predictive_spaghetti,
    compute_quantiles,
    transform_to_normal
)

# Simulation (now provided by qsp-hpc-tools package)
from qsp_hpc.simulation import (
    qsp_simulator,
    get_observed_data,
    QSPSimulator,
    SimulationPoolManager
)

# Data processing (now provided by qsp-sbi package)
from qsp_sbi.data import plot_processed_data_normality
from metadata.data.test_stat_functions import get_test_stat_function

# Priors (now provided by qsp-sbi package)
from qsp_sbi.priors import (
    load_prior,
    get_param_names,
    transform_lognormal_prior_to_normal
)

__all__ = [
    # SBI diagnostics
    'sbi_recovery',
    'sbi_z_score_contraction',
    'sbi_calibration_ecdf',
    # SBI plotting
    'plot_posterior_marginals',
    'plot_posterior_pairs',
    'generate_posterior_predictive_checks',
    'generate_posterior_predictive_simulations',
    'plot_ppc_histograms',
    'plot_posterior_predictive_spaghetti',
    # Transformations
    'compute_quantiles',
    'transform_to_normal',
    # Simulation
    'qsp_simulator',
    'get_observed_data',
    'QSPSimulator',
    'SimulationPoolManager',
    # Data processing
    'plot_processed_data_normality',
    'get_test_stat_function',
    # Priors
    'load_prior',
    'get_param_names',
    'transform_lognormal_prior_to_normal',
]
