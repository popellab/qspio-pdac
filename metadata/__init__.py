#!/usr/bin/env python3
"""
Metadata Utilities for QSPIO PDAC

This package provides PDAC-specific utilities and re-exports from qsp-hpc-tools
and qsp-sbi packages:

PDAC-specific modules:
- cache: Hash utilities for model definitions
- cli: Command-line utilities (logs_show, storage_query)
- model: Model context and extraction templates
- matlab: MATLAB utilities for model export and parameter loading

Re-exported from packages:
- qsp-hpc-tools: Simulation infrastructure (QSPSimulator, SimulationPoolManager)
- qsp-sbi: SBI inference tools (diagnostics, plotting, transforms, priors)

For new code, import directly from the packages:
    from qsp_hpc.simulation import qsp_simulator
    from qsp_sbi.inference import sbi_recovery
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
    # Priors
    'load_prior',
    'get_param_names',
    'transform_lognormal_prior_to_normal',
]
