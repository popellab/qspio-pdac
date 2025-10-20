#!/usr/bin/env python3
"""
Prior Distribution Transformations for SBI

Functions for transforming prior distributions between different spaces
(e.g., LogNormal to Normal for log-transformed parameters).

Usage:
    from metadata.priors.transform_priors import transform_lognormal_prior_to_normal

    # Load LogNormal prior
    prior_lognormal = load_prior('priors.csv')

    # Transform to Normal for log-space inference
    prior_normal = transform_lognormal_prior_to_normal(prior_lognormal)
"""

import torch.distributions as dist
from sbi.utils import MultipleIndependent


def transform_lognormal_prior_to_normal(lognormal_prior):
    """
    Transform a MultipleIndependent of LogNormal distributions to Normal distributions.

    When parameters are log-transformed, LogNormal(μ, σ) in original space
    becomes Normal(μ, σ) in log space, where μ and σ are the parameters of
    the underlying normal distribution.

    Args:
        lognormal_prior: sbi.utils.MultipleIndependent with LogNormal distributions

    Returns:
        normal_prior: MultipleIndependent with Normal distributions in log space

    Example:
        >>> prior_lognormal = load_prior('priors.csv')  # LogNormal distributions
        >>> prior_normal = transform_lognormal_prior_to_normal(prior_lognormal)
        >>> # Now use prior_normal for inference with log-transformed parameters
    """
    # Extract the base distributions from MultipleIndependent
    if hasattr(lognormal_prior, 'dists'):
        # MultipleIndependent case
        base_dists = lognormal_prior.dists
    else:
        raise ValueError("Prior must be a MultipleIndependent distribution")

    # Transform each LogNormal to Normal
    normal_dists = []
    for d in base_dists:
        if isinstance(d, dist.LogNormal):
            # LogNormal has parameters: loc (μ) and scale (σ)
            # These are the mean and std of the underlying normal
            mu = d.loc
            sigma = d.scale

            # Create Normal distribution with same parameters
            normal_dists.append(dist.Normal(mu, sigma))
        else:
            raise ValueError(f"Expected LogNormal distribution, got {type(d)}")

    # Wrap in MultipleIndependent
    normal_prior = MultipleIndependent(normal_dists)

    return normal_prior
