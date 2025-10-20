#!/usr/bin/env python3
"""
Normality Assessment for Neural Posterior Estimation

Provides diagnostic tools to assess whether data (parameters/observables)
are approximately normally distributed after adapter transformations.

This is important for normalizing flows which work best with near-normal data.

Usage:
    from metadata.data.assess_normality import assess_normality, plot_normality_diagnostics

    # After adapter transformation
    transformed_data = adapter(training_data)
    assess_normality(transformed_data, param_names, observable_names)
"""

import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from scipy import stats
from typing import Dict, List, Optional, Tuple
from pathlib import Path


def assess_normality(
    data: Dict[str, np.ndarray],
    param_names: Optional[List[str]] = None,
    observable_names: Optional[List[str]] = None,
    variable_key: str = None,
    alpha: float = 0.05
) -> Dict[str, Dict]:
    """
    Assess normality of variables using statistical tests.

    Args:
        data: Dictionary with variable arrays
        param_names: List of parameter names to check
        observable_names: List of observable names to check
        variable_key: If provided, extract columns from this key (e.g., 'inference_variables')
        alpha: Significance level for tests (default: 0.05)

    Returns:
        Dictionary with normality statistics for each variable
    """
    results = {}

    # Determine which variables to check
    var_names = []
    if variable_key and variable_key in data:
        # Extract from combined array
        arr = data[variable_key]
        if arr.ndim == 1:
            arr = arr.reshape(-1, 1)
        n_vars = arr.shape[1]
        var_names = [f'var_{i}' for i in range(n_vars)]
        variables = {name: arr[:, i] for i, name in enumerate(var_names)}
    else:
        # Use individual columns
        variables = {}
        if param_names:
            for name in param_names:
                if name in data:
                    variables[name] = data[name].flatten()
        if observable_names:
            for name in observable_names:
                if name in data:
                    variables[name] = data[name].flatten()

    print("\n" + "="*80)
    print("📊 NORMALITY ASSESSMENT")
    print("="*80)

    for var_name, var_data in variables.items():
        # Remove NaNs
        var_data = var_data[~np.isnan(var_data)]

        if len(var_data) < 3:
            print(f"\n⚠️  {var_name}: Insufficient data (n={len(var_data)})")
            continue

        # Compute statistics
        mean = np.mean(var_data)
        std = np.std(var_data)
        skewness = stats.skew(var_data)
        kurtosis = stats.kurtosis(var_data)  # Excess kurtosis (0 for normal)

        # Shapiro-Wilk test (good for n < 5000)
        if len(var_data) <= 5000:
            sw_stat, sw_pval = stats.shapiro(var_data)
        else:
            sw_stat, sw_pval = None, None

        # Anderson-Darling test
        ad_result = stats.anderson(var_data, dist='norm')
        ad_stat = ad_result.statistic
        ad_critical = ad_result.critical_values[2]  # 5% significance level

        # Kolmogorov-Smirnov test
        ks_stat, ks_pval = stats.kstest(var_data, 'norm', args=(mean, std))

        # Store results
        results[var_name] = {
            'mean': mean,
            'std': std,
            'skewness': skewness,
            'kurtosis': kurtosis,
            'shapiro_stat': sw_stat,
            'shapiro_pval': sw_pval,
            'anderson_stat': ad_stat,
            'anderson_critical': ad_critical,
            'ks_stat': ks_stat,
            'ks_pval': ks_pval,
            'n_samples': len(var_data)
        }

        # Interpret results
        print(f"\n{var_name}:")
        print(f"  n={len(var_data)}, μ={mean:.3f}, σ={std:.3f}")
        print(f"  Skewness: {skewness:.3f} ({'near-symmetric' if abs(skewness) < 0.5 else 'skewed'})")
        print(f"  Kurtosis: {kurtosis:.3f} ({'light-tailed' if kurtosis < 0 else 'heavy-tailed' if kurtosis > 1 else 'normal'})")

        if sw_pval is not None:
            is_normal = sw_pval > alpha
            print(f"  Shapiro-Wilk: p={sw_pval:.4f} ({'✓ normal' if is_normal else '✗ non-normal'})")

        is_normal_ad = ad_stat < ad_critical
        print(f"  Anderson-Darling: stat={ad_stat:.3f} ({'✓ normal' if is_normal_ad else '✗ non-normal'})")

        is_normal_ks = ks_pval > alpha
        print(f"  Kolmogorov-Smirnov: p={ks_pval:.4f} ({'✓ normal' if is_normal_ks else '✗ non-normal'})")

    print("\n" + "="*80)

    # Summary
    print("\n📈 SUMMARY:")
    non_normal = []
    for var_name, res in results.items():
        # Variable is non-normal if any test rejects normality
        if res['shapiro_pval'] is not None and res['shapiro_pval'] < alpha:
            non_normal.append(var_name)
        elif res['anderson_stat'] > res['anderson_critical']:
            non_normal.append(var_name)

    if non_normal:
        print(f"  ⚠️  {len(non_normal)}/{len(results)} variables are significantly non-normal:")
        for name in non_normal[:10]:  # Show first 10
            print(f"     - {name}")
        if len(non_normal) > 10:
            print(f"     ... and {len(non_normal)-10} more")
    else:
        print(f"  ✓ All {len(results)} variables are approximately normal")

    print("\n" + "="*80 + "\n")

    return results


def plot_normality_diagnostics(
    data: Dict[str, np.ndarray],
    variable_names: List[str],
    variable_key: Optional[str] = None,
    max_plots: int = 12,
    figsize: Tuple[int, int] = (16, 12),
    save_path: Optional[Path] = None
):
    """
    Create visual diagnostics for normality assessment.

    For each variable, creates:
    - Histogram with fitted normal distribution
    - Q-Q plot (quantile-quantile plot vs normal)

    Args:
        data: Dictionary with variable arrays
        variable_names: List of variable names to plot
        variable_key: If provided, extract columns from this key
        max_plots: Maximum number of variables to plot (default: 12)
        figsize: Figure size in inches
        save_path: Path to save figure (if None, displays only)
    """
    # Extract variables
    if variable_key and variable_key in data:
        # Extract from combined array
        arr = data[variable_key]
        if arr.ndim == 1:
            arr = arr.reshape(-1, 1)
        variables = {variable_names[i]: arr[:, i] for i in range(min(len(variable_names), arr.shape[1]))}
    else:
        # Use individual columns
        variables = {}
        for name in variable_names:
            if name in data:
                variables[name] = data[name].flatten()

    # Limit number of plots
    plot_vars = list(variables.items())[:max_plots]
    n_vars = len(plot_vars)

    # Create subplots (2 columns: histogram + Q-Q plot)
    n_rows = n_vars
    fig, axes = plt.subplots(n_rows, 2, figsize=figsize)

    if n_rows == 1:
        axes = axes.reshape(1, -1)

    for idx, (var_name, var_data) in enumerate(plot_vars):
        # Remove NaNs
        var_data = var_data[~np.isnan(var_data)]

        # Histogram + fitted normal
        ax_hist = axes[idx, 0]
        ax_hist.hist(var_data, bins=50, density=True, alpha=0.7, edgecolor='black')

        # Fit normal distribution
        mu, sigma = np.mean(var_data), np.std(var_data)
        x = np.linspace(var_data.min(), var_data.max(), 100)
        ax_hist.plot(x, stats.norm.pdf(x, mu, sigma), 'r-', linewidth=2, label='Normal fit')

        ax_hist.set_xlabel('Value')
        ax_hist.set_ylabel('Density')
        ax_hist.set_title(f'{var_name}\nHistogram (μ={mu:.2f}, σ={sigma:.2f})')
        ax_hist.legend()
        ax_hist.grid(True, alpha=0.3)

        # Q-Q plot
        ax_qq = axes[idx, 1]
        stats.probplot(var_data, dist="norm", plot=ax_qq)
        ax_qq.set_title(f'{var_name}\nQ-Q Plot')
        ax_qq.grid(True, alpha=0.3)

    plt.tight_layout()

    if save_path:
        save_path = Path(save_path)
        save_path.parent.mkdir(parents=True, exist_ok=True)
        plt.savefig(save_path, dpi=300, bbox_inches='tight')
        print(f"Saved normality diagnostics to: {save_path}")

    plt.show()


def plot_pairwise_normality(
    data: Dict[str, np.ndarray],
    variable_names: List[str],
    variable_key: Optional[str] = None,
    max_vars: int = 6,
    figsize: Tuple[int, int] = (14, 14),
    save_path: Optional[Path] = None
):
    """
    Create pairwise scatter plots to assess joint normality.

    Useful for detecting nonlinear relationships that violate joint normality
    even if marginals are normal.

    Args:
        data: Dictionary with variable arrays
        variable_names: List of variable names to plot
        variable_key: If provided, extract columns from this key
        max_vars: Maximum number of variables to include (default: 6)
        figsize: Figure size in inches
        save_path: Path to save figure
    """
    # Extract variables
    if variable_key and variable_key in data:
        arr = data[variable_key]
        if arr.ndim == 1:
            arr = arr.reshape(-1, 1)
        variables = {variable_names[i]: arr[:, i] for i in range(min(len(variable_names), arr.shape[1]))}
    else:
        variables = {}
        for name in variable_names[:max_vars]:
            if name in data:
                variables[name] = data[name].flatten()

    # Limit to max_vars
    var_items = list(variables.items())[:max_vars]
    var_names_subset = [name for name, _ in var_items]

    # Build array
    var_arrays = []
    for name, arr in var_items:
        var_arrays.append(arr)

    combined = np.column_stack(var_arrays)

    # Remove NaNs
    mask = ~np.any(np.isnan(combined), axis=1)
    combined_clean = combined[mask]

    # Create pairplot using seaborn
    import pandas as pd
    df = pd.DataFrame(combined_clean, columns=var_names_subset)

    g = sns.pairplot(df, diag_kind='kde', plot_kws={'alpha': 0.3, 's': 10})
    g.fig.suptitle('Pairwise Relationships (assessing joint normality)', y=1.02, fontsize=14, fontweight='bold')

    if save_path:
        save_path = Path(save_path)
        save_path.parent.mkdir(parents=True, exist_ok=True)
        plt.savefig(save_path, dpi=300, bbox_inches='tight')
        print(f"Saved pairwise diagnostics to: {save_path}")

    plt.show()


if __name__ == '__main__':
    print("Normality assessment tools for Neural Posterior Estimation")
    print("\nUsage:")
    print("  from metadata.data.assess_normality import assess_normality, plot_normality_diagnostics")
    print("  assess_normality(transformed_data, param_names, observable_names)")