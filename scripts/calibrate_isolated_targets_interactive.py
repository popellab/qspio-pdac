# %%
# Imports and setup
import json
from pathlib import Path
from collections import Counter
from typing import Any

import numpy as np
import yaml
from scipy.integrate import solve_ivp
from scipy.optimize import minimize

import arviz as az
import pymc as pm

# Plotting
import matplotlib.pyplot as plt

plt.style.use("seaborn-v0_8-whitegrid")
az.style.use("arviz-darkgrid")

# %%
# Configuration - edit these paths as needed
TARGETS_DIR = Path("./metadata-storage/isolated_system_targets")
OUTPUT_DIR = Path("./figures/calibration")
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

# MCMC settings
N_SAMPLES = 2000
N_TUNE = 1000
N_CHAINS = 4
RANDOM_SEED = 42

# Which targets to load (None = all, or string/list of glob patterns)
TARGET_PATTERNS = ["psc_*.yaml"]  # e.g., ["psc_death_*.yaml"] to filter

# %%
# Helper functions


def load_target(yaml_path: Path) -> dict[str, Any] | None:
    """Load and parse an IsolatedSystemTarget YAML file."""
    with open(yaml_path) as f:
        data = yaml.safe_load(f)

    # Check for error marker
    if "error" in data and len(data) <= 2:
        print(f"  Skipping {yaml_path.name}: contains error marker")
        return None

    return data


def extract_target_data(data: dict[str, Any], target_name: str) -> dict[str, Any] | None:
    """Extract calibration data from target (either submodel or direct mode).

    Supports two modes:
    - submodel mode: ODE-based calibration with submodel.code
    - direct mode: empirical data directly constrains parameter values
    """
    # Get parameters from root level (new schema)
    parameters = data.get("parameters", [])

    submodel = data.get("submodel", {}) or {}
    submodel_code = submodel.get("code", "")

    # Determine mode based on whether submodel has code
    if submodel_code and submodel_code.strip():
        mode = "submodel"
    elif parameters:
        mode = "direct"
    else:
        print(f"  {target_name}: No parameters defined - skipping")
        return None

    estimates = data.get("empirical_data", {})

    # Get median and CI95
    median = estimates.get("median", [])
    ci95 = estimates.get("ci95", [])
    units = estimates.get("units", "dimensionless")

    if not median:
        print(f"  {target_name}: No median data - skipping")
        return None

    # Extract inputs for initial conditions
    inputs = {}
    for inp in estimates.get("inputs", []):
        inputs[inp["name"]] = inp["value"]

    # Extract assumptions
    for assumption in estimates.get("assumptions", []):
        inputs[assumption["name"]] = assumption["value"]

    if mode == "submodel":
        # Extract state variable initial values
        state_vars = submodel.get("state_variables", [])
        for sv in state_vars:
            if "initial_value" in sv:
                inputs[f"_init_{sv['name']}"] = sv["initial_value"]

        return {
            "name": target_name,
            "mode": "submodel",
            "submodel_code": submodel_code,
            "parameters": parameters,
            "state_variables": state_vars,
            "t_span": submodel.get("t_span", [0, 1]),
            "t_unit": submodel.get("t_unit", "day"),
            "observable": submodel.get("observable", {}),
            "median": np.array(median),
            "ci95": np.array(ci95) if ci95 else None,
            "units": units,
            "inputs": inputs,
            "pattern": submodel.get("pattern", ""),
            "rationale": submodel.get("rationale", ""),
        }
    else:
        # Direct mode: empirical data directly constrains parameter
        return {
            "name": target_name,
            "mode": "direct",
            "parameters": parameters,
            "median": np.array(median),
            "ci95": np.array(ci95) if ci95 else None,
            "units": units,
            "inputs": inputs,
        }


def compile_submodel(code: str, target_name: str):
    """Compile submodel code and return the function."""
    namespace = {"np": np, "numpy": np}
    try:
        exec(code, namespace)
    except Exception as e:
        print(f"  {target_name}: Failed to compile submodel: {e}")
        return None

    if "submodel" not in namespace:
        print(f"  {target_name}: No 'submodel' function found in code")
        return None

    return namespace["submodel"]


def compile_observable(code: str, target_name: str):
    """Compile observable code and return the function."""
    if not code or not code.strip():
        return None

    namespace = {"np": np, "numpy": np}
    try:
        exec(code, namespace)
    except Exception as e:
        print(f"  {target_name}: Failed to compile observable: {e}")
        return None

    if "compute_observable" not in namespace:
        print(f"  {target_name}: No 'compute_observable' function found")
        return None

    return namespace["compute_observable"]


# %%
# Simulation functions


class MockUreg:
    """Mock unit registry that returns dimensionless values."""

    def __call__(self, unit_str):
        return 1.0

    def __getattr__(self, name):
        return 1.0


def simulate_or_evaluate_target(
    target: dict, params: dict[str, float], return_trajectory: bool = False
) -> float | tuple[np.ndarray, np.ndarray, float]:
    """Simulate a target's submodel or evaluate direct mode, return the observable value.

    For submodel mode: simulates ODE and returns observable.
    For direct mode: returns the parameter value directly.

    If return_trajectory=True, returns (t, y, observable) instead of just observable.
    For direct mode with return_trajectory=True, returns empty arrays for t and y.
    """
    if target["mode"] == "direct":
        # Direct mode: the parameter value IS the observable
        param_name = target["parameters"][0]
        value = params.get(param_name, np.nan)
        if return_trajectory:
            return np.array([]), np.array([[]]), value
        return value

    # Submodel mode: simulate ODE
    submodel_func = target["_submodel_func"]
    observable_func = target.get("_observable_func")

    # Get initial conditions from state variables
    y0 = []
    for sv in target["state_variables"]:
        init_key = f"_init_{sv['name']}"
        if init_key in target["inputs"]:
            y0.append(target["inputs"][init_key])
        elif "initial_value" in sv:
            y0.append(sv["initial_value"])
        else:
            y0.append(1.0)  # default

    t_span = target["t_span"]
    t_eval = np.linspace(t_span[0], t_span[1], 100)

    # Solve ODE
    try:
        sol = solve_ivp(
            lambda t, y: submodel_func(t, y, params, target["inputs"]),
            t_span,
            y0,
            t_eval=t_eval,
            method="RK45",
        )
    except Exception as e:
        if return_trajectory:
            return np.array([]), np.array([[]]), np.nan
        return np.nan

    if not sol.success:
        if return_trajectory:
            return np.array([]), np.array([[]]), np.nan
        return np.nan

    # Compute observable
    if observable_func is not None:
        obs_constants = {}
        for const in target["observable"].get("constants", []):
            obs_constants[const["name"]] = const["value"]

        try:
            result = observable_func(sol.t[-1], sol.y[:, -1], obs_constants, MockUreg())
            obs_value = float(result)
        except Exception:
            obs_value = sol.y[0, -1]
    else:
        # Default: return first state variable at final time
        obs_value = sol.y[0, -1]

    if return_trajectory:
        return sol.t, sol.y, obs_value
    return obs_value


# Alias for backward compatibility
simulate_target = simulate_or_evaluate_target


# %%
# Load all targets
print("=" * 60)
print("LOADING ISOLATED SYSTEM TARGETS")
print("=" * 60)

yaml_files = sorted(TARGETS_DIR.glob("*.yaml"))
if TARGET_PATTERNS:
    yaml_files = [f for f in yaml_files if any(f.match(p) for p in TARGET_PATTERNS)]

print(f"\nFound {len(yaml_files)} YAML files in {TARGETS_DIR}")

targets = []
for yaml_path in yaml_files:
    print(f"\nLoading {yaml_path.name}...")
    data = load_target(yaml_path)
    if data is None:
        continue

    target = extract_target_data(data, yaml_path.stem)
    if target is None:
        continue

    if target["mode"] == "submodel":
        # Compile submodel
        submodel_func = compile_submodel(target["submodel_code"], target["name"])
        if submodel_func is None:
            continue
        target["_submodel_func"] = submodel_func

        # Compile observable if present
        obs_code = target["observable"].get("code", "")
        if obs_code:
            obs_func = compile_observable(obs_code, target["name"])
            target["_observable_func"] = obs_func

        targets.append(target)
        print(f"  ✓ Loaded (submodel): {target['name']}")
        print(f"    Parameters: {target['parameters']}")
        print(f"    Pattern: {target['pattern']}")
        print(f"    t_span: {target['t_span']} {target['t_unit']}")
        print(f"    Median: {target['median']} {target['units']}")
    else:
        # Direct mode - no compilation needed
        targets.append(target)
        print(f"  ✓ Loaded (direct): {target['name']}")
        print(f"    Parameters: {target['parameters']}")
        print(f"    Median: {target['median']} {target['units']}")

print(f"\n{'=' * 60}")
print(f"SUMMARY: {len(targets)} targets loaded successfully")
print("=" * 60)

# %%
# Analyze parameter structure
param_counts = Counter()
for target in targets:
    param_counts.update(target["parameters"])

all_params = sorted(param_counts.keys())

print("\nParameters across targets:")
for param, count in param_counts.most_common():
    shared = "🔗 SHARED" if count > 1 else "  single"
    target_names = [t["name"] for t in targets if param in t["parameters"]]
    print(f"  {param}: {count} target(s) {shared}")
    for tn in target_names:
        print(f"      - {tn}")

# %%
# Plot submodel trajectories with test parameters


def plot_submodel_trajectories(targets, test_param_values=None, title_suffix=""):
    """Plot trajectories for submodel targets and parameter comparisons for direct targets.

    Args:
        targets: List of target dicts (can be submodel or direct mode)
        test_param_values: Dict of param_name -> value. If None, uses 0.1 for all.
        title_suffix: String to append to plot title
    """
    # Filter to submodel targets only for trajectory plots
    submodel_targets = [t for t in targets if t["mode"] == "submodel"]
    direct_targets = [t for t in targets if t["mode"] == "direct"]

    n_submodel = len(submodel_targets)
    n_direct = len(direct_targets)
    n_total = n_submodel + n_direct

    if n_total == 0:
        print("No targets to plot")
        return None

    n_cols = min(3, n_total)
    n_rows = (n_total + n_cols - 1) // n_cols

    fig, axes = plt.subplots(n_rows, n_cols, figsize=(5 * n_cols, 4 * n_rows))
    if n_total == 1:
        axes = np.array([axes])
    axes = axes.flatten()

    ax_idx = 0

    # Plot submodel targets (trajectories)
    for target in submodel_targets:
        ax = axes[ax_idx]
        ax_idx += 1

        # Build parameter dict
        if test_param_values is None:
            params = {p: 0.1 for p in target["parameters"]}
        else:
            params = {p: test_param_values.get(p, 0.1) for p in target["parameters"]}

        # Simulate
        t, y, obs = simulate_target(target, params, return_trajectory=True)

        if len(t) == 0:
            ax.text(0.5, 0.5, "Simulation failed", ha="center", va="center", transform=ax.transAxes)
            ax.set_title(target["name"].replace("_", "\n"), fontsize=9)
            continue

        # Plot trajectory
        for i in range(y.shape[0]):
            sv_name = target["state_variables"][i]["name"] if i < len(target["state_variables"]) else f"y[{i}]"
            ax.plot(t, y[i], lw=2, label=sv_name)

        # Mark observed data point
        obs_median = target["median"][0]
        t_final = target["t_span"][1]
        if target["ci95"] is not None and len(target["ci95"]) > 0:
            ci = target["ci95"][0]
            sigma = (ci[1] - ci[0]) / (2 * 1.96)
            ax.errorbar(t_final, obs_median, yerr=1.96 * sigma, fmt="ro", markersize=8, capsize=4, label="Observed")
        else:
            ax.plot(t_final, obs_median, "ro", markersize=8, label="Observed")

        # Annotations
        ax.set_xlabel(f"Time ({target['t_unit']})")
        ax.set_ylabel(f"{target['units']}")
        ax.set_title(f"{target['name'].replace('_', ' ')}\n{target['pattern']}", fontsize=9)
        ax.legend(fontsize=7, loc="best")

        # Show initial conditions
        init_str = ", ".join(
            [f"{sv['name']}₀={sv.get('initial_value', '?')}" for sv in target["state_variables"][:2]]
        )
        ax.text(
            0.02, 0.98, f"IC: {init_str}", transform=ax.transAxes, fontsize=7, verticalalignment="top", alpha=0.7
        )

        # Show parameter values used
        param_str = ", ".join([f"{p}={params[p]:.3g}" for p in target["parameters"][:2]])
        ax.text(
            0.02,
            0.02,
            f"Params: {param_str}",
            transform=ax.transAxes,
            fontsize=7,
            verticalalignment="bottom",
            alpha=0.7,
        )

    # Plot direct targets (parameter vs observed comparison)
    for target in direct_targets:
        ax = axes[ax_idx]
        ax_idx += 1

        param_name = target["parameters"][0]
        obs_median = target["median"][0]

        # Get test parameter value
        if test_param_values is None:
            param_val = 0.1
        else:
            param_val = test_param_values.get(param_name, obs_median)

        # Simple bar comparison
        x_pos = [0, 1]
        heights = [obs_median, param_val]
        labels = ["Observed", "Parameter"]
        colors = ["red", "blue"]

        bars = ax.bar(x_pos, heights, color=colors, alpha=0.7)

        # Add error bar for observed
        if target["ci95"] is not None and len(target["ci95"]) > 0:
            ci = target["ci95"][0]
            ax.errorbar(0, obs_median, yerr=[[obs_median - ci[0]], [ci[1] - obs_median]],
                       fmt="none", color="black", capsize=5)

        ax.set_xticks(x_pos)
        ax.set_xticklabels(labels)
        ax.set_ylabel(f"{target['units']}")
        ax.set_title(f"{target['name'].replace('_', ' ')}\n(direct mode: {param_name})", fontsize=9)

    # Hide unused axes
    for ax in axes[ax_idx:]:
        ax.set_visible(False)

    plt.suptitle(f"Calibration Targets {title_suffix}", fontsize=12, y=1.02)
    plt.tight_layout()
    return fig

# %%
# Estimate sigma from CI95
print("\nTarget data with uncertainty estimates:")
for target in targets:
    if target["ci95"] is not None and len(target["ci95"]) > 0:
        ci = target["ci95"][0]
        target["sigma"] = (ci[1] - ci[0]) / (2 * 1.96)
    else:
        # Fallback: 10% CV
        target["sigma"] = 0.1 * abs(target["median"][0])

    print(
        f"  {target['name']}: median={target['median'][0]:.4g}, "
        f"sigma={target['sigma']:.4g}, units={target['units']}"
    )

# %%
# Define negative log-likelihood


def negative_log_likelihood(
    param_values: np.ndarray, param_names: list[str], targets: list[dict]
) -> float:
    """Compute negative log-likelihood across all targets."""
    params = dict(zip(param_names, param_values))

    nll = 0.0
    for target in targets:
        # Get params for this target
        target_params = {p: params[p] for p in target["parameters"] if p in params}
        predicted = simulate_target(target, target_params)

        if np.isnan(predicted):
            return 1e10

        observed = target["median"][0]
        sigma = target["sigma"]

        # Gaussian log-likelihood
        nll += 0.5 * ((predicted - observed) / sigma) ** 2

    return nll


# %%
# Find MAP estimate
print("\n" + "=" * 60)
print("MAP ESTIMATION")
print("=" * 60)

x0 = np.ones(len(all_params)) * 0.5
bounds = [(1e-6, 10.0) for _ in all_params]

print(f"\nOptimizing {len(all_params)} parameters...")
result = minimize(
    negative_log_likelihood,
    x0,
    args=(all_params, targets),
    method="L-BFGS-B",
    bounds=bounds,
)

map_estimate = dict(zip(all_params, result.x))

print(f"\nOptimization {'converged' if result.success else 'FAILED'}")
print(f"Final NLL: {result.fun:.4f}")
print("\nMAP estimates:")
for name, val in map_estimate.items():
    print(f"  {name}: {val:.6f}")

# %%
# Quick comparison: test parameters vs MAP parameters
print("\n" + "=" * 60)
print("SUBMODEL TRAJECTORIES (MAP parameters)")
print("=" * 60)

fig = plot_submodel_trajectories(targets, test_param_values=map_estimate, title_suffix="(MAP estimates)")
plt.savefig(OUTPUT_DIR / "submodel_trajectories_map.png", dpi=150, bbox_inches="tight")
plt.show()

print(f"\nSaved: {OUTPUT_DIR / 'submodel_trajectories_map.png'}")

# %%
# PyMC Bayesian inference
print("\n" + "=" * 60)
print("BAYESIAN INFERENCE (PyMC)")
print("=" * 60)

# Build PyMC model
with pm.Model() as model:
    # Lognormal priors centered on MAP estimates
    param_rvs = {}
    for param in all_params:
        map_val = map_estimate[param]
        # Lognormal prior: median = MAP, sigma = 1.0 (wide)
        param_rvs[param] = pm.Lognormal(param, mu=np.log(map_val), sigma=1.0)

    # Likelihood for each target
    for target in targets:
        observed = target["median"][0]
        sigma = target["sigma"]

        if target["mode"] == "direct":
            # Direct mode: parameter value IS the observable
            # Simple Gaussian likelihood: param ~ Normal(observed, sigma)
            param_name = target["parameters"][0]
            predicted = param_rvs[param_name]
        else:
            # Submodel mode: use linear approximation around MAP for gradient-based sampling
            predicted_map = simulate_target(target, {p: map_estimate[p] for p in target["parameters"]})

            # Sum the relevant parameters with MAP-based scaling
            param_sum = sum(
                (param_rvs[p] - map_estimate[p]) / map_estimate[p] * predicted_map
                for p in target["parameters"]
                if p in param_rvs
            )
            predicted = predicted_map + param_sum

        pm.Normal(
            f"obs_{target['name']}",
            mu=predicted,
            sigma=sigma,
            observed=observed,
        )

# Sample
print(f"\nSampling {N_SAMPLES} draws x {N_CHAINS} chains with {N_TUNE} tuning steps...")
with model:
    trace = pm.sample(
        draws=N_SAMPLES,
        tune=N_TUNE,
        chains=N_CHAINS,
        random_seed=RANDOM_SEED,
        return_inferencedata=True,
    )

# %%
# MCMC Diagnostics
print("\n" + "=" * 60)
print("MCMC DIAGNOSTICS")
print("=" * 60)

# Summary statistics
summary = az.summary(trace, var_names=all_params)
print("\nPosterior Summary:")
print(summary)

# Trace plots
az.plot_trace(trace, var_names=all_params)
plt.tight_layout()
plt.savefig(OUTPUT_DIR / "mcmc_trace.png", dpi=150, bbox_inches="tight")
plt.show()
print(f"\nSaved: {OUTPUT_DIR / 'mcmc_trace.png'}")

# R-hat and ESS
print("\nConvergence diagnostics:")
for param in all_params:
    rhat = float(summary.loc[param, "r_hat"])
    ess_bulk = float(summary.loc[param, "ess_bulk"])
    ess_tail = float(summary.loc[param, "ess_tail"])
    status = "✓" if rhat < 1.01 else "⚠"
    print(f"  {param}: R-hat={rhat:.3f} {status}, ESS_bulk={ess_bulk:.0f}, ESS_tail={ess_tail:.0f}")

# %%
# Posterior distributions
az.plot_posterior(trace, var_names=all_params)
plt.tight_layout()
plt.savefig(OUTPUT_DIR / "mcmc_posterior.png", dpi=150, bbox_inches="tight")
plt.show()
print(f"\nSaved: {OUTPUT_DIR / 'mcmc_posterior.png'}")

# %%
# Pairwise correlations
if len(all_params) > 1:
    print("\n" + "=" * 60)
    print("POSTERIOR CORRELATIONS")
    print("=" * 60)

    az.plot_pair(trace, var_names=all_params, kind="kde", marginals=True)
    plt.tight_layout()
    plt.savefig(OUTPUT_DIR / "mcmc_pairs.png", dpi=150, bbox_inches="tight")
    plt.show()
    print(f"\nSaved: {OUTPUT_DIR / 'mcmc_pairs.png'}")

# %%
# Posterior predictive distribution
print("\n" + "=" * 60)
print("POSTERIOR PREDICTIVE DISTRIBUTION")
print("=" * 60)

# Extract posterior samples
posterior_samples = {param: trace.posterior[param].values.flatten() for param in all_params}
n_posterior_samples = min(200, len(posterior_samples[all_params[0]]))
sample_indices = np.random.choice(len(posterior_samples[all_params[0]]), n_posterior_samples, replace=False)

# Separate submodel and direct targets for different plot layouts
submodel_targets = [t for t in targets if t["mode"] == "submodel"]
direct_targets = [t for t in targets if t["mode"] == "direct"]

# Plot submodel targets (trajectory envelopes)
if submodel_targets:
    fig, axes = plt.subplots(1, len(submodel_targets), figsize=(5 * len(submodel_targets), 4))
    if len(submodel_targets) == 1:
        axes = [axes]

    for ax, target in zip(axes, submodel_targets):
        print(f"\nSimulating posterior predictive for {target['name']}...")

        predictions = []
        trajectories = []

        for idx in sample_indices:
            param_sample = {p: posterior_samples[p][idx] for p in all_params}
            target_params = {p: param_sample[p] for p in target["parameters"] if p in param_sample}

            t, y, obs = simulate_target(target, target_params, return_trajectory=True)
            if len(t) > 0:
                predictions.append(obs)
                trajectories.append((t, y))

        predictions = np.array(predictions)

        # Plot trajectory envelope
        if trajectories:
            t_common = trajectories[0][0]
            y_all = np.array([traj[1][0] for traj in trajectories])

            y_median = np.median(y_all, axis=0)
            y_lo = np.percentile(y_all, 2.5, axis=0)
            y_hi = np.percentile(y_all, 97.5, axis=0)

            ax.fill_between(t_common, y_lo, y_hi, alpha=0.3, color="blue", label="95% posterior predictive")
            ax.plot(t_common, y_median, "b-", lw=2, label="Median prediction")

        # Plot observed
        obs_median = target["median"][0]
        obs_sigma = target["sigma"]
        t_final = target["t_span"][1]

        ax.errorbar(
            t_final,
            obs_median,
            yerr=1.96 * obs_sigma,
            fmt="ro",
            markersize=10,
            capsize=5,
            label="Observed (95% CI)",
        )

        ax.set_xlabel(f"Time ({target['t_unit']})")
        ax.set_ylabel(f"State ({target['units']})")
        ax.set_title(target["name"].replace("_", " "), fontsize=10)
        ax.legend(fontsize=8)

        # Print summary
        if len(predictions) > 0:
            pred_median = np.median(predictions)
            pred_lo, pred_hi = np.percentile(predictions, [2.5, 97.5])
            print(f"  Observed: {obs_median:.4g} ± {1.96 * obs_sigma:.4g}")
            print(f"  Predicted: {pred_median:.4g} [{pred_lo:.4g}, {pred_hi:.4g}]")

    plt.tight_layout()
    plt.savefig(OUTPUT_DIR / "posterior_predictive_submodel.png", dpi=150, bbox_inches="tight")
    plt.show()
    print(f"\nSaved: {OUTPUT_DIR / 'posterior_predictive_submodel.png'}")

# Plot direct targets (posterior vs observed comparison)
if direct_targets:
    fig, axes = plt.subplots(1, len(direct_targets), figsize=(5 * len(direct_targets), 4))
    if len(direct_targets) == 1:
        axes = [axes]

    for ax, target in zip(axes, direct_targets):
        print(f"\nPosterior predictive for direct target {target['name']}...")

        param_name = target["parameters"][0]
        param_samples = posterior_samples[param_name]

        obs_median = target["median"][0]
        obs_sigma = target["sigma"]

        # Plot posterior histogram
        ax.hist(param_samples, bins=50, density=True, alpha=0.6, color="blue", label="Posterior")

        # Plot observed value and CI
        ax.axvline(obs_median, color="red", lw=2, label=f"Observed: {obs_median:.4g}")
        ax.axvspan(obs_median - 1.96 * obs_sigma, obs_median + 1.96 * obs_sigma,
                   alpha=0.2, color="red", label="Observed 95% CI")

        ax.set_xlabel(f"{param_name} ({target['units']})")
        ax.set_ylabel("Density")
        ax.set_title(f"{target['name'].replace('_', ' ')}\n(direct mode)", fontsize=10)
        ax.legend(fontsize=8)

        # Print summary
        pred_median = np.median(param_samples)
        pred_lo, pred_hi = np.percentile(param_samples, [2.5, 97.5])
        print(f"  Observed: {obs_median:.4g} ± {1.96 * obs_sigma:.4g}")
        print(f"  Posterior: {pred_median:.4g} [{pred_lo:.4g}, {pred_hi:.4g}]")

    plt.tight_layout()
    plt.savefig(OUTPUT_DIR / "posterior_predictive_direct.png", dpi=150, bbox_inches="tight")
    plt.show()
    print(f"\nSaved: {OUTPUT_DIR / 'posterior_predictive_direct.png'}")

# Store posterior summary for export
posterior_summary = {}
for param in all_params:
    samples = posterior_samples[param]
    posterior_summary[param] = {
        "mean": float(np.mean(samples)),
        "std": float(np.std(samples)),
        "median": float(np.median(samples)),
        "ci95": [float(np.percentile(samples, 2.5)), float(np.percentile(samples, 97.5))],
    }

# %%
# Export results
results = {
    "parameters": all_params,
    "map_estimate": {k: float(v) for k, v in map_estimate.items()},
    "posterior_summary": posterior_summary,
    "targets": [
        {
            "name": t["name"],
            "mode": t["mode"],
            "parameters": t["parameters"],
            "median": float(t["median"][0]),
            "sigma": float(t["sigma"]),
        }
        for t in targets
    ],
    "optimization": {
        "converged": bool(result.success),
        "final_nll": float(result.fun),
    },
    "mcmc_settings": {
        "n_samples": N_SAMPLES,
        "n_tune": N_TUNE,
        "n_chains": N_CHAINS,
        "random_seed": RANDOM_SEED,
    },
}

with open(OUTPUT_DIR / "calibration_results.json", "w") as f:
    json.dump(results, f, indent=2)

print("\nResults saved to:")
print(f"  {OUTPUT_DIR / 'calibration_results.json'}")

# %%
print("\n" + "=" * 60)
print("CALIBRATION COMPLETE")
print("=" * 60)
