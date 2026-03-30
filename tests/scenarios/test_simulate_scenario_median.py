"""Tests for median simulation scripts.

These tests verify that the scenario simulation scripts can run successfully
with median parameters from the priors file.

Tests cover:
- run_median_simulation.m - Core simulation function
- plot_mechanism_cascade.m - Mechanism cascade visualization

Usage:
    # Run slow tests (includes MATLAB simulations):
    pytest -m slow

    # Run quick tests only (file existence checks):
    pytest -m "not slow"
"""

import pytest
import subprocess
from pathlib import Path


REPO_ROOT = Path(__file__).parent.parent.parent
SCENARIO_YAML = REPO_ROOT / "scenarios" / "gvax_nivo_neoadjuvant_zheng2022.yaml"
PRIORS_CSV = REPO_ROOT / "parameters" / "pdac_priors.csv"


class TestSimulateScenarioMedianPrereqs:
    """Quick tests for prerequisite files (no MATLAB required)."""

    def test_scenario_yaml_exists(self):
        """Verify the scenario YAML file exists."""
        assert SCENARIO_YAML.exists(), f"Scenario file not found: {SCENARIO_YAML}"

    def test_priors_csv_exists(self):
        """Verify the priors CSV file exists."""
        assert PRIORS_CSV.exists(), f"Priors file not found: {PRIORS_CSV}"

    def test_run_median_simulation_exists(self):
        """Verify the core simulation function exists."""
        script_path = REPO_ROOT / "scripts" / "run_median_simulation.m"
        assert script_path.exists(), f"Script not found: {script_path}"

    def test_plot_mechanism_cascade_exists(self):
        """Verify the mechanism cascade plotter exists."""
        script_path = REPO_ROOT / "scripts" / "plot_mechanism_cascade.m"
        assert script_path.exists(), f"Script not found: {script_path}"


@pytest.mark.slow
class TestRunMedianSimulation:
    """Test the core run_median_simulation function.

    These tests verify the standalone simulation function works correctly
    for both baseline (no treatment) and scenario configurations.
    """

    def test_run_median_simulation_baseline(self):
        """Test run_median_simulation with 'baseline' (no treatment).

        This tests that the core function can:
        - Run without a scenario YAML
        - Apply median parameters from priors
        - Complete simulation successfully
        """
        matlab_cmd = (
            f"cd('{REPO_ROOT}'); "
            f"addpath('core'); "
            f"addpath('scripts'); "
            f"startup; "
            f"fprintf('Running baseline simulation test...\\n'); "
            f"try, "
            f"[simData, model, scenario] = run_median_simulation('baseline'); "
            f"assert(~isempty(simData), 'simData should not be empty'); "
            f"assert(~isempty(model), 'model should not be empty'); "
            f"assert(strcmp(scenario.scenario_id, 'baseline'), 'scenario_id should be baseline'); "
            f"C1 = select(simData, {{'Name', 'C1'}}); "
            f"assert(~isempty(C1), 'C1 should be in simulation output'); "
            f"fprintf('Baseline final cancer cells: %.2e\\n', C1.Data(end)); "
            f"fprintf('Test PASSED\\n'); "
            f"catch ME, "
            f"fprintf('Test FAILED: %s\\n', ME.message); "
            f"disp(getReport(ME)); "
            f"exit(1); "
            f"end"
        )

        result = subprocess.run(
            ["matlab", "-batch", matlab_cmd],
            capture_output=True,
            text=True,
            timeout=600,
            cwd=REPO_ROOT,
        )

        if result.stdout:
            print("\n--- MATLAB stdout ---")
            print(result.stdout)
        if result.stderr:
            print("\n--- MATLAB stderr ---")
            print(result.stderr)

        assert result.returncode == 0, (
            f"MATLAB script failed with return code {result.returncode}\n"
            f"stdout: {result.stdout}\n"
            f"stderr: {result.stderr}"
        )

    def test_run_median_simulation_scenario(self):
        """Test run_median_simulation with a scenario YAML.

        This tests that the core function can:
        - Load and parse scenario YAML
        - Configure dosing schedules
        - Run simulation with treatment
        """
        matlab_cmd = (
            f"cd('{REPO_ROOT}'); "
            f"addpath('core'); "
            f"addpath('scripts'); "
            f"startup; "
            f"fprintf('Running scenario simulation test...\\n'); "
            f"try, "
            f"[simData, model, scenario] = run_median_simulation('{SCENARIO_YAML}'); "
            f"assert(~isempty(simData), 'simData should not be empty'); "
            f"assert(isfield(scenario, 'drugs'), 'scenario should have drugs field'); "
            f"fprintf('Scenario ID: %s\\n', scenario.scenario_id); "
            f"fprintf('Drugs: %s\\n', strjoin(scenario.drugs, ', ')); "
            f"C1 = select(simData, {{'Name', 'C1'}}); "
            f"fprintf('Treatment final cancer cells: %.2e\\n', C1.Data(end)); "
            f"fprintf('Test PASSED\\n'); "
            f"catch ME, "
            f"fprintf('Test FAILED: %s\\n', ME.message); "
            f"disp(getReport(ME)); "
            f"exit(1); "
            f"end"
        )

        result = subprocess.run(
            ["matlab", "-batch", matlab_cmd],
            capture_output=True,
            text=True,
            timeout=600,
            cwd=REPO_ROOT,
        )

        if result.stdout:
            print("\n--- MATLAB stdout ---")
            print(result.stdout)
        if result.stderr:
            print("\n--- MATLAB stderr ---")
            print(result.stderr)

        assert result.returncode == 0, (
            f"MATLAB script failed with return code {result.returncode}\n"
            f"stdout: {result.stdout}\n"
            f"stderr: {result.stderr}"
        )


@pytest.mark.slow
class TestPlotMechanismCascade:
    """Test the plot_mechanism_cascade function.

    These tests verify that the mechanism cascade visualization correctly
    shows the biological pathway from treatment input to tumor outcome.
    """

    def test_plot_mechanism_cascade_runs(self):
        """Test that plot_mechanism_cascade generates figures.

        This tests that the cascade plotter can:
        - Accept baseline and treatment simulation results
        - Generate mechanism cascade figures
        - Show AUC ratios and fold changes
        """
        matlab_cmd = (
            f"cd('{REPO_ROOT}'); "
            f"addpath('core'); "
            f"addpath('scripts'); "
            f"startup; "
            f"fprintf('Running cascade plot test...\\n'); "
            f"try, "
            f"[simTx, ~, scenario] = run_median_simulation('{SCENARIO_YAML}'); "
            f"[simBase, ~, ~] = run_median_simulation('baseline', 'sim_time', simTx.time); "
            f"figs = plot_mechanism_cascade(simBase, simTx, scenario.scenario_id); "
            f"assert(~isempty(figs), 'figs should not be empty'); "
            f"fprintf('Generated %d cascade figures\\n', length(figs)); "
            f"assert(length(figs) >= 3, 'Should generate at least 3 figures'); "
            f"close all; "
            f"fprintf('Test PASSED\\n'); "
            f"catch ME, "
            f"fprintf('Test FAILED: %s\\n', ME.message); "
            f"disp(getReport(ME)); "
            f"exit(1); "
            f"end"
        )

        result = subprocess.run(
            ["matlab", "-batch", matlab_cmd],
            capture_output=True,
            text=True,
            timeout=600,
            cwd=REPO_ROOT,
        )

        if result.stdout:
            print("\n--- MATLAB stdout ---")
            print(result.stdout)
        if result.stderr:
            print("\n--- MATLAB stderr ---")
            print(result.stderr)

        assert result.returncode == 0, (
            f"MATLAB script failed with return code {result.returncode}\n"
            f"stdout: {result.stdout}\n"
            f"stderr: {result.stderr}"
        )
