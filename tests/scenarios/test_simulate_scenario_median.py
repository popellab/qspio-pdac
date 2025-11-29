"""Tests for median simulation scripts.

These tests verify that the scenario simulation scripts can run successfully
with median parameters from the priors file.

Tests cover:
- run_median_simulation.m - Core simulation function
- simulate_scenario_median.m - Single scenario plotting
- compare_scenario_to_baseline.m - Treatment vs baseline comparison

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
PRIORS_CSV = REPO_ROOT / "scenarios" / "pdac_priors.csv"


class TestSimulateScenarioMedianPrereqs:
    """Quick tests for prerequisite files (no MATLAB required)."""

    def test_scenario_yaml_exists(self):
        """Verify the scenario YAML file exists."""
        assert SCENARIO_YAML.exists(), f"Scenario file not found: {SCENARIO_YAML}"

    def test_priors_csv_exists(self):
        """Verify the priors CSV file exists."""
        assert PRIORS_CSV.exists(), f"Priors file not found: {PRIORS_CSV}"

    def test_simulate_script_exists(self):
        """Verify the MATLAB simulation script exists."""
        script_path = REPO_ROOT / "scripts" / "simulate_scenario_median.m"
        assert script_path.exists(), f"Script not found: {script_path}"

    def test_run_median_simulation_exists(self):
        """Verify the core simulation function exists."""
        script_path = REPO_ROOT / "scripts" / "run_median_simulation.m"
        assert script_path.exists(), f"Script not found: {script_path}"

    def test_compare_scenario_to_baseline_exists(self):
        """Verify the comparison script exists."""
        script_path = REPO_ROOT / "scripts" / "compare_scenario_to_baseline.m"
        assert script_path.exists(), f"Script not found: {script_path}"

    def test_plot_mechanism_cascade_exists(self):
        """Verify the mechanism cascade plotter exists."""
        script_path = REPO_ROOT / "scripts" / "plot_mechanism_cascade.m"
        assert script_path.exists(), f"Script not found: {script_path}"


@pytest.mark.slow
class TestSimulateScenarioMedian:
    """Test that simulate_scenario_median.m runs successfully.

    These tests run actual MATLAB simulations and can take several minutes.
    They are marked as 'slow' and will be skipped unless explicitly run with:
        pytest -m slow
    """

    def test_simulate_scenario_median_runs(self):
        """Test that simulate_scenario_median.m completes without error.

        This test:
        1. Runs the MATLAB script with default parameters
        2. Verifies it completes without error
        3. Checks that simulation data was generated

        The script should:
        - Load the scenario YAML
        - Compute median parameters from priors
        - Run the QSP simulation
        - Generate plots (not saved by default)
        """
        # Build MATLAB command (single line - MATLAB -batch doesn't like newlines)
        matlab_cmd = (
            f"cd('{REPO_ROOT}'); "
            f"addpath('core'); "
            f"addpath('scripts'); "
            f"startup; "
            f"fprintf('Running simulate_scenario_median test...\\n'); "
            f"try, "
            f"[simData, model, figs] = simulate_scenario_median('{SCENARIO_YAML}'); "
            f"assert(~isempty(simData), 'simData should not be empty'); "
            f"assert(~isempty(model), 'model should not be empty'); "
            f"assert(~isempty(figs), 'figs should not be empty'); "
            f"C1 = select(simData, {{'Name', 'C1'}}); "
            f"assert(~isempty(C1), 'C1 should be in simulation output'); "
            f"fprintf('Final cancer cells: %.2e\\n', C1.Data(end)); "
            f"close all; "
            f"fprintf('Test PASSED\\n'); "
            f"catch ME, "
            f"fprintf('Test FAILED: %s\\n', ME.message); "
            f"disp(getReport(ME)); "
            f"exit(1); "
            f"end"
        )

        # Run MATLAB
        result = subprocess.run(
            ["matlab", "-batch", matlab_cmd],
            capture_output=True,
            text=True,
            timeout=600,  # 10 minute timeout
            cwd=REPO_ROOT,
        )

        # Print output for debugging
        if result.stdout:
            print("\n--- MATLAB stdout ---")
            print(result.stdout)
        if result.stderr:
            print("\n--- MATLAB stderr ---")
            print(result.stderr)

        # Check return code
        assert result.returncode == 0, (
            f"MATLAB script failed with return code {result.returncode}\n"
            f"stdout: {result.stdout}\n"
            f"stderr: {result.stderr}"
        )

    def test_simulate_scenario_median_with_save_plots(self, tmp_path):
        """Test that plots can be saved to a specified directory."""
        output_dir = tmp_path / "test_figures"
        output_dir.mkdir()

        # Build MATLAB command (single line)
        matlab_cmd = (
            f"cd('{REPO_ROOT}'); "
            f"addpath('core'); "
            f"addpath('scripts'); "
            f"startup; "
            f"fprintf('Running simulate_scenario_median with save_plots...\\n'); "
            f"try, "
            f"[simData, model, figs] = simulate_scenario_median('{SCENARIO_YAML}', "
            f"'save_plots', true, 'output_dir', '{output_dir}'); "
            f"files = dir(fullfile('{output_dir}', '*.png')); "
            f"fprintf('Saved %d PNG files\\n', length(files)); "
            f"assert(length(files) >= 1, 'At least one PNG file should be saved'); "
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

        assert result.returncode == 0, f"MATLAB script failed: {result.stderr}"

        # Verify files were created
        png_files = list(output_dir.glob("*.png"))
        assert len(png_files) >= 1, f"Expected PNG files in {output_dir}, found: {png_files}"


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
class TestCompareScenarioToBaseline:
    """Test the compare_scenario_to_baseline function.

    These tests verify that the comparison script correctly runs both
    baseline and treatment simulations and generates comparison plots.
    """

    def test_compare_scenario_to_baseline_runs(self):
        """Test that compare_scenario_to_baseline completes without error.

        This tests that the comparison function can:
        - Run both baseline and treatment simulations
        - Generate comparison plots
        - Return valid figure handles
        """
        matlab_cmd = (
            f"cd('{REPO_ROOT}'); "
            f"addpath('core'); "
            f"addpath('scripts'); "
            f"startup; "
            f"fprintf('Running comparison test...\\n'); "
            f"try, "
            f"[figs, simBaseline, simScenario] = compare_scenario_to_baseline('{SCENARIO_YAML}'); "
            f"assert(~isempty(figs), 'figs should not be empty'); "
            f"assert(~isempty(simBaseline), 'simBaseline should not be empty'); "
            f"assert(~isempty(simScenario), 'simScenario should not be empty'); "
            f"fprintf('Generated %d comparison figures\\n', length(figs)); "
            f"C1_base = select(simBaseline, {{'Name', 'C1'}}); "
            f"C1_tx = select(simScenario, {{'Name', 'C1'}}); "
            f"fprintf('Baseline final cancer: %.2e\\n', C1_base.Data(end)); "
            f"fprintf('Treatment final cancer: %.2e\\n', C1_tx.Data(end)); "
            f"fprintf('Fold change: %.2f\\n', C1_tx.Data(end) / C1_base.Data(end)); "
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

    def test_compare_scenario_to_baseline_with_save_plots(self, tmp_path):
        """Test that comparison plots can be saved to a directory."""
        output_dir = tmp_path / "comparison_figures"
        output_dir.mkdir()

        matlab_cmd = (
            f"cd('{REPO_ROOT}'); "
            f"addpath('core'); "
            f"addpath('scripts'); "
            f"startup; "
            f"fprintf('Running comparison with save_plots...\\n'); "
            f"try, "
            f"[figs, ~, ~] = compare_scenario_to_baseline('{SCENARIO_YAML}', "
            f"'save_plots', true, 'output_dir', '{output_dir}'); "
            f"files = dir(fullfile('{output_dir}', '*.png')); "
            f"fprintf('Saved %d PNG files\\n', length(files)); "
            f"assert(length(files) >= 3, 'At least 3 PNG files should be saved'); "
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

        assert result.returncode == 0, f"MATLAB script failed: {result.stderr}"

        # Verify files were created
        png_files = list(output_dir.glob("*.png"))
        assert len(png_files) >= 3, f"Expected at least 3 PNG files in {output_dir}, found: {png_files}"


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

    def test_compare_with_cascade_option(self):
        """Test compare_scenario_to_baseline with show_cascade=true."""
        matlab_cmd = (
            f"cd('{REPO_ROOT}'); "
            f"addpath('core'); "
            f"addpath('scripts'); "
            f"startup; "
            f"fprintf('Running comparison with cascade option...\\n'); "
            f"try, "
            f"[figs, ~, ~] = compare_scenario_to_baseline('{SCENARIO_YAML}', "
            f"'show_cascade', true); "
            f"fprintf('Generated %d total figures\\n', length(figs)); "
            f"assert(length(figs) >= 6, 'Should have 3 comparison + 3 cascade figures'); "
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
