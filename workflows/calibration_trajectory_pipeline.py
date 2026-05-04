"""End-to-end pipeline: per-sim burn-in trajectory binaries → posterior
predictive cal-target trajectory plot.

Glues together:
  - qsp_hpc.cpp.evolve_trajectory.assemble_evolve_trajectory_long
  - qsp_inference.inference.trajectory_eval.evaluate_calibration_target_over_trajectory
  - workflows.plot_calibration_trajectories

Intended to be called from sbi_runner step 7 (PPC) once trajectory
binaries have been dumped to disk by ``CppSimulator.simulate_with_parameters(
evolve_trajectory_dir=...)``. Standalone: pass already-loaded calibration
target objects, the trajectory directory, and the model schema bits.
"""
from __future__ import annotations

from pathlib import Path
from typing import Any, Mapping, Optional, Sequence

import pandas as pd

from matplotlib.figure import Figure


def run_calibration_trajectory_pipeline(
    *,
    traj_dir: str | Path,
    species_names: list[str],
    compartment_names: list[str],
    rule_names: list[str],
    species_units: Mapping[str, str],
    calibration_targets: Sequence[Any],
    output_path: Optional[str | Path] = None,
    ureg: Any,
    title: Optional[str] = None,
    columns_needed: Optional[Sequence[str]] = None,
    sample_indices: Optional[Sequence[int]] = None,
    n_cols: int = 3,
    log_y: bool | str = False,
    time_axis: str = "absolute",
) -> Figure:
    """Walk binaries → evaluate cal targets → plot. Returns the Figure.

    Args:
        traj_dir: Directory of ``sim_<sample_index>.bin`` files.
        species_names / compartment_names / rule_names: Trajectory
            column-order metadata. Read off the simulator after PPC
            sims have populated them (or read the species_parquet
            column schema).
        species_units: Mapping of model column name → Pint unit string.
            Typically loaded from ``model_structure.json`` via
            ``qsp_hpc.utils.model_structure_units.load_units_from_model_structure``.
        calibration_targets: Sequence of cal-target objects (must expose
            ``observable_id``, ``observable.code``, ``observable.units``,
            ``observable.constants``, ``empirical_data.{median,
            ci95_lower, ci95_upper}``).
        output_path: Optional PNG (or other matplotlib-supported format)
            to write the figure to. Parent dirs are created.
        ureg: Pint UnitRegistry the cal targets were authored against.
            Pull from the same source the derive worker uses
            (``qsp_hpc.utils.unit_registry``).
        title: Optional figure suptitle (e.g. the scenario name).
        columns_needed: Optional explicit list of columns to load from
            each trajectory binary. ``None`` means "load all", which is
            simplest but pulls every species + comp + rule into memory.
            For tight memory budgets, pre-collect the union of species
            referenced by ``observable.species`` across all cal targets
            (plus any compartments those observables divide by).
        n_cols / log_y: Forwarded to :func:`plot_calibration_trajectories`.

    Returns:
        The matplotlib ``Figure``. ``output_path`` is a save convenience.
    """
    from qsp_hpc.cpp.evolve_trajectory import assemble_evolve_trajectory_long
    from qsp_inference.inference.trajectory_eval import (
        evaluate_calibration_target_over_trajectory,
    )

    from workflows.plot_calibration_trajectories import plot_calibration_trajectories

    traj_dir = Path(traj_dir)

    # 1. Assemble per-sim binaries → long-form DataFrame.
    traj_df = assemble_evolve_trajectory_long(
        traj_dir,
        species_names=list(species_names),
        compartment_names=list(compartment_names),
        rule_names=list(rule_names),
        columns=list(columns_needed) if columns_needed is not None else None,
        sample_indices=list(sample_indices) if sample_indices is not None else None,
    )
    if traj_df.empty:
        raise ValueError(
            f"no per-sim trajectory binaries found in {traj_dir} — "
            "did the upstream PPC step set evolve_trajectory_dir?"
        )

    # 2. Evaluate each cal target's compute_observable across the trajectory.
    obs_frames: list[pd.DataFrame] = []
    for target in calibration_targets:
        obs_id = (
            getattr(target, "calibration_target_id", None)
            or getattr(target, "observable_id", None)
            or getattr(target, "id", None)
        )
        if obs_id is None:
            raise ValueError(
                f"calibration target has no id field "
                "(checked calibration_target_id, observable_id, id)"
            )
        eval_df = evaluate_calibration_target_over_trajectory(
            target=target,
            traj_df=traj_df,
            species_units=species_units,
            ureg=ureg,
        )
        eval_df = eval_df.assign(observable_id=obs_id)
        obs_frames.append(eval_df)
    observable_df = pd.concat(obs_frames, ignore_index=True)

    # 3. Plot.
    fig = plot_calibration_trajectories(
        observable_df=observable_df,
        calibration_targets=list(calibration_targets),
        output_path=output_path,
        n_cols=n_cols,
        log_y=log_y,
        time_axis=time_axis,
        title=title,
    )
    return fig


def load_cal_targets_from_dirs(
    cal_dirs: Sequence[str | Path],
    *,
    model_structure: Any = None,
) -> list[Any]:
    """Walk one or more directories of CalibrationTarget YAMLs → list of
    pydantic ``CalibrationTarget`` objects.

    Args:
        cal_dirs: Directories of ``*.yaml`` cal target files.
        model_structure: ``maple.core.model_structure.ModelStructure``
            instance or a path to ``model_structure.json``. Required by
            the pydantic validator's species_units context check (since
            maple ~2026-04). Passing a path is fine — maple resolves it
            to a ModelStructure inside.
    """
    import yaml as _yaml
    from maple.core.calibration.calibration_target_models import CalibrationTarget

    context = {"model_structure": model_structure} if model_structure is not None else None
    targets: list = []
    for d in cal_dirs:
        d = Path(d)
        if not d.is_dir():
            continue
        for yml in sorted(d.glob("*.yaml")):
            with open(yml) as fh:
                data = _yaml.safe_load(fh)
            targets.append(CalibrationTarget.model_validate(data, context=context))
    return targets


def collect_required_trajectory_columns(
    calibration_targets: Sequence[Any],
) -> list[str]:
    """Union of ``observable.species`` across all cal targets — the
    minimal set of trajectory columns the cal-target observables need.

    Pass this as ``columns_needed`` to :func:`run_calibration_trajectory_pipeline`
    when the trajectory binaries dump every species (default) but the
    cal targets only reference a few.
    """
    cols: set[str] = set()
    for target in calibration_targets:
        obs = getattr(target, "observable", None)
        if obs is None:
            continue
        for col in getattr(obs, "species", []) or []:
            cols.add(col)
    return sorted(cols)


__all__ = [
    "collect_required_trajectory_columns",
    "load_cal_targets_from_dirs",
    "run_calibration_trajectory_pipeline",
]
