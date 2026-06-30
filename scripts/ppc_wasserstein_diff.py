"""Compare standardized Wasserstein distances (the PPC-grid progress metric)
across the two most-recent PPC runs, per calibration target.

Each SBI run writes one ``*_posterior_predictive_<hash>`` pool per scenario into
the shared cache (``cache/sbi_simulations/``). This script picks, per scenario,
the N newest such pools by mtime — "latest" (rank 0), "previous" (rank 1), etc.
— recomputes the *same* standardized Wasserstein-1 distance the PPC grid colors
its panels by (``plot_ppc_grid.wasserstein_standardized`` on the noise-convolved
``y_rep`` vs the observed maple bootstrap), and tabulates them side by side.

ΔW = W_latest − W_previous, in obs-σ units:
  ΔW < 0  the latest run moved the predictive CLOSER to the data (improvement)
  ΔW > 0  the latest run moved it FARTHER (regression)

The numbers match the grid exactly (same seed, same log-space rule), so this is
the tabular companion to ``plot_ppc_grid.py`` — use it to see which targets a
new run helped or hurt without eyeballing two grids.

Usage:
    # Latest vs previous run, all scenarios in the cache:
    python scripts/ppc_wasserstein_diff.py

    # Restrict to scenarios, sort by magnitude of change, write a CSV:
    python scripts/ppc_wasserstein_diff.py --scenarios baseline_no_treatment \
        --sort abs --csv /tmp/wass_diff.csv

    # Compare the 3 newest runs instead of 2:
    python scripts/ppc_wasserstein_diff.py --n 3

Recording progress over time
----------------------------
``--record`` snapshots the latest run's per-target W into a persistent wide CSV
(one column per refit, keyed by model version) plus a per-run metadata CSV, then
re-renders a human-readable progress doc. This is the calibration analogue of a
changelog: it tracks where each mechanism change moved the fit.

    # Append the latest run as a new column + log entry (note = what you tried):
    python scripts/ppc_wasserstein_diff.py --record \
        --note "v9: Treg/Th-niche binds; rho_Treg_max re-scoped to operating density"

    # Override the auto column label (default = model version):
    python scripts/ppc_wasserstein_diff.py --record --label v9b_retune --note "..."

    # Re-render the markdown after hand-editing a note in wasserstein_runs.csv:
    python scripts/ppc_wasserstein_diff.py --render

Artifacts (under --history-dir, default notes/calibration/):
    wasserstein_history.csv  wide W table: scenario,target,<label>,<label>,...
    wasserstein_runs.csv     per-run metadata: label,date,note,n_targets,median,mean
    CALIBRATION_PROGRESS.md  rendered view (current standings + run log)
"""
from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

# Reuse the grid's helpers so the numbers are identical to the PPC panels.
sys.path.insert(0, str(Path(__file__).resolve().parent))
from plot_ppc_grid import (  # noqa: E402
    SCEN_SHORT,
    SCENARIO_TO_CALDIRS,
    get_target_yaml,
    maple_bootstrap_samples,
    wasserstein_standardized,
    yrep_empirical,
)


def discover_runs_per_scenario(cache_root: Path, n: int,
                               allowed: set[str] | None
                               ) -> dict[str, list[Path]]:
    """For each scenario, the N newest ``*_posterior_predictive_*`` parquets by
    mtime (newest first). Scenarios with fewer than 1 pool are dropped."""
    out: dict[str, list[Path]] = {}
    for scen in SCENARIO_TO_CALDIRS:
        if allowed is not None and scen not in allowed:
            continue
        pools = cache_root.glob(f"*_{scen}_posterior_predictive_*")
        parquets = [(p / "test_stats.parquet") for p in pools]
        parquets = [p for p in parquets if p.exists()]
        parquets.sort(key=lambda p: p.stat().st_mtime, reverse=True)
        if parquets:
            out[scen] = parquets[:n]
    return out


def run_label(parquet: Path, scen: str) -> str:
    """Strip the pool name down to its model-version token: everything before
    ``_<confighash>_<scen>_posterior_predictive_<hash>``."""
    name = parquet.parent.name
    head = name.split(f"_{scen}_posterior_predictive_", 1)[0]
    # head == "<model_version>_<confighash>"; drop the trailing hex config hash.
    return re.sub(r"_[0-9a-fA-F]{6,}$", "", head)


def wasserstein_for_parquet(parquet: Path, scen: str,
                            repo_root: Path) -> dict[str, float]:
    """{target -> standardized Wasserstein} for one PPC parquet, exactly as the
    grid computes it: y_rep = predictive ⊛ empirical obs-noise, distanced against
    the observed maple bootstrap in obs-σ units."""
    df = pd.read_parquet(parquet)
    out: dict[str, float] = {}
    for col in (c for c in df.columns if c.startswith("ts:")):
        obs_name = col[3:]
        ypath = get_target_yaml(scen, obs_name, repo_root)
        if ypath is None:
            continue
        obs_samples = maple_bootstrap_samples(ypath)
        if obs_samples is None:
            continue
        vals = pd.to_numeric(df[col], errors="coerce").dropna().values
        if vals.size == 0:
            continue
        yrep = yrep_empirical(vals, obs_samples)
        post_y = yrep if yrep is not None else vals
        w = wasserstein_standardized(post_y, obs_samples)
        if w is not None and np.isfinite(w):
            out[obs_name] = w
    return out


def _clean_label(raw: str) -> str:
    return re.sub(r"^multi_scenario_", "", raw)  # trim noise from column header


def w_table_for_pool_map(pool_map: dict[str, Path],
                         repo_root: Path) -> tuple[pd.DataFrame, str, float]:
    """W per (scenario, target) for one {scenario: parquet} mapping (one run).
    Returns (long DataFrame [scenario, target, W], model-version label, max mtime)."""
    records, labels, mtimes = [], [], []
    for scen, pq in pool_map.items():
        labels.append(run_label(pq, scen))
        mtimes.append(pq.stat().st_mtime)
        for target, w in wasserstein_for_parquet(pq, scen, repo_root).items():
            records.append({"scenario": scen, "target": target, "W": w})
    df = pd.DataFrame.from_records(records)
    label = _clean_label(pd.Series(labels).mode().iat[0]) if labels else "run"
    return df, label, (max(mtimes) if mtimes else 0.0)


def latest_w_table(cache_root: Path, repo_root: Path,
                   allowed: set[str] | None) -> tuple[pd.DataFrame, str, float]:
    """Compute the newest run's W per (scenario, target)."""
    runs = discover_runs_per_scenario(cache_root, 1, allowed)
    if not runs:
        raise SystemExit(f"no posterior_predictive parquets under {cache_root}")
    return w_table_for_pool_map({scen: pqs[0] for scen, pqs in runs.items()},
                                repo_root)


def discover_runs_by_version(cache_root: Path, allowed: set[str] | None
                             ) -> list[tuple[str, float, dict[str, Path]]]:
    """Group cached PPC parquets into runs keyed by model version. Per
    (model-version, scenario) keep the newest parquet. Returns a list of
    (label, mtime, {scenario: parquet}) sorted oldest→newest by mtime.

    Note: model versions that were re-run many times (e.g. v5_qual_migration)
    collapse to a single column at their newest parquet — the version-to-version
    trajectory is what this tracks, not every intra-version re-fit.
    """
    by_label: dict[str, dict[str, Path]] = {}
    for scen in SCENARIO_TO_CALDIRS:
        if allowed is not None and scen not in allowed:
            continue
        for pool in cache_root.glob(f"*_{scen}_posterior_predictive_*"):
            pq = pool / "test_stats.parquet"
            if not pq.exists():
                continue
            lab = _clean_label(run_label(pq, scen))
            cur = by_label.setdefault(lab, {}).get(scen)
            if cur is None or pq.stat().st_mtime > cur.stat().st_mtime:
                by_label[lab][scen] = pq
    runs = [(lab, max(p.stat().st_mtime for p in m.values()), m)
            for lab, m in by_label.items() if m]
    runs.sort(key=lambda t: t[1])
    return runs


def _history_paths(history_dir: Path) -> tuple[Path, Path, Path]:
    return (history_dir / "wasserstein_history.csv",
            history_dir / "wasserstein_runs.csv",
            history_dir / "CALIBRATION_PROGRESS.md")


def _upsert_run(history_dir: Path, df: pd.DataFrame, label: str,
                mtime: float, note: str) -> None:
    """Write one run's W column into wasserstein_history.csv and a metadata row
    into wasserstein_runs.csv (replacing any same-label entry). No rendering."""
    from datetime import datetime

    hist_csv, runs_csv, _ = _history_paths(history_dir)
    run_date = datetime.fromtimestamp(mtime).strftime("%Y-%m-%d")
    key = ["scenario", "target"]
    new_col = df.set_index(key)["W"].rename(label)

    if hist_csv.exists():
        hist = pd.read_csv(hist_csv).set_index(key)
        if label in hist.columns:
            hist = hist.drop(columns=[label])  # refresh same-version column in place
            print(f"  note: column '{label}' already present — refreshing it.")
        hist = hist.join(new_col, how="outer")
    else:
        hist = new_col.to_frame()
    hist = hist.sort_index()
    hist.reset_index().to_csv(hist_csv, index=False)

    runs_row = {"label": label, "date": run_date, "note": note,
                "n_targets": int(new_col.notna().sum()),
                "median_W": round(float(new_col.median()), 3),
                "mean_W": round(float(new_col.mean()), 3)}
    if runs_csv.exists():
        runs = pd.read_csv(runs_csv)
        runs = runs[runs["label"] != label]
        runs = pd.concat([runs, pd.DataFrame([runs_row])], ignore_index=True)
    else:
        runs = pd.DataFrame([runs_row])
    # Order the log chronologically by date so re-renders are stable.
    runs = runs.sort_values("date", kind="stable").reset_index(drop=True)
    runs.to_csv(runs_csv, index=False)

    print(f"  recorded column '{label}' ({run_date}): "
          f"{runs_row['n_targets']} targets, median W={runs_row['median_W']}σ, "
          f"mean W={runs_row['mean_W']}σ")


def record_run(cache_root: Path, repo_root: Path, history_dir: Path,
               allowed: set[str] | None, label: str | None, note: str) -> None:
    """Append the latest run as a new W column + metadata row, then re-render."""
    df, auto_label, mtime = latest_w_table(cache_root, repo_root, allowed)
    _upsert_run(history_dir, df, label or auto_label, mtime, note)
    render_markdown(history_dir)


def backfill_runs(cache_root: Path, repo_root: Path, history_dir: Path,
                  allowed: set[str] | None, limit: int | None) -> None:
    """Seed the history with every model-version run still in the cache
    (oldest→newest), so the trajectory starts populated. Notes are left blank
    for backfilled runs — edit wasserstein_runs.csv and `--render`."""
    runs = discover_runs_by_version(cache_root, allowed)
    if limit is not None:
        runs = runs[-limit:]
    if not runs:
        raise SystemExit(f"no posterior_predictive parquets under {cache_root}")
    print(f"  backfilling {len(runs)} runs (oldest→newest):")
    for label, mtime, pool_map in runs:
        df, _auto, mt = w_table_for_pool_map(pool_map, repo_root)
        _upsert_run(history_dir, df, label, mt, note="(backfilled)")
    render_markdown(history_dir)


def render_markdown(history_dir: Path) -> None:
    """Rebuild CALIBRATION_PROGRESS.md from the two history CSVs (pure view)."""
    hist_csv, runs_csv, md_path = _history_paths(history_dir)
    if not hist_csv.exists():
        raise SystemExit(f"no history at {hist_csv} — run --record first.")
    hist = pd.read_csv(hist_csv)
    runs = pd.read_csv(runs_csv) if runs_csv.exists() else pd.DataFrame()
    w_cols = [c for c in hist.columns if c not in ("scenario", "target")]
    # Column order follows the runs log (chronological); fall back to CSV order.
    if not runs.empty:
        ordered = [c for c in runs["label"].tolist() if c in w_cols]
        w_cols = ordered + [c for c in w_cols if c not in ordered]
    latest = w_cols[-1] if w_cols else None
    prev = w_cols[-2] if len(w_cols) >= 2 else None

    def short(scen):
        return SCEN_SHORT.get(scen, scen[:8])

    lines: list[str] = []
    lines.append("# Calibration Progress")
    lines.append("")
    lines.append("Standardized Wasserstein-1 distance (obs-σ units) between the "
                 "posterior-predictive `y_rep` and the observed maple bootstrap, "
                 "per calibration target. **Lower = closer to the data.** Same "
                 "metric the PPC grid colors its panels by "
                 "(`scripts/plot_ppc_grid.py`).")
    lines.append("")
    lines.append("Auto-generated by `scripts/ppc_wasserstein_diff.py --record`. "
                 "Edit notes in `wasserstein_runs.csv` and re-run `--render`; "
                 "the W numbers live in `wasserstein_history.csv`.")
    lines.append("")

    # --- Run log (reverse-chronological) ---
    lines.append("## Run log")
    lines.append("")
    for i in range(len(w_cols) - 1, -1, -1):
        col = w_cols[i]
        meta = runs[runs["label"] == col] if not runs.empty else pd.DataFrame()
        date = meta["date"].iat[0] if not meta.empty else "?"
        note = meta["note"].iat[0] if not meta.empty else ""
        med = hist[col].median()
        mean = hist[col].mean()
        n = int(hist[col].notna().sum())
        lines.append(f"### {col} — {date}")
        if isinstance(note, str) and note.strip():
            lines.append(f"{note}")
        lines.append("")
        summ = f"- {n} targets · median W = **{med:.2f}σ** · mean W = {mean:.2f}σ"
        if i > 0:
            base = w_cols[i - 1]
            d = hist[col] - hist[base]
            d = d.dropna()
            if len(d):
                summ += (f" · vs `{base}`: {(d < -0.25).sum()} better, "
                         f"{(d > 0.25).sum()} worse, {(d.abs() <= 0.25).sum()} flat")
        lines.append(summ)
        # Top movers vs the immediately prior column.
        if i > 0:
            base = w_cols[i - 1]
            mv = hist[["scenario", "target", base, col]].copy()
            mv["delta"] = mv[col] - mv[base]
            mv = mv.dropna(subset=["delta"])
            if len(mv):
                worst = mv.sort_values("delta", ascending=False).head(3)
                best = mv.sort_values("delta").head(3)
                def mv_line(r):
                    return (f"  - {short(r['scenario'])} `{r['target']}`: "
                            f"{r[base]:.2f} → {r[col]:.2f} ({r['delta']:+.2f}σ)")
                if (best["delta"] < -0.25).any():
                    lines.append("")
                    lines.append("  Biggest improvements:")
                    for _, r in best.iterrows():
                        if r["delta"] < -0.25:
                            lines.append(mv_line(r))
                if (worst["delta"] > 0.25).any():
                    lines.append("")
                    lines.append("  Biggest regressions:")
                    for _, r in worst.iterrows():
                        if r["delta"] > 0.25:
                            lines.append(mv_line(r))
        lines.append("")

    # --- Current standings (worst-first) ---
    if latest is not None:
        lines.append(f"## Current standings — `{latest}` (worst first)")
        lines.append("")
        cur = hist[["scenario", "target", latest]].copy()
        if prev is not None:
            cur[prev] = hist[prev]
            cur["ΔW"] = cur[latest] - cur[prev]
        cur = cur.dropna(subset=[latest]).sort_values(latest, ascending=False)
        if prev is not None:
            lines.append(f"| scen | target | {prev} | **{latest}** | ΔW |")
            lines.append("|------|--------|------:|------:|----:|")
            for _, r in cur.iterrows():
                pv = f"{r[prev]:.2f}" if pd.notna(r[prev]) else "—"
                dv = f"{r['ΔW']:+.2f}" if pd.notna(r["ΔW"]) else "—"
                lines.append(f"| {short(r['scenario'])} | `{r['target']}` | "
                             f"{pv} | {r[latest]:.2f} | {dv} |")
        else:
            lines.append(f"| scen | target | **{latest}** |")
            lines.append("|------|--------|------:|")
            for _, r in cur.iterrows():
                lines.append(f"| {short(r['scenario'])} | `{r['target']}` | "
                             f"{r[latest]:.2f} |")
        lines.append("")

    md_path.write_text("\n".join(lines))
    print(f"  → rendered {md_path}")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--repo-root", type=Path, default=Path.cwd(),
                    help="Worktree root with calibration_targets/ (default: cwd).")
    ap.add_argument("--cache-root", type=Path, default=None,
                    help="PPC pool cache root (default: <repo-root>/cache/sbi_simulations/).")
    ap.add_argument("--scenarios", nargs="+", default=None,
                    help="Restrict to these scenario names (default: all found).")
    ap.add_argument("--n", type=int, default=2,
                    help="How many recent runs to compare per scenario (default 2).")
    ap.add_argument("--sort", choices=["delta", "abs", "latest", "target"],
                    default="delta",
                    help="Row order: signed ΔW (regressions first, default), "
                         "|ΔW|, latest W, or target name.")
    ap.add_argument("--csv", type=Path, default=None,
                    help="Also write the diff table to this CSV path.")
    ap.add_argument("--record", action="store_true",
                    help="Append the latest run as a new column in the persistent "
                         "history CSV + log entry, then re-render CALIBRATION_PROGRESS.md.")
    ap.add_argument("--render", action="store_true",
                    help="Re-render CALIBRATION_PROGRESS.md from the history CSVs "
                         "(no recompute; use after hand-editing a note).")
    ap.add_argument("--backfill", nargs="?", type=int, const=0, default=None,
                    metavar="N",
                    help="Seed history from every model-version run still in the "
                         "cache (oldest→newest). Optional N keeps only the N newest "
                         "versions. Notes are left as '(backfilled)' to edit later.")
    ap.add_argument("--label", default=None,
                    help="Column label for --record (default: model version).")
    ap.add_argument("--note", default="",
                    help="Note for --record (what mechanism/tweak this run is testing).")
    ap.add_argument("--history-dir", type=Path, default=None,
                    help="Where the history CSVs + progress md live "
                         "(default: <repo-root>/notes/calibration/).")
    args = ap.parse_args()

    if args.cache_root is None:
        args.cache_root = args.repo_root / "cache" / "sbi_simulations"
    if args.history_dir is None:
        args.history_dir = args.repo_root / "notes" / "calibration"
    allowed = set(args.scenarios) if args.scenarios else None

    if args.render:
        render_markdown(args.history_dir)
        return 0
    if args.backfill is not None:
        args.history_dir.mkdir(parents=True, exist_ok=True)
        backfill_runs(args.cache_root, args.repo_root, args.history_dir,
                      allowed, args.backfill or None)
        return 0
    if args.record:
        args.history_dir.mkdir(parents=True, exist_ok=True)
        record_run(args.cache_root, args.repo_root, args.history_dir,
                   allowed, args.label, args.note)
        return 0

    runs = discover_runs_per_scenario(args.cache_root, args.n, allowed)
    if not runs:
        print(f"ERROR: no posterior_predictive parquets under {args.cache_root}",
              file=sys.stderr)
        return 1

    # Per-rank run labels (mode across scenarios, since runs are batched).
    rank_labels: list[str] = []
    for rank in range(args.n):
        labels = [run_label(ps[rank], scen)
                  for scen, ps in runs.items() if len(ps) > rank]
        rank_labels.append(pd.Series(labels).mode().iat[0] if labels else f"run{rank}")

    print("=== PPC Wasserstein diff (obs-σ units, lower = closer to data) ===")
    for rank, lab in enumerate(rank_labels):
        tag = "latest" if rank == 0 else ("previous" if rank == 1 else f"rank{rank}")
        print(f"  {tag:8s} (rank {rank}): {lab}")
    print()

    # Compute W per (scenario, target) for each rank.
    records: list[dict] = []
    for scen, parquets in runs.items():
        per_rank = [wasserstein_for_parquet(p, scen, args.repo_root) for p in parquets]
        targets = sorted({t for d in per_rank for t in d})
        for t in targets:
            row = {"scenario": scen, "target": t}
            for rank in range(args.n):
                row[f"W_rank{rank}"] = per_rank[rank].get(t) if rank < len(per_rank) else None
            records.append(row)

    df = pd.DataFrame.from_records(records)
    if df.empty:
        print("No targets with an observed bootstrap to compare.", file=sys.stderr)
        return 1

    w_latest, w_prev = df["W_rank0"], df.get("W_rank1")
    df["delta"] = (w_latest - w_prev) if w_prev is not None else np.nan

    if args.sort == "delta":
        df = df.sort_values("delta", ascending=False, na_position="last")
    elif args.sort == "abs":
        df = df.reindex(df["delta"].abs().sort_values(ascending=False,
                                                      na_position="last").index)
    elif args.sort == "latest":
        df = df.sort_values("W_rank0", ascending=False, na_position="last")
    else:
        df = df.sort_values(["scenario", "target"])

    # Pretty table.
    def fmt(x):
        return "  —  " if x is None or (isinstance(x, float) and not np.isfinite(x)) \
            else f"{x:5.2f}"

    has_prev = args.n >= 2 and df["W_rank1"].notna().any()
    head = f"{'scen':<9} {'target':<34} {'W_prev':>7} {'W_latest':>9}"
    if has_prev:
        head += f" {'ΔW':>7}  flag"
    print(head)
    print("-" * len(head))
    for _, r in df.iterrows():
        scen_s = SCEN_SHORT.get(r["scenario"], r["scenario"][:8])
        line = f"{scen_s:<9} {r['target'][:34]:<34} {fmt(r.get('W_rank1')):>7} {fmt(r['W_rank0']):>9}"
        if has_prev:
            d = r["delta"]
            flag = ""
            if d is not None and np.isfinite(d):
                flag = "WORSE" if d > 0.25 else ("better" if d < -0.25 else "~")
            line += f" {('%+.2f' % d) if (d is not None and np.isfinite(d)) else '  —  ':>7}  {flag}"
        print(line)

    if has_prev:
        d = df["delta"].dropna()
        print()
        print(f"  {len(d)} comparable targets | "
              f"median ΔW={d.median():+.2f}σ  mean ΔW={d.mean():+.2f}σ | "
              f"{(d < -0.25).sum()} better, {(d > 0.25).sum()} worse, "
              f"{((d.abs() <= 0.25)).sum()} ~flat")
        print(f"  latest median W={df['W_rank0'].median():.2f}σ "
              f"vs previous median W={df['W_rank1'].median():.2f}σ")

    if args.csv:
        df.to_csv(args.csv, index=False)
        print(f"\n  → wrote {args.csv}")

    return 0


if __name__ == "__main__":
    sys.exit(main())
