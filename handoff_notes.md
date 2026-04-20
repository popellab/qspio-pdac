# Delta GPU pipeline for NPE (train + analyze) — 2026-04-19

Everything from NPE training through posterior analysis runs on Delta. Only summaries + plots come back to the laptop.

## Components

Under `pdac-build/workflows/delta/`:

| file | role |
|---|---|
| `train_npe_delta.py` | loads `theta_train.pt`/`x_train.pt`/`npe_config.json`, trains NSF, writes `density_estimator.pt` + `learning_curve.csv` + `metrics.json` |
| `train_npe.sbatch` | `gpuA40x4-interactive`, 1 GPU, 30 min |
| `run_delta_training.sh [tag]` | upload artifacts → sbatch → poll → rsync into `figures/sbi_multi/delta_out/<tag>/` |
| `analyze_npe_delta.py` | samples `(200, n_test)` + `(2000, 1)` chunked, runs `sbi_recovery`, `sbi_z_score_contraction`, `sbi_calibration_ecdf` (global + local), posterior-vs-prior plot, writes summaries |
| `analyze_npe.sbatch` | same partition, 45 min |
| `run_delta_analysis.sh <stage_dir> [tag]` | upload bundle → sbatch → poll → rsync output into `<stage_dir>/output/` |

Integrated into `pdac-build/workflows/sbi_runner.py`:

- `--pretrained-dir <dir>` — skips local training, loads `density_estimator.pt` + `learning_curve.csv` + `metrics.json`.
- `--sample-on-delta` — requires `--pretrained-dir`. Offloads **all of steps 5/5b/6** to Delta via `_analyze_on_delta`. Downloads only `recovery.png`, `sbc_ecdf_{global,local}.png`, `posterior_vs_prior.png`, `local_calibration.csv`, `posterior_samples.csv`, `posterior_summary.csv`, `run_metrics.json`. Total ~15 MB.

## One-time Delta setup

- ACCESS Delta account, Kerberos + Duo 2FA (no SSH keys accepted).
- `~/.ssh/config` Host `delta` with ControlMaster/ControlPersist 24h (already set).
- `~/sbi-env` = venv created with `--system-site-packages` on top of `pytorch-conda/2.8`, with `sbi`, `qsp-inference`, `maple` installed.
- Since `qsp-inference` GitHub repo is private and the Delta login node has no SSH-key for GitHub, install from rsync'd source:
  ```
  rsync -az --exclude .git --exclude .venv --exclude build --exclude __pycache__ \
     ~/Projects/maple/          delta:maple/
  rsync -az --exclude .git --exclude .venv --exclude build --exclude __pycache__ \
     ~/Projects/qsp-inference/  delta:qsp-inference/
  ssh delta '~/sbi-env/bin/pip install ./maple && ~/sbi-env/bin/pip install --no-deps ./qsp-inference'
  ```
  (`--no-deps` on the second install dodges the pinned git-URL conflict in `qsp-inference/pyproject.toml`; `./maple` already satisfied.)

## End-to-end run (single config)

1. **Stage training tensors** — first run of `sbi_runner.py` writes `figures/sbi_multi/artifacts/{theta_train.pt, x_train.pt, npe_config.json}` in step 4. If you already have those from a prior run, skip this.

2. **Train on Delta**
   ```
   cd ~/Projects/pdac-build
   workflows/delta/run_delta_training.sh my_run_tag
   # downloads -> figures/sbi_multi/delta_out/my_run_tag/{density_estimator.pt, learning_curve.csv, metrics.json}
   ```

3. **Run full analysis** (reloads cached sims, skips training, offloads 5/5b/6)
   ```
   .venv/bin/python -u workflows/sbi_runner.py \
     --cpp-jobs-per-chunk 400 --num-total-simulations 100000 \
     --cpp-branch cpp-sweep-binary-io --tools-branch cpp-backend-v1 \
     --pretrained-dir figures/sbi_multi/delta_out/my_run_tag \
     --sample-on-delta
   ```

## Grid of training settings

The knobs in `npe_config.json`: `hidden_features`, `num_transforms`, `num_bins`, `batch_size`, `max_epochs`. Today they live in `figures/sbi_multi/artifacts/npe_config.json`, which is what `train_npe_delta.py` reads.

Minimal sweep loop (write yourself — not in the tree today):

```bash
# sweep.sh — laptop side
for cfg in configs/grid_*.json; do
  tag="$(basename "$cfg" .json)"
  # swap in this config
  cp "$cfg" figures/sbi_multi/artifacts/npe_config.json
  # train (blocks ~4-8 min on A40)
  workflows/delta/run_delta_training.sh "$tag"
  # full analysis (another ~4 min: rehydrate sims + 1 min Delta round-trip)
  .venv/bin/python -u workflows/sbi_runner.py \
    --cpp-jobs-per-chunk 400 --num-total-simulations 100000 \
    --cpp-branch cpp-sweep-binary-io --tools-branch cpp-backend-v1 \
    --pretrained-dir figures/sbi_multi/delta_out/$tag --sample-on-delta \
    --save-dir figures/sbi_multi/runs/$tag
done
# collate
jq -s 'map({tag: input_filename, median_r2_global, median_contraction_local, n_miscal_local})' \
   figures/sbi_multi/runs/*/run_metrics.json > sweep_summary.json
```

Known friction for a real sweep, fix before running many configs:

- **Duo re-auth** every time the macOS ControlMaster socket dies (lid close, network flap). Either (a) jump-host with ControlPersist on an always-on box, or (b) run the entire sweep inside one interactive Delta session with tmux. Without this, every job resume prompts Duo.
- **Sim rehydration** (~3-4 min) happens on every `sbi_runner.py` invocation. If we cached the post–copula `theta_{train,test}.pt`/`x_{train,test}.pt` and shortcut past step 2 when `--pretrained-dir` is given, the analysis pass could drop to ~1 min per config. Not built yet.
- **Parallelism**: today each config is a separate sbatch job → no reason they can't run concurrently. Easy upgrade: fire all `run_delta_training.sh` jobs in the background in a loop (each prints its JID), poll a list, then analyze. But watch Delta's queue concurrency limits and the gpuA40x4-interactive partition size.
- `npe_config.json` is under `figures/sbi_multi/artifacts/` — which is shared by `sbi_runner.py`'s own step-4 write. A sweep that overwrites it races with any other local run. Put grid configs in a dedicated dir (`figures/sbi_multi/sweep/configs/`) and copy into place per iteration.

## What the last run produced (2026-04-19)

100k sims, bs=2048, 52 epochs, best val 174.70. Median R² ~0, median contraction_local 0.04. Top-8 identified (contraction_local > 0.5): `k_M2_pol`, `APC0_cDC2_T`, `k_cell_clear`, `k_C_CD8_exh`, `f_stroma_max`, `k_Mac_rec`, `APC0_cDC1_T`, `k_Th_pro_tumor`. 20 params > 0.3, 41 > 0.1. Artifacts at `pdac-build/figures/sbi_multi/`.

---

## NPE training-settings sweep — implemented 2026-04-19

Lives in `workflows/sweep/`:

| file | role |
|---|---|
| `grid.yaml` | 3-axis spec: `hidden_features` × `num_transforms` × `n_train_subsample`. 12 cells total. |
| `generate_configs.py` | Expands `grid.yaml` → `configs/{h{hf}_t{nt}_s{sub}}.json` + `configs/_tags.txt`. |
| `run_sweep.sh` | Full driver: serial stage → parallel train → parallel analyze → collate. |
| `collate_sweep.py` | Reads per-cell `local_calibration.csv` + `run_metrics.json` → `sweep_by_param.csv` (long form) + `sweep_summary.csv` (per-cell aggregates, gain/loss vs reference cell). |

Three new `sbi_runner.py` flags built for the sweep:

- `--cache-processed-tensors` — caches post-step-2 state (train/test tensors, copula quantiles, target_df, …) to `cache/sbi_processed/{key}.pkl`. Key = `{model_version}__{scenarios}__tier{n}__sub{N}__split{n}__s{n}`. Second hit = ~10s instead of 3–4 min. **Incompatible with** `--run-posterior-predictive` or `misspec_detection_mode` (scenario_meta['simulator'] isn't cached).
- `--stage-artifacts-only` — runs through step 2 + artifact writing, then exits. Used by the sweep driver so Delta does the actual training.
- (Already existed) `--pretrained-dir`, `--sample-on-delta`.

Artifact-writing moved to end of step 2 (was after training) so `--stage-artifacts-only` can skip everything after.

Per-param metrics in `local_calibration.csv` now include `zscore_mean_local`, `zscore_std_local`, `coverage95_local`, `post_sd_log_local` — from `qsp_inference.inference.compute_per_param_calibration` (added on `qsp-inference` branch `npe/per-param-calibration`, 4 pytest cases).

`run_delta_training.sh` now honors `ARTIFACTS` / `LOCAL_OUT` env vars so parallel cells don't race on `figures/sbi_multi/artifacts/`.

### Running the sweep

1. Merge `qsp-inference` `npe/per-param-calibration` → main and reinstall locally + rsync + reinstall on Delta.
2. `workflows/sweep/generate_configs.py` (already run — regenerate if grid changes).
3. `PY=/path/to/venv/bin/python bash workflows/sweep/run_sweep.sh`
4. Outputs in `figures/sbi_multi/sweep/`:
   - `runs/{tag}/` per cell (local_calibration.csv, recovery.png, posterior_samples.csv, …)
   - `delta_out/{tag}/` per cell (density_estimator.pt, learning_curve.csv, metrics.json)
   - `logs/train_{tag}.log`, `logs/analyze_{tag}.log`
   - `sweep_by_param.csv`, `sweep_summary.csv` (top-level)

Stage is serial (shares the processed-tensor cache — 2 unique keys across 12 cells, first hit ~4 min, rest cache-free). Train + analyze run 12 concurrent `run_delta_training.sh` / `sbi_runner` invocations; SLURM queues them; ControlMaster keeps SSH warm.

### Collation primary columns (`sweep_by_param.csv`)

`cell_tag, hidden_features, num_transforms, n_train_subsample, parameter, r2_global, r2_local, contraction_global, contraction_local, ks_pval_global, ks_pval_local, zscore_mean_local, zscore_std_local, coverage95_local, post_sd_log_local, is_miscal_local, is_identified_local`

Per-cell summary carries `n_identified_local`, `n_calibrated_local`, plus `n_newly_identified_vs_ref` / `n_lost_identified_vs_ref` / `n_newly_calibrated_vs_ref` / `n_broke_calibration_vs_ref` / `n_contraction_gain_0p1_vs_ref` computed against `ref_tag` (default: first row of `_tags.txt`, i.e. smallest cell).

---

## Sweep 1 completed (2026-04-20)

24 cells: `{128,256,512} × {5,9} × {10k,25k,50k,100k}`. Bugs hit + fixed during the run: multi-line `cmd=` in `run_sweep.sh` was eating CLI args (→ sbi_runner used defaults, 5000 sims); MaxSessions (~10) saturated on first 24-parallel fan-out (16 cells failed `Session open refused by peer`). Fixed both: driver uses bash arrays + `MAX_PARALLEL=6` throttle + `ONLY_TAGS` filter for retrying failures.

**Findings (24/24 collated in `figures/sbi_multi/sweep/sweep_summary.csv`):**

| sub | identified (mean, range) | calibrated | val_loss |
|---|---|---|---|
| 10k | 0.7 (0–2) | 142 | 194 |
| 25k | 5.0 (3–6) | 148 | 182 |
| 50k | 8.3 (7–9) | 153 | 173 |
| 100k | 8.3 (7–9) | 153 | 173 |

Data size dominates. 50k ≈ 100k because the joint-NaN-filter cap is ~48,880 survivors (54% of 100k). Capacity axes (width/depth) barely move the needle; high-capacity + low-data combinations OVERFIT (0 identified). **9 params total ever cross `contraction_local > 0.5`**, at most. Bottleneck is theta yield / parameter degeneracy, not network size.

Identified-when-enough-data: `k_M2_pol`, `k_cell_clear`, `k_C_CD8_exh`, `f_stroma_max`, `k_Mac_rec`, `APC0_cDC2_T`, `k_Th_pro_tumor`, `APC0_cDC1_T`, `k_MMP_M2`.

---

## Classifier-restricted prior (merged 2026-04-20, launch blocked)

Built to address the "yield ceiling" — 46% of prior draws fail `evolve_to_diagnosis`, so 100k sims → only 54k usable. Train a classifier on `(theta, is_valid_joint_across_scenarios)` from the existing pool, reject low-`p(valid)` thetas before simulating.

### Components (merged to main)

- **`qsp-inference`** — `compute_per_param_calibration` (PR #12), `RestrictionClassifier` + `train_restriction_classifier` + `sample_restricted` (PR #13). `scikit-learn` promoted to core dep.
- **`qsp-hpc-tools`** — PR #44 (theta_pool.py rejection-sampling against a classifier) + PR #45 (fix `_compute_config_hash` to include classifier bytes + threshold so restricted/unrestricted pools get distinct on-disk dirs).
- **`pdac-build`** (on `sweep/npe-training-grid` branch) — `workflows/restrict_prior_train.py` writes `cache/restriction_classifier/{classifier.pkl,metadata.json}`; `sbi_runner.py` CLI gains `--restriction-classifier-dir` / `--restriction-threshold`; passes `theta_pool_size=max(N_total,100k)` through to CppSimulator to avoid `IndexError` when `N_total > 100_000`. Also: parallel scenario fan-out in step 2 — scenario 1 serial (populates evolve cache), scenarios 2–N parallel via ThreadPoolExecutor.

### Classifier quality (CV AUC 0.989)

At τ=0.5: accept 54.8% of prior, 94.6% of accepted survive → 0.52 usable per prior draw (vs 0.54 baseline). At τ=0.8: accept 45%, 99% survive.

Needed sims for 50k usable: baseline 92k → τ=0.5 53k (**43% fewer sims**). Top drivers of failure: `k_stroma_support`, `f_stroma_max`, `k_C1_death`, `k_C1_growth`, `k_vas_growth`, `k_vas_decay`. Expected — all are evolve-to-diagnosis gating.

### Launch attempt died to lid-close — PICK UP HERE

Ran the first launch at 2026-04-20 02:45. Local theta-pool generation succeeded (110k × 177 accepted thetas at `cache/sbi_simulations/theta_pools/theta_pool_96eb89c0ae22759b_n110000_restricted.npy`). HPC pool dirs created with restricted config hashes: `d986ecc8`, `3e28df15`, `112b4dbb`, `2c632a12`. qsp_sim binary rebuilt on Rockfish at 02:46:17. Then user closed the laptop lid — ControlMaster to `hpc` died, subsequent SSH calls hung waiting for Duo re-auth, sbatch never submitted. **Not a bug**, just the laptop going to sleep.

The stuck process was killed, all prepared artifacts are intact. Relaunch should pick up instantly because the theta pool + HPC scenarios dirs already exist.

### Step-by-step relaunch

```
# 0. Sanity: ControlMaster to Rockfish alive + keyed, Duo push accepted
ssh hpc "squeue -u \$USER -o '%.10i %.14j %.8T %.10M' | head -5"

# 1. (Already done this session) Train classifier — skip unless retraining
#    python workflows/restrict_prior_train.py
#    → cache/restriction_classifier/{classifier.pkl,metadata.json}, CV AUC 0.989

# 2. LAUNCH the restricted 110k sim job. Use the pdac-build primary venv;
#    this worktree (sweep/npe-training-grid) has no .venv of its own.
#    Run from repo root (pdac-build-npe-sweep/).
/Users/joeleliason/Projects/pdac-build/.venv/bin/python -u workflows/sbi_runner.py \
  --cpp-jobs-per-chunk 400 --num-total-simulations 110000 \
  --cpp-branch cpp-sweep-binary-io \
  --restriction-classifier-dir cache/restriction_classifier \
  --restriction-threshold 0.5 \
  --cache-processed-tensors --stage-artifacts-only \
  --save-dir figures/sbi_multi/sweep/restricted_stage \
  2>&1 | tee figures/sbi_multi/sweep/restricted_stage/sim.log
```

Run with `run_in_background: true` + a Monitor on the log filtering for `^  --- Scenario|pool id:|HPC request|No pre-derived|submitting fresh|job_id|Submitted|Joint NaN filter|Saved processed bundle|STAGE-ARTIFACTS|Traceback|refused by peer`.

Expected flow (no changes needed to any code):

1. Classifier-restricted theta pool loads from disk cache (instant).
2. **Scenario 1 (`baseline_no_treatment`) runs sbatch synchronously** on Rockfish (~275 array tasks × ~400 sims each → 110k sims total). Populates the `evolve_cache` on HPC as it runs.
3. **Scenarios 2-4 (`clinical_progression`, `gvax_neoadjuvant_zheng2022`, `gvax_nivo_neoadjuvant_zheng2022`) launch in parallel** via `ThreadPoolExecutor` after scenario 1 completes. They submit their own sbatch arrays concurrently. Should hit the warm evolve cache so each per-sim is ~20× faster.
4. After all 4 scenarios download: joint NaN filter → ~100k survivors.
5. Processed bundle written to `cache/sbi_processed/..._restr2adbb9b075.pkl` (restriction-classifier-keyed — fixed 2026-04-20; see `_processed_cache_path` in `sbi_runner.py`).
6. Staged artifacts written to `figures/sbi_multi/sweep/restricted_stage/artifacts/`.
7. Script exits (stage-artifacts-only).

Wall time estimate: ~2-4 hours for the HPC sims + ~5 min for download + processing. Dominated by scenario 1.

### After the sims finish — sweep against the restricted pool

The existing `run_sweep.sh` driver doesn't know about the classifier. Two options:

- **Option A (quick)**: add `--restriction-classifier-dir cache/restriction_classifier --restriction-threshold 0.5` to both sbi_runner invocations in `workflows/sweep/run_sweep.sh` (the stage call at L56 and the analyze call at L127). Regenerate `workflows/sweep/configs/*.json` if the grid needs updating, otherwise reuse the 24-cell grid. Run with throttle: `MAX_PARALLEL=6 PY=/…/.venv/bin/python bash workflows/sweep/run_sweep.sh`.
- **Option B (cleaner)**: add a `restriction_classifier_dir` field to `grid.yaml`, have `generate_configs.py` emit it into the per-cell JSONs, and have `run_sweep.sh` read it out. ~20 line change across three files, but the grid spec becomes self-describing.

Either way, after the sweep completes, `sweep_by_param.csv` / `sweep_summary.csv` will show the identified-param distribution at the new effective training size of ~95k (up from 48k). If the 9-param ceiling rises, parameter identifiability really was data-starved. If it doesn't rise, the true bottleneck is observation degeneracy (same obs signature → different thetas) and next move is more / better observables or sequential SNPE.

### Known open issues / future work

- **Carry-over from unrestricted pool** — we decided against (the 54k existing valid sims are "wasted" by doing a fresh 100k restricted pool). If HPC cost matters, revisit Option 2 from the session (multi-pool support in sbi_runner) — ~60-80 lines in step 2 to concat two pools per scenario.
- **sbi-based truncated SNPE** — sequential rounds + restriction is the principled next step once we see what the single-round restricted gains. `workflows/sequential_sbi_workflow.py` is the existing skeleton.

### File map

- `cache/restriction_classifier/{classifier.pkl,metadata.json}` — trained classifier, CV AUC 0.989.
- `cache/sbi_simulations/theta_pools/theta_pool_96eb89c0ae22759b_n110000_restricted.npy` — rejection-sampled 110k pool ready for upload.
- `cache/sbi_simulations/multi_scenario_v4_all_scenarios_{d986ecc8,3e28df15,112b4dbb,2c632a12}_*` — empty pool dirs awaiting sim output.
- `workflows/restrict_prior_train.py` — retrains the classifier from the unrestricted pool's parquets. Run once per model_version or priors update.
- `workflows/restrict_prior_experiment.py` — standalone yield-diagnosis (threshold vs accept_frac vs survival table).
- `figures/sbi_multi/sweep/restricted_stage/sim.log` — 112-line log of the hung launch, useful for diffing against the next attempt.
