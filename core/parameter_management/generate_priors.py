#!/usr/bin/env python3
"""
Build pooled prior draws for a parameter from study YAMLs using inverse-variance weighted pooling.

Usage:
  python generate_priors.py \
      --param gamma_T_aCTLA4 \
      --yaml_dir ./llm-workflows/to-review/PDAC/gamma_T_aCTLA4 \
      --out_dir ./llm-workflows/to-review/PDAC/gamma_T_aCTLA4 \
      --total_draws 200000

Requirements:
  - Python: pyyaml, numpy, scipy (for .mat file generation)
  - R installed with Rscript on PATH

Notes:
  - Expects YAMLs with parameter_name matching --param and required pooling metadata:
    * parameter_estimates.derivation_process.location_and_uncertainty_derivation_code (R code)
    * parameter_estimates.link_function (identity/log/logit)  
    * parameter_estimates.link_sd (or computed from draws)
    * parameter_estimates.context_weight (or derived from quality_metrics)
  - R code should create variable 'draws' (preferred) or 'theta_draws' with parameter samples
  - Skips studies missing required metadata with warnings
  - Outputs prior.npz (Python), prior.mat (MATLAB), and prior_metadata.yaml files
"""

import argparse
import subprocess
import sys
import tempfile
from datetime import datetime
from pathlib import Path
from typing import Dict, Any, List, Tuple

import numpy as np
import yaml

try:
    from scipy.io import savemat
    HAS_SCIPY = True
except ImportError:
    HAS_SCIPY = False

QUALITY_MAP = {"HIGH": 1.0, "MEDIUM": 0.8, "LOW": 0.6}

def logit(x, eps=1e-6):
    x = np.clip(x, eps, 1 - eps)
    return np.log(x / (1 - x))

def link_apply(theta: np.ndarray, link: str, eps=1e-6):
    if link == "identity":
        return theta
    if link == "log":
        return np.log(np.clip(theta, eps, np.inf))
    if link == "logit":
        return logit(theta, eps=eps)
    raise ValueError(f"Unsupported link_function '{link}'. Use identity|log|logit.")

def slugify(name: str) -> str:
    return "".join(c if c.isalnum() else "_" for c in name).strip("_").lower()

def read_yaml(path: Path) -> Dict[str, Any]:
    with open(path, "r", encoding="utf-8") as f:
        return yaml.safe_load(f)

def derive_context_weight(meta: Dict[str, Any]) -> float:
    pe = meta.get("parameter_estimates", {}) or {}
    cw = pe.get("context_weight")
    if isinstance(cw, (int, float)) and cw > 0:
        return float(cw)
    qm = meta.get("quality_metrics", {}) or {}
    oq = QUALITY_MAP.get(str(qm.get("overall_quality", "")).upper(), None)
    rt = QUALITY_MAP.get(str(qm.get("relevance_to_target", "")).upper(), None)
    if oq is not None and rt is not None:
        return float(oq * rt)
    return 1.0

def extract_r_code(meta: Dict[str, Any]) -> str:
    pe = meta.get("parameter_estimates", {}) or {}
    dp = pe.get("derivation_process", {}) or {}
    code = dp.get("location_and_uncertainty_derivation_code", "")
    # Strip markdown fences if present
    code = code.strip()
    if code.startswith("```"):
        # remove first fence
        code = code.split("```", 2)
        if len(code) >= 3:
            # middle part is code
            return code[1].split("\n", 1)[-1] if code[1].startswith("r") else code[1]
    return code

def run_r_and_dump_draws(r_code: str, param_name: str, out_csv: Path) -> None:
    """
    Run the study R code and extract parameter draws, writing to CSV.
    
    Search priority for parameter samples:
      1. 'draws' variable (preferred)
      2. 'theta_draws' variable  
      3. Variable matching parameter name
      4. Common fallbacks: 'param_draws', 'theta'
      5. Longest numeric vector as last resort
    
    Writes CSV with single column 'theta' containing the parameter samples.
    """
    # R harness that appends to the user code
    harness = f"""
    # ---- Begin user code ----
    {r_code}

    # ---- Harvest draws ----
    get_numeric_candidates <- function() {{
      objs <- ls(envir=.GlobalEnv)
      nums <- c()
      for (nm in objs) {{
        obj <- get(nm, envir=.GlobalEnv)
        if (is.numeric(obj) && is.vector(obj) && length(obj) >= 100) {{
          nums <- c(nums, nm)
        }}
      }}
      nums
    }}

    choose_draws <- function(param_name) {{
      # try draws first, then theta_draws
      if (exists("draws")) return(draws)
      if (exists("theta_draws")) return(theta_draws)
      # try exact param_name variations
      cand_names <- c(param_name, gsub("[^A-Za-z0-9]", "", param_name),
                      tolower(param_name), toupper(param_name))
      for (nm in cand_names) {{
        if (exists(nm, envir=.GlobalEnv)) {{
          obj <- get(nm, envir=.GlobalEnv)
          if (is.numeric(obj) && is.vector(obj) && length(obj) >= 100) return(obj)
        }}
      }}
      # common fallbacks used in our metadata (removed gamma as fallback)
      for (nm in c("param_draws","theta")) {{
        if (exists(nm, envir=.GlobalEnv)) {{
          obj <- get(nm, envir=.GlobalEnv)
          if (is.numeric(obj) && is.vector(obj) && length(obj) >= 100) return(obj)
        }}
      }}
      # pick the longest numeric vector
      cands <- get_numeric_candidates()
      if (length(cands) == 0) stop("No numeric vector of length >= 100 found for draws.")
      lens <- vapply(cands, function(nm) length(get(nm, envir=.GlobalEnv)), numeric(1))
      get(cands[which.max(lens)], envir=.GlobalEnv)
    }}

    draws <- choose_draws("{param_name}")
    draws <- as.numeric(draws)
    if (any(!is.finite(draws))) {{
      draws <- draws[is.finite(draws)]
    }}
    if (length(draws) < 100) stop("Too few draws after filtering.")

    # write to CSV path passed by Python
    out_path <- "{out_csv.as_posix().replace("\\\\","/")}"
    dir.create(dirname(out_path), showWarnings = FALSE, recursive = TRUE)
    write.table(data.frame(theta=draws), file=out_path, sep=",", row.names=FALSE, col.names=TRUE)
    """
    with tempfile.TemporaryDirectory() as td:
        r_file = Path(td) / "run_study.R"
        r_file.write_text(harness, encoding="utf-8")
        cmd = ["Rscript", "--vanilla", str(r_file)]
        try:
            subprocess.run(cmd, check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        except subprocess.CalledProcessError as e:
            sys.stderr.write("R execution failed:\n")
            sys.stderr.write(e.stderr.decode("utf-8", errors="ignore"))
            raise

def compute_link_sd_from_draws(theta: np.ndarray, link: str) -> float:
    z = link_apply(theta, link)
    # Use population SD of distribution (ddof=1 for sample SD ok)
    return float(np.std(z, ddof=1))

def generate_prior_metadata(args, pooled: np.ndarray, per_study: list, out_dir: Path) -> Path:
    """Generate simple YAML metadata file with prior median and basic info."""
    
    # Extract units from first available YAML (they should be consistent)
    units = "dimensionless"  # default fallback
    for study in per_study:
        try:
            with open(study['source_path'], 'r') as f:
                source_yaml = yaml.safe_load(f)
            if source_yaml and 'parameter_units' in source_yaml:
                units = source_yaml['parameter_units']
                break
        except Exception:
            continue
    
    # Infer cancer type from path
    cancer_type = "unknown"
    try:
        # Path like: llm-workflows/to-review/PDAC/param_name/
        path_parts = Path(args.out_dir).parts
        if 'to-review' in path_parts:
            cancer_idx = path_parts.index('to-review')
            if cancer_idx + 1 < len(path_parts):
                cancer_type = path_parts[cancer_idx + 1]
    except Exception:
        pass
    
    prior_metadata = {
        'parameter_name': args.param,
        'parameter_units': units,
        'prior_median': float(np.median(pooled)),
        'prior_statistics': {
            'mean': float(np.mean(pooled)),
            'std': float(np.std(pooled)),
            'q25': float(np.percentile(pooled, 25)),
            'q75': float(np.percentile(pooled, 75)),
            'n_samples': int(len(pooled))
        },
        'generation_info': {
            'cancer_type': cancer_type,
            'generated_date': datetime.now().isoformat(),
            'source_studies': len(per_study),
            'pooling_method': 'inverse_variance_weighted'
        }
    }
    
    # Save prior metadata as YAML
    prior_meta_path = out_dir / "prior_metadata.yaml"
    with open(prior_meta_path, 'w') as f:
        yaml.dump(prior_metadata, f, default_flow_style=False)
    
    return prior_meta_path

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--param", required=True, help="Parameter name to pool (matches YAML parameter_name).")
    ap.add_argument("--yaml_dir", required=True, help="Directory containing study YAML files.")
    ap.add_argument("--out_dir", required=True, help="Directory to write pooled priors.")
    ap.add_argument("--total_draws", type=int, default=200_000, help="Total pooled draws.")
    ap.add_argument("--tau", type=float, default=0.0, help="Between-study variance bump on link scale (tau^2 added in denominator).")
    ap.add_argument("--seed", type=int, default=123, help="Random seed.")
    args = ap.parse_args()

    rng = np.random.default_rng(args.seed)
    yaml_dir = Path(args.yaml_dir)
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    # Collect study YAMLs for this parameter
    metas: List[Tuple[str, Dict[str, Any], Path]] = []
    for path in sorted(yaml_dir.glob("**/*.y*ml")):
        try:
            meta = read_yaml(path)
        except Exception:
            continue
        if not isinstance(meta, dict):
            continue
        if str(meta.get("parameter_name", "")).strip() != args.param:
            continue
        metas.append((path.stem, meta, path))

    if not metas:
        print(f"No YAMLs found for parameter_name='{args.param}' in {yaml_dir}", file=sys.stderr)
        sys.exit(1)

    # Prepare per-study draws and weights
    per_study = []
    for stem, meta, path in metas:
        study_id = stem
        pe = meta.get("parameter_estimates", {}) or {}
        link = pe.get("link_function", "identity")
        if link not in ("identity", "log", "logit"):
            raise ValueError(f"{study_id}: unsupported link_function '{link}' (use identity|log|logit).")

        context = derive_context_weight(meta)
        # Check for required metadata - skip if missing
        r_code = extract_r_code(meta)
        if not r_code:
            print(f"  Warning: {study_id} missing derivation R code, skipping", file=sys.stderr)
            continue
            
        # Check for pooling metadata
        link_sd = pe.get("link_sd", None)
        if link_sd is None:
            # We'll compute it from draws, but need link_function
            if not pe.get("link_function"):
                print(f"  Warning: {study_id} missing link_function, skipping", file=sys.stderr)
                continue
        
        # Use temp directory for per-study draws (not saved to output)
        try:
            with tempfile.TemporaryDirectory() as tmp_dir:
                draws_csv = Path(tmp_dir) / f"{study_id}.csv"
                run_r_and_dump_draws(r_code, args.param, draws_csv)
                theta = np.loadtxt(draws_csv, delimiter=",", skiprows=1)  # column header 'theta'
                if theta.ndim > 1:
                    theta = theta[:, 0]
                
                # Compute link_sd if not provided
                if link_sd is None:
                    link_sd = compute_link_sd_from_draws(theta, link)
                link_sd = float(link_sd)
                if not (np.isfinite(link_sd) and link_sd > 0):
                    print(f"  Warning: {study_id} invalid link_sd={link_sd}, skipping", file=sys.stderr)
                    continue

                per_study.append({
                    "study_id": study_id,
                    "link": link,
                    "context_weight": float(context),
                    "link_sd": link_sd,
                    "theta": theta,  # original-scale draws
                    "n_draws": int(theta.size),
                    "source_path": str(path)
                })
        except Exception as e:
            print(f"  Warning: {study_id} failed to process: {e}", file=sys.stderr)
            continue

    # Check if we have any studies with valid metadata
    if not per_study:
        print(f"No studies found with required pooling metadata for '{args.param}'", file=sys.stderr)
        sys.exit(1)
    
    # Compute precision × context weights with optional tau^2 bump
    tau2 = float(args.tau)
    numerators = []
    for s in per_study:
        numerators.append(s["context_weight"] / (s["link_sd"]**2 + tau2))
    numerators = np.array(numerators, dtype=float)
    if not np.all(np.isfinite(numerators)) or np.sum(numerators) <= 0:
        print(f"Invalid weights computed for '{args.param}'", file=sys.stderr)
        sys.exit(1)
    weights = numerators / numerators.sum()
    for s, w in zip(per_study, weights):
        s["weight"] = float(w)

    # Allocate pooled draws
    total = int(args.total_draws)
    Li = np.floor(weights * total).astype(int)
    # Ensure at least 1 draw per study and fix rounding
    Li = np.maximum(Li, 1)
    shortfall = total - Li.sum()
    # distribute remainder by descending fractional parts
    frac = (weights * total) - np.floor(weights * total)
    order = np.argsort(frac)[::-1]
    i = 0
    while shortfall > 0:
        Li[order[i % len(order)]] += 1
        shortfall -= 1
        i += 1

    # Resample from each study and pool
    pooled_list = []
    for s, n_take in zip(per_study, Li):
        idx = rng.integers(0, s["theta"].size, size=n_take)
        pooled_list.append(s["theta"][idx])
    pooled = np.concatenate(pooled_list, axis=0)
    rng.shuffle(pooled)

    # Write prior.npz and metadata YAML in the same directory as YAML files
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    
    # Save both .npz (for Python) and .mat (for MATLAB) files
    prior_npz = out_dir / "prior.npz"
    np.savez(prior_npz, samples=pooled)
    
    prior_mat = out_dir / "prior.mat"
    if HAS_SCIPY:
        # Save for MATLAB with simple structure
        savemat(prior_mat, {'samples': pooled}, oned_as='column')
        print(f"Saved prior.mat: {prior_mat}")
    else:
        print("Warning: scipy not available, skipping .mat file generation")

    # Generate prior metadata YAML
    metadata_path = generate_prior_metadata(args, pooled, per_study, out_dir)

    # Console report
    print(f"[OK] Built pooled prior for '{args.param}'")
    for s in per_study:
        print(f"  - {s['study_id']}: weight={s['weight']:.3f}, link_sd={s['link_sd']:.3f}, context={s['context_weight']:.2f}, draws={s['n_draws']}")
    print(f"Saved prior.npz: {prior_npz}")
    print(f"Saved metadata: {metadata_path}")

if __name__ == "__main__":
    main()
