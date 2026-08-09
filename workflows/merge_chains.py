#!/usr/bin/env python
"""Combine per-chain npz files from vpop_fit_array.sbatch, and diagnose across them.

Each array task writes one chain. R-hat and the cross-chain effective sample size
are the only things that need all of them, so they are computed here rather than
in the fit, and the merged file has the same layout a single multi-chain run
would have written.

    python workflows/merge_chains.py $OUT --out $OUT/post.npz

Refuses a set whose provenance disagrees: chains fitted against different code,
different priors or different constants are not four chains of one posterior, and
pooling them would hide that behind a plausible R-hat.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

# Everything that is a property of the run rather than of the chain. A difference
# in any of these means the files are not draws from one posterior.
SHARED = ("param_names", "z_columns", "aux_order", "prior_mu_0", "prior_sd_1",
          "prior_omega_0", "prior_log_R_0", "prior_sigma_R", "prior_tau_s",
          "prior_tau_u", "prior_sigma_a", "prior_sigma_b")

# Provenance travels as {argv, flags: {...}, emulator_dir, pool_dir, pool_meta,
# git_*}. These have to agree across chains.
PROV_KEYS = ("emulator_dir", "pool_dir", "pool_meta",
             "git_pdac_build", "git_qsp_inference")
# Flags allowed to differ. The seed must, --out names the file, --chains is 1 in
# every task by construction. argv differs with them and is not compared.
FLAGS_MAY_DIFFER = {"seed", "out", "chains"}


def load(paths):
    out = []
    for p in paths:
        z = np.load(p, allow_pickle=True)
        out.append((p, z))
    return out


def check_shared(files):
    ref_path, ref = files[0][0], files[0][1]
    for path, z in files[1:]:
        for k in SHARED:
            if k not in ref and k not in z:
                continue
            a, b = ref[k], z[k]
            same = (a.shape == b.shape
                    and (np.array_equal(a, b) if a.dtype == object
                         else np.allclose(np.asarray(a, float),
                                          np.asarray(b, float),
                                          rtol=0, atol=0)))
            if not same:
                raise SystemExit(
                    f"{path.name} disagrees with {ref_path.name} on {k!r}. These "
                    f"are not chains of one posterior. Refit them against the "
                    f"same inputs, or merge them in separate groups."
                )
    provs = []
    for path, z in files:
        if "provenance" not in z:
            continue
        p = json.loads(str(z["provenance"]))
        comparable = {k: p.get(k) for k in PROV_KEYS}
        comparable["flags"] = {k: v for k, v in (p.get("flags") or {}).items()
                               if k not in FLAGS_MAY_DIFFER}
        provs.append((path, comparable, (p.get("flags") or {}).get("seed")))
    for path, p, _ in provs[1:]:
        if p != provs[0][1]:
            ref_p = provs[0][1]
            diff = sorted(k for k in set(p) | set(ref_p) if p.get(k) != ref_p.get(k))
            if "flags" in diff:
                diff.remove("flags")
                diff += sorted(
                    f"flags.{k}" for k in set(p["flags"]) | set(ref_p["flags"])
                    if p["flags"].get(k) != ref_p["flags"].get(k))
            raise SystemExit(
                f"{path.name} and {provs[0][0].name} differ on {diff}. "
                f"Refusing to pool them."
            )
    seeds = [s for _, _, s in provs]
    if seeds and len(seeds) != len(set(seeds)):
        raise SystemExit(
            f"repeated seed in {seeds}. Two chains from one seed are one chain "
            f"twice, and R-hat over them is meaningless."
        )


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("indir", type=Path, help="directory holding chain_*.npz")
    ap.add_argument("--out", type=Path, default=None)
    ap.add_argument("--glob", default="chain_*.npz")
    args = ap.parse_args()

    paths = sorted(args.indir.glob(args.glob))
    if not paths:
        raise SystemExit(f"no {args.glob} under {args.indir}")
    files = load(paths)
    print(f"{len(files)} chains from {args.indir}")
    check_shared(files)

    ref = files[0][1]
    names = list(ref["param_names"])
    sites = [k for k in ref.files
             if k not in SHARED and k != "provenance"]
    n = {k: files[0][1][k].shape[0] for k in sites}
    for path, z in files[1:]:
        for k in sites:
            if z[k].shape[0] != n[k]:
                raise SystemExit(
                    f"{path.name} has {z[k].shape[0]} draws of {k!r} against "
                    f"{n[k]}. Unequal chains cannot be stacked for R-hat; "
                    f"truncate them deliberately or refit."
                )

    from numpyro.diagnostics import print_summary

    by_chain = {k: np.stack([z[k] for _, z in files]) for k in sites}
    print(f"\n{len(files)} chains x {n[sites[0]]} draws, sites {sorted(sites)}\n")
    print_summary(by_chain, prob=0.9, group_by_chain=True)

    out = args.out or (args.indir / "post.npz")
    flat = {k: v.reshape(-1, *v.shape[2:]) for k, v in by_chain.items()}
    keep = {k: ref[k] for k in ref.files if k in SHARED or k == "provenance"}
    np.savez_compressed(out, n_chains=len(files), **keep, **flat)
    print(f"\n  {len(next(iter(flat.values())))} pooled draws -> {out}")


if __name__ == "__main__":
    main()
