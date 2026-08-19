"""Which coordinates of a fit are still unconverged, by name.

Split R-hat and n_eff per parameter for ``mu`` and ``omega``, worst first, with
how far each has moved from its prior centre. The shift separates two things a
bare R-hat cannot: a coordinate the corpus never constrained sits at its prior
and its chains disagree about a prior draw, while one that has moved and still
disagrees is being pulled somewhere the sampler cannot follow.

    python worst_coords.py fixs_08e/c1 [more dirs ...]

Paths are relative to VPOP_DIR, or absolute.
"""
import argparse
from pathlib import Path

import numpy as np

import probe


def report(fit_dir: Path, top: int = 12, thresh: float = 1.3):
    from numpyro.diagnostics import effective_sample_size, split_gelman_rubin

    ps = sorted(fit_dir.glob("chain_*.npz"))
    if len(ps) < 2:
        raise SystemExit("%s: need at least 2 chains, found %d" % (fit_dir, len(ps)))
    cs = [np.load(p, allow_pickle=True) for p in ps]
    names = [str(n) for n in np.asarray(cs[0]["param_names"])]

    print("\n=== %s, %d chains ===" % (fit_dir.name, len(ps)))
    for site in ("mu", "omega"):
        if site not in cs[0].files:
            continue
        x = np.stack([np.asarray(c[site], float) for c in cs])
        rh = np.asarray(split_gelman_rubin(x), float).ravel()
        ne = np.asarray(effective_sample_size(x), float).ravel()
        flat = x.reshape(-1, x.shape[-1])
        key = "prior_%s_0" % site
        p0 = np.asarray(cs[0][key], float) if key in cs[0].files else None

        print("  %s: %d of %d past rhat %.2f" % (site, int((rh > thresh).sum()),
                                                 len(rh), thresh))
        print("    %-42s %7s %7s %9s %9s"
              % ("parameter", "rhat", "neff", "post sd", "shift"))
        order = np.argsort(-rh)[:top]
        for j in order:
            shift = abs(flat[:, j].mean() - p0[j]) if p0 is not None else np.nan
            print("    %-42s %7.3f %7.1f %9.4f %9.4f"
                  % (names[j][:42], rh[j], ne[j], flat[:, j].std(), shift))
        if p0 is not None:
            sh = np.abs(flat.mean(axis=0) - p0)
            print("    median |shift|: worst %d %.4f, all %.4f"
                  % (len(order), np.median(sh[order]), np.median(sh)))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("dirs", nargs="+", type=Path)
    ap.add_argument("--top", type=int, default=12)
    ap.add_argument("--thresh", type=float, default=1.3)
    a = ap.parse_args()
    for d in a.dirs:
        report(d if d.is_absolute() else probe.VPOP / d, a.top, a.thresh)
