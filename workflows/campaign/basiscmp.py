"""Two bases against each other, by principal angle. Does the span actually move?

A basis is only defined up to rotation within its own span, so comparing columns
of ``B`` entrywise says nothing: two decompositions of the same subspace can have
completely different columns. The question a fit cares about is whether the SPAN
changed, and principal angles are the coordinate-free way to ask.

The statistic to read is the overlap, ``||B_a' B_b||_F^2 / k``, which is the mean
squared cosine of the principal angles: 1.0 is the same subspace, 0.0 orthogonal.
The angle list says WHERE it moved -- a few large angles with the rest near zero
means the two agree except on a couple of directions, which is a different
situation from a uniform drift.

    python basiscmp.py basis_omega_k60_gated.npz basis_omega_k60.npz --k 20

Both files must decompose the same site over the same parameters. Paths are
relative to VPOP_DIR, or absolute.
"""
import argparse
from pathlib import Path

import numpy as np

import probe


def _load(p: Path):
    d = np.load(p, allow_pickle=True)
    B = np.asarray(d["B"], float)
    names = [str(x) for x in d["param_names"]]
    meta = {k: (d[k].item() if d[k].shape == () else d[k])
            for k in ("site", "at", "gated", "k") if k in d.files}
    return B, names, meta, np.asarray(d["singular_values"], float)


def run(pa: Path, pb: Path, k: int | None):
    Ba, na, ma, sa = _load(pa)
    Bb, nb, mb, sb = _load(pb)
    if na != nb:
        raise SystemExit("the two bases are over different parameters")
    # A file with no site predates --site, and everything basis.py wrote before
    # that was a mu basis. Treating the absence as a mismatch would refuse the
    # one comparison that matters: the production basis against a new one.
    sa_, sb_ = ma.get("site", "mu") or "mu", mb.get("site", "mu") or "mu"
    if sa_ != sb_:
        raise SystemExit("different sites (%s vs %s): these decompose different "
                         "sensitivities and their spans are not comparable"
                         % (sa_, sb_))
    kk = min(Ba.shape[1], Bb.shape[1]) if k is None else k
    if kk > min(Ba.shape[1], Bb.shape[1]):
        raise SystemExit("--k %d exceeds a basis's width (%d, %d)"
                         % (kk, Ba.shape[1], Bb.shape[1]))
    A, B = Ba[:, :kk], Bb[:, :kk]

    M = A.T @ B
    sv = np.linalg.svd(M, compute_uv=False)
    sv = np.clip(sv, -1.0, 1.0)
    ang = np.degrees(np.arccos(sv))
    overlap = float((sv ** 2).sum() / kk)

    print("\n=== %s  vs  %s   (site %s, k = %d) ==="
          % (pa.name, pb.name, ma.get("site"), kk))
    for tag, p_, m, s in ((" A", pa, ma, sa), (" B", pb, mb, sb)):
        print("   %s at %-12s gated=%-6s  sigma_1 %.4f"
              % (tag, m.get("at"), m.get("gated"), s[0]))
    print("   subspace overlap ||A'B||_F^2 / k = %.4f   (1 = same span)" % overlap)
    print("   principal angles, degrees: min %.2f  median %.2f  max %.2f"
          % (ang.min(), np.median(ang), ang.max()))
    print("   past 10/30/60 deg: %d / %d / %d of %d"
          % (int((ang > 10).sum()), int((ang > 30).sum()),
             int((ang > 60).sum()), kk))
    print("   largest angles: %s"
          % ", ".join("%.1f" % v for v in np.sort(ang)[::-1][:8]))

    # Nested overlap: if the disagreement is confined to the tail, the leading
    # directions still agree and a fit on the leading few is unaffected.
    print("\n   overlap by leading j, so a rotation confined to the tail shows:")
    print("   %6s %10s" % ("j", "overlap"))
    for j in (1, 2, 3, 5, 8, 12, 16, 20, 30, 40, kk):
        if j > kk:
            continue
        s = np.linalg.svd(A[:, :j].T @ B[:, :j], compute_uv=False)
        print("   %6d %10.4f" % (j, float((np.clip(s, -1, 1) ** 2).sum() / j)))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("basis_a")
    ap.add_argument("basis_b")
    ap.add_argument("--k", type=int, default=None)
    a = ap.parse_args()
    pa, pb = Path(a.basis_a), Path(a.basis_b)
    run(pa if pa.is_absolute() else probe.VPOP / a.basis_a,
        pb if pb.is_absolute() else probe.VPOP / a.basis_b, a.k)


if __name__ == "__main__":
    main()
