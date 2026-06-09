"""Posterior-overlay falsification of audit conflict scores (production run).

For two target pairs the misspecification audit flagged as conflicting
(Jacobian desired-correction cosine near -1), plot the actual posterior
predictive draws on the (target_a, target_b) plane. The real cloud shows the
targets are not in tension, which is the runbook's "falsify the score with a
trace overlay" step. No simulation: reads x_posterior_pred.npy directly.
"""
import json
import numpy as np
import matplotlib.pyplot as plt
from scipy.stats import pearsonr

RUN = "figures/sbi_fsyn_30k_maf"
names = json.load(open(f"{RUN}/artifacts/observable_names.json"))
X = np.load(f"{RUN}/artifacts/x_posterior_pred.npy")  # (n_draws, n_obs), valid-filtered


def col(name):
    return X[:, names.index(name)]


PANELS = [
    dict(
        a="gvax_nivo_neoadjuvant_zheng2022/tumor_fold_d21_gvax_nivo_mechanistic",
        b="gvax_nivo_neoadjuvant_zheng2022/caf_no_resolution_gvax_nivo_mechanistic",
        xlabel="tumor fold-change, day 21 (GVAX+nivo)",
        ylabel="CAF non-resolution (GVAX+nivo)",
        cosine=-1.00,
    ),
    dict(
        a="clinical_progression/ecm_concentration_stability_mechanistic",
        b="clinical_progression/exhaustion_worsens_untreated_mechanistic",
        xlabel="ECM stability (progression)",
        ylabel="CD8 exhaustion worsening",
        cosine=-0.51,
    ),
]

fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.5))
for ax, p in zip(axes, PANELS):
    x, y = col(p["a"]), col(p["b"])
    ok = np.isfinite(x) & np.isfinite(y)
    r = pearsonr(x[ok], y[ok])[0]
    ax.scatter(x[ok], y[ok], s=14, c="#2563eb", alpha=0.35, edgecolors="none")
    ax.set_xlabel(p["xlabel"], fontsize=11)
    ax.set_ylabel(p["ylabel"], fontsize=11)
    ax.tick_params(labelsize=9)
    ax.spines[["top", "right"]].set_visible(False)
    txt = (f"audit conflict score: cosine = {p['cosine']:+.2f}\n"
           f"actual posterior cloud:  r = {r:+.2f}")
    ax.text(0.04, 0.96, txt, transform=ax.transAxes, fontsize=10.5, va="top",
            bbox=dict(boxstyle="round,pad=0.5", fc="#f4f6f7", ec="#cdd5db", lw=1))

fig.suptitle("Flagged “conflicts”, overlaid on the real posterior draws",
             fontsize=14, fontweight="bold", color="#1a5276")
fig.tight_layout(rect=(0, 0, 1, 0.96))
out = "presentations/conflict_overlay.png"
fig.savefig(out, dpi=190, bbox_inches="tight", facecolor="white")
print("wrote", out)
