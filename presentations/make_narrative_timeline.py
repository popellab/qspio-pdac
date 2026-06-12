"""Generate the narrative-arc timeline figure for the 2026-06-09 lab meeting.

Six acts of the calibration story along a horizontal spine. Acts I-II (build +
scope-down) are muted; acts III-VI (anchor / structural-fix / detective / payoff)
are emphasized, matching the slide weighting.
"""
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

plt.rcParams.update({"font.family": "DejaVu Sans"})

# (title, date, one-liner, color, emphasized?)
ACTS = [
    ("Build big", "2025 – Feb '26",
     "Maximalist model:\nCAFs, NK, hypoxia,\nmetabolism, chemokines",
     "#9aa7b1", False),
    ("Scope down", "Feb – Mar '26",
     "Cut 4 mechanisms as\ntoo much for this model;\nSBI confirms they were\nunconstrained",
     "#7f8c9b", False),
    ("Anchor everything", "Mar '26",
     "Bench data per parameter;\nfinds values 50–280×\noff, wrong citations",
     "#2980b9", True),
    ("Structural fixes", "Apr '26",
     "Misfits were bugs, not\nbiology: missing drug,\n9.5× density bug,\ncollagen wall",
     "#1f6aa5", True),
    ("Diagnostics misled", "May '26",
     "Tools blamed the wrong\nthing; we built checks\non the checks",
     "#b9770e", True),
    ("The payoff", "Jun '26",
     "Hidden growth-rate\ncompensation, IL-2 in\npockets, accept the\nIL-10 miss",
     "#1e8449", True),
]

N = len(ACTS)
fig, ax = plt.subplots(figsize=(15.5, 6.2))
ax.set_xlim(0, N + 0.4)
ax.set_ylim(0, 10)
ax.axis("off")

# spine
y_spine = 5.0
ax.annotate("", xy=(N + 0.30, y_spine), xytext=(0.25, y_spine),
            arrowprops=dict(arrowstyle="-|>", lw=3, color="#34495e"))

xs = [i + 0.75 for i in range(N)]
for i, ((title, date, body, color, emph), x) in enumerate(zip(ACTS, xs)):
    above = (i % 2 == 0)
    # node marker
    ax.plot(x, y_spine, "o", ms=20 if emph else 14,
            color=color, mec="white", mew=2, zorder=5)
    ax.text(x, y_spine, "III IV V VI".split()[i - 2] if emph else "I II".split()[i],
            ha="center", va="center", color="white",
            fontsize=11 if emph else 9, fontweight="bold", zorder=6)

    box_y = 7.0 if above else 1.05
    txt_va = "bottom" if above else "top"
    # connector
    ax.plot([x, x], [y_spine, box_y + (1.55 if above else 0.0)],
            color=color, lw=1.4, ls="-", alpha=0.6, zorder=1)

    # card
    w, h = 0.92, 2.45
    by = box_y if above else box_y - h
    card = FancyBboxPatch((x - w / 2, by), w, h,
                          boxstyle="round,pad=0.04,rounding_size=0.10",
                          linewidth=1.6 if emph else 1.0,
                          edgecolor=color,
                          facecolor=color if emph else "white",
                          alpha=0.13 if emph else 1.0, zorder=2)
    ax.add_patch(card)
    tcol = "#1c2b36" if emph else "#7a8693"
    ax.text(x, by + h - 0.18, title, ha="center", va="top",
            fontsize=13 if emph else 11.5,
            fontweight="bold" if emph else "normal", color=color, zorder=3)
    ax.text(x, by + h - 0.62, date, ha="center", va="top",
            fontsize=8.5, style="italic", color="#7a8693", zorder=3)
    ax.text(x, by + h - 0.95, body, ha="center", va="top",
            fontsize=8.8, color=tcol, linespacing=1.25, zorder=3)

# through-line caption under the spine, spanning the emphasized acts
ax.text((xs[2] + xs[-1]) / 2, 4.05,
        "working rule:  trace it,  check whether the data can reach the target,  "
        "then fix the model, fix the data, or accept the gap",
        ha="center", va="center", fontsize=10.5, color="#34495e",
        fontstyle="italic",
        bbox=dict(boxstyle="round,pad=0.4", fc="#f4f6f7", ec="#cdd5db", lw=1))

plt.tight_layout()
out = "presentations/narrative_timeline.png"
fig.savefig(out, dpi=190, bbox_inches="tight", facecolor="white")
print("wrote", out)
