import matplotlib.pyplot as plt

import pandas as pd

df = pd.read_csv("calibration_targets/vpop_marginal_targets.csv")

df["vals"] = df["values"].apply(lambda s: [float(x) for x in s.split(";")] if isinstance(s, str) else [])


def panel(ax, row):
    """Draw one observable's marginal as a quantile ladder.

    Thin line  = q10-q90, thick bar = q25-q75, tick = median, dots = the
    individual digitized patients (`real` rows only).

    All four are population quantiles, so panels are comparable across `kind`.
    Deliberately NOT using rep_ci95: for synthesized rows it is a population
    2.5-97.5 interval, but for real rows it is a confidence interval on the
    MEDIAN (the n=9 rows are exactly the 2nd/8th order statistics), so the two
    halves of the grid would be showing different quantities.
    """
    med = row["median"]  # not row.median -- that is the DataFrame method

    ax.hlines(0, row["q10"], row["q90"], lw=1, color="0.5")
    ax.hlines(0, row["q25"], row["q75"], lw=6, color="C0", alpha=0.45)
    ax.plot(med, 0, "|", ms=14, color="C0", mew=2)
    if row["vals"]:
        ax.plot(row["vals"], [0] * len(row["vals"]), "o", ms=4,
                color="C3", alpha=0.75, zorder=3)

    if row["q10"] > 0:
        ax.set_xscale("log")

    span = row["q90"] / row["q10"] if row["q10"] > 0 else float("nan")
    ax.set_title(
        f"{row['observable'][:44]}\n{row['kind']}  ·  n={row['n_published']}  ·  q90/q10={span:.1f}x",
        fontsize=7,
    )
    ax.set_yticks([])
    ax.set_ylim(-1, 1)
    ax.tick_params(labelsize=6)



fig, ax = plt.subplots(figsize=(5, 1.8))
panel(ax, df.iloc[0])
fig.tight_layout()
