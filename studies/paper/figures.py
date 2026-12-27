import pandas as pd, numpy as np, matplotlib.pyplot as plt
from benchmark import names

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10})
a = pd.read_csv("benchmark.csv").query("N==400").set_index("case")
data = (
    a.loc[["mean", "edge", "rate", "rankEdge", "drift", "cross"], names].values.T * 100
)
fig, ax = plt.subplots(figsize=(8, 3.95), layout="constrained")
ax.imshow(data, aspect="auto", cmap="Blues", vmin=0, vmax=105)
ax.set_xticks(
    range(6),
    [
        "Mean",
        "Coupling",
        "Rate",
        "Rank-one\ncoupling",
        "Same\nreporter",
        "Cross\nreporter",
    ],
)
ax.xaxis.tick_top()
ax.set_yticks(
    range(7),
    [
        "Linear interaction",
        "Random intercept",
        "Profile",
        "Direct slope",
        "Transfer",
        "Raw covariance",
        "CD-QTL",
    ],
)
for (i, j), v in np.ndenumerate(data):
    ax.text(
        j,
        i,
        f"{v:.1f}",
        ha="center",
        va="center",
        color="white" if v > 57 else "#112840",
    )
ax.axvline(3.5, color="white", lw=4)
ax.tick_params(length=0, pad=6)
ax.spines[:].set_visible(False)
fig.savefig("Benchmark.png", dpi=260)
b = pd.read_csv("external.csv")
fig, axes = plt.subplots(
    2, 1, figsize=(8, 3.75), layout="constrained", sharex=True, sharey=True
)
for j, (s, v) in enumerate(b.groupby("shift")):
    ax = axes[j]
    for name, color, label, dx in [
        ("RandomIntercept", "#466384", "Random intercept", -0.12),
        ("CDQTL", "#007465", "CD-QTL", 0.12),
    ]:
        ax.scatter(
            v["index"] + dx, -np.log10(v[name + "_q"]), label=label, c=color, s=29
        )
    ax.axhline(-np.log10(0.05), ls="--", lw=1, color="#a64b2c")
    ax.spines[["right", "top"]].set_visible(False)
    ax.set_ylabel("−log₁₀ q")
    ax.set_ylim(-0.1, 3.25)
    ax.text(
        0.01,
        0.88,
        ["Primary windows", "Shifted windows"][j],
        transform=ax.transAxes,
        weight="bold",
    )
axes[0].legend(
    ncol=2, loc="upper right", fontsize=9, frameon=False, bbox_to_anchor=(1, 1.12)
)
axes[1].set_xticks(range(1, 20))
axes[1].set_xlabel("Mouse autosome · one midpoint marker per chromosome")
fig.savefig("External.png", dpi=260)
