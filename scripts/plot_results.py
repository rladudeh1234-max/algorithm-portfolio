"""Rebuild the portfolio figures from the archived demo CSV and slide tables."""
import csv
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.ticker import FixedLocator, StrMethodFormatter

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "figures"
GREEN, ORANGE, NAVY = "#007465", "#ae4820", "#182f40"
plt.rcParams.update({
    "font.size": 11, "text.color": NAVY, "axes.labelcolor": NAVY,
    "xtick.color": NAVY, "ytick.color": NAVY, "axes.spines.top": False,
    "axes.spines.right": False, "axes.axisbelow": True, "savefig.facecolor": "white",
})


def read_data(name):
    with (ROOT / "data" / name).open(encoding="utf-8-sig", newline="") as source:
        return list(csv.DictReader(source))


def save(fig, name):
    OUT.mkdir(exist_ok=True)
    fig.savefig(OUT / name, dpi=160, bbox_inches="tight", pad_inches=0.16)
    plt.close(fig)


def small_demo():
    data = read_data("comparison_results.csv")
    fig, ax = plt.subplots(figsize=(7.2, 3.4), layout="constrained")
    for method, color, marker in [("Naive Greedy", ORANGE, "o"), ("De Bruijn Graph", GREEN, "s")]:
        rows = [row for row in data if row["algorithm"] == method]
        ax.plot([int(row["read_count"]) for row in rows],
                [float(row["time_ms"]) for row in rows],
                color=color, marker=marker, lw=2, label=method)
    ax.set(yscale="log", ylabel="Elapsed time (ms, log scale)", xlabel="Reads in the demo",
           xticks=[8, 18, 38], ylim=(1, 1000))
    ax.yaxis.set_major_formatter(StrMethodFormatter("{x:,.0f}"))
    ax.legend(frameon=False)
    ax.grid(axis="y", alpha=.22)
    save(fig, "demo.png")


def scaling():
    rows = read_data("scaling.csv")
    lengths = [int(r["length_bp"]) for r in rows]
    fig, ax = plt.subplots(figsize=(7.2, 3.6), layout="constrained")
    for key, label, color, marker in [("greedy", "Greedy overlap", ORANGE, "o"), ("dbg", "De Bruijn graph", GREEN, "s")]:
        ax.errorbar(lengths, [float(r[f"{key}_ms"]) for r in rows],
                    yerr=[float(r[f"{key}_sd_ms"]) for r in rows], capsize=4,
                    lw=2, color=color, marker=marker, label=label)
    ax.set(xscale="log", yscale="log", xlabel="Reference length (bp, log scale)",
           ylabel="Mean time (ms, log scale)", ylim=(1, 6500))
    ax.xaxis.set_major_locator(FixedLocator(lengths))
    ax.xaxis.set_major_formatter(StrMethodFormatter("{x:,.0f}"))
    ax.tick_params(axis="x", which="minor", bottom=False)
    ax.yaxis.set_major_formatter(StrMethodFormatter("{x:,.0f}"))
    ax.grid(axis="y", alpha=.22)
    ax.legend(frameon=False)
    save(fig, "scaling.png")


def repeats():
    rows = read_data("repeats.csv")
    methods = ["greedy", "k31", "k51", "k71", "k91"]
    values = [[int(r[m]) for r in rows] for m in methods]
    fig, ax = plt.subplots(figsize=(7.2, 3.15), layout="constrained")
    cmap = LinearSegmentedColormap.from_list("successes", ["#f0f4f5", "#81c8bd", "#006a60"])
    ax.imshow(values, aspect="auto", cmap=cmap, vmin=0, vmax=5)
    ax.set_xticks(range(len(rows)), [r["repeat_bp"] for r in rows])
    ax.set_yticks(range(5), ["Greedy", "DBG k = 31", "DBG k = 51", "DBG k = 71", "DBG k = 91"])
    ax.set_xlabel("Repeat length (bp)")
    for y, row in enumerate(values):
        for x, count in enumerate(row):
            ax.text(x, y, f"{count}/{rows[x]['trials']}", ha="center", va="center",
                    color="white" if count >= 4 else NAVY)
    ax.tick_params(length=0, pad=7)
    save(fig, "repeats.png")


def coverage():
    totals = defaultdict(lambda: [0, 0, 0])
    for row in read_data("coverage.csv"):
        entry = totals[int(row["coverage_x"])]
        for i, field in enumerate(["planned_each", "single_exact", "multi_exact"]):
            entry[i] += int(row[field])
    levels = sorted(totals)
    fig, ax = plt.subplots(figsize=(7.2, 3.5), layout="constrained")
    for col, label, color, offset in [(1, "Single-k", ORANGE, -.19), (2, "Multi-k", GREEN, .19)]:
        counts = [totals[level][col] for level in levels]
        bars = ax.bar([i + offset for i in range(len(levels))], counts, .35, color=color, label=label)
        ax.bar_label(bars, labels=[str(n) for n in counts], padding=3, fontsize=10)
    ax.set_xticks(range(len(levels)), [str(level) + "×" for level in levels])
    ax.set(xlabel="Nominal sequencing coverage", ylabel="Exact recoveries (out of 15)",
           ylim=(0, 15.5), yticks=[0, 5, 10, 15])
    ax.legend(frameon=False, ncols=2, loc="upper left")
    ax.grid(axis="y", alpha=.22)
    save(fig, "coverage.png")


if __name__ == "__main__":
    small_demo()
    scaling()
    repeats()
    coverage()
