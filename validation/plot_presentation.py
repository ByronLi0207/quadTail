"""Render the README figure and cover from validation/demo_parity.csv."""

import csv
import math
from pathlib import Path

from figure_style import COLORS, SANS, finish, new_figure, style_axes

ROOT = Path(__file__).resolve().parent.parent
SOURCE = "validation/demo_parity.csv"


def log10_column(rows, name):
    return [float(row[name]) / math.log(10) if row[name] != "NA" else math.nan
            for row in rows]


def render(rows, path, height):
    thresholds = [float(row["q"]) for row in rows]
    selected = thresholds.index(600)
    exact = log10_column(rows, "log_reference")
    package = log10_column(rows, "log_lower")
    farebrother = log10_column(rows, "farebrother_log")
    gap = farebrother[selected] - exact[selected]
    if not math.isfinite(gap) or gap <= 0:
        raise ValueError("The highlighted comparison needs a positive finite log gap.")

    title = (f"At q = 600, Farebrother's estimate is {gap:.2f} "
             "orders of magnitude above the reference.")
    fig, ax = new_figure(
        title,
        r"$\log_{10}$ upper tail of $Q = 2.9 \chi^2_2 + 3 \chi^2_2$ at measured thresholds $q$",
        height_px=height, title_chars=47, subtitle_chars=95,
    )
    for text in fig.texts[:2]:
        text.set_fontsize(17)
    box = ax.get_position()
    ax.set_position((box.x0, box.y0 + 0.05, box.width, box.height - 0.05))
    style_axes(ax, grid_axis="y")
    ax.set(xlim=(0, 930), ylim=(-65, 1),
           xticks=(0, 150, 300, 450, 600, 750, 900),
           yticks=(-60, -45, -30, -15, 0))
    ax.set_xlabel("Threshold q", fontsize=11, color=COLORS["dek"], family=SANS)
    ax.set_ylabel(r"$\log_{10}$ upper-tail probability", fontsize=11, color=COLORS["dek"],
                  family=SANS)
    ax.tick_params(labelsize=10.5)
    ax.plot(thresholds, exact, color=COLORS["ink"], lw=1.4)
    ax.plot(thresholds, package, "o", color=COLORS["main"], markersize=3)
    ax.plot(thresholds, farebrother, "--o", markersize=3.25, markerfacecolor="white",
            lw=1, color=COLORS["muted"])

    x = thresholds[selected]
    low, high = exact[selected], farebrother[selected]
    ax.vlines(x, low, high, color=COLORS["neutral"], lw=1.2, zorder=1)
    ax.scatter([x], [low], color=COLORS["main"], s=17, zorder=4)
    ax.annotate(f"QuadTail and reference  {low:.2f}", (x, low),
                xytext=(-8, -8), textcoords="offset points", ha="right", va="top",
                fontsize=11, color=COLORS["main"], family=SANS)
    ax.annotate(f"Farebrother  {high:.2f}", (x, high),
                xytext=(0, 8), textcoords="offset points", ha="center",
                fontsize=11, color=COLORS["dek"], family=SANS)
    ax.annotate("q = 600", (x, (low + high) / 2),
                xytext=(8, 0), textcoords="offset points", va="center",
                fontsize=10.5, color=COLORS["dek"], family=SANS)

    finish(
        fig,
        note="Requested tolerances were absolute 1e-12 for Farebrother "
             "and relative truncation 1e-8 for QuadTail.",
        source=SOURCE,
        credit="ByronLi0207/quadTail",
        path=path,
    )


def main():
    with (ROOT / SOURCE).open(newline="") as handle:
        rows = [row for row in csv.DictReader(handle)
                if row["method"] == "joint" and int(row["max_terms"]) == 5000
                and float(row["q"]) <= 900]
    for file, height in (("hero.png", 960), ("cover.png", 1200)):
        render(rows, ROOT / "docs" / file, height)
    print("Rendered docs/hero.png and docs/cover.png using the shared figure template.")


if __name__ == "__main__":
    main()
