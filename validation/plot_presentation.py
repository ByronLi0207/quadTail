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


def reference_log10(q):
    a, b = 2.9, 3
    deficit = -math.expm1(-q * (b - a) / (2 * a * b))
    return (-q / (2 * b) + math.log1p(a * deficit / (b - a))) / math.log(10)


def render(rows, path, height):
    thresholds = [float(row["q"]) for row in rows]
    selected = thresholds.index(600)
    exact = log10_column(rows, "log_reference")
    package = log10_column(rows, "log_lower")
    farebrother = log10_column(rows, "farebrother_log")
    gap = farebrother[selected] - exact[selected]
    if not math.isfinite(gap) or gap <= 0:
        raise ValueError("The highlighted comparison needs a positive finite log gap.")

    row = rows[selected]
    target = float(row["rel_tol"])
    target_text = f"{target:.0e}".replace("e-0", "e-")
    methods = (("QuadTail", "log_lower"), ("native gx2", "default_ray_log"), ("BACH", "bach_log"))
    matched = []
    relative_errors = []
    for name, col in methods:
        if row[col] != "NA" and math.isfinite(float(row[col])):
            error = abs(math.expm1(float(row[col]) - float(row["log_reference"])))
            relative_errors.append(f"{name} {error:.2g}")
            if error < target:
                matched.append(name)
    title = (
        f"At q = 600, a 1e-12 absolute target leaves the tail estimate {gap:.0f} orders too high."
        if len(matched) == len(methods)
        else f"At q = 600, the closed-form upper tail is {math.exp(float(row['log_reference'])):.3g}."
    )
    fig, ax = new_figure(
        title,
        r"Upper-tail probability $P(Q > q)$ for $Q = 2.9 \chi^2_2 + 3 \chi^2_2$ with independent terms.",
        height_px=height, title_chars=47, subtitle_chars=100,
    )
    for text in fig.texts[:2]:
        text.set_fontsize(17)
    box = ax.get_position()
    ax.set_position((box.x0, box.y0 + 0.085, box.width, box.height - 0.085))
    style_axes(ax, grid_axis="y")
    ax.set(xlim=(0, 930), ylim=(-65, 1),
           xticks=(0, 150, 300, 450, 600, 750, 900),
           yticks=(-60, -45, -30, -15, 0))
    ax.set_xlabel(r"Threshold $q$", fontsize=12, color=COLORS["dek"], family=SANS)
    ax.set_ylabel(r"$\log_{10}$ upper-tail probability", fontsize=12, color=COLORS["dek"],
                  family=SANS)
    ax.tick_params(labelsize=11.5, colors=COLORS["dek"])
    curve = [i / 4 for i in range(3601)]
    ax.plot(curve, [reference_log10(q) for q in curve], color=COLORS["ink"], lw=1.8)
    ax.plot(thresholds, package, "o", color=COLORS["main"], markersize=3.6)
    ax.plot(thresholds, farebrother, "o", markersize=3.8, markerfacecolor="white",
            color=COLORS["muted"])

    x = thresholds[selected]
    low, high = exact[selected], farebrother[selected]
    ax.vlines(x, low, high, color=COLORS["neutral"], lw=1.2, zorder=1)
    for name, col in methods:
        if name in matched:
            ax.scatter([x], [float(row[col]) / math.log(10)], color=COLORS["main"], s=17,
                       zorder=4)
    ax.annotate(f"{', '.join(matched) or 'Closed form'}  {low:.2f}\n"
                f"within {target_text} relative error of the closed form", (x, low),
                xytext=(-8, -8), textcoords="offset points", ha="right", va="top",
                fontsize=11.5, color=COLORS["main"], family=SANS)
    ax.annotate(f"Farebrother  {high:.2f}\nAbsolute target 1e-12", (x, high),
                xytext=(0, 8), textcoords="offset points", ha="center",
                fontsize=11.5, color=COLORS["dek"], family=SANS)
    ax.annotate(f"{gap:.2f} orders apart", (x, (low + high) / 2),
                xytext=(8, 0), textcoords="offset points", va="center",
                fontsize=10.5, color=COLORS["dek"], family=SANS)
    ax.annotate("Closed form", (770, reference_log10(770)),
                xytext=(10, 5), textcoords="offset points",
                fontsize=10.5, color=COLORS["ink"], family=SANS)

    finish(
        fig,
        note="At q = 600, observed relative errors were " + ", ".join(relative_errors) + ".",
        source=SOURCE,
        credit="ByronLi0207/quadTail",
        path=path,
        footer_size=10,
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
