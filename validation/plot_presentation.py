"""Render the README figure from docs/demo-data.csv."""

import csv
import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager

ROOT = Path(__file__).resolve().parent.parent
SOURCE = "docs/demo-data.csv"
COLORS = {
    "ink": "#2a2a2a",
    "dek": "#565656",
    "muted": "#818181",
    "grid": "#d9d9d9",
    "main": "#006699",
    "neutral": "#b3b3b3",
}


def chart_font():
    # Register system fonts that matplotlib may miss, then pick a sans-serif face.
    directories = ("/System/Library/Fonts/Supplemental", "/Library/Fonts", "C:/Windows/Fonts",
                   "/usr/share/fonts/truetype/liberation", "/usr/share/fonts/truetype/msttcorefonts")
    filenames = ("Arial.ttf", "Arial Bold.ttf", "Arial Italic.ttf", "arial.ttf", "arialbd.ttf",
                 "LiberationSans-Regular.ttf", "LiberationSans-Bold.ttf")
    for directory in directories:
        for name in filenames:
            path = Path(directory) / name
            if path.is_file():
                try:
                    font_manager.fontManager.addfont(path)
                except (OSError, RuntimeError):
                    pass
    available = {font.name for font in font_manager.fontManager.ttflist}
    return next((name for name in ("Arial", "Liberation Sans") if name in available), "DejaVu Sans")


def log10_column(rows, name):
    return [float(row[name]) / math.log(10) if row[name] != "NA" else math.nan
            for row in rows]


def reference_log10(q):
    a, b = 2.9, 3
    deficit = -math.expm1(-q * (b - a) / (2 * a * b))
    return (-q / (2 * b) + math.log1p(a * deficit / (b - a))) / math.log(10)


def render(rows, path):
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
    for name, col in methods:
        if row[col] != "NA" and math.isfinite(float(row[col])):
            error = abs(math.expm1(float(row[col]) - float(row["log_reference"])))
            if error < target:
                matched.append(name)

    font = chart_font()
    fig = plt.figure(figsize=(8, 4), dpi=200, facecolor="white")
    ax = fig.add_axes([0.09, 0.255, 0.83, 0.648])
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.set(xlim=(0, 930), ylim=(-65, 1),
           xticks=(0, 150, 300, 450, 600, 750, 900),
           yticks=(-60, -45, -30, -15, 0))
    ax.set_axisbelow(True)
    ax.grid(False)
    ax.grid(axis="y", color=COLORS["grid"], lw=0.7, linestyle=(0, (2, 2)))
    ax.set_facecolor("white")
    ax.tick_params(length=0, labelsize=11.5, colors=COLORS["dek"])
    for label in ax.get_xticklabels() + ax.get_yticklabels():
        label.set_family(font)
    ax.set_xlabel(r"Threshold $q$", fontsize=12, color=COLORS["dek"], family=font)
    ax.set_ylabel(r"$\log_{10}$ upper-tail probability", fontsize=12, color=COLORS["dek"],
                  family=font)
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
                fontsize=11.5, color=COLORS["main"], family=font)
    ax.annotate(f"Farebrother  {high:.2f}\nAbsolute target 1e-12", (x, high),
                xytext=(0, 8), textcoords="offset points", ha="center",
                fontsize=11.5, color=COLORS["dek"], family=font)
    ax.annotate(f"{gap:.2f} orders apart", (x, (low + high) / 2),
                xytext=(8, 0), textcoords="offset points", va="center",
                fontsize=10.5, color=COLORS["dek"], family=font)
    ax.annotate("Closed form", (770, reference_log10(770)),
                xytext=(10, 5), textcoords="offset points",
                fontsize=10.5, color=COLORS["ink"], family=font)

    fig.canvas.draw()
    left = ax.get_tightbbox(fig.canvas.get_renderer()).x0 / fig.bbox.width
    if left < 0.07:
        pos = ax.get_position()
        overflow = 0.07 - left
        ax.set_position([pos.x0 + overflow, pos.y0, pos.width - overflow, pos.height])
    fig.savefig(path, dpi=fig.dpi, facecolor="white")
    plt.close(fig)


def main():
    with (ROOT / SOURCE).open(newline="") as handle:
        rows = [row for row in csv.DictReader(handle)
                if row["method"] == "joint" and int(row["max_terms"]) == 5000
                and float(row["q"]) <= 900]
    render(rows, ROOT / "docs" / "hero.png")
    print("Rendered docs/hero.png.")


if __name__ == "__main__":
    main()
