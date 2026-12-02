"""Compare E175 and Phase 3 TASOPT planforms with their semi-empirical outlines."""

from pathlib import Path

import matplotlib
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

from plot_stickfigs import COLORS, WIDTH_IN, draw_aircraft
from plot_case_paths import result_root

ROOT = Path(__file__).resolve().parents[1]
TASOPT_FILE = ROOT / "results/ISA/outputs/stickfig_data/e175_stickfig.csv"
SEMI_FILE = ROOT / "data/semi_e175_oml.csv"
IMAGE_FILE = ROOT / "results/ISA/images/stickfig_data/e175_semi_empirical_comparison_aiaa.png"
PHASE3_RESULTS = result_root()
PHASE3_TASOPT_FILE = PHASE3_RESULTS / "outputs/stickfig_data/phase3_quicksave_stickfig.csv"
PHASE3_SEMI_FILE = ROOT / "data/semi_phase3_oml.csv"
PHASE3_IMAGE_FILE = PHASE3_RESULTS / "images/stickfig_data/phase3_semi_empirical_comparison_aiaa.png"

def set_aiaa_style():
    plt.rcParams.update({
        "text.usetex": True,
        "font.family": "serif",
        "font.size": 10,
        "axes.labelsize": 9,
        "axes.titlesize": 10,
        "xtick.labelsize": 7,
        "ytick.labelsize": 7,
        "legend.fontsize": 7,
        "lines.markersize": 3,
        "figure.autolayout": True,
        "savefig.dpi": 350,
        "axes.grid": True,
        "grid.linestyle": ":",
        "grid.linewidth": 0.4,
    })
    return plt


def plot_comparison(tasopt_file, semi_file, image_file, legend_above=False):
    semi = pd.read_csv(semi_file)
    fig, ax = plt.subplots(figsize=(WIDTH_IN, 0.9 * WIDTH_IN))
    draw_aircraft(ax, tasopt_file, COLORS[0])

    # Both CSVs use feet, with x longitudinal and y lateral; retain their geometry.
    for _, component in semi.groupby("component", sort=False):
        if "point" in component.columns:
            component = component.sort_values("point")
        ax.plot(
            component["x_ft"], component["y_ft"], color=COLORS[1],
            linestyle="--", linewidth=1, zorder=7,
        )

    ax.set(
        xlabel="Longitudinal position, $x$ (ft)",
        ylabel="Lateral position, $y$ (ft)",
        # title="E175 planform comparison",
    )
    ax.set_aspect("equal", adjustable="box")
    ax.margins(x=0.05, y=0.12)
    ax.legend(
        handles=[
            Line2D([], [], color=COLORS[0], lw=1.1, label="TASOPT"),
            Line2D([], [], color=COLORS[1], lw=1.1, ls="--", label="Semi-empirical"),
        ],
        loc="lower center" if legend_above else "lower left",
        bbox_to_anchor=(0.5, 1.02) if legend_above else None, frameon=False,
    )
    image_file.parent.mkdir(parents=True, exist_ok=True)
    plt.tight_layout()
    fig.savefig(image_file)
    fig.savefig(image_file.with_suffix(".pdf"))
    plt.close(fig)
    print(f"Saved: {image_file}")
    print(f"Saved: {image_file.with_suffix('.pdf')}")


def main():
    set_aiaa_style()
    plot_comparison(TASOPT_FILE, SEMI_FILE, IMAGE_FILE)
    plot_comparison(PHASE3_TASOPT_FILE, PHASE3_SEMI_FILE, PHASE3_IMAGE_FILE, legend_above=True)


if __name__ == "__main__":
    main()
