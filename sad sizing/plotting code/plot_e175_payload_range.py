"""Compare published, TASOPT, and semi-empirical E175 ISA payload-range data."""

from pathlib import Path

import matplotlib
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt


ROOT = Path(__file__).resolve().parents[1]
CSV_FILE = ROOT / "results/ISA/outputs/payload_range/e175_payload_range_comparison.csv"
IMAGE_FILE = ROOT / "results/ISA/images/payload_range/e175_validation_aiaa.png"

# Hard-coded range_nm and payload_lb from CSA/SAD/payload_range_results.csv.
SEMI_RANGE_NMI = [0.0, 973.3, 1949.35, 2257.593]
SEMI_PAYLOAD_LB = [22487.0, 22487.0, 14489.0, 0.0]
SEMI_BOW_LB = 47399.0  # Published E175 BOW; convert payload to BOW + payload.

WIDTH_IN = 345 / 72.27
width = 345 / 72.27
plt.rcParams["axes.prop_cycle"] = plt.cycler(color=plt.get_cmap("Dark2").colors)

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


set_aiaa_style()

def main():
    data = pd.read_csv(CSV_FILE)
    fig, ax = plt.subplots(figsize=(0.75 * WIDTH_IN, 0.75* 0.9 * WIDTH_IN))

    published = data[data["series_type"] == "published_reference"]
    ax.plot(
        published["range_nmi"], published["bow_plus_payload_lb"],
        "k--D", label="E175 reference data",
    )

    model = data[(data["series_type"] == "model") & (data["altitude_ft"] == 35000)]
    for (altitude_ft, mach), series in model.groupby(["altitude_ft", "mach"]):
        ax.plot(
            series["range_nmi"], series["bow_plus_payload_lb"], marker="o",
            label=f"TASOPT",
        )

    ax.plot(
        SEMI_RANGE_NMI, [SEMI_BOW_LB + payload for payload in SEMI_PAYLOAD_LB],
        linestyle="-.", marker="s", label="Semi-empirical",
    )
    ax.set(
        xlabel="Range (nmi)", ylabel="BOW + Payload (lb)",
        xlim=(0, None),
    )
    ax.set_ylim(45000, 75000)
    ax.yaxis.set_major_formatter("{x:,.0f}")
    ax.legend(loc="lower left")
    IMAGE_FILE.parent.mkdir(parents=True, exist_ok=True)
    plt.tight_layout()

    fig.savefig(IMAGE_FILE)
    fig.savefig(IMAGE_FILE.with_suffix(".pdf"))
    plt.close(fig)
    print(f"Saved: {IMAGE_FILE}")
    print(f"Saved: {IMAGE_FILE.with_suffix('.pdf')}")


if __name__ == "__main__":
    main()
