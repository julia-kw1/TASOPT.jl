"""Plot CFM56 ISA altitude versus Mach at constant full-throttle net thrust."""

from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from plot_payload_range import set_aiaa_style, width

ROOT = Path(__file__).resolve().parents[1]
CSV_FILE = ROOT / "results/ISA/outputs/summary/e175_cfm56_7b27_engine_deck.csv"
IMAGE_FILE = ROOT / "results/ISA/images/other/cfm56_constant_thrust_aiaa.png"
THRUST_LEVELS_LBF = [5000, 10000, 15000, 20000, 25000]  # Per engine.


def main():
    set_aiaa_style()
    data = pd.read_csv(CSV_FILE)
    data = data.loc[
        data["engine_model"].eq("CFM56-7B27")
        & np.isclose(data["isa_deviation_K"], 0)
        & np.isclose(data["throttle_command"], 1)
        & data["converged"].eq(True) & data["status"].eq("ok")
    ]
    grid = data.pivot(
        index="altitude_ft", columns="mach", values="net_thrust_lbf_per_engine"
    ).sort_index().sort_index(axis=1)
    if grid.empty or not np.isfinite(grid.to_numpy()).all():
        raise ValueError("Expected a complete, finite ISA full-throttle grid.")
    if not (np.diff(grid.to_numpy(), axis=0) < 0).all():
        raise ValueError("Thrust must decrease with altitude for interpolation.")

    mach = np.linspace(grid.columns.min(), grid.columns.max(), 401)
    altitude = grid.index.to_numpy()
    # Interpolate thrust across Mach, then invert each altitude profile.
    profiles = np.array([np.interp(mach, grid.columns, row)
                         for row in grid.to_numpy()])
    fig, ax = plt.subplots(figsize=(width, 0.74 * width))
    for thrust in THRUST_LEVELS_LBF:
        heights = [np.interp(thrust, profile[::-1], altitude[::-1],
                             left=np.nan, right=np.nan)
                   for profile in profiles.T]
        line, = ax.plot(mach, heights)
        valid = np.flatnonzero(np.isfinite(heights))
        if valid.size:
            i = valid[len(valid) // 2]
            ax.annotate(f"{thrust:,.0f} lbf/engine", (mach[i], heights[i]),
                        xytext=(0, 4), textcoords="offset points",
                        fontsize=7, color=line.get_color())

    ax.set(
        xlabel="Mach number", ylabel="Altitude (ft)",
        title="CFM56-7B27: ISA, 100% throttle",
        xlim=(mach.min(), mach.max()), ylim=(altitude.min(), altitude.max()),
    )
    ax.yaxis.set_major_formatter("{x:,.0f}")
    IMAGE_FILE.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(IMAGE_FILE)
    fig.savefig(IMAGE_FILE.with_suffix(".pdf"))
    plt.close(fig)
    print(f"Saved: {IMAGE_FILE}")
    print(f"Saved: {IMAGE_FILE.with_suffix('.pdf')}")


if __name__ == "__main__":
    main()
