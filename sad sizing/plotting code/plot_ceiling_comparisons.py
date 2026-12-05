"""Compare saved atmosphere sweeps across latitudes and aircraft builds."""

from pathlib import Path
import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator, MultipleLocator, StrMethodFormatter, MultipleLocator

# ==============================================================================
# 1. PATHS & SWEEP SELECTIONS
# ==============================================================================
RESULTS_DIR = Path(__file__).resolve().parents[1] / "results"
OUTPUT_DIR = RESULTS_DIR / "comparisons"

LATITUDES = ("15N", "60N")

# Comment/uncomment conditions here; the subplot grid adjusts automatically.
CONDITIONS = (
    # ("ISA", "ISA"),
    ("mean", "Average"),
    ("hot", "Hot"),
    ("cold", "Cold"),
    # ("min_pressure", "min_p"),
    # ("max_pressure", "max_p"),
)

# ==============================================================================
# 2. FIGURE SIZING, AXES & TICKS (Edit visual styling here)
# ==============================================================================
PLOT_CONFIG = {
    # Dimensions
    "fig_width_in": 7.0,             # Full page width in inches (345/72.27 for 1-col)
    "row_height_in": 2.2,            # Height per subplot row in inches
    "max_cols": 3,                   # Max subplots per row before wrapping
    "colorbar_width_ratio": 0.045,   # Width of colorbar relative to one subplot
    "dpi": 350,

    # Contours & Colorbar
    "colormap": "viridis",
    "num_contour_levels": 13,
    "target_ceiling_ft": 41_000,
    "phase3_target_ceiling_ft": 65_000,
    "phase2_target_ceiling_ft": 61_000,

    # X-Axis (Mach)
    "x_label": "Mach",
    "x_tick_step": 0.05,             # Major tick interval
    "x_tick_format": "{x:.2f}",
    "x_tick_rotation": 0,
    "x_tick_fontsize": 7,

    # Y-Axis (Payload)
    "y_tick_max_bins": 6,            # Approximate number of y-axis ticks
    "y_tick_format": "{x:,.0f}",
    "y_tick_fontsize": 7,

    # Callout Boxes
    "callout_fontsize": 7,
    "marker_size": 3,
}

# ==============================================================================
# 3. AIRCRAFT BUILDS & OVERRIDES
# ==============================================================================
# Customize display titles, CSV filenames, and custom Y-axis limits per build.
BUILD_CONFIG = {
    "hybrid_no_interior": {
        "file_prefix": "e175_cfm56_no_interior",
        "title": "Phase I",
        "ylim_by_lat": {"60N": (0, 18000)},
    },
    "wing_optimized": {
        "file_prefix": "e175_cfm56_reduced_radius_composite_no_interior_wing_optimized",
        "title": "Phase II",
        "ylim_by_lat": {"15N": (0, 8000)},
    },
    "phase3": {
        "file_prefix": "phase3",
        "title": "Phase III",
        "ylim_by_lat": {"15N": (0, 3000)},
    },
}


# ==============================================================================
# 4. STYLING & DATA HELPERS
# ==============================================================================
def set_aiaa_style():
    """Configure Matplotlib defaults for AIAA publication formatting."""
    plt.rcParams.update({
        "text.usetex": True,
        "font.family": "serif",
        "font.size": 8,
        "axes.labelsize": 7,
        "axes.titlesize": 10,
        "legend.fontsize": 8,
        "savefig.dpi": PLOT_CONFIG["dpi"],
        "axes.grid": True,
        "grid.color": "0.85",
        "grid.linestyle": ":",
        "grid.linewidth": 0.4,
        "axes.spines.top": False,
        "axes.spines.right": False,
    })


def get_sweep_paths(latitude: str, build_key: str) -> list[Path]:
    """Return CSV file paths for all active conditions."""
    prefix = BUILD_CONFIG[build_key]["file_prefix"]
    filename = f"{prefix}_payload_mach_sweep.csv"
    paths = []
    for case, _ in CONDITIONS:
        base = RESULTS_DIR / "ISA" if case == "ISA" else RESULTS_DIR / latitude / case
        paths.append(base / "outputs" / "payload_mach" / filename)
    return paths


# ==============================================================================
# 5. PLOTTING & ANNOTATIONS
# ==============================================================================
def add_callout(ax, x: float, y: float, text: str, color: str = "red", above: bool = True):
    """Plot a data marker with an offset text label that stays inside the axes."""
    is_left_half = x <= np.mean(ax.get_xlim())
    label_style = dict(
        fontsize=PLOT_CONFIG["callout_fontsize"],
        color="black",
        bbox=dict(facecolor="white", edgecolor="none", pad=1.3, alpha=0.7),
    )

    ax.plot(
        x, y, "o",
        color=color,
        markersize=PLOT_CONFIG["marker_size"],
        markeredgecolor="white",
        markeredgewidth=0.4,
        zorder=5,
        clip_on=True,
    )
    ax.annotate(
        text,
        xy=(x, y),
        xytext=(6 if is_left_half else -6, 8 if above else -8),
        textcoords="offset points",
        ha="left" if is_left_half else "right",
        va="bottom" if above else "top",
        arrowprops=dict(arrowstyle="-", color="0.3", lw=0.5),
        annotation_clip=True,
        zorder=6,
        **label_style,
    )


def format_subplot_axes(ax, row: int, col: int, total_rows: int, title: str,
                        payload_col: str, mach_limits: tuple, y_limits: tuple, x_limits: tuple, x_tick_step: float):
    """Apply axis labels, limits, and tick formatting to a single subplot."""
    is_bottom_row = (row == total_rows - 1)
    is_left_col = (col == 0)

    y_label = "SO$_2$ payload (lb)" if payload_col == "so2_payload_lb" else "Payload (lb)"

    ax.set(
        title=title,
        ylabel=y_label if is_left_col else "",
        xlim=x_limits,
        ylim=y_limits,
        )
    ax.title.set_size(8)


    # X-axis ticks
    ax.xaxis.set_major_locator(MultipleLocator(x_tick_step))
    ax.xaxis.set_major_formatter(StrMethodFormatter(PLOT_CONFIG["x_tick_format"]))
    ax.tick_params(axis="x", labelsize=PLOT_CONFIG["x_tick_fontsize"], pad=3)
    plt.setp(
        ax.get_xticklabels(),
        rotation=PLOT_CONFIG["x_tick_rotation"],
        ha="right",
        rotation_mode="anchor",
    )

    # Y-axis ticks
    ax.yaxis.set_major_locator(MaxNLocator(nbins=PLOT_CONFIG["y_tick_max_bins"]))
    ax.yaxis.set_major_formatter(StrMethodFormatter(PLOT_CONFIG["y_tick_format"]))
    ax.tick_params(axis="y", labelsize=PLOT_CONFIG["y_tick_fontsize"])


def annotate_build_peaks(ax, data: pd.DataFrame, payload_col: str,
                         latitude: str, build_key: str):
    """Add build-specific peak altitude and target ceiling callouts."""
    y_min, y_max = ax.get_ylim()
    near_top_threshold = y_max - 0.05 * (y_max - y_min)

    if build_key == "hybrid_no_interior" and latitude == "60N":
        subset = data.loc[data[payload_col] == 2000]
        peak = subset.loc[subset["ceiling_ft"].idxmax()]

    elif build_key == "phase3":
        valid = data.loc[np.isfinite(data["ceiling_ft"])]
        if valid.empty:
            return

        # Callout 1: Max ceiling at heaviest valid payload
        at_max_load = valid.loc[valid[payload_col] == valid[payload_col].max()]
        loaded_peak = at_max_load.loc[at_max_load["ceiling_ft"].idxmax()]
        # add_callout(
        #     ax, loaded_peak["mach"], loaded_peak[payload_col],
        #     f"{loaded_peak['ceiling_ft']:,.0f} ft\nat {loaded_peak[payload_col]:,.0f} lb",
        #     color="black", above=False,
        # )

        # Callout 2: Overall (or 1000 lb reference) peak
        ref = valid.loc[valid[payload_col] == 1000] if latitude == "15N" else valid
        if ref.empty:
            return
        peak = ref.loc[ref["ceiling_ft"].idxmax()]

    else:
        peak = data.loc[data["ceiling_ft"].idxmax()]

    # Plot main peak callout
    px, py = peak["mach"], peak[payload_col]
    add_callout(ax, px, py, f"{peak['ceiling_ft']:,.0f} ft", above=(py < near_top_threshold))

    if build_key == "hybrid_no_interior":
        target_ft = PLOT_CONFIG["target_ceiling_ft"]
        candidates = data.loc[data["ceiling_ft"].between(target_ft, target_ft + 500)]
        if not candidates.empty:
            selected = candidates.sort_values([payload_col, "ceiling_ft"], ascending=[False, True]).iloc[0]
            add_callout(
                ax, selected["mach"], selected[payload_col],
                f"{selected[payload_col]:,.0f} lb\nat {selected['ceiling_ft']:,.0f} ft",
                color="black", above=False,
            )
    if build_key == "phase3":
        target_ft = PLOT_CONFIG["phase3_target_ceiling_ft"]
        candidates = data.loc[data["ceiling_ft"].between(target_ft, target_ft + 500)]
        if not candidates.empty:
            selected = candidates.sort_values([payload_col, "ceiling_ft"], ascending=[False, True]).iloc[0]
            add_callout(
                ax, selected["mach"], selected[payload_col],
                f"{selected[payload_col]:,.0f} lb\nat {selected['ceiling_ft']:,.0f} ft",
                color="black", above=False,
            )
    if build_key == "wing_optimized":
        target_ft = PLOT_CONFIG["phase2_target_ceiling_ft"]
        candidates = data.loc[data["ceiling_ft"].between(target_ft, target_ft + 500)]
        if not candidates.empty:
            selected = candidates.sort_values([payload_col, "ceiling_ft"], ascending=[False, True]).iloc[0]
            add_callout(
                ax, selected["mach"], selected[payload_col],
                f"{selected[payload_col]:,.0f} lb\nat {selected['ceiling_ft']:,.0f} ft",
                color="black", above=False,
            )


def plot_comparison(latitude: str, build_key: str):
    """Generate and save a multi-condition contour comparison figure."""
    frames = [pd.read_csv(p) for p in get_sweep_paths(latitude, build_key)]

    # Shared contour levels & x-limits across all subplots
    all_ceilings = np.concatenate([df["ceiling_ft"].to_numpy() for df in frames])
    #levels = np.linspace(np.nanmin(all_ceilings), np.nanmax(all_ceilings), PLOT_CONFIG["num_contour_levels"])
    levels = np.linspace(35000, 70001, 25)
    mach_limits = (min(df["mach"].min() for df in frames), max(df["mach"].max() for df in frames))

    # Dynamic grid layout based on number of active CONDITIONS
    n_plots = len(CONDITIONS)
    n_cols = min(PLOT_CONFIG["max_cols"], n_plots)
    n_rows = int(np.ceil(n_plots / n_cols))

    fig_height = n_rows * PLOT_CONFIG["row_height_in"]
    fig = plt.figure(figsize=(PLOT_CONFIG["fig_width_in"], fig_height), layout="constrained")

    width_ratios = [1] * n_cols + [PLOT_CONFIG["colorbar_width_ratio"]]
    grid = fig.add_gridspec(n_rows, n_cols + 1, width_ratios=width_ratios)

    build_title = BUILD_CONFIG[build_key].get("title", build_key.replace("_", " "))
    #fig.suptitle(f"{build_title} · {latitude.removesuffix('N')}°N")

    fig.supxlabel(PLOT_CONFIG["x_label"])

    contours = None
    for idx, (data, (_, cond_label)) in enumerate(zip(frames, CONDITIONS)):
        row, col = divmod(idx, n_cols)
        ax = fig.add_subplot(grid[row, col])

        payload_col = "so2_payload_lb" if "so2_payload_lb" in data else "payload_lb"
        ceiling_grid = data.pivot(index="mach", columns=payload_col, values="ceiling_ft")

        contours = ax.contourf(
            ceiling_grid.index.to_numpy(),
            ceiling_grid.columns.to_numpy(),
            np.ma.masked_invalid(ceiling_grid.to_numpy().T),
            levels=levels,
            cmap=PLOT_CONFIG["colormap"],
            corner_mask=True,
        )

        custom_ylim = BUILD_CONFIG[build_key].get("ylim_by_lat", {}).get(latitude)
        y_limits = custom_ylim if custom_ylim else (ceiling_grid.columns.min(), ceiling_grid.columns.max())

        if build_key == "phase3" and latitude == "15N":
            custom_xlim = (0.30, 0.55)
            custom_xtick_step = 0.05
        else:
            custom_xlim = (0.68, 0.82)
            custom_xtick_step = 0.04
        format_subplot_axes(
            ax, row, col, n_rows,
            title=f"{cond_label} day",
            payload_col=payload_col,
            mach_limits=mach_limits,
            y_limits=y_limits,
            x_limits=custom_xlim,
            x_tick_step=custom_xtick_step
        )
        annotate_build_peaks(ax, data, payload_col, latitude, build_key)
        
        if idx != 0:
            ax.set_ylabel("")
            ax.set_yticklabels([])
        
    # Shared Colorbar
    ticks = np.arange(35000, 70001, 5000)
    cbar = fig.colorbar(contours, ticks=ticks)
    cbar.set_label("Service ceiling (ft)")
    cbar.ax.yaxis.set_major_formatter(StrMethodFormatter("{x:,.0f}"))

    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    output_path = OUTPUT_DIR / f"service_ceiling__{latitude}__{build_key}.png"
    fig.savefig(output_path)
    plt.close(fig)
    print(f"Saved: {output_path}")


def main():
    set_aiaa_style()
    for latitude in LATITUDES:
        for build_key in BUILD_CONFIG:
            paths = get_sweep_paths(latitude, build_key)
            if all(p.is_file() for p in paths):
                plot_comparison(latitude, build_key)


if __name__ == "__main__":
    main()
