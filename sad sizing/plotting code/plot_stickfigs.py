"""Plot stick figure CSVs for the selected ISA, 15N, or 60N atmosphere case."""

from collections import defaultdict
from pathlib import Path

from plot_case_paths import result_root, select_result_root
import csv

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.path import Path as MplPath


# Choose "individual", "comparison", or "both".
PLOT_MODE = "comparison"

# None selects every case CSV plus the six models reused from ISA.
# Otherwise list file stems without the trailing "_stickfig.csv".
# MODEL_STEMS = None
MODEL_STEMS = ["e175_cfm56_reduced_radius_composite_no_interior_wing_optimized", "e175"]

# These models retain their ISA geometry in latitude cases.
ISA_MODEL_STEMS = (
    "e175", "b737_cfm56_donor", "e175_cfm56", "e175_cfm56_no_interior",
    "e175_cfm56_composite", "e175_cfm56_composite_no_interior",
)

# Short names make the comparison legend easier to read. Add names as needed.
DISPLAY_NAMES = {
    "b737_cfm56_donor": "B737 donor",
    "e175": "E175",
    "e175_cfm56": "CFM56",
    "e175_cfm56_no_interior": "CFM56, no interior",
    "e175_cfm56_composite": "CFM56, composite",
    "e175_cfm56_composite_no_interior": "CFM56, composite, no interior",
    "e175_cfm56_reduced_radius_no_interior": "Reduced radius",
    "e175_cfm56_reduced_radius_composite_no_interior": "Reduced Radius, Composite",
    "e175_cfm56_reduced_radius_composite_no_interior_wing_optimized": "Optimized Airframe",
}
SHOW_POINTS = False  # Draw seat markers.
SHOW_STABILITY_MARKERS = False  # Show NP and forward/aft CG markers.
SHOW_STABILITY_INFO = False  # Include CG %MAC and SM in the legend.
STABILITY_MARKER_COLOR = "#2166AC"
SAVE_PDF = False     # Also save vector PDF figures for a paper.


ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = result_root() / "outputs" / "stickfig_data"
IMAGE_DIR = result_root() / "images" / "stickfig_data"
STICKFIG_SUFFIX = "_stickfig.csv"
WIDTH_IN = 345 / 72.27  # AIAA single-column width.
COLORS = plt.get_cmap("Dark2").colors


def set_aiaa_style():
    plt.rcParams.update({
        "text.usetex": False,
        "font.family": "serif",
        "font.size": 10,
        "axes.labelsize": 9,
        "axes.titlesize": 10,
        "xtick.labelsize": 7,
        "ytick.labelsize": 7,
        "legend.fontsize": 8,
        "figure.autolayout": True,
        "savefig.dpi": 350,
        "axes.grid": True,
        "grid.color": "0.85",
        "grid.linestyle": ":",
        "grid.linewidth": 0.4,
        "axes.spines.top": False,
        "axes.spines.right": False,
    })


def selected_files():
    isa_data_dir = result_root("ISA") / "outputs" / "stickfig_data"
    if MODEL_STEMS is None:
        stems = {path.name.removesuffix(STICKFIG_SUFFIX)
                 for path in DATA_DIR.glob(f"*{STICKFIG_SUFFIX}")}
        stems.update(stem for stem in ISA_MODEL_STEMS
                     if (isa_data_dir / f"{stem}{STICKFIG_SUFFIX}").is_file())
        stems = sorted(stems)
    else:
        stems = MODEL_STEMS
    files = []
    for stem in stems:
        path = DATA_DIR / f"{stem}{STICKFIG_SUFFIX}"
        if not path.is_file() and stem in ISA_MODEL_STEMS:
            path = isa_data_dir / path.name
        files.append(path)
    missing = [path for path in files if not path.is_file()]
    if missing:
        raise FileNotFoundError("Missing stick figure CSV(s): " + ", ".join(map(str, missing))
                                + ". Export them using RUN_STICKFIGURES and STICKFIG_MODELS "
                                "in run_sad_sizing.jl for the corresponding case.")
    if not files:
        raise FileNotFoundError(f"No stick figure CSVs found in {DATA_DIR}")
    return files


def read_series(csv_file):
    series = defaultdict(list)
    components = {}
    mean_aero_chord_ft = None
    with csv_file.open(newline="", encoding="utf-8") as source:
        for row in csv.DictReader(source):
            if "component" not in row or "mean_aero_chord_ft" not in row:
                raise ValueError(f"Regenerate {csv_file.name} with the updated stick figure exporter")
            mean_aero_chord_ft = float(row["mean_aero_chord_ft"])
            components[int(row["series_id"])] = row["component"]
            series[int(row["series_id"])].append((
                int(row["point_index"]), row["plot_kind"],
                float(row["x_ft"]), float(row["y_ft"]),
            ))
    if not mean_aero_chord_ft or mean_aero_chord_ft <= 0:
        raise ValueError(f"Invalid mean aerodynamic chord in {csv_file}")
    return [
        (components[series_id], sorted(points))
        for series_id, points in sorted(series.items())
    ], mean_aero_chord_ft


def fuselage_end_ft(csv_file):
    series, _ = read_series(csv_file)
    fuselage = [points for component, points in series
                if component == "geometry" and len(points) >= 20
                and points[0][1] == "path"]
    if not fuselage:
        raise ValueError(f"Missing fuselage outline in {csv_file}")
    return max(point[2] for points in fuselage for point in points)


def cross(a, b):
    return a[0] * b[1] - a[1] * b[0]


def segment_parameter(p, q, a, b):
    r = (q[0] - p[0], q[1] - p[1])
    s = (b[0] - a[0], b[1] - a[1])
    denominator = cross(r, s)
    if abs(denominator) < 1e-12:
        return None
    ap = (a[0] - p[0], a[1] - p[1])
    t = cross(ap, s) / denominator
    u = cross(ap, r) / denominator
    return t if 0 < t < 1 and 0 <= u <= 1 else None


def draw_nacelle(ax, points, wing_polygons, color, *, linewidth=1.15):
    xy = [(point[2], point[3]) for point in points]
    for p, q in zip(xy, xy[1:]):
        cuts = [0.0, 1.0]
        for polygon in wing_polygons:
            for a, b in zip(polygon, polygon[1:] + polygon[:1]):
                t = segment_parameter(p, q, a, b)
                if t is not None:
                    cuts.append(t)
        cuts = sorted(set(round(t, 10) for t in cuts))
        for start, end in zip(cuts, cuts[1:]):
            midpoint = (p[0] + (q[0] - p[0]) * (start + end) / 2,
                        p[1] + (q[1] - p[1]) * (start + end) / 2)
            under_wing = any(MplPath(polygon).contains_point(midpoint)
                             for polygon in wing_polygons)
            x = [p[0] + (q[0] - p[0]) * t for t in (start, end)]
            y = [p[1] + (q[1] - p[1]) * t for t in (start, end)]
            ax.plot(x, y, color=color, linewidth=linewidth, alpha=0.95,
                    linestyle=(0, (3, 2)) if under_wing else "-", zorder=6)


def draw_position(ax, x, marker, color):
    is_np = marker == "D"
    ax.scatter([x], [0], marker=marker, s=28 if is_np else 16,
               facecolor="white" if is_np else color, edgecolor=color,
               linewidth=1.1 if is_np else 0.6, zorder=9 if is_np else 10)


def leading_edge_mac_ft(wing_outline):
    """Area-weighted wing leading edge, including the constant-chord centerbox."""
    if len(wing_outline) != 6:
        raise ValueError("Expected six points in the wing outline")
    leading = wing_outline[:3]
    trailing = list(reversed(wing_outline[3:]))
    root_chord = trailing[0][0] - leading[0][0]
    area = leading[0][1] * root_chord
    first_moment = area * leading[0][0]
    for i in (0, 1):
        x0, y0 = leading[i]
        x1, y1 = leading[i + 1]
        c0 = trailing[i][0] - x0
        c1 = trailing[i + 1][0] - x1
        dy = y1 - y0
        area += dy * (c0 + c1) / 2
        first_moment += dy * (2 * x0 * c0 + x0 * c1 + x1 * c0 + 2 * x1 * c1) / 6
    if area <= 0:
        raise ValueError("Invalid wing area in stick figure CSV")
    return first_moment / area


def draw_aircraft(ax, csv_file, color):
    series, mean_aero_chord_ft = read_series(csv_file)
    wing_indices = [i for i, (component, _) in enumerate(series)
                    if component == "wing_outline"]
    if not wing_indices:
        wing_indices = [0, 1]  # Older CSVs stored the wing outlines first.
    wing_polygons = [
        [(point[2], point[3]) for point in series[i][1]]
        for i in wing_indices
    ]
    if len(wing_polygons) != 2:
        raise ValueError(f"Expected two wing outlines in {csv_file}")
    positive_wing = max(wing_polygons, key=lambda outline: max(y for _, y in outline))
    x_le_mac_ft = leading_edge_mac_ft(positive_wing)
    np_index = next((i for i, (component, _) in enumerate(series)
                     if component == "neutral_point"), None)
    if np_index is None:
        raise ValueError(f"Missing NP in {csv_file}")
    engine_indices = [i for i, (component, _) in enumerate(series)
                      if component == "engine_nacelle"]
    if not engine_indices:
        engine_indices = [np_index - 1]  # Older CSVs stored nacelles just before NP.
    np_x = None
    cg_x = None
    for i, (component, points) in enumerate(series):
        kind = points[0][1]
        x = [point[2] for point in points]
        y = [point[3] for point in points]
        if component == "neutral_point":
            np_x = x[0]
        elif component == "cg_range":
            cg_x = sorted(x)
        elif i in engine_indices:
            outlines = [points[j:j + 5] for j in range(0, len(points), 5)]
            for outline in outlines:
                if len(outline) != 5:
                    raise ValueError(f"Invalid nacelle outline in {csv_file}")
                draw_nacelle(ax, outline, wing_polygons, color)
                if len(engine_indices) == 1:
                    mirrored = [(index, kind, x_ft, -y_ft)
                                for index, kind, x_ft, y_ft in outline]
                    draw_nacelle(ax, mirrored, wing_polygons, color)
        elif kind == "scatter":
            if SHOW_POINTS:
                ax.scatter(x, y, s=5, color=color, alpha=0.7, linewidths=0)
        else:
            ax.plot(x, y, color=color, linewidth=1.1, alpha=0.9,
                    solid_joinstyle="round", solid_capstyle="round", zorder=4)
    if np_x is None or cg_x is None or len(cg_x) != 2:
        raise ValueError(f"Missing NP or CG range in {csv_file}")
    if SHOW_STABILITY_MARKERS:
        draw_position(ax, np_x, "D", STABILITY_MARKER_COLOR)
        draw_position(ax, cg_x[0], "^", STABILITY_MARKER_COLOR)
        draw_position(ax, cg_x[1], "v", STABILITY_MARKER_COLOR)
    sm_fwd = 100 * (np_x - cg_x[0]) / mean_aero_chord_ft
    sm_aft = 100 * (np_x - cg_x[1]) / mean_aero_chord_ft
    cg_mac_fwd = 100 * (cg_x[0] - x_le_mac_ft) / mean_aero_chord_ft
    cg_mac_aft = 100 * (cg_x[1] - x_le_mac_ft) / mean_aero_chord_ft
    return sm_fwd, sm_aft, cg_mac_fwd, cg_mac_aft


def marker_handle(marker, label):
    return Line2D([], [], linestyle="none", marker=marker, markersize=4,
                  markerfacecolor="white" if marker == "D" else STABILITY_MARKER_COLOR,
                  markeredgecolor=STABILITY_MARKER_COLOR, label=label)


def reserve_legend_space(ax, fraction):
    lower, upper = ax.get_ylim()
    ax.set_ylim(lower, upper + fraction * (upper - lower))


def finish_figure(fig, ax, filename):
    ax.set(xlabel="Longitudinal position, $x$ (ft)",
           ylabel="Lateral position, $y$ (ft)")
    ax.set_aspect("equal", adjustable="box")
    ax.margins(x=0.04, y=0.06)
    IMAGE_DIR.mkdir(parents=True, exist_ok=True)
    image_file = IMAGE_DIR / filename
    fig.savefig(image_file, dpi=350)
    if SAVE_PDF:
        fig.savefig(image_file.with_suffix(".pdf"))
    plt.close(fig)
    print(f"Saved: {image_file.resolve()}")


def plot_individual(csv_file):
    fig, ax = plt.subplots(figsize=(WIDTH_IN, WIDTH_IN))
    sm_fwd, sm_aft, cg_mac_fwd, cg_mac_aft = draw_aircraft(ax, csv_file, "black")
    stem = csv_file.name.removesuffix(STICKFIG_SUFFIX)
    ax.set_title(DISPLAY_NAMES.get(stem, stem.replace("_", " ")), pad=8)
    if SHOW_STABILITY_MARKERS:
        handles = [
            marker_handle("D", "NP"),
            marker_handle("^", (f"CG fwd: {cg_mac_fwd:.1f}% MAC, SM {sm_fwd:.1f}%"
                                if SHOW_STABILITY_INFO else "CG forward")),
            marker_handle("v", (f"CG aft: {cg_mac_aft:.1f}% MAC, SM {sm_aft:.1f}%"
                                if SHOW_STABILITY_INFO else "CG aft")),
        ]
    else:
        handles = ([Line2D([], [], linestyle="none",
                           label=(f"CG fwd/aft: {cg_mac_fwd:.1f}/{cg_mac_aft:.1f}% MAC; "
                                  f"SM: {sm_fwd:.1f}/{sm_aft:.1f}%"))]
                   if SHOW_STABILITY_INFO else [])
    if handles:
        reserve_legend_space(ax, 0.19 if SHOW_STABILITY_MARKERS else 0.10)
        ax.legend(handles=handles, loc="upper left", ncol=1,
                  frameon=True, facecolor="white", framealpha=0.9,
                  handlelength=1.0, handletextpad=0.4,
                  labelspacing=0.25, borderpad=0.25)
    ax.set_xlim(-3, fuselage_end_ft(csv_file) + 10)
    finish_figure(fig, ax, f"{stem}_stickfig_aiaa.png")


def plot_comparison(csv_files):
    fig, ax = plt.subplots(figsize=(4.15, 5.0))  # Square AIAA double-column figure.
    ax.set_title("Stick Figure Comparison", pad=8)
    handles = []
    for index, csv_file in enumerate(csv_files):
        color = COLORS[index % len(COLORS)]
        sm_fwd, sm_aft, cg_mac_fwd, cg_mac_aft = draw_aircraft(ax, csv_file, color)
        stem = csv_file.name.removesuffix(STICKFIG_SUFFIX)
        label = DISPLAY_NAMES.get(stem, stem.replace("_", " "))
        if SHOW_STABILITY_INFO:
            label += (f": CG {cg_mac_fwd:.0f}/{cg_mac_aft:.0f}% MAC, "
                      f"SM {sm_fwd:.0f}/{sm_aft:.0f}%")
        handles.append(Line2D([], [], color=color, linewidth=1.4, label=label))
    if SHOW_STABILITY_MARKERS:
        handles.extend([
            marker_handle("D", "NP"), marker_handle("^", "CG forward"),
            marker_handle("v", "CG aft"),
        ])
    ax.set_xlim(-3, max(fuselage_end_ft(path) for path in csv_files) + 10)
    reserve_legend_space(ax, 0.02 * len(handles) + 0.02)
    ax.legend(handles=handles, loc="upper left",
              ncol=1,
              frameon=True, facecolor="none", framealpha=0.9,
              edgecolor="none", handlelength=1.0, handletextpad=0.4,
              labelspacing=0.2, borderpad=0.25)
    finish_figure(fig, ax, "stickfig_comparison.png")


def main():
    global DATA_DIR, IMAGE_DIR
    root = select_result_root()
    DATA_DIR = root / "outputs" / "stickfig_data"
    IMAGE_DIR = root / "images" / "stickfig_data"
    print(f"Stick figure data: {DATA_DIR}")
    print(f"Stick figure images: {IMAGE_DIR}")
    if PLOT_MODE not in {"individual", "comparison", "both"}:
        raise ValueError("PLOT_MODE must be 'individual', 'comparison', or 'both'")
    set_aiaa_style()
    csv_files = selected_files()
    if PLOT_MODE in {"individual", "both"}:
        for csv_file in csv_files:
            plot_individual(csv_file)
    if PLOT_MODE in {"comparison", "both"}:
        plot_comparison(csv_files)


if __name__ == "__main__":
    main()
