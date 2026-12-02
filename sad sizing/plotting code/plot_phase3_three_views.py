"""Plot Phase 3 front, side, and top stick figures in one row with shared axes."""

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.path import Path as PolygonPath

from plot_case_paths import select_result_root
from plot_stickfigs import WIDTH_IN, draw_nacelle, read_series, segment_parameter, set_aiaa_style

MODEL_STEM = "phase3"
TOP_STEM = "phase3_quicksave"


def check_sources(front, side, top_file):
    """Reject mixed aircraft snapshots instead of plotting a hybrid geometry."""
    sources = []
    for data in (front, side, pd.read_csv(top_file)):
        if "model_sha256" not in data or data["model_sha256"].isna().any():
            raise ValueError("Missing source metadata; export all views with stickfig_side_front.jl.")
        sources.extend(data["model_sha256"].unique())
    if len(set(sources)) != 1:
        raise ValueError("View CSVs use different aircraft snapshots. Rerun stickfig_side_front.jl.")


def ground_views(front, side):
    """Move both views to the same tire-contact datum, without changing the CSVs."""
    bottoms = []
    for data in (front, side):
        tires = data.loc[data["component"].str.startswith("tire_")]
        if tires.empty:
            raise ValueError("No tires found; regenerate CSVs with stickfig_side_front.jl.")
        bottoms.extend(tires.groupby("series_id")["z_ft"].min())
    if not np.allclose(bottoms, bottoms[0], rtol=0, atol=1e-6):
        raise ValueError("Tire bottoms must share one contact plane in both CSVs.")
    ground_z = bottoms[0]
    return (front.assign(z_ft=front["z_ft"]-ground_z),
            side.assign(z_ft=side["z_ft"]-ground_z))


def draw_paths(ax, data, horizontal, vertical):
    for _, series in data.groupby("series_id", sort=False):
        series = series.sort_values("point_index")
        propeller = series["component"].iloc[0].startswith("propeller")
        ax.plot(
            series[horizontal], series[vertical],
            color="0.45" if propeller else "black",
            linestyle="--" if propeller else "-", linewidth=0.8,
        )


def outside_segments(points, masks):
    """Keep line segments outside the masks, splitting at exact intersections."""
    paths = [PolygonPath(polygon) for polygon in masks]
    visible = []
    for p, q in zip(points[:-1], points[1:]):
        cuts = [0.0, 1.0]
        for polygon in masks:
            for a, b in zip(polygon[:-1], polygon[1:]):
                t = segment_parameter(p, q, a, b)
                if t is not None:
                    cuts.append(t)
        cuts = sorted(set(cuts))
        for start, end in zip(cuts[:-1], cuts[1:]):
            midpoint = p + (q-p)*(start+end)/2
            if any(path.contains_point(midpoint) for path in paths):
                continue
            visible.extend([p+(q-p)*start, p+(q-p)*end, [np.nan, np.nan]])
    return np.asarray(visible)


def draw_side(ax, side):
    """Draw side-view outlines with a schematic tail junction."""
    series = {name: group.sort_values("point_index")
              for name, group in side.groupby("component", sort=False)}
    polygons = {name: group[["x_ft", "z_ft"]].to_numpy()
                for name, group in series.items()}
    wing_sections = [name for name in series if name.startswith("wing_section_")]
    wing_root, wing_tip = wing_sections[0], wing_sections[-1]
    fuselage = polygons["fuselage"]
    tail_end = fuselage[np.argmax(fuselage[:, 0])]
    tires = [polygon for name, polygon in polygons.items() if name.startswith("tire_")]
    for name, points in polygons.items():
        if name in wing_sections and name not in (wing_root, wing_tip):
            continue  # Show root and tip sections, omitting the intermediate break.
        if name == "vertical_tail":
            # The CSV orders the fin as root LE, tip LE, tip TE, root TE, then closure.
            leading_edge = outside_segments(points[:2], [fuselage])
            trailing_edge = outside_segments(np.array([points[2], tail_end]), [fuselage])
            for edge in (leading_edge, trailing_edge):
                if edge.size:
                    ax.plot(*edge.T, color="black", linewidth=0.8)
            continue
        elif name == "fuselage":
            masks = tires  # Keep the upper tailcone; hide the line behind tires.
        elif name == "engine_nacelle":
            masks = [polygons[wing_root], polygons[wing_tip]]
        else:
            masks = []
        if name in ("wing_leading_edge", "wing_trailing_edge"):
            points = points[[0, -1]]  # Straight root-to-tip LE and TE connections.
        if name.startswith("horizontal_tail_section_"):
            # The exported section runs along the upper surface first.
            points = points[:np.argmax(points[:, 0])+1]
        if masks:
            points = outside_segments(points, masks)
        if points.size:
            propeller = name.startswith("propeller")
            ax.plot(points[:, 0], points[:, 1], linewidth=0.8,
                    color="0.45" if propeller else "black",
                    linestyle="--" if propeller else "-")


def draw_top(ax, csv_file, side, front):
    series, _ = read_series(csv_file)
    wing_polygons = [[(point[2], point[3]) for point in points]
                     for component, points in series if component == "wing_outline"]
    for component, points in series:
        if component in ("engine_nacelle", "neutral_point", "cg_range"):
            continue
        if points[0][1] == "scatter":
            continue
        ax.plot([p[2] for p in points], [p[3] for p in points],
                color="black", linewidth=0.8)

    # Reuse the side/front placements instead of the older top-view engine sketch.
    nacelle = side.loc[side["component"] == "engine_nacelle"].sort_values("point_index")
    openings = front.loc[front["component"].str.startswith("engine_nacelle_")]
    for _, opening in openings.groupby("series_id", sort=False):
        ymin, ymax = opening["y_ft"].min(), opening["y_ft"].max()
        center, radius = (ymin+ymax)/2, (ymax-ymin)/2
        y = center + radius*np.array([-1, 1, 2/3, -2/3, -1])
        outline = [(i, "path", x, yy) for i, (x, yy) in enumerate(zip(nacelle["x_ft"], y))]
        draw_nacelle(ax, outline, wing_polygons, "black", linewidth=0.8)

    propellers = front.loc[front["component"].str.startswith("propeller_")]
    draw_paths(ax, propellers, "x_ft", "y_ft")


def main():
    set_aiaa_style()
    root = select_result_root()
    data_dir = root / "outputs" / "stickfig_data"
    front = pd.read_csv(data_dir / f"{MODEL_STEM}_front_stickfig.csv")
    side = pd.read_csv(data_dir / f"{MODEL_STEM}_side_stickfig.csv")
    top_file = data_dir / f"{TOP_STEM}_stickfig.csv"
    check_sources(front, side, top_file)
    front, side = ground_views(front, side)
    fig, axes = plt.subplots(
        1, 3, figsize=(2*WIDTH_IN, 0.72*WIDTH_IN), sharex=True, sharey=True,
    )
    draw_paths(axes[0], front, "y_ft", "z_ft")
    draw_side(axes[1], side)
    draw_top(axes[2], top_file, side, front)

    for ax, title, xlabel, ylabel in zip(
        axes, ("(a) Front", "(b) Side", "(c) Top"),
        ("$y$ (ft)", "$x$ (ft)", "$x$ (ft)"),
        ("$z$ (ft)", "$z$ (ft)", "$y$ (ft)"),
    ):
        ax.set(title=title, xlabel=xlabel, ylabel=ylabel)
        ax.set_aspect("equal", adjustable="box")

    # Share numerical limits as well as scale across all three coordinate pairs.
    x = np.concatenate([line.get_xdata() for ax in axes for line in ax.lines])
    y = np.concatenate([line.get_ydata() for ax in axes for line in ax.lines])
    margin = 0.04*max(np.nanmax(x)-np.nanmin(x), np.nanmax(y)-np.nanmin(y))
    axes[0].set_xlim(np.nanmin(x)-margin, np.nanmax(x)+margin)
    axes[0].set_ylim(np.nanmin(y)-margin, np.nanmax(y)+margin)
    for ax in axes[:2]:
        ax.axhline(0, color="0.6", linewidth=0.5, linestyle=":", zorder=0)
    fig.tight_layout(pad=0.35, w_pad=0.3)

    image_file = root / "images" / "stickfig_data" / f"{MODEL_STEM}_three_views_aiaa.png"
    image_file.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(image_file, bbox_inches="tight", pad_inches=0.03)
    fig.savefig(image_file.with_suffix(".pdf"), bbox_inches="tight", pad_inches=0.03)
    plt.close(fig)
    print(f"Saved: {image_file}")
    print(f"Saved: {image_file.with_suffix('.pdf')}")


if __name__ == "__main__":
    main()
