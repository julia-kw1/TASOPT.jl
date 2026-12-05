"""Render nose-aligned E175 and Phase I–III OML comparisons in AIAA style.

Phase I and II use the OML.csv entries in their semi-empirical ZIP archives.
Phase II is exported as a separate illustration with the semi-empirical
fuselage drawn at the TASOPT radius of 41 inches.
Phase III uses the OML currently in data/semi_phase3_oml.csv.
"""

import argparse
from hashlib import sha256
from math import ceil, floor, isclose
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from zipfile import ZipFile

import pandas as pd

from plot_e175_stickfig_comparison import set_aiaa_style
from plot_phase3_three_views import check_sources, draw_top
from plot_stickfigs import COLORS, WIDTH_IN, draw_aircraft
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MultipleLocator
from matplotlib.transforms import Bbox


ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
OUTPUT = RESULTS / "comparisons"
MODELS = {
    "e175": RESULTS / "ISA/models/e175.toml",
    "phase1": RESULTS / "60N/mean/models/e175_cfm56_no_interior.toml",
    "phase2": RESULTS / "15N/mean/models/e175_cfm56_reduced_radius_composite_no_interior_wing_optimized.toml",
    "phase3": RESULTS / "15N/mean/models/phase3_quicksave.jld2",
}
SEMI_ARCHIVES = {"phase1": "Phase_1_Fixed_E175", "phase2": "Phase_2_SO2_GA"}
SEMI_FILES = {
    "e175": ROOT / "data/semi_e175_oml.csv",
    "phase3": ROOT / "data/semi_phase3_oml.csv",
}
PHASE2_FUSELAGE_RADIUS_IN = 41.0

# Export geometry directly from the saved models without running sizing or missions.
EXPORT_GEOMETRY = """
using TASOPT, CSV, SHA
include(joinpath(ARGS[1], "plotting code", "stickfig_side_front.jl"))
output_dir = ARGS[2]
for (name, model_file) in zip(ARGS[3:2:end], ARGS[4:2:end])
    model_sha256 = bytes2hex(open(sha256, model_file))
    aircraft = SideFrontStickfigData.load_aircraft(model_file)
    fuse = aircraft.fuselage.layout
    provenance = (; model_sha256, nose_ft=fuse.x_nose / TASOPT.ft_to_m,
                   fuselage_radius_ft=fuse.radius / TASOPT.ft_to_m,
                   wingspan_ft=aircraft.wing.layout.span / TASOPT.ft_to_m)
    SideFrontStickfigData.StickfigData.save(aircraft, name; output_dir, provenance)
    if name == "phase3"
        rows = NamedTuple[]
        SideFrontStickfigData.engine_outlines!(rows, aircraft, SideFrontStickfigData.SETTINGS)
        for view in ("side", "front")
            CSV.write(joinpath(output_dir, "phase3_" * view * "_engines.csv"),
                [(; row..., provenance...) for row in rows if row.view == view])
        end
    end
end
"""


def read_semi_empirical(name, archive_dir):
    if name in SEMI_ARCHIVES:
        stem = SEMI_ARCHIVES[name]
        with ZipFile(archive_dir / f"{stem}.zip") as archive:
            with archive.open(f"{stem}/OML.csv") as source:
                outline = pd.read_csv(source)
    else:
        outline = pd.read_csv(SEMI_FILES[name])

    fuselage = outline.loc[outline["component"].eq("fuselage")]
    if fuselage.empty:
        raise ValueError(f"{name} semi-empirical OML has no fuselage outline")
    # Apply the same longitudinal translation to every component.
    return outline.assign(x_ft=outline["x_ft"] - fuselage["x_ft"].min())


def phase2_fuselage_illustration(outline, tasopt_radius_ft):
    """Match the drawn fuselage half-width while preserving all other coordinates."""
    if not isclose(12 * tasopt_radius_ft, PHASE2_FUSELAGE_RADIUS_IN, abs_tol=1e-6):
        raise ValueError("The saved Phase II TASOPT fuselage does not have a 41-inch radius")
    fuselage_mask = outline["component"].eq("fuselage")
    y = outline.loc[fuselage_mask, "y_ft"]
    center = (y.min() + y.max()) / 2
    radius = (y.max() - y.min()) / 2
    if not radius > 0:
        raise ValueError("Phase II semi-empirical fuselage outline has no lateral extent")
    adjusted = outline.copy()
    adjusted.loc[fuselage_mask, "y_ft"] = center + (y - center) * (tasopt_radius_ft / radius)
    return adjusted


def draw_tasopt(ax, name, model, directory):
    source = directory / f"{name}_stickfig.csv"
    geometry = pd.read_csv(source)
    model_hash = sha256(model.read_bytes()).hexdigest()
    if not geometry["model_sha256"].eq(model_hash).all():
        raise ValueError(f"Outline does not match the current model {model}")
    wing = geometry.loc[geometry["component"].eq("wing_outline"), "y_ft"]
    if not isclose(wing.max() - wing.min(), geometry["wingspan_ft"].iat[0], abs_tol=1e-7):
        raise ValueError(f"Exported outline and model wingspan differ for {name}")

    nose = geometry["nose_ft"].iat[0]
    if nose:
        geometry.assign(x_ft=geometry["x_ft"] - nose).to_csv(source, index=False)
    if name == "phase3":
        side = pd.read_csv(directory / "phase3_side_engines.csv")
        front = pd.read_csv(directory / "phase3_front_engines.csv")
        check_sources(front, side, source)
        draw_top(ax, source, side.assign(x_ft=side["x_ft"] - nose),
                 front.assign(x_ft=front["x_ft"] - nose))
        for line in ax.lines:
            line.set(color=COLORS[0], linewidth=1.1)
    else:
        draw_aircraft(ax, source, COLORS[0])
    return geometry["fuselage_radius_ft"].iat[0]


def draw_comparison(name, model, semi_empirical, directory):
    fig, ax = plt.subplots(figsize=(WIDTH_IN, 1.05 * WIDTH_IN))
    fig.subplots_adjust(left=0.17, right=0.97, bottom=0.13, top=0.96)
    radius_ft = draw_tasopt(ax, name, model, directory)
    if name == "phase2":
        semi_empirical = phase2_fuselage_illustration(semi_empirical, radius_ft)
    for _, component in semi_empirical.groupby("component", sort=False):
        if "point" in component:
            component = component.sort_values("point")
        ax.plot(component["x_ft"], component["y_ft"], color=COLORS[1],
                linestyle="--", linewidth=1.0, zorder=7)
    ax.set(xlabel="Longitudinal position, $x$ (ft)", ylabel="Lateral position, $y$ (ft)")
    ax.set_aspect("equal", adjustable="box")
    for axis in (ax.xaxis, ax.yaxis):
        axis.set_major_locator(MultipleLocator(20))
    ax.legend(
        handles=[
            Line2D([], [], color=COLORS[0], lw=1.1, label="TASOPT"),
            Line2D([], [], color=COLORS[1], lw=1.1, ls="--", label="Semi-empirical"),
        ],
        loc="upper right", frameon=True, facecolor="white", edgecolor="none",
    )
    return fig, ax


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive-dir", type=Path, default=Path.home() / "Downloads",
                        help="Directory containing the Phase I and II OML ZIP archives.")
    args = parser.parse_args()
    semi_empirical = {name: read_semi_empirical(name, args.archive_dir) for name in MODELS}

    set_aiaa_style()
    plt.rcParams.update({
        "text.usetex": False,
        "font.serif": ["Times New Roman", "DejaVu Serif"],
        "mathtext.fontset": "stix",
        "figure.autolayout": False,
    })
    with TemporaryDirectory(prefix="tasopt_oml_") as temporary:
        directory = Path(temporary)
        model_args = [str(value) for name, model in MODELS.items() for value in (name, model)]
        subprocess.run(
            ["julia", f"--project={ROOT.parent}", "-", str(ROOT), str(directory), *model_args],
            input=EXPORT_GEOMETRY, text=True, encoding="utf-8", check=True,
        )
        figures = {
            name: draw_comparison(name, model, semi_empirical[name], directory)
            for name, model in MODELS.items()
        }

        bounds = Bbox.union([ax.dataLim for _, ax in figures.values()])
        x_padding = 0.04 * bounds.width
        x_limits = (5 * floor((bounds.xmin - x_padding) / 5),
                    5 * ceil((bounds.xmax + x_padding) / 5))
        y_limit = 5 * ceil(1.05 * max(abs(bounds.ymin), abs(bounds.ymax)) / 5)
        OUTPUT.mkdir(parents=True, exist_ok=True)
        for name, (fig, ax) in figures.items():
            ax.set(xlim=x_limits, ylim=(-y_limit, y_limit))
            stem = "phase2_oml_41in_fuselage_illustration" if name == "phase2" else f"{name}_oml_comparison"
            destination = OUTPUT / f"{stem}_aiaa.png"
            fig.savefig(destination, dpi=350, facecolor="white")
            plt.close(fig)
            print(f"Saved: {destination}")
        print(f"Shared limits (ft): x={x_limits}, y={(-y_limit, y_limit)}")


if __name__ == "__main__":
    main()
