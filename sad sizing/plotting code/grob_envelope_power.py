"""Evaluate the Grob model at requested flight points for flight_envelope.jl."""

import argparse
from pathlib import Path
import sys

import numpy as np


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("model_dir", type=Path)
    parser.add_argument("points", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()

    sys.path.insert(0, str(args.model_dir.resolve()))
    from strato_engine.engine import COLUMNS, run_sweep

    points = np.loadtxt(args.points, delimiter=",", skiprows=1, ndmin=2)
    altitude_ft, mach = points.T
    power_col = COLUMNS.index("max_power_hp_per_engine")
    efficiency_col = COLUMNS.index("prop_efficiency")
    flags_col = COLUMNS.index("flags")
    # The source deck exporter and the Grob power plot both use 440 hp per engine.
    rated_hp = 440.0
    propulsive_watts = np.full(len(points), np.nan)
    for height in np.unique(altitude_ft):
        at_height = altitude_ft == height
        rows = run_sweep({"h_vec": [height], "M_vec": mach[at_height], "throt_vec": [1.0]})
        shaft_hp = np.minimum(rows[:, power_col], rated_hp)
        propulsive_watts[at_height] = np.where(
            rows[:, flags_col] == 0, rows[:, efficiency_col]*shaft_hp*745.699872, np.nan
        )
    np.savetxt(args.output, propulsive_watts)


if __name__ == "__main__":
    main()
