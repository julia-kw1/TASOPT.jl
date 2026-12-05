"""Print a LaTeX service-ceiling parity table from the saved mean-atmosphere sweeps."""

import csv
from math import isclose, isfinite, sqrt
from pathlib import Path
from statistics import fmean, quantiles


SIZING_DIR = Path(__file__).resolve().parent.parent
PHASE_SWEEPS = (
    # The narrower Phase I sweep uses the same atmospheric profile as the semi-empirical run.
    ("I", "60N", "e175_cfm56_no_interior_payload_mach_sweep.csv"),
    ("II", "15N", "e175_cfm56_reduced_radius_composite_no_interior_wing_optimized_payload_mach_sweep.csv"),
    ("III", "15N", "phase3_payload_mach_sweep.csv"),
)
CLIMB_CRITERION_FPM = 500
# A ceiling reported at the TASOPT search limit is a lower bound.
CEILING_SEARCH_LIMIT_FT = 70_000


def read_sweep(path, mach_column):
    points = {}
    with path.open(newline="", encoding="utf-8-sig") as source:
        for row in csv.DictReader(source):
            # Ignore floating-point serialization noise when matching the saved grids.
            payload = round(float(row["so2_payload_lb"]), 6)
            mach = round(float(row[mach_column]), 6)
            key = (payload, mach)
            if key in points:
                raise ValueError(f"Duplicate payload and Mach in {path}: {key}")
            points[key] = row
    return points


def ceiling_differences(phase_number, latitude, tasopt_filename):
    semi_path = SIZING_DIR / "data" / f"semi_phase{phase_number}_sweep_results.csv"
    tasopt_path = SIZING_DIR / "results" / latitude / "mean" / "outputs" / "payload_mach" / tasopt_filename
    semi_mach_column = "Mach_cruise" if phase_number == 3 else "cruise_mach"
    semi_points = read_sweep(semi_path, semi_mach_column)
    tasopt_points = read_sweep(tasopt_path, "mach")

    differences = []
    for key, semi in semi_points.items():
        tasopt = tasopt_points.get(key)
        if tasopt is None or semi["mission_success"].lower() != "true":
            continue
        if semi.get("feasible", "true").lower() != "true" or tasopt["payload_package_feasible"].lower() != "true":
            continue
        if semi["service_ceiling_status"] != "converged" or semi.get("service_ceiling_is_lower_bound", "").lower() == "true":
            continue

        semi_ceiling = float(semi["service_ceiling_ft"] or "nan")
        tasopt_ceiling = float(tasopt["ceiling_ft"] or "nan")
        if not (isfinite(semi_ceiling) and isfinite(tasopt_ceiling)) or tasopt_ceiling >= CEILING_SEARCH_LIMIT_FT:
            continue
        if float(semi["service_roc_criterion_fpm"]) != CLIMB_CRITERION_FPM:
            continue
        if float(tasopt["service_ceiling_roc_fpm"]) != CLIMB_CRITERION_FPM:
            continue
        ceiling_mach = float(semi["service_ceiling_mach"] or "nan")
        if not isclose(ceiling_mach, key[1], rel_tol=0, abs_tol=1e-6):
            continue

        differences.append((semi_ceiling - tasopt_ceiling) / 1000)

    if not differences:
        raise ValueError(f"No comparable service ceilings for Phase {phase_number}")
    return differences


def main():
    table_rows = []
    for number, (phase, latitude, filename) in enumerate(PHASE_SWEEPS, start=1):
        differences = ceiling_differences(number, latitude, filename)
        absolute_differences = [abs(value) for value in differences]
        bias = fmean(differences)
        mae = fmean(absolute_differences)
        rmse = sqrt(fmean(value**2 for value in differences))
        p95 = quantiles(absolute_differences, n=100, method="inclusive")[94] if len(differences) > 1 else mae
        table_rows.append(rf"{phase} & {len(differences)} & ${bias:+.2f}$ & {mae:.2f} & {rmse:.2f} & {p95:.2f} \\")

    print(r"""\begin{table}[htbp]
\centering
\caption{Service-ceiling parity (differences in 1,000 ft).}
\label{tab:service_ceiling_parity}
\begin{tabular}{lrrrrr}
\hline
Phase & Matched pairs & Bias & MAE & RMSE & $P_{95}(|\Delta|)$ \\
\hline""")
    print("\n".join(table_rows))
    print(r"""\hline
\end{tabular}
\end{table}""")


if __name__ == "__main__":
    main()
