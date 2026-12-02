"""Shared atmosphere selection for the SAD plotting scripts."""

import argparse
from pathlib import Path
import re


ROOT = Path(__file__).resolve().parents[1]


def result_root(atmosphere=None, scenario=None):
    if atmosphere is None or (atmosphere != "ISA" and scenario is None):
        # Read the two plain string settings without executing the Julia runner.
        source = (ROOT / "run_sad_sizing.jl").read_text(encoding="utf-8")
        settings = dict(re.findall(r'^(latitude|scenario)\s*=\s*"([^"\n]*)"',
                                   source, flags=re.MULTILINE))
        atmosphere = atmosphere or settings["latitude"]
        scenario = scenario or settings["scenario"]
    if atmosphere not in ("ISA", "15N", "60N"):
        raise ValueError(f"Unknown atmosphere: {atmosphere}")
    root = ROOT / "results" / atmosphere
    if atmosphere != "ISA":
        if scenario not in ("mean", "hot", "cold", "min_pressure", "max_pressure"):
            raise ValueError(f"Unknown atmosphere scenario: {scenario}")
        root /= scenario
    return root


def select_result_root(default_atmosphere=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--atmosphere", choices=("ISA", "15N", "60N"),
                        default=default_atmosphere)
    parser.add_argument("--scenario", choices=("mean", "hot", "cold", "min_pressure", "max_pressure"))
    arguments = parser.parse_args()
    return result_root(arguments.atmosphere, arguments.scenario)
