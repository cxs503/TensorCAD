"""Compare a fresh run with the committed CPU observations, without torch."""

import json
import math
import sys
from pathlib import Path

REFERENCE = Path(__file__).resolve().parents[2] / "docs" / "experiments" / "ellipse-cell"
FILES = ("gradient.json", "study.json", "controls.json", "sections.json")


def require(ok: bool, label: str) -> None:
    if not ok:
        raise ValueError(label)


def check_row(row: dict, label: str) -> None:
    failed = [key for key in ("clear_cut_spread", "mass_flux_spread", "net_flux_error") if row[key] >= 1e-4]
    require(failed == row["failed_flux_checks"], f"{label} flux classification")
    n = row["n"]
    a, b = row["axes_over_period"]
    for axis, t in ((a, row["t"]), (b, -row["t"])):
        require(math.isclose(axis, 0.21 * math.exp(t), rel_tol=1e-14), f"{label} axis")
    mass = (1 + row["relative_mass_drift"]) * row["fluid_nodes"]
    drag = (n / 20) * row["raw_force"] * n**2 * (1 - math.pi * a * b) / mass
    require(math.isclose(drag, row["drag"], rel_tol=1e-12), f"{label} force normalization")
    require(max(row["relative_pair_error"], row["relative_budget_error"]) < 1e-9, f"{label} momentum")
    if row["rest_repair"]:
        require(abs(row["relative_mass_drift"]) < 1e-10, f"{label} mass")


def check(actual: dict, ref: dict) -> None:
    """Match topology and exclusions exactly. Allow CPU roundoff in measurements."""

    def visit(value, expected, path, key):
        require(type(value) is type(expected), f"{path} type")
        if isinstance(expected, list):
            require(len(value) == len(expected), f"{path} sample count")
            for index, item in enumerate(expected):
                visit(value[index], item, f"{path}[{index}]", key)
        elif isinstance(expected, dict):
            require(value.keys() == expected.keys(), f"{path} fields")
            for name, item in expected.items():
                visit(value[name], item, f"{path}.{name}", name)
            if "fluid_nodes" in expected:
                check_row(value, path)
            if "checks" in expected:
                for sample in value["checks"]:
                    fd = (sample["upper"] - sample["lower"]) / (2 * sample["h"])
                    require(fd != 0 and fd == sample["fd"], f"{path} finite difference")
                    error = abs(value["center"]["ad"] / fd - 1)
                    require(error == sample["error"] and error < 1e-4, f"{path} gradient")
        elif isinstance(expected, float):
            require(math.isfinite(value), f"{path} nonfinite")
            if key in ("n", "t", "phase", "h", "target", "tau", "speed", "radius", "xi", "selected_t"):
                require(value == expected, f"{path} condition")
            elif key in (
                "ad",
                "fd",
                "upper",
                "lower",
                "raw_force",
                "drag",
                "scaled_drive",
                "acceleration",
                "drag_reduction",
                "raw_force_reduction",
                "drive_reduction",
            ):
                require(math.isclose(value, expected, rel_tol=1e-5), f"{path} numerical regression")
            else:
                require(math.isclose(value, expected, rel_tol=1e-5, abs_tol=1e-6), f"{path} diagnostic")
        elif key != "torch":
            require(value == expected, f"{path} changed")

    visit(actual, ref, ref["schema"], "")


if __name__ == "__main__":
    for name in FILES:
        check(json.loads((Path(sys.argv[1]) / name).read_text()), json.loads((REFERENCE / name).read_text()))
        print(name, "matches reference")
