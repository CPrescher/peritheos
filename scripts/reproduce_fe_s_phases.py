"""Check the shocked pyrrhotite, liquid FeS and greigite records.

Repository maintenance tool. The two Hugoniot lines are refitted from the
bundled shots and liquid FeS from two densities and four plotted sound
velocities. Greigite is checked against its plotted states and transitions.
"""

from __future__ import annotations

import csv
import itertools
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import brentq, least_squares

from scripts.fe_s_comparison import check_published, compare, standard_errors, status

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "peritheos/data"
SHOTS = DATA / "datasets/pyrrhotite-ahrens-1979-brown-1984-hugoniot.csv"
EV_PER_GPA_A3 = 1 / 160.2176634
AVOGADRO = 0.602214076  # cm3/mol per A3
# Morard et al. (2018), Table 2: V0 per FeS (cm3/mol), K0 (GPa), K0', alpha0.
LIQUID = (2 * 11.8, 16.5, 6.21)
ALPHA0, T_LIQUID = 1.29e-4, 1650.0
FES_MASS = 55.845 + 32.06  # g/mol
# FeS curves of Figure 10 at 1900 K, read from the vector paths of the PDF:
# pressure (GPa) with density (kg/m3) or sound velocity (m/s).
FIGURE_10_DENSITY = (
    (1.0001, 3831.12),
    (2.0003, 4006.22),
    (3.0004, 4152.85),
    (4.0006, 4280.86),
    (5.0007, 4394.89),
    (6.0000, 4498.57),
    (7.0001, 4593.62),
)
FIGURE_10_VELOCITY = (
    (1.0005, 2461.08),
    (2.0007, 2682.01),
    (3.0000, 2866.53),
    (4.0002, 3026.94),
    (5.0008, 3169.58),
    (5.9997, 3298.80),
    (7.0003, 3417.34),
)
# Huang et al. (2017), Table 1: E0 (eV), V0 (A3), K0 (GPa), K0' per formula unit.
FE3S4 = {
    "FIM-SP": (-40.71, 120.8, 56.6, 3.8),
    "FIM-CS": (-40.48, 110.2, 46.6, 3.9),
    "FM1-CS": (-40.07, 98.7, 86.9, 5.0),
    "FM2-CS": (-39.64, 92.7, 118.6, 5.0),
}
# Figure 5: largest volume per formula unit (A3; the states step down by 1 A3) and
# pressures (GPa) read from the vector paths of the PDF. FIM-SP is in the catalog.
FIGURE_5 = {
    "FIM-CS": (
        104,
        (3.037, 3.613, 4.212, 4.832, 5.485, 6.181, 6.900, 7.651, 8.445, 9.272, 10.142),
    ),
    "FM1-CS": (92, (7.314, 8.684, 10.143, 11.691, 13.329, 15.086, 16.947, 18.943)),
    "FM2-CS": (84, (15.012, 17.350, 19.851, 22.516, 25.360, 28.413, 31.659)),
}
# Transition: phases, printed pressure (GPa), printed volume step (percent).
FE3S4_STEPS = (
    ("FIM-SP", "FIM-CS", 3.4, 9.7),
    ("FIM-CS", "FM1-CS", 8.5, 5.1),
    ("FM1-CS", "FM2-CS", 17.0, 3.1),
)
REPORT = "docs/literature-reproductions/fe-s-phases.md"


def dataset(material: str, identifier: str) -> dict[str, np.ndarray]:
    """Columns of a small table stored in the material file."""
    document = json.loads((DATA / f"materials/{material}.eosmat").read_bytes())
    table = next(d for d in document["datasets"] if d["identifier"] == identifier)
    return {
        c["name"]: np.array([row[i] for row in table["rows"]])
        for i, c in enumerate(table["columns"])
    }


def shots(branch: str) -> dict[str, np.ndarray]:
    with SHOTS.open(encoding="utf-8", newline="") as handle:
        rows = [r for r in csv.DictReader(handle) if r["fit_branch"] == branch]
    names = ("rho0_g_cm3", "us_km_s", "up_km_s", "pressure_gpa", "density_g_cm3")
    return {n: np.array([float(r[n]) for r in rows]) for n in names}


def hugoniot_fit(branch: str) -> dict[str, float]:
    """Equal-weight straight line; the paper does not state weights for Figure 3."""
    data = shots(branch)
    slope, intercept = np.polyfit(data["up_km_s"], data["us_km_s"], 1)
    return {
        "c0": float(intercept),
        "s": float(slope),
        "mean_rho0": float(data["rho0_g_cm3"].mean()),
        "shots": len(data["up_km_s"]),
    }


def vinet(v, v0, k0, kp):
    x = (v / v0) ** (1 / 3)
    return 3 * k0 * (1 - x) / x**2 * math.exp(1.5 * (kp - 1) * (1 - x))


def bm3(v, v0, k0, kp):
    t = (v0 / v) ** (1 / 3)
    return 1.5 * k0 * (t**7 - t**5) * (1 + 0.75 * (kp - 4) * (t**2 - 1))


def bm3_energy(v, e0, v0, k0, kp):
    t = (v0 / v) ** (2 / 3)
    strain = (t - 1) ** 3 * kp + (t - 1) ** 2 * (6 - 4 * t)
    return e0 + 9 * v0 * k0 / 16 * strain * EV_PER_GPA_A3


def liquid_state(pressure, temperature=1900.0, k0=LIQUID[1], kp=LIQUID[2]):
    """Density (kg/m3) and sound velocity (m/s) of liquid FeS.

    Expansion follows alpha = alpha0 exp[-K0' (1 - V/V0)] with Grueneisen
    parameter 1. Table 2 does not define these terms; this reading is inferred
    because it returns the authors' own 1900 K curves of Figure 10.
    """
    v0 = LIQUID[0]
    v = brentq(lambda x: vinet(x, v0, k0, kp) - pressure, 0.4 * v0, 1.2 * v0)
    x, eta = (v / v0) ** (1 / 3), 1.5 * (kp - 1)
    bulk = k0 / x**2 * math.exp(eta * (1 - x)) * (1 + (eta * x + 1) * (1 - x))
    alpha = ALPHA0 * math.exp(-kp * (1 - v / v0))
    step = temperature - T_LIQUID
    # (d alpha / dP)_T = -alpha K0' (V/V0) / KT
    bulk_hot = 1 / (1 / bulk + step * alpha * kp * (v / v0) / bulk)
    density = FES_MASS / (v * math.exp(alpha * step)) * 1000
    velocity = math.sqrt(bulk_hot * 1e9 * (1 + alpha * temperature) / density)
    return density, velocity


def figure_10_differences() -> dict[str, float]:
    """Largest model minus Figure 10 difference at 1900 K."""
    return {
        "density_kg_m3": max(abs(liquid_state(p)[0] - d) for p, d in FIGURE_10_DENSITY),
        "velocity_m_s": max(abs(liquid_state(p)[1] - u) for p, u in FIGURE_10_VELOCITY),
    }


def liquid_data():
    return (
        dataset("fes_liquid", "fes_liquid_morard_2018_figure9_velocity"),
        dataset("fes_liquid", "fes_liquid_morard_2018_table1"),
    )


def liquid_fit(temperature=1900.0, k0_prime=None) -> dict:
    """Weighted fit of K0 and K0' to four velocities and two densities."""
    sound, density = liquid_data()

    def residual(c):
        kp = c[1] if k0_prime is None else k0_prime
        model = [
            liquid_state(p, temperature, c[0], kp)[1] for p in sound["pressure_gpa"]
        ]
        rho = [liquid_state(p, 1900.0, c[0], kp)[0] for p in density["pressure_gpa"]]
        return np.concatenate(
            [
                (model - sound["velocity_m_s"]) / sound["velocity_m_s_error"],
                (rho - density["density_1900k_kg_m3"])
                / density["density_1900k_kg_m3_error"],
            ]
        )

    start = [12.0, 5.0] if k0_prime is None else [12.0]
    fit = least_squares(residual, start, x_scale=start, xtol=1e-12)
    errors = standard_errors(fit)
    names = ("K0", "K0_prime")[: len(start)]
    return {
        "parameters": dict(zip(names, map(float, fit.x))),
        "standard_errors": dict(zip(names, map(float, errors))),
        "observations": len(fit.fun),
        "degrees_of_freedom": len(fit.fun) - len(start),
        "reduced_chi_square": float(np.sum(fit.fun**2) / (len(fit.fun) - len(start))),
        "solver_success": bool(fit.success),
    }


def greigite_transitions() -> list[dict]:
    """Equal-enthalpy pressures and volume steps of the Table 1 equations."""

    def state(pressure, phase):
        e0, *eos = FE3S4[phase]
        v = brentq(lambda x: bm3(x, *eos) - pressure, 0.6 * eos[0], 1.01 * eos[0])
        return v, bm3_energy(v, e0, *eos) + pressure * v * EV_PER_GPA_A3

    result = []
    for low, high, printed, step in FE3S4_STEPS:
        p = brentq(lambda x, a=low, b=high: state(x, a)[1] - state(x, b)[1], 0, 30)
        collapse = 1 - state(printed, high)[0] / state(printed, low)[0]
        result.append(
            {
                "from": low,
                "to": high,
                "pressure_gpa": p,
                "printed_pressure_gpa": printed,
                "volume_step_percent": 100 * collapse,
                "printed_volume_step_percent": step,
            }
        )
    return result


def greigite_marker_fit() -> dict:
    """BM3 through the ten plotted FIM-SP states (volume per conventional cell).

    Circular: ``greigite_figure_5`` shows that the plotted pressures are
    derivatives of the authors' own fit.
    """
    data = dataset("greigite", "greigite_huang_2017_figure5_fim_sp_digitized")
    p, v = data["pressure_gpa"], data["volume_a3_conventional_cell"]
    source = (8 * FE3S4["FIM-SP"][1], *FE3S4["FIM-SP"][2:])
    fit = least_squares(lambda c: bm3(v, *c) - p, source, x_scale=source, xtol=1e-12)
    return {
        "observations": len(p),
        "parameters": dict(zip(("V0", "K0", "K0_prime"), map(float, fit.x))),
        "standard_errors": dict(
            zip(("V0", "K0", "K0_prime"), map(float, standard_errors(fit)))
        ),
        "rmse_gpa": float(np.sqrt(np.mean(fit.fun**2))),
        "published_rmse_gpa": float(np.sqrt(np.mean((bm3(v, *source) - p) ** 2))),
    }


def greigite_figure_5() -> dict[str, dict]:
    """Scatter of the plotted states of each phase about Table 1 and one BM3.

    ``rounding_gpa`` is the largest pressure change the rounding of the
    Table 1 coefficients allows at each state.
    """
    data = dataset("greigite", "greigite_huang_2017_figure5_fim_sp_digitized")
    states = {"FIM-SP": (data["volume_a3_conventional_cell"] / 8, data["pressure_gpa"])}
    for phase, (largest, pressures) in FIGURE_5.items():
        states[phase] = (largest - np.arange(len(pressures)), np.array(pressures))
    result = {}
    for phase, (v, p) in states.items():
        source = np.array(FE3S4[phase][1:])
        fit = least_squares(
            lambda c, v=v, p=p: bm3(v, *c) - p, source, x_scale=source, xtol=1e-12
        )
        corners = [
            np.abs(bm3(v, *(source + 0.05 * np.array(sign))) - bm3(v, *source))
            for sign in itertools.product((-1, 1), repeat=3)
        ]
        result[phase] = {
            "observations": len(p),
            "table_1_difference_gpa": np.abs(p - bm3(v, *source)),
            "rounding_gpa": np.max(corners, axis=0),
            "refit_rmse_gpa": float(np.sqrt(np.mean(fit.fun**2))),
        }
    return result


def liquid_outcome(record) -> dict:
    result = liquid_fit()
    published = {"K0": (16.5, 0.5), "K0_prime": (6.21, None)}
    check_published(record, published)
    comparisons = compare(
        published,
        {n: (result["parameters"][n], result["standard_errors"][n]) for n in published},
    )
    return {
        "status": status(comparisons),
        "dataset_identifiers": [
            "fes_liquid_morard_2018_figure9_velocity",
            "fes_liquid_morard_2018_table1",
        ],
        "observations": result["observations"],
        "selection": "Four plotted Fe49S51 sound velocities and both Table 1 densities, all at 1900 K.",
        "fit_kind": "liquid_velocity_density",
        "objective": "velocity and density residuals weighted by the plotted and printed errors",
        "absolute_sigma": False,
        "free_parameters": list(published),
        "fixed_parameters": ["V0"],
        "parameters": comparisons,
        "degrees_of_freedom": result["degrees_of_freedom"],
        "reduced_chi_square": result["reduced_chi_square"],
        "solver_success": result["solver_success"],
        "qualification": "The temperatures of the velocity runs are not published in the sources read; 1900 K is the temperature printed on the figures. At 1650 K the same fit gives K0 = {:.1f} GPa and K0' = {:.1f}. The thermal law is inferred from the paper's Figure 10.".format(
            *liquid_fit(1650.0)["parameters"].values()
        ),
        "reproduction_report": REPORT,
    }


def greigite_outcome(record) -> dict:
    v0, k0, kp = FE3S4["FIM-SP"][1:]
    stored = {"V0": (round(8 * v0, 6), None), "K0": (k0, None), "K0_prime": (kp, None)}
    check_published(record, stored)
    fit, steps = greigite_marker_fit(), greigite_transitions()
    if any(
        abs(s["pressure_gpa"] - s["printed_pressure_gpa"]) > 0.35 for s in steps
    ) or not np.isclose(fit["parameters"]["K0"], 56.6, atol=2.0):
        raise AssertionError("Huang et al. source-equation check failed")
    return {
        "status": "source_reconstruction",
        "comparison_scope": "source_equation",
        "fit_kind": "source_curve_validation_only",
        "dataset_identifiers": ["greigite_huang_2017_figure5_fim_sp_digitized"],
        "observations": fit["observations"],
        "selection": "The ten FIM-SP states of Figure 5.",
        "source_equation_check": {"plotted_states": fit, "transitions": steps},
        "qualification": "The plotted states and the three printed transition pressures agree with Table 1. The plotted pressures come from the authors' own fit, so refitting them is circular; the calculated energies are not published.",
        "reproduction_report": REPORT,
    }


def ledger_outcome(record) -> dict:
    if record["identifier"].startswith("fes_liquid_"):
        return liquid_outcome(record)
    return greigite_outcome(record)


def liquid_panels(fitted) -> list[dict]:
    """Velocities and densities with the published and the stored refit K0, K0'."""
    sound, density = liquid_data()
    result = []
    for index, (title, table, name, unit) in enumerate(
        (
            ("Liquid FeS density at 1900 K", density, "density_1900k_kg_m3", "kg/m³"),
            ("Liquid FeS sound velocity", sound, "velocity_m_s", "m/s"),
        )
    ):
        p = table["pressure_gpa"]
        grid = np.linspace(2.0, 7.0, 120)

        def model(x, c, index=index):
            return np.array([liquid_state(xi, 1900.0, *c)[index] for xi in x])

        pair = (LIQUID[1:], fitted)
        result.append(
            {
                "title": title,
                "x": p,
                "observed": table[name],
                "sigma": table[name + "_error"],
                "predictions": [model(p, c) for c in pair],
                "grid": grid,
                "curves": [model(grid, c) for c in pair],
                "unit": unit,
            }
        )
    return result


def reproduce() -> dict:
    return {
        "fe09s_solid_branch": hugoniot_fit("solid"),
        "fe09s_liquid": hugoniot_fit("liquid"),
        "fes_liquid_figure_10_differences": figure_10_differences(),
        "fes_liquid": liquid_fit(),
        "fes_liquid_velocities_at_1650_k": liquid_fit(1650.0),
        "fes_liquid_k0_prime_fixed": liquid_fit(k0_prime=LIQUID[2]),
        "greigite_transitions": greigite_transitions(),
        "greigite_plotted_states": greigite_marker_fit(),
        "greigite_figure_5": {
            phase: {
                "observations": item["observations"],
                "largest_table_1_difference_gpa": float(
                    item["table_1_difference_gpa"].max()
                ),
                "refit_rmse_gpa": item["refit_rmse_gpa"],
            }
            for phase, item in greigite_figure_5().items()
        },
    }


if __name__ == "__main__":
    print(json.dumps(reproduce(), indent=2))
