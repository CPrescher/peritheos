"""Refits of the Thompson (2020) and Valencia (2022) Fe3S equations.

Thompson et al. (2020): the 300 K BM3 is refitted to the markers of Figure 3 and
both thermal terms to the 79 heated points of Figure 4, whose temperatures are
plotted in Figure 1. Valencia et al. (2022): the static BM3 is refitted to the
calculated energies of Figure 2. No result replaces a published coefficient.
"""

from __future__ import annotations

import csv
import json
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq, least_squares

from scripts.fe_s_comparison import check_published, compare, standard_errors, status

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "peritheos/data/datasets"
COLD = "fe3s_thompson_2020_figure3_300k_digitized"
HEATED = "fe3s_thompson_2020_figures4_5_heated_digitized"
ENERGY = "fe3s_valencia_2022_figure2_tetragonal_fm_digitized"
FILES = {
    COLD: "fe3s-thompson-2020-figure3-300k-vector-digitized.csv",
    HEATED: "fe3s-thompson-2020-figures4-5-heated-vector-digitized.csv",
    ENERGY: "fe3s-valencia-2022-figure2-tetragonal-fm-digitized.csv",
}
REPORT = "docs/literature-reproductions/fe3s-thompson-2020-valencia-2022.md"
RECORDS = {
    "fe3s_thompson_2020_combined_300k_bm3": "cold",
    "fe3s_thompson_2020_bm3_mgd": "mgd",
    "fe3s_thompson_2020_bm3_linear_thermal": "linear",
    "fe3s_valencia_2022_static_bm3": "static",
}

V0, K0, K0_PRIME = 377.0, 126.0, 5.1  # Table 1, combined 300 K fit
GAMMA0, Q, THETA0 = 1.01, 1.0, 417.0  # Table 1, MGD row with q fixed
ALPHA_KT = 0.0035  # GPa/K, Table 1
R_GAS, N_A = 8.314462618, 6.02214076e23
FE3S_MASS = 3 * 55.845 + 32.06
# Table 2: temperature, pressure, density, volume per atom, K_T
TABLE_2 = (
    (300, 140, 10.48, 7.907, 715),
    (300, 250, 11.83, 7.004, 1132),
    (300, 330, 12.60, 6.577, 1427),
    (5500, 140, 10.20, 8.123, 643),
    (5500, 250, 11.63, 7.122, 1063),
    (5500, 330, 12.43, 6.664, 1360),
)
STATIC = (339.0, 175.0, 5.1)  # Valencia Table 1, per 8-formula-unit cell
EV_PER_GPA_A3 = 1 / 160.2176634


def rows(identifier):
    with (DATA / FILES[identifier]).open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def column(table, name):
    return np.array([float(row[name]) for row in table])


def bm3(volume, v0=V0, k0=K0, kp=K0_PRIME):
    x = (v0 / np.asarray(volume, dtype=float)) ** (1 / 3)
    return 1.5 * k0 * (x**7 - x**5) * (1 + 0.75 * (kp - 4) * (x * x - 1))


def _debye(x):
    return 3 / x**3 * quad(lambda t: t**3 / np.expm1(t) if t else 0.0, 0, x)[0]


def mgd_thermal(volume, temperature, gamma0=GAMMA0, q=Q):
    """Mie-Grueneisen-Debye pressure above 300 K, integrated theta(V), 4 atoms."""
    gamma = gamma0 * (volume / V0) ** q
    theta = THETA0 * np.exp((gamma0 - gamma) / q)
    molar = volume / 8 * N_A * 1e-30  # m^3/mol

    def energy(t):
        return 12 * R_GAS * t * _debye(theta / t)

    return gamma / molar * (energy(temperature) - energy(300.0)) / 1e9


def linear_thermal(volume, temperature):
    return ALPHA_KT * (temperature - 300.0)


def cold_fit():
    table = rows(COLD)
    p = column(table, "pressure_gpa")
    v = column(table, "volume_a3_conventional_cell")
    fit = least_squares(
        lambda c: bm3(v, V0, *c) - p, [150.0, 4.0], x_scale=[100.0, 5.0], xtol=1e-13
    )
    dof = len(p) - 2
    covariance = np.linalg.inv(fit.jac.T @ fit.jac) * np.sum(fit.fun**2) / dof
    return {
        "observations": len(p),
        "parameters": dict(zip(("K0", "K0_prime"), map(float, fit.x))),
        "standard_errors": dict(
            zip(("K0", "K0_prime"), map(float, np.sqrt(np.diag(covariance))))
        ),
        "degrees_of_freedom": dof,
        "pressure_range_gpa": [float(p.min()), float(p.max())],
        "rmse_gpa": float(np.sqrt(np.mean(fit.fun**2))),
        "published_rmse_gpa": float(np.sqrt(np.mean((bm3(v) - p) ** 2))),
        "solver_success": bool(fit.success),
    }


def table_2(thermal):
    """Calculated minus printed Table 2 values."""
    result = []
    for t, p, density, volume, bulk in TABLE_2:

        def pressure(v, t=t):
            return bm3(v) + (thermal(v, t) if t > 300 else 0.0)

        v = brentq(lambda x, p=p: pressure(x) - p, 180, 380)
        kt = -v * (pressure(v * 1.0005) - pressure(v * 0.9995)) / (0.001 * v)
        rho = 8 * FE3S_MASS / (v * N_A * 1e-24)
        result.append(
            {
                "temperature_k": t,
                "pressure_gpa": p,
                "volume_per_atom_difference_a3": float(v / 32 - volume),
                "density_difference_g_cm3": float(rho - density),
                "bulk_modulus_difference_gpa": float(kt - bulk),
            }
        )
    return result


def thermal_fit(kind, cold=(K0, K0_PRIME)):
    """Unweighted pressure fit of the thermal coefficient, cold curve fixed."""
    table = rows(HEATED)
    p = column(table, "pressure_gpa")
    v = column(table, "volume_a3_conventional_cell")
    t = column(table, "temperature_k")
    base = bm3(v, V0, *cold) - p

    def term(c):
        if kind == "linear":
            return c[0] * (t - 300.0)
        q = c[1] if kind == "mgd_free_q" else Q
        return np.array([mgd_thermal(vi, ti, c[0], q) for vi, ti in zip(v, t)])

    names, start = {
        "linear": (["alpha_KT"], [0.004]),
        "mgd": (["gamma0"], [1.2]),
        "mgd_free_q": (["gamma0", "q"], [1.2, 1.2]),
    }[kind]
    fit = least_squares(lambda c: base + term(c), start, x_scale=start, xtol=1e-12)
    published = {"linear": [ALPHA_KT], "mgd": [GAMMA0], "mgd_free_q": [0.9, 0.6]}[kind]
    return {
        "observations": len(p),
        "parameters": dict(zip(names, map(float, fit.x))),
        "standard_errors": dict(zip(names, map(float, standard_errors(fit)))),
        "pressure_range_gpa": [float(p.min()), float(p.max())],
        "temperature_range_k": [float(t.min()), float(t.max())],
        "degrees_of_freedom": len(p) - len(names),
        "rmse_gpa": float(np.sqrt(np.mean(fit.fun**2))),
        "published_rmse_gpa": float(np.sqrt(np.mean((base + term(published)) ** 2))),
        "solver_success": bool(fit.success),
    }


def misfit_check(thermal, field):
    """Plotted Figure 5 misfits against the published equation, in percent.

    The axis label says calculated minus observed; both signs are evaluated.
    """
    table = rows(HEATED)
    p = column(table, "pressure_gpa")
    v = column(table, "volume_a3_conventional_cell")
    t = column(table, "temperature_k")
    plotted = column(table, field)
    calculated = bm3(v) + np.array([thermal(vi, ti) for vi, ti in zip(v, t)])
    percent = 100 * (p - calculated) / p
    return {
        "observed_minus_calculated_rms": float(
            np.sqrt(np.mean((percent - plotted) ** 2))
        ),
        "axis_label_calculated_minus_observed_rms": float(
            np.sqrt(np.mean((-percent - plotted) ** 2))
        ),
    }


def static_states():
    """Volume (A^3 per cell) and energy (eV per cell) of the Figure 2 markers."""
    table = rows(ENERGY)
    return (
        8 * column(table, "volume_a3_formula_unit"),
        8 * column(table, "energy_ev_formula_unit"),
    )


def bm3_energy(volume, e0, v0, k0, kp):
    y = (v0 / volume) ** (2 / 3)
    return e0 + 9 * v0 * k0 / 16 * EV_PER_GPA_A3 * (
        (y - 1) ** 3 * kp + (y - 1) ** 2 * (6 - 4 * y)
    )


def static_fit(limit=None):
    """Unweighted energy fit; ``limit`` keeps states below a pressure in GPa."""
    v, e = static_states()
    if limit is not None:
        keep = bm3(v, *STATIC) < limit
        v, e = v[keep], e[keep]
    fit = least_squares(
        lambda c: bm3_energy(v, *c) - e,
        [e.min(), 350.0, 150.0, 4.0],
        x_scale=[1.0, 300.0, 100.0, 5.0],
        xtol=1e-13,
    )
    offset = float(np.mean(e - bm3_energy(v, 0.0, *STATIC)))
    source = bm3_energy(v, offset, *STATIC)
    names = ("E0", "V0", "K0", "K0_prime")
    return {
        "observations": len(v),
        "parameters": dict(zip(names, map(float, fit.x))),
        "standard_errors": dict(zip(names, map(float, standard_errors(fit)))),
        "published_energy_offset_ev": offset,
        "degrees_of_freedom": len(v) - 4,
        # per formula unit, eight in the cell
        "rmse_mev_per_formula_unit": float(125 * np.sqrt(np.mean(fit.fun**2))),
        "published_rmse_mev_per_formula_unit": float(
            125 * np.sqrt(np.mean((source - e) ** 2))
        ),
        "solver_success": bool(fit.success),
    }


@lru_cache(maxsize=1)
def reproduce():
    return {
        "cold": cold_fit(),
        "mgd": {
            **thermal_fit("mgd"),
            "table_2": table_2(mgd_thermal),
            "figure_5_percent": misfit_check(mgd_thermal, "misfit_mgd_percent"),
        },
        "mgd_free_q": thermal_fit("mgd_free_q"),
        "linear": {
            **thermal_fit("linear"),
            "figure_5_percent": misfit_check(
                linear_thermal, "misfit_linear_thermal_percent"
            ),
        },
        "refitted_cold_curve": {
            kind: thermal_fit(kind, cold=tuple(cold_fit()["parameters"].values()))
            for kind in ("mgd", "linear")
        },
        "static": static_fit(),
        "static_below_50_gpa": static_fit(50.0),
    }


PUBLISHED = {
    "cold": {"K0": (126.0, 2.0), "K0_prime": (5.1, 0.1)},
    "mgd": {"gamma0": (GAMMA0, 0.03)},
    "linear": {"alpha_KT": (ALPHA_KT, 0.0001)},
    "static": {name: (v, None) for name, v in zip(("V0", "K0", "K0_prime"), STATIC)},
}
COLUMNS = {
    "pressure": "pressure_gpa",
    "volume": "volume_a3_conventional_cell",
    "temperature": "temperature_k",
}
QUALIFICATION = {
    "cold": "Fitted to digitized markers. The Seagle and Chen pressures are Thompson et al.'s recalculated values, not the original ones.",
    "thermal": "Temperatures are read from Figure 1 and paired with the Figure 4 points by marker, temperature bin and pressure. The cold coefficients are held at the published values, as in the paper; its weights are not stated.",
    "static": "Fitted to all 16 plotted ferromagnetic states, as the text describes. The paper treats Fe3S as non-magnetic above 50 GPa; the states below 50 GPa alone give V0 = 339.2, K0 = 173 and K0' = 5.1. The paper does not state the volume range.",
}


def ledger_outcome(record):
    kind = RECORDS[record["identifier"]]
    check_published(record, PUBLISHED[kind])
    result = reproduce()[kind]
    refit = {
        name: (result["parameters"][name], result["standard_errors"][name])
        for name in PUBLISHED[kind]
    }
    comparisons = compare(PUBLISHED[kind], refit)
    outcome = {
        "status": status(comparisons),
        "observations": result["observations"],
        "absolute_sigma": False,
        "free_parameters": list(PUBLISHED[kind]),
        "parameters": comparisons,
        "degrees_of_freedom": result["degrees_of_freedom"],
        "solver_success": result["solver_success"],
        "reproduction_report": REPORT,
    }
    if kind == "static":
        return {
            **outcome,
            "dataset_identifiers": [ENERGY],
            "selection": "All 16 ferromagnetic tetragonal markers of Figure 2.",
            "fit_kind": "static_energy_volume",
            "objective": "unweighted energy residuals; source weights not stated",
            "fixed_parameters": [],
            "rmse_mev_per_formula_unit": result["rmse_mev_per_formula_unit"],
            "published_rmse_mev_per_formula_unit": result[
                "published_rmse_mev_per_formula_unit"
            ],
            "qualification": QUALIFICATION["static"],
        }
    outcome.update(
        {
            "objective": "unweighted pressure residuals; source weights not stated",
            "observed_pressure_range_gpa": result["pressure_range_gpa"],
            "rmse_gpa": result["rmse_gpa"],
            "published_rmse_gpa": result["published_rmse_gpa"],
        }
    )
    if kind == "cold":
        return {
            **outcome,
            "dataset_identifiers": [COLD],
            "selection": "All 300 K markers of Figure 3: Kamada (2014), Chen (2007), Seagle (2006) and four new points.",
            "fit_kind": "independent_300k_pressure_fit",
            "fixed_parameters": ["V0"],
            "qualification": QUALIFICATION["cold"],
        }
    return {
        **outcome,
        "dataset_identifiers": [HEATED],
        "selection": "All 79 heated markers of Figure 4.",
        "columns": COLUMNS,
        "fit_kind": "thermal_pressure_fit",
        "fixed_parameters": ["V0", "K0", "K0_prime", "Tr"]
        + (["theta0", "q", "n"] if kind == "mgd" else []),
        "observed_temperature_range_k": result["temperature_range_k"],
        "qualification": QUALIFICATION["thermal"],
    }


def energy_panel(refit):
    """Figure 2 states with both equations, for the reconstruction report.

    ``refit`` holds the stored V0, K0 and K0'. Nothing is fitted here: the best
    energy offset for given coefficients is the mean difference.
    """
    v, e = static_states()
    grid = np.linspace(v.min(), v.max(), 160)
    source, fitted = (
        (float(np.mean(e - bm3_energy(v, 0.0, *c))), *c) for c in (STATIC, refit)
    )
    return {
        "x": v,
        "observed": 125 * (e - fitted[0]),
        "predictions": [
            125 * (bm3_energy(v, *c) - fitted[0]) for c in (source, fitted)
        ],
        "grid": grid,
        "curves": [125 * (bm3_energy(grid, *c) - fitted[0]) for c in (source, fitted)],
    }


if __name__ == "__main__":
    print(json.dumps(reproduce(), indent=2, allow_nan=False))
