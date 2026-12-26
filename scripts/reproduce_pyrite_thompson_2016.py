"""Audit the bundled pyrite EOS records against their primary P-V-T tables.

Sources: Thompson et al. (2016), Tables 1-2 and Supplemental Table S1 (accepted
manuscript), and Merkel et al. (2002), Tables 1 and 4. The equations below are
written out from the papers and do not call Peritheos. Refits are diagnostics,
never replacements for the published coefficients.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.optimize import least_squares

from scripts.fe_s_comparison import check_published

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "peritheos/data/datasets"
S1 = DATA / "pyrite-thompson-2016-table-s1.csv"
NE1 = DATA / "pyrite-merkel-2002-table1.csv"
CARD = ROOT / "peritheos/data/materials/pyrite.eosmat"
REPORT = ROOT / "docs/data/pyrite-thompson-2016-merkel-2002-reproduction.json"

GAS_CONSTANT = 8.314462618
CELL = 4 / 0.602214076  # Z = 4: angstrom^3 per conventional cell from cm^3/mol
T_REF = 300.0
V0_THOMPSON = 23.93  # cm^3/mol, Table 2, held fixed
V0_MERKEL = 5.417**3 / CELL  # zero-pressure lattice constant 5.417(5) angstrom
THETA0 = 624.0  # K, Table 2
ATOMS = 3

MERKEL = "pyrite_merkel_2002_bm3"
VINET = "pyrite_thompson_2016_vinet_debye_quadratic"
BM3 = "pyrite_thompson_2016_bm3_debye_quadratic"
PUBLISHED = {
    MERKEL: {"K0": (133.5, 5.2), "K0_prime": (5.73, 0.58)},
    VINET: {"K0": (139.7, 1.5), "K0_prime": (5.69, 0.19), "q": (2.04, 0.28)},
    BM3: {"K0": (140.2, 1.5), "K0_prime": (5.52, 0.19), "q": (2.14, 0.29)},
}
FIXED = {VINET: (1.39, 2.53e-3), BM3: (1.40, 2.51e-3)}  # gamma0, A2 in J/K^2/mol


def vinet(volume, v0, k0, kp):
    """Vinet equation of Thompson et al. (2016), p. 7."""
    eta = (volume / v0) ** (1 / 3)
    return 3 * k0 * (1 - eta) / eta**2 * np.exp(1.5 * (kp - 1) * (1 - eta))


def birch_murnaghan(volume, v0, k0, kp):
    x = (v0 / volume) ** (1 / 3)
    return 1.5 * k0 * (x**7 - x**5) * (1 + 0.75 * (kp - 4) * (x**2 - 1))


def debye_energy(theta, temperature):
    """Debye thermal energy per mole of FeS2, without zero-point energy."""
    z = theta / temperature
    integral = quad(lambda x: x**3 / math.expm1(x) if x else 0.0, 0, z)[0]
    return 9 * ATOMS * GAS_CONSTANT * temperature * integral / z**3


def thermal_pressure(volume, temperature, gamma0, q, a2):
    """(gamma/V)[E_D(T)-E_D(300)+A2(T^2-300^2)/2], p. 8, in GPa."""

    def one(v, t):
        gamma = gamma0 * (v / V0_THOMPSON) ** q
        theta = THETA0 * math.exp((gamma0 - gamma) / q)
        energy = debye_energy(theta, t) - debye_energy(theta, T_REF)
        return gamma / v * (energy + 0.5 * a2 * (t**2 - T_REF**2)) * 1e-3

    return np.array([one(v, t) for v, t in np.broadcast(volume, temperature)])


COLD = {MERKEL: birch_murnaghan, VINET: vinet, BM3: birch_murnaghan}


def read_table(path, names):
    with path.open(newline="", encoding="utf-8") as stream:
        rows = list(csv.DictReader(stream))
    return [
        np.array([float(row[name]) if row[name] else 0.0 for row in rows])
        for name in names
    ]


def thompson_rows():
    return read_table(
        S1,
        [
            "pressure_gpa",
            "pressure_uncertainty_gpa",
            "molar_volume_cm3_mol",
            "molar_volume_uncertainty_cm3_mol",
            "temperature_k",
            "temperature_uncertainty_k",
        ],
    )


def merkel_rows():
    return read_table(
        NE1,
        [
            "pressure_gpa",
            "pressure_uncertainty_gpa",
            "molar_volume_cm3_mol",
            "molar_volume_uncertainty_cm3_mol",
        ],
    )


def _regress(pressure_of, pressure, sigmas, start, weighted=True):
    """Pressure residuals with effective variance; errors scaled by chi^2/dof.

    ``sigmas`` holds the pressure error and, for each further coordinate, a
    pair of its error and a function giving the pressure derivative.
    """

    def residuals(parameters):
        difference = pressure_of(parameters) - pressure
        if not weighted:
            return difference
        variance = sigmas[0] ** 2
        for error, derivative in sigmas[1:]:
            variance = variance + (derivative(parameters) * error) ** 2
        return difference / np.sqrt(variance)

    fit = least_squares(residuals, start, x_scale=np.abs(start), xtol=1e-12, ftol=1e-12)
    if not fit.success:
        raise RuntimeError(fit.message)
    degrees = len(pressure) - len(start)
    reduced = 2 * fit.cost / degrees
    errors = np.sqrt(np.diag(np.linalg.inv(fit.jac.T @ fit.jac)) * reduced)
    difference = pressure_of(fit.x) - pressure
    return {
        "values": fit.x.tolist(),
        "errors": errors.tolist(),
        "observations": len(pressure),
        "reduced_chi_square": float(reduced) if weighted else None,
        "rmse_gpa": float(np.sqrt(np.mean(difference**2))),
    }


def cold_fit(record, rows, v0, weighted=True):
    pressure, sigma_p, volume, sigma_v = rows
    curve = COLD[record]
    step = 1e-4 * volume

    def slope(p):
        return (curve(volume + step, v0, *p) - curve(volume - step, v0, *p)) / (
            2 * step
        )

    return _regress(
        lambda p: curve(volume, v0, *p),
        pressure,
        [sigma_p, (sigma_v, slope)],
        [140.0, 5.0],
        weighted,
    )


def total_pressure(record, volume, temperature, k0, kp, q):
    gamma0, a2 = FIXED[record]
    return COLD[record](volume, V0_THOMPSON, k0, kp) + thermal_pressure(
        volume, temperature, gamma0, q, a2
    )


def thermal_fit(record, rows, weighted=True):
    """Refit q on the laser-heated rows with the printed K0 and K0' held."""
    pressure, sigma_p, volume, sigma_v, temperature, sigma_t = rows
    k0, kp = (PUBLISHED[record][name][0] for name in ("K0", "K0_prime"))

    def model(p, dv=0.0, dt=0.0):
        return total_pressure(
            record, volume * (1 + dv), temperature * (1 + dt), k0, kp, p[0]
        )

    h = 1e-4
    return _regress(
        model,
        pressure,
        [
            sigma_p,
            (sigma_v, lambda p: (model(p, dv=h) - model(p, dv=-h)) / (2 * h * volume)),
            (
                sigma_t,
                lambda p: (model(p, dt=h) - model(p, dt=-h)) / (2 * h * temperature),
            ),
        ],
        [1.5],
        weighted,
    )


def published_rmse(record):
    if record == MERKEL:
        pressure, _, volume, _ = merkel_rows()
        calculated = birch_murnaghan(volume, V0_MERKEL, 133.5, 5.73)
    else:
        pressure, _, volume, _, temperature, _ = thompson_rows()
        cold = merkel_rows()
        pressure = np.r_[pressure, cold[0]]
        volume = np.r_[volume, cold[2]]
        temperature = np.r_[temperature, np.full(len(cold[0]), T_REF)]
        calculated = total_pressure(
            record,
            volume,
            temperature,
            *(PUBLISHED[record][name][0] for name in ("K0", "K0_prime", "q")),
        )
    return float(np.sqrt(np.mean((calculated - pressure) ** 2)))


def refit(record, weighted=True):
    """Staged replay: 300 K isotherm first, then q on the heated rows."""
    ne1 = merkel_rows()
    if record == MERKEL:
        return [cold_fit(record, ne1, V0_MERKEL, weighted)]
    rows = thompson_rows()
    ambient = rows[4] == T_REF
    cold = [np.r_[a[ambient], b] for a, b in zip(rows[:4], ne1)]
    return [
        cold_fit(record, cold, V0_THOMPSON, weighted),
        thermal_fit(record, [column[~ambient] for column in rows], weighted),
    ]


def compare(record, stages):
    values = [value for stage in stages for value in stage["values"]]
    errors = [error for stage in stages for error in stage["errors"]]
    limits = {"K0": 0.15, "K0_prime": 0.20, "q": 0.25}
    result = []
    for (name, (source, source_error)), value, error in zip(
        PUBLISHED[record].items(), values, errors
    ):
        difference = value - source
        relative = abs(difference / source)
        prefix = "rt_eos." if record != MERKEL and name != "q" else ""
        result.append(
            {
                "parameter": prefix + name,
                "published": source,
                "published_error": source_error,
                "refit": value,
                "refit_error": error,
                "difference": difference,
                "relative_difference": relative,
                "similar": bool(
                    relative <= limits[name]
                    or (name == "K0_prime" and abs(difference) <= 1.0)
                ),
                "within_combined_2sigma": bool(
                    abs(difference) <= 2 * math.hypot(source_error, error)
                ),
            }
        )
    return result


QUALIFICATION = {
    MERKEL: "V0 fixed at the ambient 5.417 Å cell; effective pressure-volume variance. The paper does not state its weights.",
    VINET: "Staged: K0 and K0' on the 20 rows at room temperature (12 of Table S1, 8 of Merkel run NE1), then q on the 46 heated rows with the printed K0, K0', gamma0, theta0 and A2 held. Effective variance from the reported P, V and T errors. The staging and weights are assumed; the paper states neither.",
}
QUALIFICATION[BM3] = QUALIFICATION[VINET]


def ledger_outcome(record):
    """Row for the shared record-level refit ledger."""
    identifier = record["identifier"]
    check_published(record, PUBLISHED[identifier])
    stages = refit(identifier)
    parameters = compare(identifier, stages)
    parity = all(p["similar"] and p["within_combined_2sigma"] for p in parameters)
    similar = all(p["similar"] or p["within_combined_2sigma"] for p in parameters)
    status = "parity" if parity else "similar" if similar else "parity_not_achieved"
    pressure, _, _, _, temperature, _ = thompson_rows()
    if identifier == MERKEL:
        pressure, temperature = merkel_rows()[0], np.array([293.0])
    fixed = ["V0"]
    if identifier != MERKEL:
        fixed += ["Tr", "theta0", "gamma0", "n", "A"]
        # The cold stage also holds the 293 K rows of Merkel run NE1.
        temperature = np.r_[temperature, 293.0]
    return {
        "status": status,
        "dataset_identifiers": list(record.get("fit_datasets", [])),
        "fit_kind": "isothermal_pv" if identifier == MERKEL else "staged_pvt",
        "objective": "effective_variance",
        "free_parameters": [p["parameter"] for p in parameters],
        "fixed_parameters": fixed,
        "parameters": parameters,
        "observations": sum(stage["observations"] for stage in stages),
        "observed_pressure_range_gpa": [float(pressure.min()), float(pressure.max())],
        "observed_temperature_range_k": [
            float(temperature.min()),
            float(temperature.max()),
        ],
        "solver_success": True,
        "published_rmse_gpa": published_rmse(identifier),
        "qualification": QUALIFICATION[identifier],
        "reason": QUALIFICATION[identifier],
    }


def reproduce():
    rows = thompson_rows()
    ambient = rows[4] == T_REF
    own_rows_only = cold_fit(
        VINET, [column[ambient] for column in rows[:4]], V0_THOMPSON
    )
    alpha, heat_capacity = 25.7e-6, 62.17  # Table 2
    gamma = {}
    for record in (VINET, BM3):
        k0 = PUBLISHED[record]["K0"][0]
        value = FIXED[record][0]
        ks = k0 * (1 + alpha * value * T_REF)
        gamma[record] = alpha * ks * 1e3 * V0_THOMPSON / heat_capacity
    return {
        "records": {
            record: {
                "published_rmse_gpa": published_rmse(record),
                "effective_variance": refit(record),
                "unweighted_sensitivity": refit(record, weighted=False),
                "comparison": compare(record, refit(record)),
            }
            for record in PUBLISHED
        },
        "gamma0_from_table2": gamma,
        "abstract_versus_table1": {
            "abstract": {"K0": 141.2, "K0_prime": 5.56, "q": 2.06},
            "vinet_refit_of_the_12_own_300_k_rows_only": own_rows_only,
        },
    }


def native_checks(card):
    """Largest differences between Peritheos and the equations above."""
    from peritheos import Material, load_eosmat

    material = Material.from_eosmat(load_eosmat(card), require_primary_validation=False)
    pressure, _, volume, _, temperature, _ = thompson_rows()
    result = {}
    for record in (VINET, BM3):
        eos = material.get_eos_record(record)
        source = total_pressure(
            record,
            volume,
            temperature,
            *(PUBLISHED[record][name][0] for name in ("K0", "K0_prime", "q")),
        )
        native = np.array(
            [float(eos.pressure(v * CELL, t)) for v, t in zip(volume, temperature)]
        )
        inverse = np.array(
            [float(eos.volume(p, t)) for p, t in zip(native, temperature)]
        )
        result[record] = {
            "max_pressure_difference_gpa": float(np.max(np.abs(native - source))),
            "max_volume_roundtrip_a3": float(np.max(np.abs(inverse - volume * CELL))),
        }
    cold = merkel_rows()
    eos = material.get_eos_record(MERKEL)
    native = np.array([float(eos.pressure(v * CELL)) for v in cold[2]])
    source = birch_murnaghan(cold[2], V0_MERKEL, 133.5, 5.73)
    result[MERKEL] = {
        "max_pressure_difference_gpa": float(np.max(np.abs(native - source))),
        "max_volume_roundtrip_a3": float(
            np.max(
                np.abs(
                    np.array([float(eos.volume(p)) for p in native]) - cold[2] * CELL
                )
            )
        ),
    }
    return result


def _close(left, right):
    if isinstance(left, dict):
        return left.keys() == right.keys() and all(
            _close(left[k], right[k]) for k in left
        )
    if isinstance(left, list):
        return len(left) == len(right) and all(map(_close, left, right))
    if isinstance(left, float) and isinstance(right, float):
        return bool(np.isclose(left, right, rtol=1e-4, atol=1e-6))
    return left == right


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    result = reproduce()
    for record, check in native_checks(CARD).items():
        if check["max_pressure_difference_gpa"] > 1e-3:
            raise SystemExit(f"{record}: Peritheos differs from the source equation")
        print(record, check)
    if args.check:
        if not _close(result, json.loads(REPORT.read_text(encoding="utf-8"))):
            raise SystemExit("Pyrite reproduction report is stale")
        print("Pyrite reproduction verified")
    else:
        REPORT.write_bytes((json.dumps(result, indent=2) + "\n").encode("utf-8"))
        print(REPORT.relative_to(ROOT))


if __name__ == "__main__":
    main()
