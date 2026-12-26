"""Check the static Pnma Fe2S BM3 of Bazhanova, Roizen and Oganov (2017).

Table 3 prints the coefficients per atom and Table 1 prints the relaxed cell
at 300 GPa. The compression points are not published, so there is no refit.
Two results of the paper that do not come from the fit are compared instead: that
cell, and the pressure change of the formation enthalpies in Figure 3a, which is
the integral of the reaction volume.
"""

from __future__ import annotations

import json
from itertools import product
from math import dist, prod
from pathlib import Path

from scipy.integrate import quad
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parents[1]
ATOMS_PER_CELL = 12
V0_PER_ATOM, K0, K0_PRIME = 10.69, 210.11, 4.74  # Table 3, page 1030
V0_ROUNDING = 0.005  # half the last printed digit of V0
CELL_300_GPA = (4.234, 3.178, 5.984)  # Table 1, page 1028
SITES_300_GPA = {
    "Fe_first_row": (0.6665, 0.25, 0.4304),
    "Fe_second_row": (0.4687, 0.75, 0.2053),
    "S": (0.7885, 0.75, 0.6052),
}
# Table 3, page 1030, per atom: V0 (A3), K0 (GPa), K0'.
ELEMENTS = {"Fe": (10.16, 303.37, 4.31), "S": (17.11, 66.71, 3.82)}
# Formation enthalpy of Fe2S (eV/atom), read from Figure 3a of arXiv:1703.01214.
FORMATION_ENTHALPY = {100: -0.9092, 200: -1.1712, 300: -1.3262, 400: -1.4142}
ENTHALPY_READING_ERROR = 0.003
EV_PER_GPA_A3 = 1 / 160.2176634
FE_S_BOND_LIMIT = 2.5  # angstrom; lies in the gap between shells at 300 GPa


def bm3_pressure(volume: float, v0: float, k0: float, k0_prime: float) -> float:
    """Evaluate the third-order Birch-Murnaghan law without Peritheos."""
    x = (v0 / volume) ** (1.0 / 3.0)
    return 1.5 * k0 * (x**7 - x**5) * (1.0 + 0.75 * (k0_prime - 4.0) * (x**2 - 1.0))


def equivalent_sites(site: tuple[float, float, float]) -> set[tuple[float, ...]]:
    """Return the Pnma (No. 62, standard setting) orbit of one site."""
    x, y, z = site
    half = [
        (x, y, z),
        (-x + 0.5, -y, z + 0.5),
        (-x, y + 0.5, -z),
        (x + 0.5, -y + 0.5, -z + 0.5),
    ]
    return {
        tuple(round((sign * value) % 1.0, 8) % 1.0 for value in position)
        for position in half
        for sign in (1, -1)
    }


def iron_sulfur_coordination(label: str) -> int:
    """Count S neighbours of one Fe site inside the bond limit."""
    centre = [f * a for f, a in zip(SITES_300_GPA[label], CELL_300_GPA)]
    return sum(
        dist(centre, [(f + t) * a for f, t, a in zip(position, shift, CELL_300_GPA)])
        < FE_S_BOND_LIMIT
        for position in equivalent_sites(SITES_300_GPA["S"])
        for shift in product((-1, 0, 1), repeat=3)
    )


def mean_volume(coefficients, low: float, high: float) -> float:
    """Pressure-averaged volume per atom between two pressures."""
    v0 = coefficients[0]

    def volume(p):
        return brentq(lambda v: bm3_pressure(v, *coefficients) - p, 0.2 * v0, 1.01 * v0)

    return quad(volume, low, high)[0] / (high - low)


def enthalpy_steps() -> list[dict[str, float]]:
    """Mean Fe2S volume from Figure 3a, with Fe and S from Table 3."""
    result = []
    for low, high in ((100, 200), (200, 300), (300, 400)):
        change = FORMATION_ENTHALPY[high] - FORMATION_ENTHALPY[low]
        elements = (
            2 * mean_volume(ELEMENTS["Fe"], low, high)
            + mean_volume(ELEMENTS["S"], low, high)
        ) / 3
        scale = 1 / (EV_PER_GPA_A3 * (high - low))
        result.append(
            {
                "pressure_gpa": [low, high],
                "mean_volume_from_enthalpy_a3_per_atom": elements + change * scale,
                "reading_error_a3_per_atom": 2**0.5 * ENTHALPY_READING_ERROR * scale,
                "mean_volume_from_eos_a3_per_atom": mean_volume(
                    (V0_PER_ATOM, K0, K0_PRIME), low, high
                ),
            }
        )
    return result


def ledger_outcome(record) -> dict[str, object]:
    cell, steps = reproduce(), enthalpy_steps()
    if abs(cell["eos_pressure_at_table_1_volume_gpa"] - 300) > 0.64 or any(
        abs(
            s["mean_volume_from_enthalpy_a3_per_atom"]
            - s["mean_volume_from_eos_a3_per_atom"]
        )
        > 2 * s["reading_error_a3_per_atom"]
        for s in steps
    ):
        raise AssertionError("Bazhanova Fe2S source-equation check failed")
    return {
        "status": "source_reconstruction",
        "comparison_scope": "source_equation",
        "fit_kind": "source_curve_validation_only",
        "dataset_identifiers": [],
        "selection": "The 300 GPa cell of Table 1 and the formation enthalpies of Figure 3a at 100, 200, 300 and 400 GPa.",
        "source_equation_check": {
            "pressure_at_table_1_volume_gpa": cell[
                "eos_pressure_at_table_1_volume_gpa"
            ],
            "formation_enthalpy_steps": steps,
        },
        "qualification": "The compression states are not published, so the coefficients cannot be refitted. The equation returns the 300 GPa cell of Table 1 and, with the paper's Fe and S equations, the pressure change of the plotted formation enthalpies within reading error.",
        "reproduction_report": "docs/literature-reproductions/bazhanova-2017-fe2s.md",
    }


def reproduce() -> dict[str, object]:
    """Compare the published EOS with the published 300 GPa structure."""
    v0 = V0_PER_ATOM * ATOMS_PER_CELL
    cell_volume = prod(CELL_300_GPA)
    pressure = bm3_pressure(cell_volume, v0, K0, K0_PRIME)
    volume = brentq(lambda v: bm3_pressure(v, v0, K0, K0_PRIME) - 300.0, 0.4 * v0, v0)
    rounding = max(
        abs(
            bm3_pressure(
                cell_volume,
                (V0_PER_ATOM + sign * V0_ROUNDING) * ATOMS_PER_CELL,
                K0,
                K0_PRIME,
            )
            - pressure
        )
        for sign in (-1, 1)
    )
    return {
        "V0_a3_per_cell": v0,
        "table_1_volume_a3_per_cell": cell_volume,
        "eos_pressure_at_table_1_volume_gpa": pressure,
        "eos_volume_at_300_gpa_a3_per_cell": volume,
        "pressure_change_from_v0_rounding_gpa": rounding,
        "sites_per_cell": {
            name: len(equivalent_sites(site)) for name, site in SITES_300_GPA.items()
        },
        "iron_sulfur_coordination": {
            name: iron_sulfur_coordination(name)
            for name in ("Fe_first_row", "Fe_second_row")
        },
        "c_over_a": CELL_300_GPA[2] / CELL_300_GPA[0],
    }


if __name__ == "__main__":
    print(json.dumps({**reproduce(), "enthalpy_steps": enthalpy_steps()}, indent=2))
