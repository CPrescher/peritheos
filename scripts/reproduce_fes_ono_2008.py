#!/usr/bin/env python3
"""Check the static GGA FeS equations of state of Ono (2008) and Bazhanova (2017).

The Birch-Murnaghan pressure is written out here, independently of Peritheos.
Printed values are compared directly. The calculated states of three phases are
plotted (Ono Figure 2, Bazhanova Figure 2c); they are digitized in the material
files, and the refit ledger fits them with errors in both variables. The fits
here show how the choice of residual changes the result.
"""

from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import brentq, least_squares

from scripts.fe_s_comparison import standard_errors

ROOT = Path(__file__).resolve().parents[1]
# Plotted calculated states: material file and dataset.
STATES = {
    "fes_ono_2008_gga_bm3": ("fes", "fes_ono_2008_figure2_fes_vi_digitized"),
    "fes_ii_ono_2008_gga_bm3": ("fes_ii", "fes_ii_ono_2008_figure2_digitized"),
    "fes_vii_pmmn_bazhanova_2017_gga_bm3": (
        "fes_vii_pmmn",
        "fes_vii_pmmn_bazhanova_2017_figure2c_digitized",
    ),
}

# V0 (A3 per stored cell), K0 (GPa), K0', formula units per stored cell.
# Ono Table 3 prints troilite as 682.80 A3 for 24 FeS. Bazhanova Table 3 prints
# 11.71 A3 per atom, four atoms per Pmmn cell.
COEFFICIENTS = {
    "troilite_ono_2008_gga_bm3": (682.80 / 2, 65.2, -1.28, 12),
    "fes_ii_ono_2008_gga_bm3": (109.57, 73.1, 0.94, 4),
    "fes_iii_ono_2008_gga_bm3": (293.57, 157.6, 5.02, 12),
    "fes_ono_2008_gga_bm3": (96.24, 175.7, 4.39, 4),
    "fes_vii_pmmn_ono_2008_gga_bm3": (46.95, 176.0, 4.35, 2),
    "fes_b2_ono_2008_gga_bm3": (23.15, 172.5, 4.54, 1),
    "fes_vii_pmmn_bazhanova_2017_gga_bm3": (11.71 * 4, 170.02, 4.50, 2),
}

# Printed cells (a, b, c in A) and the pressure printed with them.
PRINTED_CELLS = (
    ("fes_ii_ono_2008_gga_bm3", (5.592, 3.297, 5.695), 4.0, "Ono Table 2"),
    ("fes_ono_2008_gga_bm3", (4.892, 3.121, 5.143), 56.0, "Ono Table 2"),
    ("fes_ono_2008_gga_bm3", (4.6656, 2.9871, 4.8931), 130.0, "Ono Table 4"),
    ("fes_vii_pmmn_ono_2008_gga_bm3", (2.5059, 3.8494, 3.4401), 130.0, "Ono Table 4"),
    (
        "fes_vii_pmmn_bazhanova_2017_gga_bm3",
        (3.629, 2.296, 3.317),
        300.0,
        "Bazhanova Table 1",
    ),
)

# Printed volume reduction (percent) between two phases at one pressure (GPa).
PRINTED_REDUCTIONS = (
    ("fes_ii_ono_2008_gga_bm3", "fes_ono_2008_gga_bm3", 7.0, 7.1),
    ("fes_ii_ono_2008_gga_bm3", "fes_iii_ono_2008_gga_bm3", 7.0, 5.8),
    ("fes_iii_ono_2008_gga_bm3", "fes_ono_2008_gga_bm3", 40.0, 1.0),
    ("fes_ono_2008_gga_bm3", "fes_vii_pmmn_ono_2008_gga_bm3", 135.0, 3.7),
)


def pressure(volume, v0, k0, kp):
    """Third-order Birch-Murnaghan pressure in GPa."""
    x = (v0 / np.asarray(volume, dtype=float)) ** (1.0 / 3.0)
    return 1.5 * k0 * (x**7 - x**5) * (1.0 + 0.75 * (kp - 4.0) * (x**2 - 1.0))


def volume_per_fes(name, target):
    """Volume per FeS in A3 at a pressure in GPa."""
    v0, k0, kp, z = COEFFICIENTS[name]
    root = brentq(lambda v: float(pressure(v, v0, k0, kp)) - target, 0.65 * v0, v0)
    return root / z


def plotted_states(name):
    material, identifier = STATES[name]
    path = ROOT / f"peritheos/data/materials/{material}.eosmat"
    document = json.loads(path.read_bytes())
    table = next(d for d in document["datasets"] if d["identifier"] == identifier)
    names = [c["name"] for c in table["columns"]]
    columns = dict(zip(names, np.array(table["rows"], dtype=float).T))
    return columns["pressure_gpa"], columns["volume_a3_conventional_cell"]


def refit(name, residual):
    """Unweighted refit of the plotted states in pressure or in volume."""
    observed, volumes = plotted_states(name)
    published = COEFFICIENTS[name][:3]

    def volume(p, c):
        # Step down from the expanded side: a soft K0' has a second root.
        low = 1.05 * c[0]
        while float(pressure(low, *c)) < p:
            low *= 0.98
            if low < 0.3 * c[0]:
                raise ValueError(f"no volume at {p} GPa")
        return brentq(lambda v: float(pressure(v, *c)) - p, low, low / 0.97)

    def difference(c):
        if residual == "pressure":
            return pressure(volumes, *c) - observed
        return np.array([volume(p, c) for p in observed]) - volumes

    fit = least_squares(difference, published, x_scale=published, xtol=1e-12)
    return {
        "observations": len(observed),
        "coefficients": dict(zip(("V0", "K0", "K0_prime"), map(float, fit.x))),
        "standard_errors": dict(
            zip(("V0", "K0", "K0_prime"), map(float, standard_errors(fit)))
        ),
        "rms": float(np.sqrt(np.mean(fit.fun**2))),
        "published_rms": float(np.sqrt(np.mean(difference(published) ** 2))),
    }


def reproduce():
    cells = []
    for name, axes, printed, location in PRINTED_CELLS:
        volume = math.prod(axes)
        calculated = float(pressure(volume, *COEFFICIENTS[name][:3]))
        cells.append(
            {
                "record": name,
                "location": location,
                "volume_a3": volume,
                "printed_gpa": printed,
                "calculated_gpa": calculated,
            }
        )
    reductions = []
    for low, high, target, printed in PRINTED_REDUCTIONS:
        change = 1.0 - volume_per_fes(high, target) / volume_per_fes(low, target)
        reductions.append(
            {
                "from": low,
                "to": high,
                "pressure_gpa": target,
                "printed_percent": printed,
                "calculated_percent": 100.0 * change,
            }
        )
    return {
        "printed_cells": cells,
        "printed_volume_reductions": reductions,
        "refits": {
            name: {kind: refit(name, kind) for kind in ("pressure", "volume")}
            for name in STATES
        },
    }


if __name__ == "__main__":
    print(json.dumps(reproduce(), indent=2))
