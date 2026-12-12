"""Sweep bundled EOS records with independent numerical consistency checks.

Repository maintenance tool, not an installed API. For every evaluable record
it checks, over the record's stated validity range (the reference isotherm and
a temperature grid for thermal records):

* P -> V -> P and V -> P -> V round trips, including the range ends and P = 0;
* the returned volume lies on a branch with a positive bulk modulus;
* K and K' against fourth-order central differences of P(V);
* thermal expansion against (dP/dT)_V / K_T and against (dV/dT)_P / V;
* C_P - C_V = alpha^2 K_T V T, K_S = K_T (1 + alpha gamma T),
  gamma = alpha K_T V / C_V, C_V = T (dS/dT)_V and the Maxwell relation
  (dS/dV)_T = (dP/dT)_V where the model exposes these quantities;
* the thermal-pressure increment vanishes at the reference temperature;
* array input equals scalar input elementwise, with shape and dtype kept.

Finite differences use steps of 5e-4 V and 1e-3 T, so tolerances are 1e-6 to
1e-5 for derivative checks and 1e-9 to 1e-10 for round trips. Low
temperatures (below half the reference temperature) are skipped for
derivative checks, where the quantities approach zero and relative finite
differences only measure roundoff. A flagged item is a lead to investigate, not
a verdict: a published parameterisation may itself break an identity (for
example the Fei et al. 2007 ``variable_exponent`` Debye law is not
thermodynamically integrated).

With ``--unreachable`` it instead lists, for every record, the states of its
stated validity grid (``--points`` pressures and temperatures per axis) whose
isotherm has no root on the branch connected to ``V0``: the target pressure
is below the isotherm's pressure minimum, or beyond where the model can be
evaluated. Such a stated range includes states the model cannot reach.

Usage::

    python scripts/sweep_numerical_consistency.py [--record ID] [--json PATH]
    python scripts/sweep_numerical_consistency.py --unreachable [--points N]
"""

from __future__ import annotations

import argparse
import collections
import json
import math
import warnings
from collections.abc import Callable, Iterable
from dataclasses import asdict, dataclass

import numpy as np

from peritheos import list_materials
from peritheos.eos import ThermalEOS
from peritheos.errors import PeritheosError

ROUND_TRIP_PRESSURE = 1.0e-9
ROUND_TRIP_VOLUME = 1.0e-10
ISOTHERMAL_DERIVATIVE = 1.0e-8
THERMAL_DERIVATIVE = 1.0e-5


@dataclass
class Finding:
    """One check whose relative difference exceeds its tolerance."""

    record: str
    model: str
    check: str
    where: str
    relative_difference: float | None
    detail: str = ""


@dataclass
class SweepResult:
    """Largest relative difference per check and model, plus flagged items."""

    records: int
    largest: dict[str, dict[str, float]]
    findings: list[Finding]


def model_name(eos) -> str:
    """Return ``Thermal/Reference`` or the isothermal model name."""
    reference = getattr(eos, "rt_eos", None)
    name = type(eos).__name__
    return name if reference is None else f"{name}/{type(reference).__name__}"


def central_derivative(function: Callable[[float], float], x: float, step: float):
    """Return the fourth-order central first derivative."""
    return (
        -function(x + 2 * step)
        + 8 * function(x + step)
        - 8 * function(x - step)
        + function(x - 2 * step)
    ) / (12 * step)


def relative(a: float, b: float, floor: float = 0.0) -> float:
    """Return ``|a - b|`` relative to the larger magnitude (or ``floor``)."""
    return abs(a - b) / max(abs(a), abs(b), floor, 1e-300)


class _Sweep:
    def __init__(self) -> None:
        self.largest: dict[str, dict[str, float]] = collections.defaultdict(dict)
        self.findings: list[Finding] = []

    def compare(self, record, check, where, value, tolerance):
        model = model_name(record.eos)
        if not math.isfinite(value):
            self.flag(record, check, where, None, "non-finite")
            return
        if value > self.largest[check].get(model, 0.0):
            self.largest[check][model] = float(value)
        if value > tolerance:
            self.flag(record, check, where, float(value))

    def flag(self, record, check, where, value, detail=""):
        self.findings.append(
            Finding(
                record.identifier, model_name(record.eos), check, where, value, detail
            )
        )

    def record(self, record) -> None:
        eos = record.eos
        if record.is_hugoniot or not hasattr(eos, "pressure"):
            return
        thermal = isinstance(eos, ThermalEOS)
        reference = eos.rt_eos if thermal else eos
        if not hasattr(reference, "V0"):
            return
        v0 = float(reference.V0)
        temperatures = _temperatures(record) if thermal else [None]
        for temperature in temperatures:
            self.isotherm(record, eos, thermal, v0, temperature)
        if thermal:
            self.reference_state(record, eos, v0)

    def isotherm(self, record, eos, thermal, v0, temperature):
        tag = "ref" if temperature is None else f"T={temperature:g}"
        args = () if temperature is None else (temperature,)

        def pressure(volume):
            return float(eos.pressure(volume, *args))

        volumes = []
        for target in _pressures(record):
            try:
                volume = float(eos.volume(target, *args))
            except PeritheosError as error:
                self.flag(
                    record, "volume inversion", f"P={target:g} {tag}", None, str(error)
                )
                continue
            volumes.append(volume)
            where = f"P={target:g} {tag}"
            self.compare(
                record,
                "P->V->P",
                where,
                abs(pressure(volume) - target) / max(1.0, abs(target)),
                ROUND_TRIP_PRESSURE,
            )
            self.compare(
                record,
                "V->P->V",
                where,
                relative(volume, float(eos.volume(pressure(volume), *args))),
                ROUND_TRIP_VOLUME,
            )
            if float(eos.bulk_modulus(volume, *args)) <= 0.0:
                self.flag(record, "K>0 at the returned volume", where, None)
        if not volumes:
            volumes = list(v0 * np.linspace(0.8, 1.0, 5))
        volumes = sorted(set(volumes))
        derivative_temperature = temperature is None or temperature >= 0.5 * float(
            eos.Tr
        )
        for volume in volumes[:: max(1, len(volumes) // 4)]:
            where = f"V/V0={volume / v0:.5f} {tag}"
            step = 5e-4 * volume
            try:
                bulk = float(eos.bulk_modulus(volume, *args))
                expected = -volume * central_derivative(pressure, volume, step)
            except PeritheosError as error:
                self.flag(record, "derivative evaluation", where, None, str(error))
                continue
            self.compare(
                record,
                "K vs -V dP/dV",
                where,
                relative(bulk, expected),
                THERMAL_DERIVATIVE if thermal else ISOTHERMAL_DERIVATIVE,
            )
            if not thermal:
                slope = central_derivative(
                    lambda x: float(eos.bulk_modulus(x)), volume, step
                )
                derivative = slope / central_derivative(pressure, volume, step)
                self.compare(
                    record,
                    "K' vs dK/dP",
                    where,
                    relative(
                        float(eos.bulk_modulus_derivative(volume)), derivative, 1e-3
                    ),
                    1e-6,
                )
            elif derivative_temperature:
                self.thermal(record, eos, volume, temperature, where)
        self.arrays(record, eos, np.asarray(volumes[:8], dtype=float), args, tag)

    def thermal(self, record, eos, volume, temperature, where):
        step_t, step_v = 1e-3 * temperature, 5e-4 * volume
        try:
            bulk = -volume * central_derivative(
                lambda x: float(eos.pressure(x, temperature)), volume, step_v
            )
            slope = central_derivative(
                lambda x: float(eos.pressure(volume, x)), temperature, step_t
            )
            alpha = float(eos.thermal_expansivity(volume, temperature))
            self.compare(
                record,
                "alpha vs (dP/dT)/K",
                where,
                relative(alpha, slope / bulk, 1e-9),
                THERMAL_DERIVATIVE,
            )
            target = float(eos.pressure(volume, temperature))
            isobaric = central_derivative(
                lambda x: float(eos.volume(target, x)), temperature, step_t
            )
            self.compare(
                record,
                "alpha vs (dV/dT)/V",
                where,
                relative(alpha, isobaric / volume, 1e-9),
                THERMAL_DERIVATIVE,
            )
        except PeritheosError as error:
            self.flag(record, "thermal evaluation", where, None, str(error))
            return
        try:
            cv = float(eos.molar_heat_capacity_v(volume, temperature))
            cp = float(eos.molar_heat_capacity_p(volume, temperature))
            ks = float(eos.adiabatic_bulk_modulus(volume, temperature))
        except (PeritheosError, NotImplementedError, AttributeError):
            return
        alpha = slope / bulk
        gamma = alpha * bulk * volume * 1e4 / cv
        self.compare(
            record,
            "CP-CV = alpha^2 K V T",
            where,
            relative(cp - cv, alpha**2 * bulk * volume * temperature * 1e4, 1e-6 * cv),
            THERMAL_DERIVATIVE,
        )
        self.compare(
            record,
            "KS = KT(1+alpha gamma T)",
            where,
            relative(ks, bulk * (1 + alpha * gamma * temperature)),
            THERMAL_DERIVATIVE,
        )
        try:
            self.compare(
                record,
                "gamma = alpha K V/CV",
                where,
                relative(
                    float(eos.gruneisen_parameter(volume, temperature)), gamma, 1e-6
                ),
                THERMAL_DERIVATIVE,
            )
        except TypeError:
            pass  # volume-only Gruneisen parameter
        entropy = getattr(eos, "thermal_entropy", None)
        if entropy is not None:
            self.compare(
                record,
                "CV = T dS/dT",
                where,
                relative(
                    cv,
                    temperature
                    * central_derivative(
                        lambda x: float(entropy(volume, x)), temperature, step_t
                    ),
                    1e-9,
                ),
                THERMAL_DERIVATIVE,
            )
            self.compare(
                record,
                "Maxwell dS/dV = dP/dT",
                where,
                relative(
                    central_derivative(
                        lambda x: float(entropy(x, temperature)), volume, step_v
                    ),
                    1e4 * slope,
                    1e-6,
                ),
                THERMAL_DERIVATIVE,
            )
        energy = getattr(eos, "thermal_internal_energy", None)
        if energy is not None:
            self.compare(
                record,
                "CV = dU/dT",
                where,
                relative(
                    cv,
                    central_derivative(
                        lambda x: float(energy(volume, x)), temperature, step_t
                    ),
                    1e-9,
                ),
                THERMAL_DERIVATIVE,
            )

    def reference_state(self, record, eos, v0):
        for ratio in (1.0, 0.9, 0.7):
            try:
                increment = float(eos.thermal_pressure_increment(v0 * ratio, eos.Tr))
            except PeritheosError as error:
                self.flag(
                    record, "Pth(Tr) evaluation", f"V/V0={ratio}", None, str(error)
                )
                continue
            self.compare(
                record, "Pth increment at Tr", f"V/V0={ratio}", abs(increment), 1e-12
            )

    def arrays(self, record, eos, volumes, args, tag):
        if volumes.size < 2:
            return
        scalar = np.array([float(eos.pressure(float(v), *args)) for v in volumes])
        array = eos.pressure(volumes, *args)
        if not (
            isinstance(array, np.ndarray)
            and array.shape == volumes.shape
            and array.dtype == np.float64
        ):
            self.flag(record, "array shape and dtype", tag, None, repr(type(array)))
        elif not np.array_equal(array, scalar):
            self.compare(
                record,
                "array vs scalar P",
                tag,
                float(np.max(np.abs(array - scalar) / np.maximum(1.0, np.abs(scalar)))),
                1e-14,
            )
        empty = eos.pressure(np.array([], dtype=float), *args)
        if np.shape(empty) != (0,):
            self.flag(record, "empty array", tag, None, str(np.shape(empty)))


def _temperatures(record, points: int = 4) -> list[float]:
    reference = float(record.reference_temperature)
    low, high = record.validity.temperature_k
    values = [reference]
    if math.isfinite(high) and high > low:
        values += list(np.linspace(max(low, 1.0), high, points))
    else:
        values += [2 * reference, 5 * reference]
    unique: list[float] = []
    for value in values:
        if value > 0 and all(abs(value - other) > 1e-9 for other in unique):
            unique.append(float(value))
    return unique


def _pressures(record, points: int = 7) -> list[float]:
    low, high = record.validity.pressure_gpa
    if not (math.isfinite(low) and math.isfinite(high)):
        return [0.0]
    grid = set(np.linspace(low, high, points).tolist())
    if low <= 0.0 <= high:
        grid.add(0.0)
    return sorted(grid)


def sweep(records: Iterable) -> SweepResult:
    """Run every check on ``records`` and return the summary."""
    state = _Sweep()
    count = 0
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        for record in records:
            count += 1
            try:
                state.record(record)
            except Exception as error:  # noqa: BLE001 - report, never hide
                state.flag(
                    record, "sweep error", "", None, f"{type(error).__name__}: {error}"
                )
    return SweepResult(count, dict(state.largest), state.findings)


@dataclass
class UnreachableState:
    """A state of a record's validity grid with no root on the V0 branch."""

    record: str
    pressure_gpa: float
    temperature_k: float | None
    detail: str


def unreachable_states(records: Iterable, points: int = 13) -> list[UnreachableState]:
    """Return validity-grid states whose volume inversion has no V0-branch root.

    A state counts when the inversion reports the target as outside the
    invertible range: the isotherm's branch from ``V0`` ends (at its pressure
    minimum or where the model can no longer be evaluated) before reaching the
    target pressure. Other errors are not counted here; the sweep flags them.
    """
    states = []
    for record in records:
        eos = record.eos
        if record.is_hugoniot or not hasattr(eos, "volume"):
            continue
        thermal = isinstance(eos, ThermalEOS)
        if not hasattr(eos.rt_eos if thermal else eos, "V0"):
            continue
        temperatures = _temperatures(record, points) if thermal else [None]
        for temperature in temperatures:
            args = () if temperature is None else (temperature,)
            for pressure in _pressures(record, points):
                try:
                    eos.volume(pressure, *args)
                except PeritheosError as error:
                    if "invertible" in str(error):
                        states.append(
                            UnreachableState(
                                record.identifier, pressure, temperature, str(error)
                            )
                        )
    return states


def bundled_records(identifier: str | None = None) -> list:
    """Return every bundled EOS record, or the one named ``identifier``."""
    records = [
        record for material in list_materials() for record in material.eos_records
    ]
    if identifier is not None:
        records = [record for record in records if record.identifier == identifier]
    return records


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--record", help="sweep one record identifier only")
    parser.add_argument("--json", help="write the full result to this JSON file")
    parser.add_argument(
        "--unreachable",
        action="store_true",
        help="list validity-grid states with no root on the V0 branch instead",
    )
    parser.add_argument(
        "--points",
        type=int,
        default=13,
        help="pressures and temperatures per axis for --unreachable (default 13)",
    )
    arguments = parser.parse_args(argv)
    if arguments.unreachable:
        states = unreachable_states(bundled_records(arguments.record), arguments.points)
        by_record = collections.defaultdict(list)
        for state in states:
            by_record[state.record].append(state)
        print(f"{len(by_record)} records with unreachable validity-grid states")
        for record, items in sorted(by_record.items()):
            listed = ", ".join(
                f"{item.pressure_gpa:g} GPa"
                + ("" if item.temperature_k is None else f" {item.temperature_k:g} K")
                for item in items
            )
            print(f"{record} ({len(items)}): {listed}")
        if arguments.json:
            with open(arguments.json, "w", encoding="utf-8", newline="\n") as handle:
                json.dump([asdict(item) for item in states], handle, indent=1)
                handle.write("\n")
        return 0
    result = sweep(bundled_records(arguments.record))
    print(f"{result.records} records, {len(result.findings)} flagged items")
    for check, models in sorted(result.largest.items()):
        for model, value in sorted(models.items()):
            print(f"{value:10.2e}  {check:28s} {model}")
    for finding in result.findings:
        print("FLAG", finding)
    if arguments.json:
        with open(arguments.json, "w", encoding="utf-8", newline="\n") as handle:
            json.dump(
                {
                    "records": result.records,
                    "largest": result.largest,
                    "findings": [asdict(item) for item in result.findings],
                },
                handle,
                indent=1,
            )
            handle.write("\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
