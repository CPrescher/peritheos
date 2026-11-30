"""Repository maintenance: compare the enforced range of every record in two catalogs.

The single-range migration (``scripts/migrate_single_range.py``) must not change
what ``check_validity=True`` enforces. This check loads every EOS record of a
*before* and an *after* catalog with the library and writes one row per
record:

* the enforced pressure, temperature and V/V0 ranges, read from the loaded
  ``EOSRecord.validity`` (what ``within_calibration_range`` and
  ``check_validity=True`` use), not from the file text;
* for an isothermal or Hugoniot record, which accepts only its reference
  temperature, whether that range admits ``temperature_ref`` instead of the
  temperature range itself;
* the pressure and temperature range catalog search uses;
* a probe vector: ``ValidityRange.contains`` on a grid built from every finite
  bound of both rows (each bound, the bound times ``1 ± 1e-6``, midpoints and
  ``±inf``), at ``temperature_ref`` for a non-thermal record and on the same
  kind of temperature grid for a thermal one, compared exactly.

The check fails on any differing row (or a record present on one side only)
unless the record is listed with a decision identifier in ``--decisions``, a
JSON object ``{"<record>": "<decision id>"}``.

Usage::

    python scripts/check_single_range.py --before ROOT --after ROOT \\
        [--decisions decisions.json] [--output rows.csv]

``ROOT`` is a repository root (``peritheos/data/materials`` and
``peritheos/data/audits``). Both catalogs are read with the library of this
checkout. This is not an installed-package tool.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import sys
from collections.abc import Iterable, Mapping
from pathlib import Path
from typing import Any

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from peritheos._eosmat_audit import merge_audit  # noqa: E402
from peritheos.catalog_search import _calibration_range  # noqa: E402
from peritheos.materials import EOSRecord, Material, _closed_interval  # noqa: E402

#: Relative offset of the probes beside each finite bound.
PROBE_OFFSET = 1.0e-6
COLUMNS = (
    "material",
    "record",
    "equation_kind",
    "temperature_ref",
    "before_pressure_gpa",
    "after_pressure_gpa",
    "before_temperature_k",
    "after_temperature_k",
    "before_volume_ratio",
    "after_volume_ratio",
    "before_admits_temperature_ref",
    "after_admits_temperature_ref",
    "before_search",
    "after_search",
    "probe_vector_equal",
    "equal",
    "change_reason",
)


def _kind(record: EOSRecord) -> str:
    if record.is_hugoniot:
        return "hugoniot"
    return "thermal" if record.is_thermal else "isothermal"


def load_rows(root: Path, materials: Iterable[str] | None = None) -> dict:
    """``{(material, record): row}`` of every EOS record under ``root``.

    A material file is merged with its sidecar when it has one and loaded
    with every record (including explicit-selection records) and without the
    primary-validation requirement.
    """
    root = Path(root)
    names = (
        sorted(p.stem for p in (root / "peritheos/data/materials").glob("*.eosmat"))
        if materials is None
        else sorted(materials)
    )
    rows: dict[tuple[str, str], dict[str, Any]] = {}
    for material in names:
        document = json.loads(
            (root / f"peritheos/data/materials/{material}.eosmat").read_bytes()
        )
        sidecar = root / f"peritheos/data/audits/{material}.audit.json"
        if sidecar.exists():
            document = merge_audit(document, json.loads(sidecar.read_bytes()))
        identifiers = [r["identifier"] for r in document.get("eos_records", [])]
        if not identifiers:
            continue
        loaded = Material.from_eosmat(
            document,
            require_primary_validation=False,
            record_identifiers=identifiers,
        )
        for record in loaded.eos_records:
            rows[(material, record.identifier)] = record_row(material, record)
    return rows


def record_row(material: str, record: EOSRecord) -> dict[str, Any]:
    """The enforced range of one loaded record (see the module docstring)."""
    validity = record.validity
    reference = float(record.reference_temperature)
    return {
        "material": material,
        "record": record.identifier,
        "equation_kind": _kind(record),
        "temperature_ref": reference,
        "thermal": bool(record.is_thermal),
        "pressure_gpa": tuple(float(v) for v in validity.pressure_gpa),
        "temperature_k": tuple(float(v) for v in validity.temperature_k),
        "volume_ratio": (
            None
            if validity.volume_ratio is None
            else tuple(float(v) for v in validity.volume_ratio)
        ),
        "admits_temperature_ref": bool(
            _closed_interval(np.asarray(reference), validity.temperature_k)
        ),
        "search": (
            _calibration_range(record, "pressure_gpa"),
            _calibration_range(record, "temperature_k"),
        ),
        "validity": validity,
    }


def _grid(*bounds: tuple[float, float] | None) -> np.ndarray:
    """Probe points beside every finite bound, midpoints and infinities."""
    points = {-math.inf, math.inf}
    for pair in bounds:
        if pair is None:
            continue
        finite = [b for b in pair if math.isfinite(b)]
        for bound in finite:
            step = PROBE_OFFSET * abs(bound) if bound else PROBE_OFFSET
            points.update((bound, bound - step, bound + step))
        if len(finite) == 2:
            points.add(0.5 * (finite[0] + finite[1]))
    return np.array(sorted(points))


def probe_vector(row: Mapping[str, Any], other: Mapping[str, Any]) -> np.ndarray:
    """``contains`` of ``row`` on the grid built from ``row`` and ``other``."""
    pressure = _grid(row["pressure_gpa"], other["pressure_gpa"])
    ratios = [r for r in (row["volume_ratio"], other["volume_ratio"]) if r]
    volume = _grid(*ratios) if ratios else np.array([1.0])
    if row["thermal"]:
        temperature = _grid(row["temperature_k"], other["temperature_k"])
        temperature = temperature[temperature > 0.0]
    else:
        temperature = np.array([row["temperature_ref"]])
    p, t, v = np.meshgrid(pressure, temperature, volume, indexing="ij")
    return np.asarray(row["validity"].contains(p, t, v))


def _temperature(row: Mapping[str, Any]) -> Any:
    # A non-thermal record accepts only temperature_ref; its range matters
    # only through whether it admits it (compared separately).
    return row["temperature_k"] if row["thermal"] else None


def compare(before: Mapping[str, Any], after: Mapping[str, Any]) -> tuple[bool, bool]:
    """``(equal, probe vector equal)`` of two rows of the same record."""
    probes = bool(
        np.array_equal(probe_vector(before, after), probe_vector(after, before))
    )
    same = (
        before["equation_kind"] == after["equation_kind"]
        and before["temperature_ref"] == after["temperature_ref"]
        and before["pressure_gpa"] == after["pressure_gpa"]
        and _temperature(before) == _temperature(after)
        and before["volume_ratio"] == after["volume_ratio"]
        and before["admits_temperature_ref"] == after["admits_temperature_ref"]
        and before["search"] == after["search"]
        and probes
    )
    return same, probes


def _text(value: Any) -> str:
    if value is None:
        return ""
    if isinstance(value, tuple):
        return json.dumps(
            [_text(v) if isinstance(v, tuple) or v is None else v for v in value]
        )
    return json.dumps(value)


def table(
    before: Mapping[tuple[str, str], Mapping[str, Any]],
    after: Mapping[tuple[str, str], Mapping[str, Any]],
    decisions: Mapping[str, str] | None = None,
) -> tuple[list[dict[str, str]], list[str]]:
    """The before/after rows and the failures (differing rows not listed)."""
    decisions = decisions or {}
    rows: list[dict[str, str]] = []
    failures: list[str] = []
    for key in sorted({*before, *after}):
        old, new = before.get(key), after.get(key)
        reason = decisions.get(key[1], "")
        if old is None or new is None:
            equal = probes = False
        else:
            equal, probes = compare(old, new)
        base = new or old
        assert base is not None
        rows.append(
            {
                "material": key[0],
                "record": key[1],
                "equation_kind": base["equation_kind"],
                "temperature_ref": repr(base["temperature_ref"]),
                **{
                    f"{side}_{name}": ""
                    if row is None
                    else _text(
                        _temperature(row) if name == "temperature_k" else row[name]
                    )
                    for side, row in (("before", old), ("after", new))
                    for name in ("pressure_gpa", "temperature_k", "volume_ratio")
                },
                **{
                    f"{side}_admits_temperature_ref": ""
                    if row is None
                    else str(row["admits_temperature_ref"])
                    for side, row in (("before", old), ("after", new))
                },
                **{
                    f"{side}_search": "" if row is None else _text(row["search"])
                    for side, row in (("before", old), ("after", new))
                },
                "probe_vector_equal": str(probes),
                "equal": str(equal),
                "change_reason": reason,
            }
        )
        if not equal and not reason:
            failures.append(f"{key[0]}/{key[1]}: enforced range differs")
    rows = [{column: row[column] for column in COLUMNS} for row in rows]
    unused = set(decisions) - {key[1] for key in {*before, *after}}
    failures.extend(
        f"{name}: listed decision names no record" for name in sorted(unused)
    )
    return rows, failures


def write_csv(rows: list[dict[str, str]], path: Path) -> None:
    with Path(path).open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=COLUMNS)
        writer.writeheader()
        writer.writerows(rows)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--before", type=Path, required=True)
    parser.add_argument("--after", type=Path, required=True)
    parser.add_argument("--decisions", type=Path)
    parser.add_argument("--output", type=Path)
    arguments = parser.parse_args(argv)
    decisions = (
        json.loads(arguments.decisions.read_text(encoding="utf-8"))
        if arguments.decisions
        else {}
    )
    rows, failures = table(
        load_rows(arguments.before), load_rows(arguments.after), decisions
    )
    if arguments.output:
        write_csv(rows, arguments.output)
    differing = sum(row["equal"] != "True" for row in rows)
    print(f"{len(rows)} records, {differing} differing, {len(failures)} unexplained")
    for failure in failures:
        print(failure)
    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
