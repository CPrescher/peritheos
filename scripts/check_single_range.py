"""Repository maintenance: compare the enforced range of every record in two catalogs.

The single-range migration (``scripts/migrate_single_range.py``) must not change
what ``check_validity=True`` enforces, what historical exports contain or what
a record's summary says. This check loads every EOS record of a *before* and
an *after* catalog and writes one row per record:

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
  kind of temperature grid for a thermal one, compared exactly;
* whether the record's entry of the v3 and of the v4 export of its material
  document (merged with its sidecar, and of the record file alone:
  ``include_audit=False``), of the material's
  ``Material.to_eosmat(format_version=3)``, and the text of
  ``EOSRecord.summary()`` are equal on both sides.

A row is ``equal`` when the enforced range, the admission of
``temperature_ref``, the search range and the probe vector agree. The check
fails on a row that is not ``equal``, on any differing export or summary and
on a record present on one side only, unless the record is listed with a
decision identifier in ``--decisions``, a JSON object
``{"<record>": "<decision id>"}``. The count of equal exports and summaries is
always printed. Two summary changes the migration makes by design are
reported by kind and are not failures (:func:`summary_change`, and for the
material summary :func:`material_summary_change`):
``temperature_only`` (a non-thermal record's validity line no longer prints
the temperature bound the migration drops) and ``validity_stated`` (a record
whose validity the migration made names that range as the stated one).

Two ways to read the catalogs:

* by default both are read with the library of this checkout, from the files
  under each root (record file merged with its sidecar);
* ``--bundled`` reads each side through the bundled-catalog API of its own
  tree's library (``get_material_document``, ``get_eos_record``,
  ``get_material``) in a subprocess; ``--before-rev REV`` builds the *before*
  tree from ``git archive REV`` of this repository (with this checkout's
  compiled extension), so the *before* catalog is read by the library it was
  written for. The probe vectors are evaluated here from the bounds each side
  reports.

Usage::

    python scripts/check_single_range.py --before ROOT --after ROOT \\
        [--decisions decisions.json] [--output rows.csv]
    python scripts/check_single_range.py --bundled --before-rev REV \\
        --after ROOT [--decisions decisions.json] [--output rows.csv]

``ROOT`` is a repository root (``peritheos/data/materials`` and
``peritheos/data/audits``; with ``--bundled`` also the ``peritheos`` package
with its compiled extension). This is not an installed-package tool.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import math
import shutil
import subprocess
import sys
import tarfile
import tempfile
from collections.abc import Iterable, Mapping
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[1]

#: Relative offset of the probes beside each finite bound.
PROBE_OFFSET = 1.0e-6
#: Columns comparing what a user reads besides the enforced range.
OUTPUT_COLUMNS = (
    "v3_export",
    "v4_export",
    "file_v3_export",
    "file_v4_export",
    "object_v3_export",
    "summary",
    "material_summary",
)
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
    *(f"{name}_equal" for name in OUTPUT_COLUMNS),
    "change_reason",
)


def _digest(value: Any) -> str:
    # Key order included: the bytes a consumer serializes.
    text = json.dumps(value, ensure_ascii=False, allow_nan=True)
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def _entries(document: Mapping[str, Any]) -> dict[str, str]:
    """Digest of each record entry of an exported document."""
    return {
        record.get("identifier"): _digest(record)
        for record in document.get("eos_records", [])
    }


def _kind(record: Any) -> str:
    if record.is_hugoniot:
        return "hugoniot"
    return "thermal" if record.is_thermal else "isothermal"


def _pair(values: Any) -> tuple[float, float] | None:
    return None if values is None else tuple(float(v) for v in values)


def _row(material: str, record: Any, outputs: Mapping[str, Any]) -> dict[str, Any]:
    """The enforced range of one loaded record and its output digests."""
    import numpy as np

    from peritheos.catalog_search import _calibration_range
    from peritheos.materials import _closed_interval

    validity = record.validity
    reference = float(record.reference_temperature)
    return {
        "material": material,
        "record": record.identifier,
        "equation_kind": _kind(record),
        "temperature_ref": reference,
        "thermal": bool(record.is_thermal),
        "pressure_gpa": _pair(validity.pressure_gpa),
        "temperature_k": _pair(validity.temperature_k),
        "volume_ratio": _pair(validity.volume_ratio),
        "admits_temperature_ref": bool(
            _closed_interval(np.asarray(reference), validity.temperature_k)
        ),
        "search": (
            _pair(_calibration_range(record, "pressure_gpa")),
            _pair(_calibration_range(record, "temperature_k")),
        ),
        **outputs,
    }


def load_rows(root: Path, materials: Iterable[str] | None = None) -> dict:
    """``{(material, record): row}`` of every EOS record under ``root``.

    Read with the library of this checkout: a material file is merged with
    its sidecar when it has one and loaded with every record (including
    explicit-selection records) and without the primary-validation
    requirement. Exports are converted from the merged document.
    """
    if str(ROOT) not in sys.path:
        sys.path.insert(0, str(ROOT))
    from peritheos._eosmat_audit import merge_audit
    from peritheos.eosmat import convert_eosmat
    from peritheos.materials import Material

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
        record_file = _record_file_view(root, material, document)
        sidecar = root / f"peritheos/data/audits/{material}.audit.json"
        if sidecar.exists():
            document = merge_audit(document, json.loads(sidecar.read_bytes()))
        identifiers = [r["identifier"] for r in document.get("eos_records", [])]
        if not identifiers:
            continue
        exports = {
            "v3_export": _entries(
                convert_eosmat(document, version=3, legacy_uncertainty_units=False)
            ),
            "v4_export": _entries(
                convert_eosmat(document, version=4, legacy_uncertainty_units=False)
            ),
            **{
                f"file_v{version}_export": _entries(
                    convert_eosmat(
                        record_file, version=version, legacy_uncertainty_units=False
                    )
                )
                for version in (3, 4)
            },
        }
        loaded = Material.from_eosmat(
            document,
            require_primary_validation=False,
            record_identifiers=identifiers,
        )
        exports["object_v3_export"] = _entries(loaded.to_eosmat(format_version=3))
        material_text = loaded.summary()
        for record in loaded.eos_records:
            outputs = {
                name: values.get(record.identifier) for name, values in exports.items()
            }
            outputs["summary"] = record.summary()
            outputs["material_summary"] = material_text
            rows[(material, record.identifier)] = _row(material, record, outputs)
    return rows


def _record_file_view(root: Path, material: str, document: dict) -> dict:
    """The record file as ``get_material_document(include_audit=False)`` exports
    it: in a historical layout its range comes from the sidecar's
    ``range_evidence`` blocks alone."""
    import copy

    from peritheos._eosmat_audit import RANGE_EVIDENCE_KEY, restore_legacy_ranges

    result = copy.deepcopy(document)
    sidecar = root / f"peritheos/data/audits/{material}.audit.json"
    entries = (
        json.loads(sidecar.read_bytes()).get("records", {}) if sidecar.exists() else {}
    )
    for record in result.get("eos_records", []):
        evidence = entries.get(record.get("identifier"), {}).get(RANGE_EVIDENCE_KEY)
        if evidence is not None:
            record[RANGE_EVIDENCE_KEY] = copy.deepcopy(evidence)
            restore_legacy_ranges(record)
    return result


def emit_rows() -> list[dict[str, Any]]:
    """Rows of the bundled catalog of the library on ``sys.path`` (``--emit``).

    Uses only the public bundled-catalog API, so the library of any commit
    since the v5 catalog can run it.
    """
    from peritheos import get_eos_record, get_material
    from peritheos.eosmat import get_material_document, list_material_documents

    rows = []
    for material in list_material_documents():
        stored = get_material_document(material, format_version=None)
        identifiers = [r["identifier"] for r in stored.get("eos_records", [])]
        if not identifiers:
            continue
        exports = {
            "v3_export": _entries(get_material_document(material)),
            "v4_export": _entries(get_material_document(material, format_version=4)),
            "file_v3_export": _entries(
                get_material_document(material, include_audit=False)
            ),
            "file_v4_export": _entries(
                get_material_document(material, format_version=4, include_audit=False)
            ),
        }
        try:
            objects = _entries(get_material(material).to_eosmat(format_version=3))
        except Exception:  # noqa: BLE001 - a card without executable records
            objects = {}
        exports["object_v3_export"] = objects
        try:
            material_text = get_material(material).summary()
        except Exception:  # noqa: BLE001 - a card without executable records
            material_text = None
        for identifier in identifiers:
            try:
                record = get_eos_record(identifier)
            except Exception:  # noqa: BLE001 - a deferred or explicit-only record
                # Not executable through the catalog: load it from the
                # complete document, as load_rows does.
                from peritheos import Material

                record = Material.from_eosmat(
                    stored,
                    require_primary_validation=False,
                    record_identifiers=[identifier],
                ).eos_records[0]
            outputs = {name: values.get(identifier) for name, values in exports.items()}
            outputs["summary"] = record.summary()
            outputs["material_summary"] = material_text
            rows.append(_row(material, record, outputs))
    return rows


def bundled_rows(tree: Path) -> dict:
    """Rows of ``tree``'s bundled catalog, read by ``tree``'s own library."""
    result = subprocess.run(
        [
            sys.executable,
            "-I",
            # UTF-8 standard streams whatever the locale.
            "-X",
            "utf8",
            str(Path(__file__).resolve()),
            "--emit",
            str(tree),
        ],
        cwd=tree,
        capture_output=True,
        text=True,
        check=False,
        encoding="utf-8",
    )
    if result.returncode != 0:
        raise SystemExit(f"reading {tree} failed:\n{result.stderr[-4000:]}")
    rows = {}
    for row in json.loads(result.stdout):
        for name in ("pressure_gpa", "temperature_k", "volume_ratio"):
            row[name] = _pair(row[name])
        row["search"] = tuple(_pair(v) for v in row["search"])
        rows[(row["material"], row["record"])] = row
    return rows


def archived_tree(revision: str, target: Path) -> Path:
    """``git archive REVISION`` of this repository, with this checkout's
    compiled extension, unpacked under ``target``."""
    archive = subprocess.run(
        ["git", "-C", str(ROOT), "archive", revision],
        capture_output=True,
        check=True,
    ).stdout
    with tarfile.open(fileobj=io.BytesIO(archive)) as bundle:
        bundle.extractall(target, filter="data")
    for extension in (ROOT / "peritheos").glob("_rust*"):
        shutil.copy2(extension, target / "peritheos" / extension.name)
    return target


def _validity(row: Mapping[str, Any]) -> Any:
    from peritheos.materials import ValidityRange

    return ValidityRange(
        pressure_gpa=row["pressure_gpa"],
        temperature_k=row["temperature_k"],
        volume_ratio=row["volume_ratio"],
    )


def _grid(*bounds: tuple[float, float] | None) -> Any:
    """Probe points beside every finite bound, midpoints and infinities."""
    import numpy as np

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


def probe_vector(row: Mapping[str, Any], other: Mapping[str, Any]) -> Any:
    """``contains`` of ``row`` on the grid built from ``row`` and ``other``."""
    import numpy as np

    pressure = _grid(row["pressure_gpa"], other["pressure_gpa"])
    ratios = [r for r in (row["volume_ratio"], other["volume_ratio"]) if r]
    volume = _grid(*ratios) if ratios else np.array([1.0])
    if row["thermal"]:
        temperature = _grid(row["temperature_k"], other["temperature_k"])
        temperature = temperature[temperature > 0.0]
    else:
        temperature = np.array([row["temperature_ref"]])
    p, t, v = np.meshgrid(pressure, temperature, volume, indexing="ij")
    return np.asarray(_validity(row).contains(p, t, v))


def _temperature(row: Mapping[str, Any]) -> Any:
    # A non-thermal record accepts only temperature_ref; its range matters
    # only through whether it admits it (compared separately).
    return row["temperature_k"] if row["thermal"] else None


def compare(before: Mapping[str, Any], after: Mapping[str, Any]) -> tuple[bool, bool]:
    """``(equal, probe vector equal)`` of two rows of the same record."""
    import numpy as np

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


#: ``summary_equal`` of a summary whose only change is the temperature a
#: non-thermal record's validity line no longer prints: the migration drops
#: that bound (the record accepts only ``temperature_ref`` either way).
TEMPERATURE_ONLY = "temperature_only"
#: ``summary_equal`` of a record whose ``validity`` the migration made from
#: its experimental ranges: the line that named the experimental range as
#: enforced now names the stated (validity) range, and the data range follows
#: unchanged.
VALIDITY_STATED = "validity_stated"
ENFORCED = " (enforced by check_validity=True)"
_VALIDITY = "    Validity range"
_DATA = "    Experimental data range"


def _without_temperature(line: str) -> str:
    prefix, _, ranges = line.partition(": ")
    kept = [part for part in ranges.split(", ") if not part.startswith("T ")]
    return f"{prefix}: {', '.join(kept)}"


def summary_change(before: Mapping[str, Any], after: Mapping[str, Any]) -> Any:
    """``False``, or the one expected kind of change between two summaries.

    :data:`TEMPERATURE_ONLY`: exactly one line of a non-thermal record
    differs, by the temperature bound it no longer states as enforced (the
    validity line without it, or a data range of only that temperature no
    longer marked as enforced).
    :data:`VALIDITY_STATED`: the line naming the experimental data range as
    enforced is replaced by the validity line with that range (without the
    temperature of a non-thermal record) and the unchanged data-range line.
    Every other line is equal.
    """
    old = before["summary"].splitlines()
    new = after["summary"].splitlines()
    thermal = before["thermal"] or after["thermal"]
    if len(old) == len(new):
        changed = [(a, b) for a, b in zip(old, new) if a != b]
        if not thermal and len(changed) == 1:
            line, revised = changed[0]
            if line.startswith(_VALIDITY) and revised == _without_temperature(line):
                return TEMPERATURE_ONLY
            # A record whose only stated range was that temperature.
            ranges = line.partition(": ")[2].split(", ")
            if (
                line.startswith(_DATA + ENFORCED)
                and revised == line.replace(ENFORCED, "", 1)
                and all(part.startswith("T ") for part in ranges)
            ):
                return TEMPERATURE_ONLY
        return False
    if len(new) != len(old) + 1:
        return False
    for index, line in enumerate(old):
        if line.startswith(_DATA + ENFORCED):
            data = line.replace(ENFORCED, "", 1)
            stated = _VALIDITY + ENFORCED + data[len(_DATA) :]
            if not thermal:
                stated = _without_temperature(stated)
            expected = [*old[:index], stated, data, *old[index + 1 :]]
            return VALIDITY_STATED if new == expected else False
    return False


#: ``material_summary_equal`` of a material summary whose only changes are
#: record-table T cells of isothermal or Hugoniot records that now show the
#: reference temperature, the only one they accept: ``-`` before (no stated
#: temperature bound) or a wider stated interval before.
REFERENCE_TEMPERATURE_SHOWN = "reference_temperature_shown"
REFERENCE_TEMPERATURE_NARROWED = "reference_temperature_narrowed"


def _cells(line: str) -> list[str]:
    import re

    return re.split(r"\s{2,}", line.strip())


def material_summary_change(before: str | None, after: str | None) -> Any:
    """``False``, or the kind of change in a material summary's record table.

    Every differing line holds the old cells, realigned to a changed column
    width, or is a table row equal to the old one except in one cell, the T
    column: :data:`REFERENCE_TEMPERATURE_SHOWN` when every old
    cell was ``-``, :data:`REFERENCE_TEMPERATURE_NARROWED` when any was an
    interval containing the new single temperature.
    """
    if before is None or after is None:
        return False
    old, new = before.splitlines(), after.splitlines()
    if len(old) != len(new):
        return False
    kinds = set()
    for line, revised in zip(old, new):
        if line == revised:
            continue
        a, b = _cells(line), _cells(revised)
        if len(a) != len(b):
            return False
        differing = [i for i, (x, y) in enumerate(zip(a, b)) if x != y]
        if not differing:
            continue  # the same cells, realigned to a changed column width
        if len(differing) != 1:
            return False
        was, now = a[differing[0]], b[differing[0]]
        try:
            value = float(now)
        except ValueError:
            return False
        if was == "-":
            kinds.add(REFERENCE_TEMPERATURE_SHOWN)
            continue
        low, _, high = (
            was.partition("-") if " to " not in was else was.partition(" to ")
        )
        try:
            if not float(low) <= value <= float(high or low):
                return False
        except ValueError:
            return False
        kinds.add(REFERENCE_TEMPERATURE_NARROWED)
    if not kinds:
        return False
    return (
        REFERENCE_TEMPERATURE_NARROWED
        if REFERENCE_TEMPERATURE_NARROWED in kinds
        else REFERENCE_TEMPERATURE_SHOWN
    )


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
            outputs = dict.fromkeys(OUTPUT_COLUMNS, False)
        else:
            equal, probes = compare(old, new)
            outputs = {name: old.get(name) == new.get(name) for name in OUTPUT_COLUMNS}
            if not outputs["summary"]:
                outputs["summary"] = summary_change(old, new)
            if not outputs["material_summary"]:
                outputs["material_summary"] = material_summary_change(
                    old.get("material_summary"), new.get("material_summary")
                )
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
                **{f"{name}_equal": str(same) for name, same in outputs.items()},
                "change_reason": reason,
            }
        )
        if not equal and not reason:
            failures.append(f"{key[0]}/{key[1]}: enforced range differs")
        for name, same in outputs.items():
            if same is False and not reason:
                failures.append(f"{key[0]}/{key[1]}: {name} differs")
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
    arguments = sys.argv[1:] if argv is None else argv
    if arguments[:1] == ["--emit"]:
        # Run by bundled_rows with ``-I`` in the tree: import its library.
        sys.path.insert(0, str(Path(arguments[1]).resolve()))
        print(json.dumps(emit_rows(), allow_nan=True))
        return 0
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--before", type=Path)
    parser.add_argument("--before-rev")
    parser.add_argument("--after", type=Path, required=True)
    parser.add_argument("--bundled", action="store_true")
    parser.add_argument("--decisions", type=Path)
    parser.add_argument("--output", type=Path)
    parsed = parser.parse_args(arguments)
    if (parsed.before is None) == (parsed.before_rev is None):
        parser.error("give exactly one of --before and --before-rev")
    if parsed.before_rev is not None and not parsed.bundled:
        parser.error("--before-rev reads the before catalog with --bundled")
    decisions = (
        json.loads(parsed.decisions.read_text(encoding="utf-8"))
        if parsed.decisions
        else {}
    )
    with tempfile.TemporaryDirectory(prefix="single-range-base-") as name:
        if parsed.bundled:
            before_tree = (
                archived_tree(parsed.before_rev, Path(name))
                if parsed.before_rev is not None
                else parsed.before
            )
            before, after = bundled_rows(before_tree), bundled_rows(parsed.after)
        else:
            before, after = load_rows(parsed.before), load_rows(parsed.after)
    rows, failures = table(before, after, decisions)
    if parsed.output:
        write_csv(rows, parsed.output)
    differing = sum(row["equal"] != "True" for row in rows)
    print(f"{len(rows)} records, {differing} differing, {len(failures)} unexplained")
    for name in OUTPUT_COLUMNS:
        same = sum(row[f"{name}_equal"] == "True" for row in rows)
        kinds = {
            kind: sum(row[f"{name}_equal"] == kind for row in rows)
            for kind in (
                TEMPERATURE_ONLY,
                VALIDITY_STATED,
                REFERENCE_TEMPERATURE_SHOWN,
                REFERENCE_TEMPERATURE_NARROWED,
            )
        }
        print(
            f"  {name}: {same} of {len(rows)} equal"
            + "".join(f", {n} {kind}" for kind, n in kinds.items() if n)
        )
    materials: dict[str, str] = {}
    for row in rows:
        materials.setdefault(row["material"], row["material_summary_equal"])
    print(
        f"  material summaries: {len(materials)} materials; "
        + ", ".join(
            f"{kind} {n}"
            for kind, n in sorted(
                {
                    k: list(materials.values()).count(k)
                    for k in set(materials.values())
                }.items()
            )
        )
    )
    for failure in failures:
        print(failure)
    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
