"""Repository maintenance: state one range per bundled EOS record (``validity``).

Bundled records used to state up to three ranges: ``validity``, the legacy
``experimental_pressure_range_gpa`` / ``experimental_temperature_range_k`` and
a top-level ``pressure_range_status``. ``EOSRecord.validity`` (what
``check_validity=True`` enforces) is ``validity`` when present and otherwise the
experimental ranges. This tool rewrites every record so that ``validity`` is
the only range in the record file, without changing what is enforced:

* A record without ``validity`` gets one made from its experimental ranges
  (``created``). A record with ``validity`` keeps its bounds.
* An isothermal or Hugoniot record accepts only its ``temperature_ref``; its
  temperature bound is removed when it admits that temperature
  (``dropped``). A bound that excludes it is refused (it would change
  enforcement; correct it first with ``scripts/apply_catalog_revision.py``).
  Where dropping it would leave ``validity`` with notes and no bound, the
  bound is kept (``nonthermal_temperature_kept_for_notes``): it admits only
  what the record accepts anyway, so enforcement is unchanged and the notes
  stay where they are.
* ``experimental_pressure_range_gpa`` and ``experimental_temperature_range_k``
  move verbatim to the record's sidecar block ``range_evidence``
  (``data_pressure_gpa``, ``data_temperature_k``): the span of the data is
  kept, also where it equals the stated range.
* What a v3 or v4 export needs to write the record exactly as before and
  cannot derive goes to ``range_evidence.legacy_validity`` (export
  bookkeeping, :func:`legacy_validity`): ``created`` or the dropped
  ``temperature_k``, the same facts as the binding entry.
* ``pressure_range_status`` becomes ``validity.pressure_basis`` whenever the
  record states a pressure range (``validity.pressure_gpa``) and has no
  different data pressure span the status could describe instead: the span
  equals the stated range, or the record has none (``status_to_validity``).
  It becomes ``range_evidence.pressure_basis`` only where a data pressure span
  exists and differs from the stated range, which it then describes
  (``status_to_sidecar_data_span_differs``), or where the record states no
  pressure range at all (``status_to_sidecar_no_pressure_range``).

Refused, with the reason: a ``validity`` object without a bound, a record whose
migrated ``validity`` would hold notes but no bound, a non-thermal temperature
bound excluding ``temperature_ref``, a record that already has
``range_evidence`` and still legacy fields, and a material whose files do not
round trip through the formatter or whose pre-split file is not recovered
exactly afterwards. A refused material is left unchanged; the others are
migrated. Running the tool again changes nothing (migrated records have no
legacy fields).

Everything is computed in a staging copy of the repository
(``scripts/apply_catalog_revision.py`` ``copy_repository``): the record files
and sidecars, the audit-split binding (``scripts/split_eosmat_audits.py``
``single_range_receipt``: a ``single_range`` entry per migrated record and the
rebound after-hashes; every pre-split file is recovered exactly), identical
Rust fixture copies, and the generated pages. The staged catalog is then
checked: the enforced range of every record equals the original
(``scripts/check_single_range.py``), the scientific snapshot fingerprint is
unchanged, the audit split and the catalog-revision ledger verify, and every
material loads. Only then are files written.

Usage::

    python scripts/migrate_single_range.py --check            # dry run
    python scripts/migrate_single_range.py --output-root DIR  # migrate a copy
    python scripts/migrate_single_range.py                    # migrate in place

``--skip-generators`` leaves the generated pages as they are (for a quick dry
run; the written tree then needs ``python -m scripts.generate_*``). This is not
an installed-package tool.
"""

from __future__ import annotations

import argparse
import copy
import json
import sys
import tempfile
from collections import Counter
from collections.abc import Iterator, Mapping
from contextlib import contextmanager
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from peritheos._eosmat_audit import (  # noqa: E402
    LEGACY_VALIDITY_KEY,
    RANGE_EVIDENCE_KEY,
    RANGE_EVIDENCE_LEGACY,
    merge_audit,
)
from peritheos._eosmat_format import format_audit, format_eosmat  # noqa: E402
from peritheos.materials import Material, _closed_interval  # noqa: E402
from scripts.apply_catalog_revision import (  # noqa: E402
    GENERATORS,
    _changed_files,
    _fixtures,
    _run,
    copy_repository,
)
from scripts.check_single_range import (  # noqa: E402
    OUTPUT_COLUMNS,
    load_rows,
    table,
)
from scripts.split_eosmat_audits import (  # noqa: E402
    RECEIPT,
    SINGLE_RANGE,
    receipt_text,
    single_range_receipt,
)

LEGACY_FIELDS = tuple(RANGE_EVIDENCE_LEGACY.values())
BOUNDS = ("pressure_gpa", "temperature_k", "volume_ratio")
#: Key order of a migrated ``validity`` object.
VALIDITY_ORDER = (
    "pressure_gpa",
    "temperature_k",
    "volume_ratio",
    "pressure_basis",
    "notes",
)


class Refused(ValueError):
    """A record or material the tool cannot migrate losslessly."""

    def __init__(self, code: str, detail: str) -> None:
        super().__init__(f"{code}: {detail}")
        self.code = code
        self.detail = detail


@dataclass
class RecordPlan:
    """The migration of one record (``entry`` is its binding entry)."""

    record: dict
    evidence: dict | None
    entry: dict
    categories: list[str] = field(default_factory=list)


def _ordered(values: dict) -> dict:
    return {
        **{key: values[key] for key in VALIDITY_ORDER if key in values},
        **{key: values[key] for key in values if key not in VALIDITY_ORDER},
    }


def legacy_validity(entry: Mapping[str, Any]) -> dict | None:
    """The ``range_evidence.legacy_validity`` of a binding entry, if any.

    ``{"created": true}`` for a ``validity`` made from the legacy ranges,
    ``{"temperature_k": <dropped bound>}`` for a dropped non-thermal bound
    (verbatim), ``None`` otherwise. The migration never does both.
    """
    if entry.get("created"):
        return {"created": True}
    dropped = entry.get("dropped") or {}
    if "temperature_k" in dropped:
        return {"temperature_k": copy.deepcopy(dropped["temperature_k"])}
    return None


def _holds_notes(validity: dict) -> bool:
    """Whether the temperature bound is the only bound of a validity with notes."""
    others = [b for b in BOUNDS if b != "temperature_k" and validity.get(b) is not None]
    return not others and "notes" in validity


def migrate_record(record: dict, *, thermal: bool, reference: float) -> RecordPlan:
    """The single-range form of one record file entry (``record`` unchanged).

    ``thermal`` and ``reference`` are the loaded record's ``is_thermal`` and
    ``reference_temperature``.
    """
    identifier = record.get("identifier")
    result = copy.deepcopy(record)
    legacy = {key: result.pop(key) for key in LEGACY_FIELDS if key in result}
    pressure = legacy.get("experimental_pressure_range_gpa")
    temperature = legacy.get("experimental_temperature_range_k")
    status = legacy.get("pressure_range_status")
    validity = result.get("validity")
    if validity is not None and not isinstance(validity, dict):
        raise Refused("validity", f"{identifier}: validity is not an object")
    if isinstance(validity, dict) and not any(
        validity.get(b) is not None for b in BOUNDS
    ):
        raise Refused("empty_validity", f"{identifier}: validity states no bound")
    if not legacy and not (
        not thermal
        and isinstance(validity, dict)
        and "temperature_k" in validity
        and not _holds_notes(validity)
    ):
        return RecordPlan(result, None, {}, ["unchanged"])
    if RANGE_EVIDENCE_KEY in record:
        raise Refused(
            "mixed", f"{identifier}: has range_evidence and still legacy range fields"
        )
    entry: dict[str, Any] = {}
    categories: list[str] = []
    if validity is None:
        values: dict[str, Any] = {}
        if pressure is not None:
            values["pressure_gpa"] = copy.deepcopy(pressure)
        if temperature is not None:
            values["temperature_k"] = copy.deepcopy(temperature)
        if values:
            entry["created"] = True
            categories.append("validity_created")
    else:
        values = copy.deepcopy(validity)
        categories.append("validity_kept")
        for bound, span in (("pressure_gpa", pressure), ("temperature_k", temperature)):
            if span is not None and values.get(bound) != span:
                categories.append(
                    f"data_{bound.split('_')[0]}_"
                    + ("differs" if bound in values else "not_enforced")
                )
    if not thermal and "temperature_k" in values:
        bound = tuple(values["temperature_k"])
        if not bool(_closed_interval(np.asarray(reference), bound)):
            raise Refused(
                "temperature_excludes_reference",
                f"{identifier}: temperature bound {list(bound)} K excludes "
                f"temperature_ref {reference:g} K; correct it with a catalog revision",
            )
        if _holds_notes(values):
            # Dropping the bound would leave notes without a bound; the bound
            # admits temperature_ref, so keeping it enforces the same.
            categories.append("nonthermal_temperature_kept_for_notes")
        else:
            dropped = values.pop("temperature_k")
            if not entry.get("created"):
                entry["dropped"] = {"temperature_k": dropped}
            categories.append("nonthermal_temperature_dropped")
    evidence: dict[str, Any] = {}
    if pressure is not None:
        evidence["data_pressure_gpa"] = copy.deepcopy(pressure)
    if temperature is not None:
        evidence["data_temperature_k"] = copy.deepcopy(temperature)
    if status is not None:
        if values.get("pressure_gpa") is None:
            # No stated pressure range: the basis describes the data span.
            evidence["pressure_basis"] = status
            categories.append("status_to_sidecar_no_pressure_range")
        elif pressure is not None and values["pressure_gpa"] != pressure:
            # It describes the data span, which differs from the stated range.
            evidence["pressure_basis"] = status
            categories.append("status_to_sidecar_data_span_differs")
        else:
            values["pressure_basis"] = status
            categories.append("status_to_validity")
    # Last in the block, where an undo of a later revision puts it back.
    bookkeeping = legacy_validity(entry)
    if bookkeeping is not None:
        evidence[LEGACY_VALIDITY_KEY] = bookkeeping
    if values and not any(values.get(b) is not None for b in BOUNDS):
        raise Refused(
            "notes_without_bound",
            f"{identifier}: the migrated validity would hold "
            f"{sorted(values)} but no bound",
        )
    if values:
        result["validity"] = _ordered(values)
    else:
        result.pop("validity", None)
        if validity is not None:
            categories.append("validity_removed")
    return RecordPlan(result, evidence or None, entry, categories)


def _kinds(document: dict) -> dict[str, tuple[bool, float]]:
    identifiers = [r["identifier"] for r in document.get("eos_records", [])]
    if not identifiers:
        return {}
    loaded = Material.from_eosmat(
        document, require_primary_validation=False, record_identifiers=identifiers
    )
    return {
        r.identifier: (bool(r.is_thermal), float(r.reference_temperature))
        for r in loaded.eos_records
    }


@dataclass
class MaterialPlan:
    material: str
    files: tuple[bytes, bytes] | None = None
    entries: list = field(default_factory=list)
    categories: Counter = field(default_factory=Counter)
    refused: list[str] = field(default_factory=list)


def plan_material(root: Path, material: str, binding: dict | None) -> MaterialPlan:
    """Migrate one material's record file and sidecar, in memory."""
    plan = MaterialPlan(material)
    record_path = root / f"peritheos/data/materials/{material}.eosmat"
    audit_path = root / f"peritheos/data/audits/{material}.audit.json"
    record_bytes = record_path.read_bytes()
    audit_bytes = audit_path.read_bytes()
    document = json.loads(record_bytes)
    sidecar = json.loads(audit_bytes)
    if format_eosmat(document).encode("utf-8") != record_bytes or (
        format_audit(sidecar).encode("utf-8") != audit_bytes
    ):
        plan.refused.append("format: the files do not round trip through the formatter")
        return plan
    kinds = _kinds(merge_audit(document, sidecar))
    existing = {index: entry for index, entry in (binding or {}).get(SINGLE_RANGE, [])}
    entries = dict(existing)
    changed = False
    for index, record in enumerate(document.get("eos_records", [])):
        identifier = record["identifier"]
        thermal, reference = kinds[identifier]
        entry_record = sidecar["records"].get(identifier, {})
        merged_record = {**record, **entry_record}
        try:
            result = migrate_record(merged_record, thermal=thermal, reference=reference)
        except Refused as error:
            plan.refused.append(str(error))
            continue
        plan.categories.update(result.categories)
        if result.categories == ["unchanged"]:
            continue
        if index in existing:
            plan.refused.append(f"rebound: {identifier} already has a binding entry")
            continue
        changed = True
        audit_only = set(entry_record)
        document["eos_records"][index] = {
            k: v for k, v in result.record.items() if k not in audit_only
        }
        if result.evidence is not None:
            if identifier not in sidecar["records"]:
                plan.refused.append(f"no_sidecar_entry: {identifier}")
                continue
            sidecar["records"][identifier][RANGE_EVIDENCE_KEY] = result.evidence
        entries[index] = result.entry
    if plan.refused:
        plan.files = None
        return plan
    if changed:
        plan.files = (
            format_eosmat(document).encode("utf-8"),
            format_audit(sidecar).encode("utf-8"),
        )
        plan.entries = [[index, entries[index]] for index in sorted(entries)]
    return plan


@contextmanager
def _stage(root: Path, output_root: Path | None) -> Iterator[Path]:
    if output_root is not None:
        if output_root.exists() and any(output_root.iterdir()):
            raise SystemExit(f"--output-root {output_root} must be empty or absent")
        output_root.mkdir(parents=True, exist_ok=True)
        copy_repository(root, output_root)
        yield output_root
        return
    with tempfile.TemporaryDirectory(prefix="single-range-") as name:
        copy_repository(root, Path(name))
        yield Path(name)


def migrate(
    root: Path = ROOT,
    *,
    check: bool = False,
    output_root: Path | None = None,
    generators: bool = True,
    materials: list[str] | None = None,
) -> dict[str, Any]:
    """Run the migration (see the module docstring); return the report."""
    receipt = json.loads((root / RECEIPT.relative_to(ROOT)).read_bytes())
    names = materials or sorted(
        p.stem for p in (root / "peritheos/data/materials").glob("*.eosmat")
    )
    report: dict[str, Any] = {
        "materials": 0,
        "migrated_materials": [],
        "categories": Counter(),
        "refused": {},
    }
    plans = {}
    for material in names:
        plan = plan_material(root, material, receipt["materials"].get(material))
        report["materials"] += 1
        report["categories"].update(plan.categories)
        if plan.refused:
            report["refused"][material] = plan.refused
        elif plan.files is not None:
            plans[material] = plan
    report["migrated_materials"] = sorted(plans)
    files = {m: p.files for m, p in plans.items() if p.files is not None}
    unbound = sorted(set(files) - set(receipt["materials"]))
    if unbound:
        raise Refused("unbound", f"materials without an audit-split binding: {unbound}")
    revised_receipt = single_range_receipt(
        receipt, {m: p.entries for m, p in plans.items()}, files
    )
    if check and output_root is None and not files:
        return report
    with _stage(root, output_root) as stage:
        for material, (record_bytes, audit_bytes) in files.items():
            (stage / f"peritheos/data/materials/{material}.eosmat").write_bytes(
                record_bytes
            )
            (stage / f"peritheos/data/audits/{material}.audit.json").write_bytes(
                audit_bytes
            )
            _fixtures(stage, root, material)
        if revised_receipt is not None:
            (stage / RECEIPT.relative_to(ROOT)).write_text(
                receipt_text(revised_receipt), encoding="utf-8"
            )
        _verify(root, stage, report)
        if generators and files:
            for module in GENERATORS:
                _run(stage, ["-m", module], "generator")
        changed = _changed_files(stage, root)
        report["changed_files"] = sorted(changed)
        if not check and output_root is None:
            for relative, content in changed.items():
                target = root / relative
                if content is None:
                    target.unlink()
                else:
                    target.parent.mkdir(parents=True, exist_ok=True)
                    target.write_bytes(content)
    return report


def _verify(root: Path, stage: Path, report: dict[str, Any]) -> None:
    """Enforcement, snapshot, receipt and ledger checks of the staged tree."""
    from scripts.catalog_revisions import fingerprint, verify_ledger
    from scripts.scientific_source_snapshot import scientific_snapshot
    from scripts.split_eosmat_audits import verify_catalog

    rows, failures = table(load_rows(root), load_rows(stage))
    report["rows"] = len(rows)
    report["differing_rows"] = sum(row["equal"] != "True" for row in rows)
    report["outputs"] = {
        name: Counter(row[f"{name}_equal"] for row in rows) for name in OUTPUT_COLUMNS
    }
    if failures:
        raise Refused("enforcement_changed", "; ".join(failures[:10]))
    before = fingerprint(scientific_snapshot(root))
    after = fingerprint(scientific_snapshot(stage))
    if before != after:
        raise Refused("snapshot_changed", "the scientific snapshot fingerprint changed")
    report["scientific_snapshot"] = after
    verify_catalog(stage)
    failures = verify_ledger(stage)
    if failures:
        raise Refused("ledger", "; ".join(failures[:10]))


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--check", action="store_true", help="dry run; write nothing")
    parser.add_argument("--output-root", type=Path, help="migrate a copy here")
    parser.add_argument("--skip-generators", action="store_true")
    parser.add_argument("materials", nargs="*")
    arguments = parser.parse_args(argv)
    try:
        report = migrate(
            ROOT,
            check=arguments.check,
            output_root=arguments.output_root,
            generators=not arguments.skip_generators,
            materials=arguments.materials or None,
        )
    except Refused as error:
        print(f"refused: {error}")
        return 1
    print(f"materials: {report['materials']}")
    print(f"migrated materials: {len(report['migrated_materials'])}")
    for category, count in sorted(report["categories"].items()):
        print(f"  {category}: {count}")
    if "rows" in report:
        print(
            f"enforced ranges: {report['rows']} records, "
            f"{report['differing_rows']} differing"
        )
        for name, kinds in report["outputs"].items():
            print(
                f"  {name}: " + ", ".join(f"{k} {n}" for k, n in sorted(kinds.items()))
            )
    for material, reasons in sorted(report["refused"].items()):
        for reason in reasons:
            print(f"refused {material}: {reason}")
    if "changed_files" in report:
        print(f"changed files: {len(report['changed_files'])}")
    return 1 if report["refused"] else 0


if __name__ == "__main__":
    raise SystemExit(main())
