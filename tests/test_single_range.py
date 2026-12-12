"""One stated range per record: readers, writers, search and the migration."""

import copy
import hashlib
import json
import math
import shutil
from dataclasses import replace

import numpy as np
import pytest

from peritheos import Material, convert_eosmat, load_eosmat, save_eosmat
from peritheos.catalog_search import _calibration_range
from peritheos.eosmat import list_material_documents, validate_eosmat_document
from peritheos.errors import EosmatError
from scripts.check_single_range import load_rows, table
from scripts.migrate_single_range import (
    LEGACY_FIELDS,
    Refused,
    migrate_record,
    plan_material,
)
from scripts.split_eosmat_audits import (
    RECEIPT,
    ROOT,
    SINGLE_RANGE,
    recover_pre_split,
    restore_single_range,
    single_range_receipt,
)

PARAMETERS = {
    "V0": {"value": 74.7, "error": 0.02},
    "K0": {"value": 160, "error": 2},
    "K0_prime": {"value": 4, "fixed": True},
}
THERMAL = {
    "model": "MieGruneisenDebye",
    "parameters": {"Tr": 300, "theta0": 760, "gamma0": 1.5, "q": 1, "n": 2},
}


def document(*records, version=5):
    return {
        "format_version": version,
        "identifier": "example_oxide",
        "formula": "MgO",
        "formula_units_per_cell": 4,
        "eos_records": list(records),
    }


def isothermal(**fields):
    return {
        "identifier": "example_oxide_bm3",
        "model": "BM3",
        "temperature_ref": 300,
        "parameters": copy.deepcopy(PARAMETERS),
        **fields,
    }


def thermal(**fields):
    return {
        "identifier": "example_oxide_mgd",
        "model": "BM3",
        "temperature_ref": 300,
        "parameters": copy.deepcopy(PARAMETERS),
        "thermal": copy.deepcopy(THERMAL),
        **fields,
    }


def loaded(*records, version=5):
    material = Material.from_eosmat(
        document(*records, version=version), require_primary_validation=False
    )
    return material.eos_records


# Readers: old files load exactly as before -----------------------------------


@pytest.mark.parametrize("version", [4, 5])
def test_legacy_experimental_ranges_are_enforced_without_validity(version):
    (record,) = loaded(
        thermal(
            experimental_pressure_range_gpa=[0, 30],
            experimental_temperature_range_k=[300, 2000],
            pressure_range_status="reported_exactly",
        ),
        version=version,
    )
    assert record.validity.pressure_gpa == (0.0, 30.0)
    assert record.validity.temperature_k == (300.0, 2000.0)


@pytest.mark.parametrize("version", [4, 5])
def test_validity_alone_is_enforced_even_where_it_omits_a_quantity(version):
    (record,) = loaded(
        thermal(
            validity={"pressure_gpa": [0, 50]},
            experimental_pressure_range_gpa=[0, 30],
            experimental_temperature_range_k=[300, 2000],
        ),
        version=version,
    )
    assert record.validity.pressure_gpa == (0.0, 50.0)
    assert record.validity.temperature_k == (np.nextafter(0.0, 1.0), math.inf)


@pytest.mark.parametrize("version", [4, 5])
def test_a_validity_object_without_a_bound_still_loads_and_enforces_nothing(
    version, tmp_path
):
    records = [isothermal(validity={"notes": ["Why no range."]})]
    (record,) = loaded(*records, version=version)
    assert record.validity.pressure_gpa == (-math.inf, math.inf)
    assert record.validity.notes == ("Why no range.",)
    path = tmp_path / "old.eosmat"
    path.write_bytes(json.dumps(document(*records, version=version)).encode("utf-8"))
    assert load_eosmat(path)["eos_records"][0]["validity"] == {
        "notes": ["Why no range."]
    }


def test_a_v5_validity_object_without_a_bound_saves_and_round_trips(tmp_path):
    # Existing files keep loading and saving; the bundled catalog and the
    # revision tool require a bound instead (test below, apply_catalog_revision).
    unbounded = document(isothermal(validity={"notes": ["Why no range."]}))
    save_eosmat(tmp_path / "new.eosmat", unbounded)
    assert load_eosmat(tmp_path / "new.eosmat") == unbounded
    converted = convert_eosmat(
        document(*unbounded["eos_records"], version=4), version=5
    )
    assert converted["eos_records"][0]["validity"] == {"notes": ["Why no range."]}
    validate_eosmat_document(converted)
    save_eosmat(tmp_path / "v4.eosmat", document(*unbounded["eos_records"], version=4))


def programmatic(record, **validity):
    """``record`` as a newly constructed material, without file metadata."""
    fresh = replace(
        record,
        eosmat_metadata={},
        validity=replace(record.validity, **validity),
    )
    return Material(
        identifier="example_oxide",
        formula=record.material,
        phase=record.phase,
        cell_contents=record.cell_contents,
        eos_records=(fresh,),
        formula_units_per_cell=4,
    )


def test_programmatic_v5_export_writes_validity_only():
    (record,) = loaded(thermal(validity={"pressure_gpa": [0, 30]}))
    material = programmatic(record)
    native = material.to_eosmat(format_version=5)["eos_records"][0]
    assert native["validity"] == {"pressure_gpa": [0.0, 30.0]}
    assert "experimental_pressure_range_gpa" not in native
    # Historical exports also repeat it as the range their readers fall back to.
    historical = material.to_eosmat(format_version=3)["eos_records"][0]
    assert historical["experimental_pressure_range_gpa"] == [0.0, 30.0]
    unbounded = programmatic(
        record, pressure_gpa=(-math.inf, math.inf), notes=("A note.",)
    )
    native = unbounded.to_eosmat(format_version=5)["eos_records"][0]
    assert native["validity"] == {"notes": ["A note."]}


# Validation of the new fields --------------------------------------------------


def test_pressure_basis_is_read_inside_validity():
    record = isothermal(
        validity={"pressure_gpa": [0, 30], "pressure_basis": "reported_exactly"}
    )
    validate_eosmat_document(document(record))
    (loaded_record,) = loaded(record)
    assert loaded_record.validity.pressure_gpa == (0.0, 30.0)


@pytest.mark.parametrize(
    ("fields", "message"),
    [
        (
            {"validity": {"pressure_gpa": [0, 30], "pressure_basis": "measured"}},
            "pressure_basis must be one of",
        ),
        (
            {
                "validity": {"pressure_gpa": [0, 30], "pressure_basis": "theoretical"},
                "pressure_range_status": "theoretical",
            },
            "keep one",
        ),
        (
            {"validity": {"volume_ratio": [0.7, 1], "pressure_basis": "theoretical"}},
            "which is absent",
        ),
        ({"validity": {"pressure_gpa": [30, 0]}}, "must be ordered"),
        ({"validity": {"temperature_k": [2000, 300]}}, "must be ordered"),
        ({"experimental_pressure_range_gpa": [30, 0]}, "must be ordered"),
        ({"range_evidence": {"data_pressure_gpa": [30, 0]}}, "must be ordered"),
        ({"range_evidence": {"observed": [0, 30]}}, "unknown fields"),
        ({"range_evidence": {}}, "must not be empty"),
        ({"range_evidence": {"pressure_basis": "measured"}}, "must be one of"),
    ],
)
def test_invalid_range_fields_are_rejected(fields, message):
    with pytest.raises(EosmatError, match=message):
        validate_eosmat_document(document(isothermal(**fields)))


def test_compatibility_exports_restore_pressure_range_status():
    native = document(
        isothermal(
            validity={"pressure_gpa": [0, 30], "pressure_basis": "reported_exactly"},
            range_evidence={"data_pressure_gpa": [1, 30]},
        )
    )
    for version in (3, 4):
        record = convert_eosmat(native, version=version)["eos_records"][0]
        assert record["pressure_range_status"] == "reported_exactly"
        assert "pressure_basis" not in record["validity"]
    assert convert_eosmat(native)["eos_records"][0] == native["eos_records"][0]


def test_single_range_file_round_trips_byte_for_byte(tmp_path):
    native = document(
        thermal(
            validity={
                "pressure_gpa": [0, 30],
                "temperature_k": [300, 2000],
                "pressure_basis": "reported_exactly",
                "notes": ["A note."],
            },
            range_evidence={"data_pressure_gpa": [0.5, 30]},
        )
    )
    first = tmp_path / "first.eosmat"
    save_eosmat(first, native)
    second = tmp_path / "second.eosmat"
    save_eosmat(second, load_eosmat(first))
    assert first.read_bytes() == second.read_bytes()
    (record,) = Material.from_eosmat(
        load_eosmat(first), require_primary_validation=False
    ).eos_records
    assert record.audit["range_evidence"] == {"data_pressure_gpa": [0.5, 30]}
    overview = record.overview()
    assert overview["ranges"]["experimental"] == {
        "pressure_gpa": [0.5, 30],
        "temperature_k": None,
        "status": "reported_exactly",
    }


# Search uses the enforced range ------------------------------------------------


def test_search_range_is_the_enforced_range():
    iso, hot = loaded(
        isothermal(
            validity={"pressure_gpa": [0, 30]},
            experimental_temperature_range_k=[295, 788],
        ),
        thermal(
            validity={"pressure_gpa": [0, 50]},
            experimental_temperature_range_k=[300, 2000],
        ),
    )
    assert _calibration_range(iso, "pressure_gpa") == (0.0, 30.0)
    assert _calibration_range(iso, "temperature_k") == (300.0, 300.0)
    # The legacy temperature range is not enforced, so search has none.
    assert _calibration_range(hot, "temperature_k") is None
    (excluded,) = loaded(isothermal(validity={"temperature_k": [473, 673]}))
    assert _calibration_range(excluded, "temperature_k") is None
    assert _calibration_range(excluded, "pressure_gpa") is None


def test_bundled_search_ranges_equal_the_enforced_ranges():
    rows = load_rows(ROOT)
    assert rows
    for row in rows.values():
        pressure, temperature = row["search"]
        if all(math.isinf(b) for b in row["pressure_gpa"]):
            assert pressure is None
        else:
            assert pressure == row["pressure_gpa"]
        if not row["thermal"]:
            expected = (row["temperature_ref"],) * 2
            assert temperature == (expected if row["admits_temperature_ref"] else None)


# The migration ------------------------------------------------------------------


def legacy_records():
    return [
        (
            isothermal(
                experimental_pressure_range_gpa=[0, 30],
                experimental_temperature_range_k=[300, 300],
                pressure_range_status="reported_exactly",
            ),
            False,
        ),
        (
            isothermal(
                validity={"pressure_gpa": [0, 40], "temperature_k": [300, 300]},
                experimental_pressure_range_gpa=[1, 30],
                pressure_range_status="reported_qualitatively",
            ),
            False,
        ),
        (
            thermal(
                validity={
                    "pressure_gpa": [0, 30],
                    "temperature_k": [300, 2000],
                    "notes": ["Why."],
                },
                experimental_pressure_range_gpa=[0, 30],
                experimental_temperature_range_k=[310, 2000],
                pressure_range_status="theoretical",
            ),
            True,
        ),
        (isothermal(pressure_range_status="theoretical"), False),
        (thermal(experimental_temperature_range_k=[300, 900]), True),
    ]


@pytest.mark.parametrize("index", range(5))
def test_migrated_record_is_lossless_idempotent_and_enforces_the_same(index):
    original, is_thermal = legacy_records()[index]
    plan = migrate_record(original, thermal=is_thermal, reference=300.0)
    migrated = plan.record
    assert not {
        "experimental_pressure_range_gpa",
        "experimental_temperature_range_k",
        "pressure_range_status",
    } & set(migrated)
    if plan.evidence:
        validate_eosmat_document(
            document({**migrated, "range_evidence": plan.evidence})
        )
    before, after = loaded(original)[0], loaded(migrated)[0]
    assert before.validity.pressure_gpa == after.validity.pressure_gpa
    assert before.validity.volume_ratio == after.validity.volume_ratio
    if is_thermal:
        assert before.validity.temperature_k == after.validity.temperature_k
    else:
        assert after.validity.contains(0.0 if index else 15.0, 300.0, 1.0) == (
            before.validity.contains(0.0 if index else 15.0, 300.0, 1.0)
        )
    restored = {**copy.deepcopy(migrated)}
    if plan.evidence:
        restored["range_evidence"] = plan.evidence
    restore_single_range(restored, plan.entry)
    assert restored == original
    assert list(restored.get("validity", {})) == list(original.get("validity", {}))
    again = migrate_record(migrated, thermal=is_thermal, reference=300.0)
    assert again.categories == ["unchanged"] and again.record == migrated


def test_status_moves_into_validity_only_when_it_describes_validity():
    same = migrate_record(legacy_records()[0][0], thermal=False, reference=300.0)
    assert same.record["validity"] == {
        "pressure_gpa": [0, 30],
        "pressure_basis": "reported_exactly",
    }
    assert same.entry == {"created": True}
    differs = migrate_record(legacy_records()[1][0], thermal=False, reference=300.0)
    assert "pressure_basis" not in differs.record["validity"]
    assert differs.evidence == {
        "data_pressure_gpa": [1, 30],
        "pressure_basis": "reported_qualitatively",
        # Export bookkeeping: the dropped bound, as the binding entry says.
        "legacy_validity": {"temperature_k": [300, 300]},
    }
    assert differs.entry == {"dropped": {"temperature_k": [300, 300]}}
    assert same.evidence == {
        "data_pressure_gpa": [0, 30],
        "data_temperature_k": [300, 300],
        "legacy_validity": {"created": True},
    }
    # A stated pressure range without a data pressure span keeps the basis.
    plain = migrate_record(
        isothermal(
            validity={"pressure_gpa": [0, 40]},
            pressure_range_status="reported_exactly",
        ),
        thermal=False,
        reference=300.0,
    )
    assert plain.record["validity"]["pressure_basis"] == "reported_exactly"
    assert plain.categories.count("status_to_validity") == 1
    # No stated pressure range: the basis goes to the sidecar.
    unstated = migrate_record(
        isothermal(
            validity={"volume_ratio": [0.8, 1.0]},
            pressure_range_status="theoretical",
        ),
        thermal=False,
        reference=300.0,
    )
    assert unstated.evidence == {"pressure_basis": "theoretical"}
    assert "status_to_sidecar_no_pressure_range" in unstated.categories
    assert "status_to_sidecar_data_span_differs" in differs.categories


@pytest.mark.parametrize(
    ("record", "is_thermal", "code"),
    [
        (isothermal(validity={"notes": ["No range."]}), False, "empty_validity"),
        (
            isothermal(validity={"pressure_gpa": [0, 9], "temperature_k": [473, 673]}),
            False,
            "temperature_excludes_reference",
        ),
        (
            isothermal(
                experimental_pressure_range_gpa=[0, 9],
                range_evidence={"data_pressure_gpa": [0, 9]},
            ),
            False,
            "mixed",
        ),
    ],
)
def test_records_that_cannot_be_migrated_losslessly_are_refused(
    record, is_thermal, code
):
    with pytest.raises(Refused) as error:
        migrate_record(record, thermal=is_thermal, reference=300.0)
    assert error.value.code == code


def test_a_temperature_bound_holding_notes_is_kept(tmp_path):
    original = isothermal(
        validity={"temperature_k": [300, 300], "notes": ["No pressure range."]},
        pressure_range_status="reference_parameterization",
    )
    plan = migrate_record(original, thermal=False, reference=300.0)
    assert "nonthermal_temperature_kept_for_notes" in plan.categories
    assert "nonthermal_temperature_dropped" not in plan.categories
    assert plan.record["validity"] == original["validity"]
    assert plan.evidence == {"pressure_basis": "reference_parameterization"}
    assert plan.entry == {}
    # Lossless, idempotent, and the kept form loads, writes and enforces the same.
    restored = {**copy.deepcopy(plan.record), "range_evidence": plan.evidence}
    restore_single_range(restored, plan.entry)
    assert restored == original
    again = migrate_record(plan.record, thermal=False, reference=300.0)
    assert again.categories == ["unchanged"] and again.record == plan.record
    migrated = document(plan.record)
    validate_eosmat_document(
        {**migrated, "eos_records": [{**plan.record, "range_evidence": plan.evidence}]}
    )
    before, after = loaded(original)[0], loaded(plan.record)[0]
    for temperature in (300.0, 310.0):
        assert after.validity.contains(10.0, temperature, 1.0) == (
            before.validity.contains(10.0, temperature, 1.0)
        )
    path = tmp_path / "kept.eosmat"
    save_eosmat(path, migrated)
    assert load_eosmat(path) == migrated
    reloaded = Material.from_eosmat(load_eosmat(path), require_primary_validation=False)
    assert reloaded.eos_records[0].validity == after.validity


def _migrated_bundled(tmp_path, material):
    """The material's migrated files and binding, and whether this run made them.

    Before the bundled catalog is migrated the migration is planned on a copy
    and checked against the bundled files (same enforcement, record by
    record); afterwards the bundled files are the migrated ones.
    """
    receipt = json.loads(RECEIPT.read_bytes())
    binding = receipt["materials"][material]
    for relative in (
        f"peritheos/data/materials/{material}.eosmat",
        f"peritheos/data/audits/{material}.audit.json",
    ):
        (tmp_path / relative).parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(ROOT / relative, tmp_path / relative)
    if SINGLE_RANGE in binding:
        files = tuple(
            (tmp_path / relative).read_bytes()
            for relative in (
                f"peritheos/data/materials/{material}.eosmat",
                f"peritheos/data/audits/{material}.audit.json",
            )
        )
        return files, binding, None
    plan = plan_material(tmp_path, material, binding)
    assert not plan.refused and plan.files is not None
    revised = single_range_receipt(
        receipt, {material: plan.entries}, {material: plan.files}
    )
    new_binding = revised["materials"][material]
    assert new_binding[SINGLE_RANGE] == plan.entries
    assert "single_range_revision" in revised
    (tmp_path / f"peritheos/data/materials/{material}.eosmat").write_bytes(
        plan.files[0]
    )
    (tmp_path / f"peritheos/data/audits/{material}.audit.json").write_bytes(
        plan.files[1]
    )
    rows, failures = table(load_rows(ROOT, [material]), load_rows(tmp_path, [material]))
    assert rows and not failures
    assert all(row["equal"] == "True" for row in rows)
    return plan.files, new_binding, plan


def test_bundled_copper_migrates_with_its_kept_temperature_bound(tmp_path):
    material, identifier = "copper", "copper_fratanduono_2020_vinet3_298k"
    files, binding, plan = _migrated_bundled(tmp_path, material)
    if plan is not None:
        assert plan.categories["nonthermal_temperature_kept_for_notes"] == 1
    record = next(
        r for r in json.loads(files[0])["eos_records"] if r["identifier"] == identifier
    )
    assert record["validity"]["temperature_k"] == [298.0, 298.0]
    assert "pressure_range_status" not in record
    assert json.loads(files[1])["records"][identifier]["range_evidence"] == {
        "pressure_basis": "reference_parameterization"
    }
    index = [r["identifier"] for r in json.loads(files[0])["eos_records"]].index(
        identifier
    )
    assert dict(binding[SINGLE_RANGE])[index] == {}


def test_migrated_bundled_material_recovers_its_pre_split_file(tmp_path):
    material = "akimotoite"
    original = json.loads(RECEIPT.read_bytes())["materials"][material]
    files, binding, _ = _migrated_bundled(tmp_path, material)
    expected = original.get("catalog_revision_sha256", original["before_sha256"])
    recovered = recover_pre_split(material, *files, binding)
    assert hashlib.sha256(recovered).hexdigest() == expected
    # The migrated files state one range per record and keep the data span.
    record_file = json.loads(files[0])
    sidecar = json.loads(files[1])
    for record in record_file["eos_records"]:
        assert "experimental_pressure_range_gpa" not in record
        assert "pressure_range_status" not in record
    assert any("range_evidence" in entry for entry in sidecar["records"].values())
    # Idempotent: a second plan changes nothing.
    again = plan_material(tmp_path, material, binding)
    assert again.files is None and not again.refused


def test_check_fails_on_a_changed_range_unless_a_decision_lists_it(tmp_path):
    root = {}
    for side, bound in (("before", [0, 30]), ("after", [0, 31])):
        base = tmp_path / side / "peritheos/data/materials"
        base.mkdir(parents=True)
        payload = document(isothermal(validity={"pressure_gpa": bound}))
        (base / "example_oxide.eosmat").write_bytes(json.dumps(payload).encode("utf-8"))
        root[side] = tmp_path / side
    before, after = load_rows(root["before"]), load_rows(root["after"])
    rows, failures = table(before, before)
    assert len(rows) == 1 and rows[0]["equal"] == "True" and not failures
    rows, failures = table(before, after)
    assert rows[0]["equal"] == "False" and rows[0]["probe_vector_equal"] == "False"
    # The exports and the summary state the changed range too.
    assert failures == [
        "example_oxide/example_oxide_bm3: enforced range differs",
        "example_oxide/example_oxide_bm3: v3_export differs",
        "example_oxide/example_oxide_bm3: v4_export differs",
        "example_oxide/example_oxide_bm3: file_v3_export differs",
        "example_oxide/example_oxide_bm3: file_v4_export differs",
        "example_oxide/example_oxide_bm3: object_v3_export differs",
        "example_oxide/example_oxide_bm3: summary differs",
        "example_oxide/example_oxide_bm3: material_summary differs",
    ]
    rows, failures = table(before, after, {"example_oxide_bm3": "D9"})
    assert not failures and rows[0]["change_reason"] == "D9"
    _, failures = table(before, before, {"missing_record": "D9"})
    assert failures == ["missing_record: listed decision names no record"]


def test_bundled_catalog_has_no_validity_object_without_a_bound():
    for material in list_material_documents():
        record_file = json.loads(
            (ROOT / f"peritheos/data/materials/{material}.eosmat").read_bytes()
        )
        for record in record_file["eos_records"]:
            validity = record.get("validity")
            if validity is not None:
                assert any(
                    key in validity
                    for key in ("pressure_gpa", "temperature_k", "volume_ratio")
                ), record["identifier"]


@pytest.mark.parametrize("index", range(5))
def test_historical_exports_of_a_migrated_record_are_unchanged(index):
    """v3 and v4 exports, and ``to_eosmat(3)``, give the record as before.

    The record is first written in the native key order, as bundled files are.
    """
    from peritheos._eosmat_format import format_eosmat

    record, is_thermal = legacy_records()[index]
    original = json.loads(format_eosmat(document(record)))["eos_records"][0]
    plan = migrate_record(original, thermal=is_thermal, reference=300.0)
    migrated = copy.deepcopy(plan.record)
    if plan.evidence:
        migrated["range_evidence"] = plan.evidence
    for version in (3, 4):
        old = convert_eosmat(document(original), version=version)
        new = convert_eosmat(document(migrated), version=version)
        assert json.dumps(new) == json.dumps(old), version
    # The object export keeps the values; its key order follows the loaded
    # metadata, and the before/after check compares the bundled catalog's
    # bytes (scripts/check_single_range.py).
    old = Material.from_eosmat(document(original), require_primary_validation=False)
    new = Material.from_eosmat(document(migrated), require_primary_validation=False)
    assert new.to_eosmat(format_version=3) == old.to_eosmat(format_version=3)
    # v5 reading ignores the bookkeeping: a same-version conversion keeps it.
    assert convert_eosmat(document(migrated)) == document(migrated)


def test_bundled_catalog_states_its_ranges_in_one_form():
    """All or nothing: once migrated, no bundled record holds a legacy field.

    Before the migration no binding holds ``single_range`` and no sidecar
    ``range_evidence``; after it every material with legacy fields is migrated,
    and the export bookkeeping of each sidecar agrees with its binding.
    """
    from scripts.migrate_single_range import legacy_validity

    bindings = json.loads(RECEIPT.read_bytes())["materials"]
    migrated = {m for m, b in bindings.items() if SINGLE_RANGE in b}
    legacy, evidence = set(), set()
    for material in list_material_documents():
        records = json.loads(
            (ROOT / f"peritheos/data/materials/{material}.eosmat").read_bytes()
        )["eos_records"]
        audit = ROOT / f"peritheos/data/audits/{material}.audit.json"
        entries = json.loads(audit.read_bytes())["records"] if audit.exists() else {}
        for index, record in enumerate(records):
            if any(key in record for key in LEGACY_FIELDS):
                legacy.add(material)
            block = entries.get(record["identifier"], {}).get("range_evidence")
            if block is not None:
                evidence.add(material)
            if material in migrated:
                entry = dict(bindings[material][SINGLE_RANGE]).get(index, {})
                stated = (block or {}).get("legacy_validity")
                assert stated == legacy_validity(entry), record["identifier"]
    if migrated:
        assert not legacy, sorted(legacy)
    else:
        assert not evidence, sorted(evidence)


CASES = ROOT / "crates/peritheos/tests/data/single_range_cases.json"


@pytest.mark.parametrize(
    "case", json.loads(CASES.read_bytes())["cases"], ids=lambda case: case["name"]
)
def test_shared_cases_validate_and_write_as_in_rust(case, tmp_path):
    """The same outcomes as crates/peritheos/tests/single_range.rs."""
    if case["validate"] is not None:
        with pytest.raises(EosmatError, match=case["validate"]):
            validate_eosmat_document(case["document"])
        return
    validate_eosmat_document(case["document"])
    if case["write"] is not None:
        with pytest.raises(EosmatError, match=case["write"]):
            save_eosmat(tmp_path / "case.eosmat", case["document"])
    else:
        save_eosmat(tmp_path / "case.eosmat", case["document"])


def test_material_export_keeps_pressure_basis_and_range_evidence():
    native = document(
        isothermal(
            validity={
                "pressure_gpa": [0, 30],
                "pressure_basis": "reported_exactly",
                "notes": ["A note."],
            },
            range_evidence={"data_pressure_gpa": [1, 30]},
        )
    )
    material = Material.from_eosmat(native, require_primary_validation=False)
    record = material.to_eosmat()["eos_records"][0]
    assert record["validity"] == {
        "pressure_gpa": [0.0, 30.0],
        "pressure_basis": "reported_exactly",
        "notes": ["A note."],
    }
    assert record["range_evidence"] == {"data_pressure_gpa": [1, 30]}
    assert "pressure_range_status" not in record
