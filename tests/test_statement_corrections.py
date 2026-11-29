"""Statement corrections: an audit statement a later revision made false.

Covers the ``statement_corrections`` audit block (Python reader, schema, split
and merge, v3 export), ``scripts/apply_statement_corrections.py`` (refusals,
the receipt binding, byte-exact pre-split recovery and ``--verify``) and the
material sheets, which show the correction in place of the statement. Records
and revisions are found at run time; every change is made on a copy.
"""

import copy
import json
import shutil
from pathlib import Path

import jsonschema
import pytest

from peritheos import convert_eosmat
from peritheos._eosmat_audit import (
    AUDIT_RECORD_KEYS,
    STATEMENT_CORRECTION_KEYS,
    merge_audit,
    source_note,
    split_document,
)
from peritheos._eosmat_format import format_audit
from peritheos.errors import EosmatError
from peritheos_build import AUDIT_RECORD_KEYS as BUILD_AUDIT_RECORD_KEYS
from scripts import apply_statement_corrections as tool
from scripts.generate_material_summaries import corrected
from scripts.split_eosmat_audits import RECEIPT, STATEMENT_CORRECTIONS, pre_split_bytes
from tests.test_material_text import _catalog_copy, _sidecar, standalone

ROOT = Path(__file__).resolve().parents[1]
KEY = STATEMENT_CORRECTIONS


def entry(**changes):
    value = {
        "corrected_on": "2026-11-29",
        "superseded_statement": "Fictional statement.",
        "fields": ["scope_history.0"],
        "correction": "Fictional correction.",
        "revision": "2026-11-28-example",
    }
    value.update(changes)
    return {k: v for k, v in value.items() if v is not None}


def test_block_is_an_audit_block_split_merged_exported_and_described():
    assert KEY in AUDIT_RECORD_KEYS and KEY in BUILD_AUDIT_RECORD_KEYS
    document = standalone()
    record = document["eos_records"][0]
    record["scope_history"] = ["Fictional statement. Kept verbatim."]
    record[KEY] = [entry()]
    records, sidecar = split_document(document, add_check=False)
    assert KEY not in records["eos_records"][0]
    stored = sidecar["records"]["example_bm3"]
    assert stored[KEY] == [entry()]
    assert list(json.loads(format_audit(sidecar))["records"]["example_bm3"])[-1] == KEY
    merged = merge_audit(records, sidecar)
    assert merged["eos_records"][0][KEY] == [entry()]
    # The statement itself is not edited.
    assert merged["eos_records"][0]["scope_history"] == record["scope_history"]
    for version in (3, 4):
        assert convert_eosmat(merged, version=version)["eos_records"][0][KEY] == [
            entry()
        ]
    schema = json.loads(
        (ROOT / "peritheos/data/eosmat-v5.schema.json").read_text(encoding="utf-8")
    )
    jsonschema.Draft202012Validator(schema).validate(merged)
    assert set(STATEMENT_CORRECTION_KEYS) == set(
        schema["$defs"][KEY]["items"]["required"]
    )


@pytest.mark.parametrize(
    ("block", "message"),
    [
        ([], "non-empty array"),
        ({}, "non-empty array"),
        ([entry(revision=None)], "exactly the keys"),
        ([{**entry(), "extra": 1}], "exactly the keys"),
        ([entry(corrected_on="2026-13-01")], "corrected_on must be an ISO date"),
        ([entry(correction=" ")], "correction must be a non-empty string"),
        ([entry(fields=[])], "fields must be a non-empty array"),
        ([entry(fields=["scope_history", "scope_history"])], "distinct"),
        ([entry(fields=["notes"])], "not a dotted path"),
        ([entry(fields=["evidence..x"])], "not a dotted path"),
        ([entry(fields=[f"{KEY}.0"])], "not a dotted path"),
        ([entry(), entry()], "corrects one statement twice"),
    ],
)
def test_invalid_block_is_rejected_inline_and_in_a_sidecar(block, message):
    document = standalone()
    document["eos_records"][0][KEY] = block
    with pytest.raises(EosmatError, match=message):
        convert_eosmat(document, version=3)
    records, sidecar = split_document(standalone(), add_check=False)
    sidecar["records"]["example_bm3"] = {KEY: block}
    with pytest.raises(EosmatError, match=message):
        merge_audit(records, sidecar)


# The repository tool, on a copy of a revised material ---------------------


def _candidate():
    """A bundled record a catalog revision changed, with an audit statement
    that ``check.source_note`` does not show, found at run time."""
    ledger = tool.read_ledger()
    bindings = json.loads(RECEIPT.read_bytes())["materials"]
    for revision in ledger.values():
        material = revision["material"]
        if revision.get("kind") != "set_fields" or material not in bindings:
            continue
        sidecar = json.loads(
            (ROOT / f"peritheos/data/audits/{material}.audit.json").read_bytes()
        )
        document = json.loads(
            (ROOT / f"peritheos/data/materials/{material}.eosmat").read_bytes()
        )
        merged = {
            r["identifier"]: r for r in merge_audit(document, sidecar)["eos_records"]
        }
        for record, audit in sidecar["records"].items():
            if KEY in audit or not tool.changes_record(revision, record):
                continue
            shown = source_note(merged[record]) or ""
            for path, text in tool.text_fields(audit):
                statement = text.split(". ")[0]
                if len(statement) > 30 and statement not in shown:
                    return material, record, revision, statement
    pytest.skip("no revised record with an unshown audit statement")


@pytest.fixture
def revised_copy(tmp_path):
    material, record, revision, statement = _candidate()
    root = _catalog_copy(tmp_path, [material])
    (root / tool.LEDGER).parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(ROOT / tool.LEDGER, root / tool.LEDGER)
    sidecar = _sidecar(root, material)
    request = {
        "superseded_statement": statement,
        "fields": tool.holding_fields(sidecar["records"][record], statement),
        "correction": "Fictional correction written by a test.",
        "revision": revision["id"],
    }
    return root, material, record, revision, request


def _plan(root, material, record, request, date="2099-01-01", allow=()):
    return tool.plan({material: {record: [request]}}, date, allow=allow, root=root)


def _reasons(result):
    return {line.split(": ")[1] for line in result.refusals}


def test_correction_is_bound_recovers_the_pre_split_file_and_verifies(revised_copy):
    root, material, record, revision, request = revised_copy
    record_path = root / f"peritheos/data/materials/{material}.eosmat"
    record_bytes = record_path.read_bytes()
    pre_split = pre_split_bytes(material, root=root)
    sidecar_before = _sidecar(root, material)
    result = _plan(root, material, record, request)
    assert result.refusals == [] and result.entries
    tool.apply(result, root)
    # The record file is unchanged; the statement stays verbatim.
    assert record_path.read_bytes() == record_bytes
    sidecar = _sidecar(root, material)
    audit = sidecar["records"][record]
    assert audit[KEY] == [{"corrected_on": "2099-01-01", **request}]
    stripped = copy.deepcopy(sidecar)
    del stripped["records"][record][KEY]
    assert stripped == sidecar_before
    receipt = json.loads((root / RECEIPT.relative_to(ROOT)).read_bytes())
    order = [r["identifier"] for r in json.loads(record_bytes.decode())["eos_records"]]
    assert receipt["materials"][material][KEY] == [order.index(record)]
    assert "statement_correction_revision" in receipt
    assert pre_split_bytes(material, root=root) == pre_split
    assert tool.verify(root) == (1, [])
    # The same statement is not corrected twice.
    assert "duplicate" in _reasons(_plan(root, material, record, request))
    # A later edit that drops the statement from a field is reported.
    path = request["fields"][0]
    *parents, last = path.split(".")
    node = audit
    for segment in parents:
        node = node[int(segment)] if isinstance(node, list) else node[segment]
    key = int(last) if isinstance(node, list) else last
    node[key] = node[key].replace(request["superseded_statement"], "Edited.")
    (root / f"peritheos/data/audits/{material}.audit.json").write_text(
        format_audit(sidecar)
    )
    _, failures = tool.verify(root)
    assert any("not_found" in failure for failure in failures)
    assert any("changed" in failure for failure in failures)


def test_each_refusal(revised_copy):
    root, material, record, revision, request = revised_copy
    assert "not_found" in _reasons(
        _plan(root, material, record, {**request, "fields": ["scope_history.99"]})
    )
    if len(request["fields"]) > 1:
        assert "unnamed_field" in _reasons(
            _plan(root, material, record, {**request, "fields": request["fields"][:1]})
        )
    assert "unknown_revision" in _reasons(
        _plan(root, material, record, {**request, "revision": "no-such-revision"})
    )
    other = next(
        r["id"] for r in tool.read_ledger(root).values() if r["material"] != material
    )
    assert "revision_scope" in _reasons(
        _plan(root, material, record, {**request, "revision": other})
    )
    assert "revision_date" in _reasons(
        _plan(root, material, record, request, date="2000-01-01")
    )
    numbers = {**request, "correction": "Now 123.456 GPa."}
    assert "guard numbers" in _reasons(_plan(root, material, record, numbers))
    allowed = _plan(
        root, material, record, numbers, allow=[f"{material}/{record}:numbers"]
    )
    assert allowed.refusals == [] and allowed.allowed
    # A statement the reader sees in check.source_note is refused.
    document = json.loads(
        (root / f"peritheos/data/materials/{material}.eosmat").read_bytes()
    )
    merged = {
        r["identifier"]: r
        for r in merge_audit(document, _sidecar(root, material))["eos_records"]
    }
    shown = source_note(merged[record])
    if shown:
        audit = _sidecar(root, material)["records"][record]
        visible = {
            **request,
            "superseded_statement": shown,
            "fields": tool.holding_fields(audit, shown),
        }
        assert "shown_in_source_note" in _reasons(
            _plan(root, material, record, visible)
        )
    # Nothing was written.
    assert tool.verify(root) == (0, [])


def test_bundled_corrections_verify():
    _, failures = tool.verify()
    assert failures == []


def test_material_sheet_shows_the_correction_in_place_of_the_statement():
    document = standalone()
    record = document["eos_records"][0]
    record["evidence"]["scientific_validation"]["note"] = (
        "Kept. Fictional statement. Also kept."
    )
    record[KEY] = [entry(fields=["evidence.scientific_validation.note"])]
    shown = corrected(document)
    assert shown["eos_records"][0]["evidence"]["scientific_validation"]["note"] == (
        "Kept. [Corrected 2026-11-29: Fictional correction.] Also kept."
    )
    # The document itself keeps the statement verbatim.
    assert "Fictional statement." in record["evidence"]["scientific_validation"]["note"]
