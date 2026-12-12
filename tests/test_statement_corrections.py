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
from peritheos._eosmat_format import format_audit, format_eosmat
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
        "contradicted_by": ["parameters.V0"],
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
        ([entry(fields=["superseded_record_text.notes"])], "not a dotted path"),
        ([entry(contradicted_by=[])], "contradicted_by must be"),
        ([entry(contradicted_by=["a..b"])], "contradicted_by must be"),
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
    """A bundled record whose latest catalog revision set a non-null field the
    record still holds, and an audit text field ``check.source_note`` does
    not show, found at run time."""
    ledger = tool.read_ledger()
    bindings = json.loads(RECEIPT.read_bytes())["materials"]
    latest = {}
    for revision in ledger.values():
        latest[revision["material"]] = revision
    for material, revision in sorted(latest.items()):
        if material not in bindings:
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
        for operation in revision.get("forward", []):
            record = operation.get("record")
            if not isinstance(record, str) or record not in sidecar["records"]:
                continue
            audit = sidecar["records"][record]
            path = ".".join(str(s) for s in operation.get("path", []))
            if (
                KEY in audit
                or operation.get("op") != "set"
                or operation.get("after") is None
                or tool.resolve(merged[record], path) != operation["after"]
            ):
                continue
            shown = source_note(merged[record]) or ""
            for _, text in tool.text_fields(audit):
                # A whole field value is a valid statement.
                if 30 < len(text) <= 300 and text.endswith(".") and text not in shown:
                    return material, record, revision, text, path
    pytest.skip("no revised record with an unshown audit statement")


@pytest.fixture
def revised_copy(tmp_path):
    material, record, revision, statement, path = _candidate()
    root = _catalog_copy(tmp_path, [material])
    (root / tool.LEDGER).parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(ROOT / tool.LEDGER, root / tool.LEDGER)
    sidecar = _sidecar(root, material)
    request = {
        "superseded_statement": statement,
        "fields": tool.holding_fields(sidecar["records"][record], statement),
        "correction": "Fictional correction written by a test.",
        "revision": revision["id"],
        "contradicted_by": [path],
    }
    return root, material, record, revision, request


def _plan(root, material, record, request, date="2099-01-01", allow=()):
    return tool.plan({material: {record: [request]}}, date, allow=allow, root=root)


def _reasons(result):
    return {line.split(": ")[1] for line in result.refusals}


def _write_sidecar(root, material, sidecar):
    (root / f"peritheos/data/audits/{material}.audit.json").write_bytes(
        format_audit(sidecar).encode("utf-8")
    )


def _write_record(root, material, document):
    (root / f"peritheos/data/materials/{material}.eosmat").write_bytes(
        format_eosmat(document).encode("utf-8")
    )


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
    assert sidecar["records"][record][KEY] == [
        {"corrected_on": "2099-01-01", **request}
    ]
    stripped = copy.deepcopy(sidecar)
    del stripped["records"][record][KEY]
    assert stripped == sidecar_before
    receipt = json.loads((root / RECEIPT.relative_to(ROOT)).read_bytes())
    order = [r["identifier"] for r in json.loads(record_bytes)["eos_records"]]
    assert receipt["materials"][material][KEY] == [order.index(record)]
    assert "statement_correction_revision" in receipt
    assert pre_split_bytes(material, root=root) == pre_split
    assert tool.verify(root) == (1, [])
    assert "duplicate" in _reasons(_plan(root, material, record, request))
    # The cited revision cannot be undone while the entry cites it.
    from scripts.apply_catalog_revision import Refused, plan_undo

    with pytest.raises(Refused, match="cited_by_statement_correction"):
        plan_undo(revision["id"], root)
    # Removing the entry gives every file back byte for byte.
    tool.remove(material, record, revision["id"], root)
    assert _sidecar(root, material) == sidecar_before
    assert (
        KEY
        not in json.loads((root / RECEIPT.relative_to(ROOT)).read_bytes())["materials"][
            material
        ]
    )
    assert tool.verify(root) == (0, [])


def test_verify_fails_when_the_contradicting_value_is_gone(revised_copy):
    # Simulates a later revision that sets the field back.
    root, material, record, revision, request = revised_copy
    tool.apply(_plan(root, material, record, request), root)
    document = json.loads(
        (root / f"peritheos/data/materials/{material}.eosmat").read_bytes()
    )
    path = request["contradicted_by"][0]
    target = next(r for r in document["eos_records"] if r["identifier"] == record)
    *parents, last = path.split(".")
    node = target
    for segment in parents:
        node = node[int(segment)] if isinstance(node, list) else node[segment]
    if last not in node:
        pytest.skip("the contradicting field is in the audit sidecar")
    node[last] = None if not isinstance(node[last], str) else node[last] + "x"
    _write_record(root, material, document)
    _, failures = tool.verify(root)
    assert any("no_longer_holds" in failure for failure in failures)


def test_each_refusal(revised_copy):
    root, material, record, revision, request = revised_copy
    assert "not_found" in _reasons(
        _plan(root, material, record, {**request, "fields": ["scope_history.99"]})
    )
    fragment = request["superseded_statement"][:-1]
    assert "not_sentence" in _reasons(
        _plan(root, material, record, {**request, "superseded_statement": fragment})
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
    assert "not_set_by_revision" in _reasons(
        _plan(root, material, record, {**request, "contradicted_by": ["label"]})
    )
    numbers = {**request, "correction": "Now 123.456 GPa."}
    assert "guard numbers" in _reasons(_plan(root, material, record, numbers))
    allowed = _plan(
        root, material, record, numbers, allow=[f"{material}/{record}:numbers"]
    )
    assert allowed.refusals == [] and allowed.allowed
    assert tool.verify(root) == (0, [])


def test_statement_in_an_unnamed_field_is_refused(revised_copy):
    root, material, record, revision, request = revised_copy
    sidecar = _sidecar(root, material)
    audit = sidecar["records"][record]
    audit["scope_history"] = [
        *audit.get("scope_history", []),
        request["superseded_statement"],
    ]
    _write_sidecar(root, material, sidecar)
    reasons = _reasons(_plan(root, material, record, request))
    assert reasons == {"unnamed_field"}
    # A stored original is history: it is never a field to name.
    sidecar = _sidecar(root, material)
    sidecar["records"][record]["scope_history"].pop()
    sidecar["records"][record]["superseded_record_text"] = {
        "notes": request["superseded_statement"],
        "superseded_on": "2026-11-29",
    }
    _write_sidecar(root, material, sidecar)
    assert _plan(root, material, record, request).refusals == []


def test_statement_shown_in_the_source_note_is_refused(revised_copy):
    root, material, record, revision, request = revised_copy
    sidecar = _sidecar(root, material)
    validation = (
        sidecar["records"][record]
        .setdefault("evidence", {})
        .setdefault("scientific_validation", {})
    )
    validation.setdefault("primary_source_check", {})["record_note"] = request[
        "superseded_statement"
    ]
    _write_sidecar(root, material, sidecar)
    shown = {
        **request,
        "fields": tool.holding_fields(
            sidecar["records"][record], request["superseded_statement"]
        ),
    }
    assert _reasons(_plan(root, material, record, shown)) == {"shown_in_source_note"}


def test_whole_sentences():
    text = "First sentence. Second one, with a clause; and more. Third."
    assert tool.whole_sentences(text, text)
    assert tool.whole_sentences(text, "Second one, with a clause; and more.")
    assert tool.whole_sentences(
        text, "First sentence. Second one, with a clause; and more."
    )
    assert not tool.whole_sentences(text, "Second one, with a clause")
    assert not tool.whole_sentences(text, "and more.")
    assert not tool.whole_sentences(text, "econd one, with a clause; and more.")


def test_bundled_corrections_verify():
    _, failures = tool.verify()
    assert failures == []


NOTE = (
    "2026-11-29, catalog revision 2026-11-28-example: Fictional correction. The "
    "original wording is kept in the audit sidecar under statement_corrections."
)


def test_material_sheet_shows_each_correction_once():
    document = standalone()
    record = document["eos_records"][0]
    validation = record["evidence"]["scientific_validation"]
    validation["note"] = "Kept. Fictional statement. Also kept."
    validation["primary_source_check"] = {"finding": "Fictional statement."}
    record["evidence"]["parameter_provenance"] = {"V0": "Fictional statement."}
    record[KEY] = [
        entry(
            fields=[
                "evidence.parameter_provenance.V0",
                "evidence.scientific_validation.note",
                "evidence.scientific_validation.primary_source_check.finding",
            ]
        )
    ]
    shown = corrected(document)["eos_records"][0]["evidence"]
    marker = (
        "[Corrected 2026-11-29 (catalog revision 2026-11-28-example); see "
        "Corrections under Source review.]"
    )
    # Every corrected field keeps a marker naming date and revision; the
    # correction is printed once, in the section the sheet prints first.
    assert shown["scientific_validation"]["note"] == f"Kept. {marker} Also kept."
    assert shown["scientific_validation"]["primary_source_check"]["finding"] == marker
    assert shown["parameter_provenance"]["V0"] == marker
    assert shown["scientific_validation"]["corrections"] == [NOTE]
    assert "corrections" not in shown["parameter_provenance"]
    # The document itself keeps the statement verbatim.
    assert validation["primary_source_check"]["finding"] == "Fictional statement."


def test_marker_and_entry_appear_together_in_any_block_shape():
    # A list-valued top-level block and a field directly in evidence, built
    # at run time: each holds the one entry when it is the only section.
    statement = "Fictional statement."
    for path, holder, label in (
        ("scope_history.1", ("scope_history",), "Scope history"),
        ("evidence.fictional_note", ("evidence",), "Evidence"),
    ):
        document = standalone()
        record = document["eos_records"][0]
        record["scope_history"] = ["Kept.", f"Before. {statement}"]
        record["evidence"]["fictional_note"] = statement
        record[KEY] = [entry(fields=[path])]
        shown = corrected(document)["eos_records"][0]
        marker = (
            "[Corrected 2026-11-29 (catalog revision 2026-11-28-example); see "
            f"Corrections under {label}.]"
        )
        text = json.dumps(shown)
        assert text.count(marker) == 1 and text.count(NOTE) == 1
        block = shown[holder[0]]
        if isinstance(block, list):
            assert block == ["Kept.", f"Before. {marker}", f"Correction {NOTE}"]
        else:
            assert block["fictional_note"] == marker
            assert block["corrections"] == [NOTE]


def test_reports_and_refit_page_show_the_correction_with_its_marker():
    # Generated pages print a corrected statement as its correction plus a
    # marker naming the revision; the record keeps the statement verbatim.
    from scripts.validate_primary_eos_refits import render_markdown

    record = standalone()["eos_records"][0]
    record["scope_history"] = ["Before. Fictional statement. After."]
    record[KEY] = [entry()]
    shown = tool.corrected_record(record)
    marker = tool.shown_correction(entry())
    assert marker.startswith("Fictional correction. [Corrected 2026-11-29:")
    assert "2026-11-28-example" in marker
    assert shown["scope_history"] == [f"Before. {marker} After."]
    assert record["scope_history"] == ["Before. Fictional statement. After."]
    ledger = json.loads((ROOT / "docs/data/primary-eos-refits.json").read_bytes())
    item = next(i for i in ledger["records"] if i.get("reason"))
    statement = item["reason"].split(". ")[0]
    correction = entry(superseded_statement=statement)
    page = render_markdown(ledger, {item["record_identifier"]: [correction]})
    row = next(line for line in page.splitlines() if item["record_identifier"] in line)
    assert tool.shown_correction(correction) in row
    # The bundled pages show no corrected statement on its own.
    pages = [
        (ROOT / "docs/primary-eos-refits.md").read_text(encoding="utf-8"),
        *(
            p.read_text(encoding="utf-8")
            for p in (ROOT / "docs/reconstruction-reports").glob("*.md")
        ),
    ]
    for corrections in tool.corrections_by_record().values():
        for bundled in corrections:
            assert all(bundled["superseded_statement"] not in page for page in pages)
