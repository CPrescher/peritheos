"""The text ledger binds the current wording of every reworded field.

Stored originals (``superseded_record_text``, ``superseded_material_text``,
``check_text``) let every recovery check put the original text back, so they
say nothing about the wording a reader sees now. ``docs/data/
text-revisions.json`` (``scripts/text_revisions.py``) binds it: a hand edit
of current text fails, with the field named, however many hashes of the
receipt, the rights review, the dataset bindings or the pattern inputs are
recomputed, while rewording through the tools, rewording again and returning
to the original keep verifying. Every change is made on a temporary copy.
"""

from __future__ import annotations

import copy
import json
from collections.abc import Callable
from pathlib import Path

import pytest

from peritheos._eosmat_audit import MATERIAL_AUDIT_KEY, check_block, merge_audit
from peritheos._eosmat_format import format_audit, format_eosmat
from scripts import apply_record_text as record_tool
from scripts import dataset_bindings, revise_pattern_inputs
from scripts import text_revisions as ledger_module
from scripts.apply_catalog_revision import copy_repository
from scripts.apply_check_text import apply_plan as apply_check_text
from scripts.apply_check_text import plan_changes as plan_check_text
from scripts.apply_check_text import verify as verify_check_text
from scripts.review_eos_structure_rights import build_review
from scripts.split_eosmat_audits import (
    RECEIPT,
    check_text,
    dataset_by_identifier,
    receipt_text,
    set_check_text,
    verify_catalog,
)
from scripts.text_revisions import (
    BACKFILL_TOOL,
    CHECK_TOOL,
    LEDGER,
    RECORD_TOOL,
    backfill,
    base_failures,
    ledger_failures,
    read_ledger,
    text_sha256,
    verify,
)

ROOT = Path(__file__).resolve().parents[1]
RECEIPT_PATH = RECEIPT.relative_to(ROOT).as_posix()
TAMPERED = "Copied from ICSD entry 99999."


def _sha(data: bytes) -> str:
    import hashlib

    return hashlib.sha256(data).hexdigest()


def _paths(material: str) -> tuple[str, str]:
    return (
        f"peritheos/data/materials/{material}.eosmat",
        f"peritheos/data/audits/{material}.audit.json",
    )


def _load(root: Path, material: str) -> tuple[dict, dict]:
    record, audit = _paths(material)
    return json.loads((root / record).read_bytes()), json.loads(
        (root / audit).read_bytes()
    )


def _save(root: Path, material: str, document: dict, sidecar: dict) -> None:
    record, audit = _paths(material)
    (root / record).write_bytes(format_eosmat(document).encode("utf-8"))
    (root / audit).write_bytes(format_audit(sidecar).encode("utf-8"))


def _receipt(root: Path) -> dict:
    return json.loads((root / RECEIPT_PATH).read_bytes())


# Files a test may change, restored after each test --------------------------

_RESTORED = (
    RECEIPT_PATH,
    LEDGER,
    record_tool.LEDGER,
    record_tool.LEDGER_MARKDOWN,
    *dataset_bindings.REBOUND,
    revise_pattern_inputs.INPUTS,
    revise_pattern_inputs.RECEIPT,
    revise_pattern_inputs.POLICY,
    revise_pattern_inputs.CIF_REVIEW,
)


@pytest.fixture(scope="module")
def shared(tmp_path_factory):
    """One writable repository copy for the module (restored per test)."""
    root = tmp_path_factory.mktemp("text-ledger") / "repo"
    copy_repository(ROOT, root)
    return root


@pytest.fixture
def repo(shared):
    names = [
        *_RESTORED,
        *build_review(shared),
        *(
            p.relative_to(shared).as_posix()
            for directory in ("materials", "audits")
            for p in (shared / "peritheos/data" / directory).iterdir()
            if p.is_file()
        ),
    ]
    saved = {n: (shared / n).read_bytes() for n in names if (shared / n).exists()}
    yield shared
    for name, data in saved.items():
        path = shared / name
        if not path.exists() or path.read_bytes() != data:
            (shared / name).write_bytes(data)


# The bundled ledger -----------------------------------------------------------


def test_the_bundled_ledger_binds_the_current_wording():
    assert verify() == []
    ledger = read_ledger()
    assert ledger_failures(ledger) == []
    tools = {entry["tool"] for entry in ledger["revisions"]}
    assert tools <= set(ledger_module.TOOLS)


def test_the_backfill_runs_once_and_is_reproducible(repo):
    with pytest.raises(ValueError, match="runs once"):
        backfill(repo)
    bundled = read_ledger(repo)
    (repo / LEDGER).unlink()
    # Without the ledger nothing binds the reworded fields; one failure says so.
    failures = verify(repo)
    assert len(failures) == 1 and "is missing" in failures[0]
    files = {n: (repo / n).read_bytes() for m in ["akimotoite"] for n in _paths(m)}
    first = backfill(repo, "2026-11-30")
    assert backfill(repo, "2026-11-30") == first
    assert {n: (repo / n).read_bytes() for n in files} == files
    (repo / LEDGER).write_bytes(ledger_module.ledger_text(first).encode("utf-8"))
    assert verify(repo) == []
    # The bundled backfill entries are what a backfill of their materials
    # binds (later tool entries may follow them).
    backfilled = [e for e in bundled["revisions"] if e["tool"] == BACKFILL_TOOL]
    by_material = {e["material"]: e for e in first["revisions"]}
    for entry in backfilled:
        later = [
            e
            for e in bundled["revisions"]
            if e["material"] == entry["material"] and e["tool"] != BACKFILL_TOOL
        ]
        if not later:
            assert by_material[entry["material"]] == entry


# Tampering --------------------------------------------------------------------


def _first(predicate: Callable[[str, dict, dict, dict], object]):
    receipt = _receipt(ROOT)["materials"]
    for path in sorted((ROOT / "peritheos/data/materials").glob("*.eosmat")):
        document, sidecar = _load(ROOT, path.stem)
        found = predicate(path.stem, document, sidecar, receipt.get(path.stem, {}))
        if found:
            return found
    raise AssertionError("no bundled field of this kind")


def _record_notes(root: Path, level: int) -> tuple[str, str]:
    material, identifier = _first(
        lambda m, d, s, b: next(
            (
                (m, i)
                for i, e in s["records"].items()
                if "notes" in (e.get("superseded_record_text") or {})
            ),
            None,
        )
    )
    document, sidecar = _load(root, material)
    record = next(r for r in document["eos_records"] if r["identifier"] == identifier)
    record["notes"] = TAMPERED
    _save(root, material, document, sidecar)
    if level >= 2:
        # The refit ledger's copy of the notes, as its check asks for.
        record_tool.sync_ledger(
            {identifier: {"label": record.get("label"), "source_notes": TAMPERED}},
            root,
        )
    return material, f"{material}/{identifier}: notes "


def _material_notes(root: Path, level: int) -> tuple[str, str]:
    material = _first(
        lambda m, d, s, b: m if "notes" in s.get(MATERIAL_AUDIT_KEY, {}) else None
    )
    document, sidecar = _load(root, material)
    document["notes"] = TAMPERED
    _save(root, material, document, sidecar)
    return material, f"{material}: material notes "


def _check_note(root: Path, level: int) -> tuple[str, str]:
    def find(material, document, sidecar, binding):
        for index, fields in binding.get("check_text", []):
            identifier = document["eos_records"][index]["identifier"]
            entry = sidecar["records"].get(identifier, {})
            if "record_note" in fields and check_text(entry, "record_note"):
                return material, identifier

    material, identifier = _first(find)
    document, sidecar = _load(root, material)
    set_check_text(sidecar["records"][identifier], "record_note", TAMPERED)
    # The record file's check block shows it, as its own check requires.
    merged = merge_audit(copy.deepcopy(document), copy.deepcopy(sidecar))
    complete = next(r for r in merged["eos_records"] if r["identifier"] == identifier)
    record = next(r for r in document["eos_records"] if r["identifier"] == identifier)
    record["check"] = check_block(
        {k: v for k, v in complete.items() if k != "check"},
        merged,
        audit=record["check"].get("audit"),
    )
    _save(root, material, document, sidecar)
    return material, f"{material}/{identifier}: check text record_note "


def _dataset_text(root: Path, level: int) -> tuple[str, str]:
    def find(material, document, sidecar, binding):
        for identifier, fields in (
            sidecar.get(MATERIAL_AUDIT_KEY, {}).get("datasets", {}).items()
        ):
            for name in ("description", "notes"):
                if name in fields:
                    return material, identifier, name

    material, identifier, name = _first(find)
    document, sidecar = _load(root, material)
    dataset = dataset_by_identifier(document, identifier)
    before = copy.deepcopy(dataset)
    dataset[name] = TAMPERED
    _save(root, material, document, sidecar)
    if level >= 2:
        change = dataset_bindings.Change(material, identifier, before, dataset)
        for relative, data in dataset_bindings.rebind(root, [change]).items():
            (root / relative).write_bytes(data)
    return material, f"{material}/{identifier}: dataset {name} "


def _pattern_qualification(root: Path, level: int) -> tuple[str, str]:
    material = _first(
        lambda m, d, s, b: m if s.get(MATERIAL_AUDIT_KEY, {}).get("source") else None
    )
    document, sidecar = _load(root, material)
    document["source"]["pattern_qualification"] = TAMPERED
    _save(root, material, document, sidecar)
    # The manifest it copies, with every pin of it.
    inputs = root / revise_pattern_inputs.INPUTS
    manifest = json.loads(inputs.read_bytes())
    model = document["source"]["pattern_input_model"]
    manifest["materials"][model]["qualification"] = TAMPERED
    inputs.write_bytes(revise_pattern_inputs._dump(manifest))
    if level >= 2:
        receipt_path = root / revise_pattern_inputs.RECEIPT
        receipt = json.loads(receipt_path.read_bytes())
        receipt["inputs_sha256"] = _sha(inputs.read_bytes())
        receipt_path.write_bytes(revise_pattern_inputs._dump(receipt))
        policy_path = root / revise_pattern_inputs.POLICY
        policy = json.loads(policy_path.read_bytes())
        policy["calculated_pattern_replacement"]["sha256"] = _sha(
            receipt_path.read_bytes()
        )
        policy_path.write_bytes(revise_pattern_inputs._dump(policy))
    return material, f"{material}: source.pattern_qualification "


TAMPERING = {
    "record_notes": _record_notes,
    "material_notes": _material_notes,
    "check_text": _check_note,
    "dataset_text": _dataset_text,
    "pattern_qualification": _pattern_qualification,
}


def _rebind_receipt(root: Path, material: str) -> None:
    receipt = _receipt(root)
    record, audit = _paths(material)
    binding = receipt["materials"][material]
    binding["after_record_sha256"] = _sha((root / record).read_bytes())
    binding["after_audit_sha256"] = _sha((root / audit).read_bytes())
    (root / RECEIPT_PATH).write_bytes(receipt_text(receipt).encode("utf-8"))


@pytest.mark.parametrize("level", [0, 1, 2], ids=["alone", "receipt", "every_pin"])
@pytest.mark.parametrize("kind", sorted(TAMPERING))
def test_a_hand_edit_of_current_text_fails_with_the_field_named(repo, kind, level):
    material, named = TAMPERING[kind](repo, level)
    if level >= 1:
        _rebind_receipt(repo, material)
    if level >= 2:
        # The rights review regenerated from the rebound files.
        for relative, data in build_review(repo).items():
            (repo / relative).write_bytes(data)
    failures = verify(repo)
    assert len(failures) == 1 and failures[0].startswith(named), failures
    assert LEDGER in failures[0]
    with pytest.raises(ValueError) as error:
        verify_catalog(repo)
    if level >= 1:
        # The receipt no longer stops it; the text ledger does.
        assert named in str(error.value)
    assert any(f.startswith(named) for f in verify_check_text(repo)[1])


def test_a_hand_written_ledger_entry_passes_but_never_hides_an_edited_entry(repo):
    """The stated limit: no secret, the history is the anchor."""
    material, named = _material_notes(repo, 0)
    _rebind_receipt(repo, material)
    base = (repo / LEDGER).read_bytes()
    ledger = read_ledger(repo)
    document, sidecar = _load(repo, material)
    texts = ledger_module.current_texts(document, sidecar)
    before = {**texts, ("material", None, "notes"): "x"}
    entry = ledger_module.new_entry(
        ledger, material, "2026-12-01", RECORD_TOOL, before, texts
    )
    appended = ledger_module.appended(ledger, [entry])
    (repo / LEDGER).write_bytes(ledger_module.ledger_text(appended).encode("utf-8"))
    # Indistinguishable from a tool run, but visible as an appended entry.
    assert verify(repo) == []
    assert base_failures(repo, lambda relative: base) == []
    # Rebinding an earlier entry instead is caught: by its content digest, and
    # against the base revision even with every digest recomputed.
    edited = copy.deepcopy(ledger)
    last = max(
        i
        for i, e in enumerate(edited["revisions"])
        if e["material"] == material
        and any((f["target"], f["field"]) == ("material", "notes") for f in e["fields"])
    )
    for item in edited["revisions"][last]["fields"]:
        if (item["target"], item["field"]) == ("material", "notes"):
            item["sha256"] = text_sha256(TAMPERED)
    (repo / LEDGER).write_bytes(ledger_module.ledger_text(edited).encode("utf-8"))
    assert any("content_sha256" in f for f in verify(repo))
    edited["revisions"][last]["content_sha256"] = ledger_module.content_sha256(
        edited["revisions"][last]
    )
    (repo / LEDGER).write_bytes(ledger_module.ledger_text(edited).encode("utf-8"))
    failures = base_failures(repo, lambda relative: base)
    assert failures and "append-only" in failures[0]
    # A removed ledger binds nothing.
    (repo / LEDGER).unlink()
    assert any("is missing" in f for f in verify(repo))
    assert base_failures(repo, lambda relative: base)
    assert base_failures(repo, lambda relative: None) == []


# Rewording through the tools ---------------------------------------------------


def _entries(root: Path) -> list[dict]:
    return read_ledger(root)["revisions"]


def _material_notes_change(root: Path, material: str, notes: str | None) -> None:
    current = _load(root, material)[0].get("notes")
    batches = {
        material: {
            record_tool.MATERIAL_KEY: {
                "before": {"notes": current},
                "after": {"notes": notes},
            }
        }
    }
    plan = record_tool.plan_changes(batches, {}, root=root)
    assert plan.refusals == [] and plan.changes
    record_tool.apply_plan(plan, "2026-12-01", root)


def test_rewording_again_and_returning_to_the_original_keep_verifying(repo):
    material = _first(
        lambda m, d, s, b: m if "notes" in s.get(MATERIAL_AUDIT_KEY, {}) else None
    )
    original = _load(repo, material)[1][MATERIAL_AUDIT_KEY]["notes"]
    current = _load(repo, material)[0]["notes"]
    count = len(_entries(repo))
    # Rewording again with words of the current notes passes every guard.
    _material_notes_change(repo, material, current + " Reworded.")
    assert verify(repo) == [] and verify_catalog(repo) > 0
    entry = _entries(repo)[-1]
    assert entry["material"] == material and entry["tool"] == RECORD_TOOL
    assert entry["fields"] == [
        {
            "target": "material",
            "identifier": None,
            "field": "notes",
            "sha256": text_sha256(current + " Reworded."),
        }
    ]
    _material_notes_change(repo, material, current)
    assert verify(repo) == []
    # Returning to the original removes the stored original; the ledger
    # records that wording too and keeps every earlier entry.
    _material_notes_change(repo, material, original)
    assert MATERIAL_AUDIT_KEY not in _load(repo, material)[1] or (
        "notes" not in _load(repo, material)[1][MATERIAL_AUDIT_KEY]
    )
    assert verify(repo) == [] and verify_catalog(repo) > 0
    assert len(_entries(repo)) == count + 3
    assert ledger_failures(read_ledger(repo)) == []


def test_record_and_check_text_rewording_with_an_override_is_bound(repo):
    material, identifier = _first(
        lambda m, d, s, b: next(
            (
                (m, i)
                for i, e in s["records"].items()
                if "notes" in (e.get("superseded_record_text") or {})
            ),
            None,
        )
    )
    record = next(
        r
        for r in _load(repo, material)[0]["eos_records"]
        if r["identifier"] == identifier
    )
    notes = "Reworded; 98765.4321 is not in the record."
    batches = {
        material: {
            identifier: {
                "before": {"notes": record.get("notes")},
                "after": {"notes": notes},
            }
        }
    }
    refused = record_tool.plan_changes(batches, {}, root=repo)
    assert {r.reason for r in refused.refusals} == {"numbers"}
    plan = record_tool.plan_changes(
        batches, {}, allow=[f"{identifier}:numbers"], root=repo
    )
    record_tool.apply_plan(plan, "2026-12-01", repo)
    assert _entries(repo)[-1]["fields"][0]["sha256"] == text_sha256(notes)
    assert verify(repo) == []
    plan = plan_check_text(
        {material: {identifier: {"source_note": "Checked against Table 1."}}},
        root=repo,
    )
    assert plan.refusals == []
    apply_check_text(plan, repo, "2026-12-02")
    entry = _entries(repo)[-1]
    assert (entry["tool"], entry["date"]) == (CHECK_TOOL, "2026-12-02")
    assert [(f["target"], f["field"]) for f in entry["fields"]] == [
        ("check", "record_note")
    ]
    assert verify(repo) == [] and verify_check_text(repo)[1] == []


def test_a_tool_refuses_to_build_on_a_hand_edit(repo):
    material, named = _material_notes(repo, 0)
    _rebind_receipt(repo, material)
    record, audit = _paths(material)
    files = {n: (repo / n).read_bytes() for n in (record, audit, RECEIPT_PATH, LEDGER)}
    document = _load(repo, material)[0]
    identifier = document["eos_records"][0]["identifier"]
    batches = {
        material: {
            identifier: {
                "before": {"notes": document["eos_records"][0].get("notes")},
                "after": {"notes": "Reworded."},
            }
        }
    }
    # The dry run (planning) already refuses the material, naming the field.
    plan = record_tool.plan_changes(batches, {}, root=repo)
    assert [(r.record, r.reason) for r in plan.refusals] == [
        (identifier, "text_binding")
    ]
    assert named in plan.refusals[0].detail and not plan.changes
    # A plan built without planning is refused on apply, nothing written.
    plan.changes = {material: {identifier: {"notes": "Reworded."}}}
    with pytest.raises(ValueError, match="material notes"):
        record_tool.apply_plan(plan, "2026-12-01", repo)
    assert {n: (repo / n).read_bytes() for n in files} == files


def test_the_command_line_refuses_cleanly(monkeypatch, capsys):
    def refuse(plan, date, root=None):
        raise ValueError("al: material notes is not the value bound in the ledger")

    monkeypatch.setattr(record_tool, "apply_plan", refuse)
    assert record_tool.main([]) == 1
    output = capsys.readouterr().out
    assert "FAILED al: material notes" in output and "nothing was written" in output


def test_a_hand_revert_to_the_stored_original_fails(repo):
    """The ledger's latest entry still names the reworded text."""
    material = _first(
        lambda m, d, s, b: (
            m
            if set(s.get(MATERIAL_AUDIT_KEY, {})) == {"notes", "superseded_on"}
            else None
        )
    )
    document, sidecar = _load(repo, material)
    document["notes"] = sidecar.pop(MATERIAL_AUDIT_KEY)["notes"]
    _save(repo, material, document, sidecar)
    receipt = _receipt(repo)
    receipt["materials"][material].pop(MATERIAL_AUDIT_KEY, None)
    (repo / RECEIPT_PATH).write_bytes(receipt_text(receipt).encode("utf-8"))
    _rebind_receipt(repo, material)
    failures = verify(repo)
    assert len(failures) == 1
    assert failures[0].startswith(f"{material}: material notes has no stored original")


def test_an_empty_value_is_not_an_absent_one(repo):
    """A bound absent validity note does not admit an empty list."""
    material, identifier = _first(
        lambda m, d, s, b: next(
            (
                (m, r["identifier"])
                for r in d["eos_records"]
                if "validity_notes"
                in (
                    s["records"].get(r["identifier"], {}).get("superseded_record_text")
                    or {}
                )
                and isinstance(r.get("validity"), dict)
                and "notes" not in r["validity"]
            ),
            None,
        )
    )
    document, sidecar = _load(repo, material)
    record = next(r for r in document["eos_records"] if r["identifier"] == identifier)
    record["validity"]["notes"] = []
    _save(repo, material, document, sidecar)
    _rebind_receipt(repo, material)
    failures = verify(repo)
    assert len(failures) == 1
    assert failures[0].startswith(f"{material}/{identifier}: validity_notes ")


def test_an_entry_names_a_known_tool_and_a_date(repo):
    ledger = read_ledger(repo)
    material = ledger["revisions"][0]["material"]
    for key, value, message in (
        ("tool", "by hand", "is not one of"),
        ("date", "30.11.2026", "is not YYYY-MM-DD"),
        ("date", "2026-13-40", "is not a date"),
    ):
        edited = copy.deepcopy(ledger)
        entry = edited["revisions"][0]
        entry[key] = value
        entry["content_sha256"] = ledger_module.content_sha256(entry)
        # Rechain the material's next entry, as a careful editor would.
        for later in edited["revisions"][1:]:
            if later["material"] == material:
                later["previous_sha256"] = ledger_module.fingerprint(entry)
                later["content_sha256"] = ledger_module.content_sha256(later)
                break
        failures = ledger_failures(edited)
        assert len(failures) == 1 and message in failures[0], failures
    with pytest.raises(ValueError, match="not a tool"):
        ledger_module.new_entry(ledger, material, "2026-12-01", "by hand", {}, {})


def test_the_base_comparison_says_what_it_compared(repo):
    base = (repo / LEDGER).read_bytes()
    assert ledger_module.base_comparison(repo, lambda relative: base) == (
        [],
        f"its {len(read_ledger(repo)['revisions'])} entries compared",
    )
    assert ledger_module.base_comparison(repo, lambda relative: None) == (
        [],
        "the base revision has no ledger; nothing compared",
    )

    def unreadable(relative):
        raise ValueError("--base x: cannot read")

    failures, note = ledger_module.base_comparison(repo, unreadable)
    assert failures == ["--base x: cannot read"] and "could not be read" in note
    with pytest.raises(ValueError, match="unknown revision"):
        ledger_module.git_reader("no-such-revision-of-this-repository", ROOT)
