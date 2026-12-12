"""The in-process caches of the catalog-revision checks never give a stale proof.

``material_revisions`` and the receipt bindings are cached by the exact bytes
of their file, pre-split recoveries by binding (which pins both files by hash)
and revision walks by starting hash, layout and the revisions' content
digests. Each test warms the caches, then changes one input in the same
process and requires the change to be seen; or mutates a returned object and
requires the next call to be unaffected.
"""

from __future__ import annotations

import hashlib
import json
import shutil
from collections import Counter
from pathlib import Path

import pytest

from scripts import apply_catalog_revision as tool
from scripts import catalog_revisions
from scripts import split_eosmat_audits as split
from scripts.catalog_revisions import (
    LEDGER,
    content_sha256,
    ledger_text,
    material_revisions,
    prior_revision_bytes,
    read_ledger,
    verify_ledger,
)
from scripts.text_revisions import LEDGER as TEXT_LEDGER

ROOT = Path(__file__).resolve().parents[1]
RECEIPT = split.RECEIPT.relative_to(split.ROOT).as_posix()
ONE_SIGMA = 0.6826894921370859


def _sha(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _copy_catalog(target: Path) -> Path:
    """The files recovery, the revision walk and the ledger check read: the
    bundled data, the audit-split receipt, the ledger, the rights policy and
    the text ledger."""
    shutil.copytree(ROOT / "peritheos/data", target / "peritheos/data")
    for relative in (RECEIPT, LEDGER, tool.POLICY, TEXT_LEDGER):
        (target / relative).parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(ROOT / relative, target / relative)
    return target


def _cold(call):
    """``call()`` with every cache emptied first."""
    catalog_revisions._BY_MATERIAL.clear()
    catalog_revisions._WALKED.clear()
    split._RECOVERED.clear()
    split._BINDINGS.clear()
    return call()


def _original(material: str, root: Path) -> bytes:
    """The material's original pre-split file, through every cached step."""
    return prior_revision_bytes(
        split.pre_split_bytes(material, root=root), material, root
    )


def _revised_twice() -> str:
    counts = Counter(r["material"] for r in read_ledger(ROOT)["revisions"])
    return next(m for m, n in sorted(counts.items()) if n >= 2)


def _unrevised() -> str:
    revised = {r["material"] for r in read_ledger(ROOT)["revisions"]}
    bindings = json.loads((ROOT / RECEIPT).read_bytes())["materials"]
    return next(m for m in sorted(bindings) if m not in revised)


@pytest.fixture
def catalog(tmp_path):
    root = _copy_catalog(tmp_path / "repo")
    # Warm every cache on the unchanged copy.
    assert split.verify_catalog(root) > 0
    return root


def _flip_last_hex(text: str) -> str:
    return text[:-1] + ("0" if text[-1] != "0" else "1")


# (a) One changed input between two calls in the same process ------------------


@pytest.mark.parametrize("which", ["record", "sidecar"])
def test_a_changed_material_file_is_seen_after_a_cached_recovery(catalog, which):
    material = _revised_twice()
    before = _original(material, catalog)
    relative = (
        f"peritheos/data/materials/{material}.eosmat"
        if which == "record"
        else f"peritheos/data/audits/{material}.audit.json"
    )
    path = catalog / relative
    data = path.read_bytes()
    # One byte: the newline ending the file becomes a space.
    path.write_bytes(data[:-1] + b" ")
    reason = "record file changed" if which == "record" else "sidecar changed"
    with pytest.raises(ValueError, match=reason):
        split.pre_split_bytes(material, root=catalog)
    with pytest.raises(ValueError, match=reason):
        split.verify_catalog(catalog)
    path.write_bytes(data)
    assert _original(material, catalog) == before


def test_a_changed_ledger_head_is_seen_after_a_cached_lookup(catalog):
    material = _revised_twice()
    ledger = read_ledger(catalog)
    head = [r for r in ledger["revisions"] if r["material"] == material][-1]
    head["reason"] = head["reason"][:-1] + ("?" if head["reason"][-1] != "?" else "!")
    (catalog / LEDGER).write_bytes(ledger_text(ledger).encode("utf-8"))
    with pytest.raises(ValueError, match="does not match the revision"):
        split.pre_split_bytes(material, root=catalog)
    assert material_revisions(material, catalog)[-1]["reason"] == head["reason"]
    assert any(material in f for f in verify_ledger(catalog))


def test_a_rewritten_earlier_revision_is_walked_again(catalog):
    """An earlier revision changed together with its own digest (the head
    and the binding untouched) must not reuse the earlier walk."""
    material = _revised_twice()
    before = _original(material, catalog)
    ledger = read_ledger(catalog)
    first = next(r for r in ledger["revisions"] if r["material"] == material)
    operation = next(o for o in first["reverse"] if o["op"] == "set")
    if operation["after_present"] and isinstance(operation["after"], (int, float)):
        operation["after"] = operation["after"] + 1
    else:
        operation["after_present"], operation["after"] = True, 0.5
    first["content_sha256"] = content_sha256(first)
    (catalog / LEDGER).write_bytes(ledger_text(ledger).encode("utf-8"))
    reference = split.pre_split_bytes(material, root=catalog)
    with pytest.raises(ValueError):
        prior_revision_bytes(reference, material, catalog)
    (catalog / LEDGER).write_bytes((ROOT / LEDGER).read_bytes())
    assert _original(material, catalog) == before


def test_a_changed_reference_is_refused_after_a_cached_walk(catalog):
    """The starting-hash check comes before the cache lookup."""
    material = _revised_twice()
    reference = split.pre_split_bytes(material, root=catalog)
    prior_revision_bytes(reference, material, catalog)
    with pytest.raises(ValueError, match="revision reference changed"):
        prior_revision_bytes(reference + b" ", material, catalog)


def test_an_earlier_revision_off_its_digest_is_refused_after_a_cached_walk(
    catalog,
):
    """Every revision's content digest is checked on a cache hit too."""
    material = _revised_twice()
    reference = split.pre_split_bytes(material, root=catalog)
    prior_revision_bytes(reference, material, catalog)
    ledger = read_ledger(catalog)
    first = next(r for r in ledger["revisions"] if r["material"] == material)
    first["reason"] = first["reason"][:-1] + (
        "?" if first["reason"][-1] != "?" else "!"
    )
    (catalog / LEDGER).write_bytes(ledger_text(ledger).encode("utf-8"))
    with pytest.raises(ValueError, match="differs from its content digest"):
        prior_revision_bytes(reference, material, catalog)


@pytest.mark.parametrize("revised", [True, False])
def test_a_changed_receipt_binding_is_seen_after_a_cached_recovery(catalog, revised):
    material = _revised_twice() if revised else _unrevised()
    receipt = json.loads((catalog / RECEIPT).read_bytes())
    binding = receipt["materials"][material]
    binding["before_sha256"] = _flip_last_hex(binding["before_sha256"])
    (catalog / RECEIPT).write_bytes(split.receipt_text(receipt).encode("utf-8"))
    with pytest.raises(ValueError):
        _original(material, catalog)
    with pytest.raises(ValueError):
        split.verify_catalog(catalog)


def test_a_changed_text_ledger_is_seen_after_cached_recoveries(catalog):
    # The text ledger is read on every check and is no cache key: a cached
    # recovery restores the stored originals, so the current wording it
    # binds is checked separately.
    ledger = json.loads((catalog / TEXT_LEDGER).read_bytes())
    removed = ledger["revisions"].pop()
    (catalog / TEXT_LEDGER).write_bytes(
        (json.dumps(ledger, indent=2, ensure_ascii=False) + "\n").encode("utf-8")
    )
    _original(removed["material"], catalog)
    with pytest.raises(ValueError, match=removed["material"]):
        split.verify_catalog(catalog)


# (b) No shared mutable state --------------------------------------------------


def test_objects_from_cached_calls_are_new_each_time(catalog):
    material = _revised_twice()
    expected = [
        r for r in read_ledger(catalog)["revisions"] if r["material"] == material
    ]
    revisions = material_revisions(material, catalog)
    assert revisions == expected
    revisions[-1]["forward"].clear()
    revisions.append({"id": "extra"})
    assert material_revisions(material, catalog) == expected
    receipt_path = catalog / RECEIPT
    stored = json.loads(receipt_path.read_bytes())["materials"][material]
    binding = split._receipt_binding(receipt_path, material)
    assert binding == stored
    binding["before_sha256"] = "0" * 64
    binding.clear()
    assert split._receipt_binding(receipt_path, material) == stored


def test_a_binding_changed_after_a_cached_recovery_is_checked(catalog):
    material = _unrevised()
    record = (catalog / f"peritheos/data/materials/{material}.eosmat").read_bytes()
    audit = (catalog / f"peritheos/data/audits/{material}.audit.json").read_bytes()
    binding = json.loads((catalog / RECEIPT).read_bytes())["materials"][material]
    original = split.recover_pre_split(material, record, audit, binding)
    binding["before_sha256"] = _flip_last_hex(binding["before_sha256"])
    with pytest.raises(ValueError, match="predecessor changed"):
        split.recover_pre_split(material, record, audit, binding)
    assert _sha(original) != binding["before_sha256"]


# (c) An apply and its undo in one process -------------------------------------


def _confidence_request(root: Path) -> dict:
    """Set the 1-sigma confidence on a record without one (mechanism only)."""
    for path in sorted((root / "peritheos/data/materials").glob("*.eosmat")):
        for record in json.loads(path.read_bytes())["eos_records"]:
            if "parameter_error_confidence" not in record:
                return {
                    "id": "t-cache",
                    "material": path.stem,
                    "kind": "set_fields",
                    "date": "2026-11-30",
                    "decided_by": "Test",
                    "reason": "Mechanism test on a temporary copy.",
                    "source": {"citation": "Test fixture", "location": "none"},
                    "rights": {
                        "reviewed_by": "Test",
                        "date": "2026-11-30",
                        "statement": "Test fixture; no third-party content.",
                    },
                    "changes": [
                        {
                            "record": record["identifier"],
                            "path": ["parameter_error_confidence"],
                            "expected_absent": True,
                            "value": ONE_SIGMA,
                        }
                    ],
                }
    raise AssertionError("every record has parameter_error_confidence")


def _proofs(root: Path, material: str) -> tuple:
    return (
        split.pre_split_bytes(material, root=root),
        _original(material, root),
        verify_ledger(root),
        split.verify_catalog(root),
    )


def test_cached_proofs_follow_an_apply_and_its_undo(tmp_path, monkeypatch):
    root = tmp_path / "repo"
    tool.copy_repository(ROOT, root)
    monkeypatch.setattr(catalog_revisions, "ROOT", root)
    request = _confidence_request(root)
    material = request["material"]
    start = _proofs(root, material)
    ledger_before = (root / LEDGER).read_bytes()
    tool.apply_plan(tool.plan_revision(request, root, derived=False), root)
    applied = _proofs(root, material)
    # Every warm answer equals a cold recomputation, at every state.
    assert applied == _cold(lambda: _proofs(root, material))
    assert applied[0] != start[0] and applied[1] == start[1]
    assert applied[2] == []
    ledger_applied = (root / LEDGER).read_bytes()
    tool.apply_plan(tool.plan_undo(request["id"], root, derived=False), root)
    undone = _proofs(root, material)
    assert undone == start == _cold(lambda: _proofs(root, material))
    assert (root / LEDGER).read_bytes() == ledger_before
    # The applied ledger over the undone files is refused, warm as cold.
    (root / LEDGER).write_bytes(ledger_applied)
    assert verify_ledger(root) != []
    with pytest.raises(ValueError):
        split.pre_split_bytes(material, root=root)
    assert _cold(lambda: verify_ledger(root)) != []
    (root / LEDGER).write_bytes(ledger_before)
    assert _proofs(root, material) == start


def test_cached_proofs_follow_a_single_range_bound_revision(tmp_path, monkeypatch):
    """A bound of a migration-created validity: the binding's single_range
    entry, the sidecar's range_evidence and the revision's reference-side
    operations all change, and every warm proof equals a cold one."""
    from scripts.migrate_single_range import migrate

    material = "thorianite"
    identifier = "thorianite_chidester_2018_bm3_linear_thermal"
    root = tmp_path / "repo"
    tool.copy_repository(ROOT, root)
    monkeypatch.setattr(catalog_revisions, "ROOT", root)
    binding = json.loads((root / RECEIPT).read_bytes())["materials"][material]
    if "single_range" not in binding:
        migrate(root, materials=[material], generators=False)
    record = next(
        r
        for r in json.loads(
            (root / f"peritheos/data/materials/{material}.eosmat").read_bytes()
        )["eos_records"]
        if r["identifier"] == identifier
    )
    low, high = record["validity"]["pressure_gpa"]
    request = {
        **{k: v for k, v in _confidence_request(root).items() if k != "changes"},
        "id": "t-cache-range",
        "material": material,
        "changes": [
            {
                "record": identifier,
                "path": ["validity", "pressure_gpa"],
                "expected": [low, high],
                "value": [low, high + 2],
            }
        ],
    }
    start = _proofs(root, material)
    tool.apply_plan(tool.plan_revision(request, root, derived=False), root)
    applied = _proofs(root, material)
    assert applied == _cold(lambda: _proofs(root, material))
    assert applied[0] != start[0] and applied[1] == start[1] and applied[2] == []
    tool.apply_plan(tool.plan_undo(request["id"], root, derived=False), root)
    assert _proofs(root, material) == start == _cold(lambda: _proofs(root, material))
