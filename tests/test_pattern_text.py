"""Calculated-pattern qualification text: the input manifest, its receipt and records.

``scripts/revise_pattern_inputs.py`` corrects a ``qualification`` of
``peritheos/data/calculated-pattern-inputs.json`` and re-issues every pin;
``scripts/apply_record_text.py`` then rewrites the record's copy,
``source.pattern_qualification``, keeping the original under ``source`` in the
``superseded_material_text`` block. Materials are found at run time and every
change is made on a temporary copy.
"""

import copy
import hashlib
import json
import shutil
from pathlib import Path

import jsonschema
import pytest

from peritheos import convert_eosmat
from peritheos._eosmat_audit import MATERIAL_AUDIT_KEY, merge_audit, split_document
from peritheos._eosmat_format import format_eosmat
from peritheos.errors import EosmatError
from scripts import apply_record_text as tool
from scripts import revise_pattern_inputs as inputs_tool
from scripts.catalog_revisions import material_revisions
from scripts.split_eosmat_audits import (
    RECEIPT,
    pre_split_bytes,
    pre_split_view,
    verify_catalog,
)
from tests.test_material_text import _catalog_copy, _document, _sidecar, standalone

ROOT = Path(__file__).resolve().parents[1]
KEY = tool.MATERIAL_KEY
FIELD = "pattern_qualification"
SOURCE_BLOCK = {
    "source": {FIELD: "Original qualification.", "superseded_on": "2026-11-29"}
}


def _json(root, relative):
    return json.loads((root / relative).read_bytes())


def calculated_materials(root=ROOT):
    """Materials whose record names its own calculated-pattern input model."""
    inputs = _json(root, inputs_tool.INPUTS)["materials"]
    return [
        material
        for material in sorted(inputs)
        if _json(root, f"peritheos/data/materials/{material}.eosmat")
        .get("source", {})
        .get("pattern_input_model")
        == material
    ]


def unrevised_material():
    """A calculated-pattern material without a source original or revision."""
    for material in calculated_materials():
        block = _json(ROOT, f"peritheos/data/audits/{material}.audit.json").get(
            MATERIAL_AUDIT_KEY, {}
        )
        if "source" not in block and not material_revisions(material):
            return material
    pytest.skip("every calculated-pattern material is already revised")


def material_without_qualification():
    for path in sorted((ROOT / "peritheos/data/materials").glob("*.eosmat")):
        document = json.loads(path.read_bytes())
        if document.get("eos_records") and FIELD not in document.get("source", {}):
            return path.stem
    pytest.skip("every material has a pattern qualification")


def test_source_block_is_split_merged_exported_and_validated():
    document = standalone(superseded_material_text=copy.deepcopy(SOURCE_BLOCK))
    records, sidecar = split_document(document, add_check=False)
    assert sidecar[MATERIAL_AUDIT_KEY] == SOURCE_BLOCK
    merged = merge_audit(records, sidecar)
    assert merged[MATERIAL_AUDIT_KEY] == SOURCE_BLOCK
    for version in (3, 4):
        assert convert_eosmat(merged, version=version)[MATERIAL_AUDIT_KEY] == (
            SOURCE_BLOCK
        )
    schema = json.loads(
        (ROOT / "peritheos/data/eosmat-v5.schema.json").read_text(encoding="utf-8")
    )
    jsonschema.Draft202012Validator(schema).validate(merged)


@pytest.mark.parametrize(
    ("block", "message"),
    [
        ({"source": {FIELD: "x"}}, "superseded_on must be an ISO date"),
        ({"source": {FIELD: None, "superseded_on": "2026-11-29"}}, "must be a string"),
        ({"source": {"pattern_kind": "x", "superseded_on": "2026-11-29"}}, "unknown"),
        ({"source": {"superseded_on": "2026-11-29"}}, "names no superseded field"),
        ({"source": "x"}, "must be an object"),
    ],
)
def test_invalid_source_block_is_rejected_inline_and_in_a_sidecar(block, message):
    with pytest.raises(EosmatError, match=message):
        convert_eosmat(standalone(superseded_material_text=block), version=3)
    records, sidecar = split_document(standalone(), add_check=False)
    sidecar[MATERIAL_AUDIT_KEY] = block
    with pytest.raises(EosmatError, match=message):
        merge_audit(records, sidecar)


def _pattern_copy(tmp_path, material):
    root = _catalog_copy(tmp_path, [material])
    target = root / tool.PATTERN_INPUTS
    target.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(ROOT / tool.PATTERN_INPUTS, target)
    return root


def _set_input(root, material, text):
    path = root / tool.PATTERN_INPUTS
    inputs = json.loads(path.read_bytes())
    inputs["materials"][material]["qualification"] = text
    path.write_bytes(
        (json.dumps(inputs, indent=2, ensure_ascii=False) + "\n").encode("utf-8")
    )


def _request(root, material, text):
    current = _document(root, material)["source"][FIELD]
    return {material: {KEY: {"before": {FIELD: current}, "after": {FIELD: text}}}}


def _files(root, material):
    paths = [
        RECEIPT.relative_to(ROOT),
        Path(f"peritheos/data/materials/{material}.eosmat"),
        Path(f"peritheos/data/audits/{material}.audit.json"),
    ]
    return {path: (root / path).read_bytes() for path in paths}


def test_rewrite_must_equal_the_input_and_recovers_the_pre_split_file(tmp_path):
    material = unrevised_material()
    root = _pattern_copy(tmp_path, material)
    before = _files(root, material)
    original = _document(root, material)
    pre_split = pre_split_bytes(material, root=root)
    assert pre_split == pre_split_bytes(material)
    first = original["source"][FIELD] + " Fictional clarification."
    # The record copies the input manifest: a text it does not hold is refused.
    plan = tool.plan_changes(_request(root, material, first), {}, root=root)
    assert {(r.record, r.reason) for r in plan.refusals} == {(KEY, "pattern_inputs")}
    assert not plan.changes
    _set_input(root, material, first)
    plan = tool.plan_changes(_request(root, material, first), {}, root=root)
    assert plan.refusals == [] and plan.changes == {material: {KEY: {FIELD: first}}}
    tool.apply_plan(plan, "2026-11-29", root)
    document = _document(root, material)
    assert document["source"][FIELD] == first
    # Only that one text changed; key order is kept.
    restored = copy.deepcopy(document)
    restored["source"][FIELD] = original["source"][FIELD]
    assert format_eosmat(restored) == before[
        Path(f"peritheos/data/materials/{material}.eosmat")
    ].decode("utf-8")
    block = _sidecar(root, material)[MATERIAL_AUDIT_KEY]
    assert block["source"] == {
        FIELD: original["source"][FIELD],
        "superseded_on": "2026-11-29",
    }
    receipt = json.loads((root / RECEIPT.relative_to(ROOT)).read_bytes())
    assert receipt["materials"][material][MATERIAL_AUDIT_KEY] is True
    assert "source.pattern_qualification" in receipt["material_text_revision"]
    assert pre_split_bytes(material, root=root) == pre_split
    assert verify_catalog(root) == 1
    view = pre_split_view(merge_audit(document, _sidecar(root, material)), root)
    assert view["source"][FIELD] == original["source"][FIELD]
    # A second rewrite keeps the first original and its date.
    second = original["source"][FIELD] + " Second fictional clarification."
    _set_input(root, material, second)
    plan = tool.plan_changes(_request(root, material, second), {}, root=root)
    tool.apply_plan(plan, "2026-11-30", root)
    assert _sidecar(root, material)[MATERIAL_AUDIT_KEY]["source"] == block["source"]
    assert pre_split_bytes(material, root=root) == pre_split
    # Back to the original: every file returns byte for byte.
    _set_input(root, material, original["source"][FIELD])
    plan = tool.plan_changes(
        _request(root, material, original["source"][FIELD]), {}, root=root
    )
    tool.apply_plan(plan, "2026-12-01", root)
    assert _files(root, material) == before


def test_a_qualification_is_rewritten_never_added_or_removed(tmp_path):
    material = unrevised_material()
    root = _pattern_copy(tmp_path, material)
    plan = tool.plan_changes(_request(root, material, None), {}, root=root)
    assert {(r.record, r.reason) for r in plan.refusals} == {(KEY, "source_field")}
    other = material_without_qualification()
    root = _catalog_copy(tmp_path / "other", [other])
    request = {other: {KEY: {"before": {FIELD: None}, "after": {FIELD: "New."}}}}
    plan = tool.plan_changes(request, {}, root=root)
    assert {(r.record, r.reason) for r in plan.refusals} == {(KEY, "source_field")}


def test_bundled_records_equal_their_inputs_and_the_receipt_chain_holds():
    assert inputs_tool.record_mismatches() == []
    assert inputs_tool.verify() == []
    data, failures = inputs_tool.walk_back()
    assert failures == []
    receipt = _json(ROOT, inputs_tool.RECEIPT)
    revisions = receipt.get(inputs_tool.REVISIONS_KEY, [])
    first = revisions[0]["previous_inputs_sha256"] if revisions else None
    assert hashlib.sha256(data).hexdigest() == (first or receipt["inputs_sha256"])


# The input manifest tool, on a minimal copy -----------------------------------


def _cif_material():
    """A calculated-pattern material whose input CIF the CIF review lists."""
    inputs = _json(ROOT, inputs_tool.INPUTS)["materials"]
    files = {r["file"] for r in _json(ROOT, inputs_tool.CIF_REVIEW)["files"]}
    for material in calculated_materials():
        resource = inputs[material].get("resource", "")
        if resource.removeprefix("datasets/") in files:
            return material, resource.removeprefix("datasets/")
    pytest.skip("no calculated-pattern input CIF is in the CIF review")


@pytest.fixture
def manifest_copy(tmp_path, monkeypatch):
    """The manifest, receipt, policy, CIF review and one material's files."""
    import scripts.review_eos_structure_rights as review

    # The rights review covers the whole catalog; here it has no outputs.
    monkeypatch.setattr(review, "build_review", lambda root=ROOT: {})
    material, cif = _cif_material()
    relatives = [
        inputs_tool.INPUTS,
        inputs_tool.RECEIPT,
        inputs_tool.POLICY,
        inputs_tool.CIF_REVIEW,
        f"peritheos/data/materials/{material}.eosmat",
    ]
    document = _json(ROOT, relatives[-1])
    relatives += [
        f"peritheos/data/{d['resource']['path']}"
        for d in document.get("datasets", [])
        if d.get("resource")
    ]
    # Every record that copies a manifest text, for the agreement check.
    relatives += [
        f"peritheos/data/materials/{m}.eosmat"
        for m in _json(ROOT, inputs_tool.INPUTS)["materials"]
        if m != material
    ]
    for relative in relatives:
        (tmp_path / relative).parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(ROOT / relative, tmp_path / relative)
    return tmp_path, material, cif


def _manifest_request(root, material, cif, suffix):
    model = _json(root, inputs_tool.INPUTS)["materials"][material]
    row = next(
        r for r in _json(root, inputs_tool.CIF_REVIEW)["files"] if r["file"] == cif
    )
    return {
        "date": "2026-11-29",
        "decided_by": "Test curator",
        "reason": "Fictional correction for a test.",
        "inputs": {
            material: {
                "before": model["qualification"],
                "after": model["qualification"] + suffix,
            }
        },
        "cif_review": {
            cif: {
                "before": row["qualification"],
                "after": row["qualification"] + suffix,
            }
        },
    }


def test_manifest_revision_reissues_every_pin_and_walks_back(manifest_copy):
    root, material, cif = manifest_copy
    original = (root / inputs_tool.INPUTS).read_bytes()
    receipt_before = _json(root, inputs_tool.RECEIPT)
    files, refusals, _ = inputs_tool.plan(
        _manifest_request(root, material, cif, " Fictional sentence."), root=root
    )
    assert refusals == []
    assert inputs_tool.apply(files, root) == sorted(files)
    data = (root / inputs_tool.INPUTS).read_bytes()
    receipt = _json(root, inputs_tool.RECEIPT)
    assert receipt["inputs_sha256"] == hashlib.sha256(data).hexdigest()
    revision = receipt[inputs_tool.REVISIONS_KEY][-1]
    assert revision["previous_inputs_sha256"] == receipt_before["inputs_sha256"]
    assert revision["changes"][0]["material"] == material
    # Only the qualification and the pins changed.
    old_manifest, new_manifest = json.loads(original), json.loads(data)
    new_manifest["materials"][material]["qualification"] = old_manifest["materials"][
        material
    ]["qualification"]
    assert new_manifest == old_manifest
    assert {
        k: v
        for k, v in receipt.items()
        if k not in ("inputs_sha256", "inputs_revisions")
    } == {
        k: v
        for k, v in receipt_before.items()
        if k not in ("inputs_sha256", "inputs_revisions")
    }
    policy = _json(root, inputs_tool.POLICY)
    assert (
        policy["calculated_pattern_replacement"]["sha256"]
        == hashlib.sha256((root / inputs_tool.RECEIPT).read_bytes()).hexdigest()
    )
    review = _json(root, inputs_tool.CIF_REVIEW)
    row = next(r for r in review["files"] if r["file"] == cif)
    assert row["qualification"].endswith(" Fictional sentence.")
    assert review[inputs_tool.CORRECTIONS_KEY][-1]["file"] == cif
    # Restoring the stored texts gives the earlier manifest byte for byte.
    recovered, failures = inputs_tool.walk_back(root)
    assert failures == []
    first = receipt[inputs_tool.REVISIONS_KEY][0]["previous_inputs_sha256"]
    assert hashlib.sha256(recovered).hexdigest() == first
    assert inputs_tool.verify(root, records=False) == []
    # The record still holds the old copy until the text tool rewrites it.
    assert [m for m, _ in inputs_tool.record_mismatches(root)] == [material]
    # A second revision chains onto the first.
    files, refusals, _ = inputs_tool.plan(
        _manifest_request(root, material, cif, " Another."), root=root
    )
    inputs_tool.apply(files, root)
    recovered, failures = inputs_tool.walk_back(root)
    assert failures == [] and hashlib.sha256(recovered).hexdigest() == first
    # A hand edit of the manifest is reported.
    manifest = json.loads((root / inputs_tool.INPUTS).read_bytes())
    manifest["materials"][material]["qualification"] += " Hand edit."
    (root / inputs_tool.INPUTS).write_bytes(
        (json.dumps(manifest, indent=2) + "\n").encode("utf-8")
    )
    assert any("inputs_sha256" in f for f in inputs_tool.verify(root, records=False))


def test_amend_regenerates_the_latest_revision_as_one_entry(manifest_copy, monkeypatch):
    root, material, cif = manifest_copy
    before = {
        relative: (root / relative).read_bytes()
        for relative in (
            inputs_tool.INPUTS,
            inputs_tool.RECEIPT,
            inputs_tool.CIF_REVIEW,
        )
    }
    count = len(_json(root, inputs_tool.RECEIPT).get(inputs_tool.REVISIONS_KEY, []))
    request = _manifest_request(root, material, cif, " Fictional sentence.")
    files, _, _ = inputs_tool.plan(request, root=root)
    inputs_tool.apply(files, root)

    # The published receipt (stubbed: the one before this revision) does not
    # hold the revision, so it may be amended.
    def unpublished(relative):
        return before[relative]

    # Undoing the latest revision gives the files as they were before it.
    assert inputs_tool.unapplied_latest(root, unpublished) == before
    # Published, or not provably unpublished: refused, with no override.
    published = (root / inputs_tool.RECEIPT).read_bytes()
    for reader, message in (
        (lambda relative: published, "is published"),
        (lambda relative: None, "cannot read"),
        (lambda relative: b"not json", "cannot read"),
    ):
        with pytest.raises(ValueError, match=message):
            inputs_tool.unapplied_latest(root, reader)
    # The default reader asks the repository for the published ref; a ref it
    # cannot resolve cannot prove the revision unpublished.
    monkeypatch.setattr(inputs_tool, "PUBLISHED_REF", "no-such-ref-for-a-test")
    with pytest.raises(ValueError, match="cannot read"):
        inputs_tool.unapplied_latest(root)
    request["reason"] = "Corrected fictional reason."
    files, refusals, _ = inputs_tool.plan(
        request, root=root, base=inputs_tool.unapplied_latest(root, unpublished)
    )
    assert refusals == []
    inputs_tool.apply(files, root)
    receipt = _json(root, inputs_tool.RECEIPT)
    revisions = receipt[inputs_tool.REVISIONS_KEY]
    assert len(revisions) == count + 1
    assert revisions[-1]["reason"] == "Corrected fictional reason."
    corrections = _json(root, inputs_tool.CIF_REVIEW)[inputs_tool.CORRECTIONS_KEY]
    assert [c["reason"] for c in corrections].count("Corrected fictional reason.") == 1
    assert "Fictional correction for a test." not in [c["reason"] for c in corrections]
    _, failures = inputs_tool.walk_back(root)
    assert failures == [] and inputs_tool.verify(root, records=False) == []


def test_manifest_guards_refuse_and_allow_overrides(manifest_copy):
    root, material, cif = manifest_copy
    request = _manifest_request(root, material, cif, " At 123.456 GPa.")
    _, refusals, _ = inputs_tool.plan(request, root=root)
    assert any(f"{material}: guard numbers" in r for r in refusals)
    _, refusals, allowed = inputs_tool.plan(
        request, allow={f"{material}:numbers", f"{cif}:numbers"}, root=root
    )
    assert refusals == [] and len(allowed) == 2
    request = _manifest_request(root, material, cif, " See docs/x.md.")
    _, refusals, _ = inputs_tool.plan(request, root=root)
    assert any("forbidden_text" in r for r in refusals)
    request = _manifest_request(root, material, cif, " New.")
    request["inputs"][material]["before"] = "Different."
    _, refusals, _ = inputs_tool.plan(request, root=root)
    assert f"{material}: before differs from the manifest" in refusals
    # Nothing was written by a refused or dry run.
    assert (root / inputs_tool.INPUTS).read_bytes() == (
        ROOT / inputs_tool.INPUTS
    ).read_bytes()
