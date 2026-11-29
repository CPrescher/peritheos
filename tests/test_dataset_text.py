"""Dataset text revisions keep the replaced original in the audit sidecar.

Covers the ``datasets`` part of the material-level ``superseded_material_text``
block and the ``"(datasets)"`` input of ``scripts/apply_record_text.py``:
validation, the audit-split receipt binding and byte-exact pre-split
recovery, loading the result, a second rewrite, a revert, per-part dates, the
guards, ``--verify`` and the refusal of declarations bound by hash elsewhere
(observation views, optional-dataset policy, redistribution review).
Materials and datasets are found at run time; every change is made on a
temporary copy, which holds no binding files unless a test copies them.
"""

import copy
import json
from pathlib import Path

import jsonschema
import pytest

from peritheos import Material, convert_eosmat
from peritheos._eosmat_audit import MATERIAL_AUDIT_KEY, merge_audit, split_document
from peritheos._eosmat_format import format_audit, format_eosmat
from peritheos.eosmat import load_eosmat
from peritheos.errors import DatasetError, EosmatError
from peritheos.observations import observation_registry, plan_dataset_observations
from peritheos_build import digest
from scripts import apply_record_text as tool
from scripts.split_eosmat_audits import (
    RECEIPT,
    pre_split_bytes,
    pre_split_view,
    verify_catalog,
)
from tests.test_catalog_revisions import HAS_TEXT_BASE, _read_at_revision
from tests.test_material_text import (
    _catalog_copy,
    _document,
    _files,
    _sidecar,
    standalone,
)

ROOT = Path(__file__).resolve().parents[1]
MATERIALS = ROOT / "peritheos/data/materials"
POLICY = ROOT / "packages/peritheos-datasets/datasets.json"
KEY = tool.DATASETS_KEY
DESCRIPTION = "Rewritten dataset description without numbers."
NOTES = "Rewritten dataset notes without numbers."


def _copyable(bindings, material):
    """Bound and without catalog revisions (the copy has no revision ledger)."""
    binding = bindings.get(material)
    return binding is not None and not any(
        key.startswith("catalog_revision") for key in binding
    )


def find_dataset(accept, materials=None):
    """The first copyable material with EOS records and a dataset ``accept``
    takes (``accept`` gets the material document and the dataset)."""
    bindings = json.loads(RECEIPT.read_bytes())["materials"]
    for path in sorted(MATERIALS.glob("*.eosmat")):
        if materials is not None and path.stem not in materials:
            continue
        document = json.loads(path.read_bytes())
        if not _copyable(bindings, path.stem) or not document.get("eos_records"):
            continue
        for dataset in document.get("datasets", []):
            if accept(document, dataset):
                return path.stem, dataset["identifier"]
    pytest.skip("no bundled dataset of this kind")


def has_both(document, dataset):
    """Description and notes present and within the dataset length limits."""
    return (
        isinstance(dataset.get("description"), str)
        and isinstance(dataset.get("notes"), str)
        and len(dataset["description"]) < 300
        and len(dataset["notes"]) < 600
    )


def _dataset(root, material, identifier):
    return next(
        d
        for d in _document(root, material)["datasets"]
        if d["identifier"] == identifier
    )


def _change(root, material, identifier, **after):
    dataset = _dataset(root, material, identifier)
    return {
        material: {
            KEY: {
                identifier: {
                    "before": {name: dataset.get(name) for name in after},
                    "after": after,
                }
            }
        }
    }


def _refusals(root, batches, allow=()):
    plan = tool.plan_changes(batches, {}, allow=allow, root=root)
    return {(r.record, r.reason) for r in plan.refusals}, plan


def _rewrite(root, material, identifier, date, **after):
    refusals, plan = _refusals(root, _change(root, material, identifier, **after))
    assert refusals == set()
    expected = {k: v for k, v in after.items()}
    assert plan.changes == {material: {KEY: {identifier: expected}}}
    tool.apply_plan(plan, date, root)


BLOCK = {
    "datasets": {
        "example_data": {
            "description": None,
            "notes": "Original.",
            "superseded_on": "2026-11-29",
        }
    }
}


def test_dataset_block_is_merged_converted_and_matches_the_schema():
    records, sidecar = split_document(
        standalone(superseded_material_text=copy.deepcopy(BLOCK)), add_check=False
    )
    assert sidecar[MATERIAL_AUDIT_KEY] == BLOCK
    merged = merge_audit(records, sidecar)
    assert merged[MATERIAL_AUDIT_KEY] == BLOCK
    for version in (3, 4):
        assert convert_eosmat(merged, version=version)[MATERIAL_AUDIT_KEY] == BLOCK
    schema = json.loads(
        (ROOT / "peritheos/data/eosmat-v5.schema.json").read_text(encoding="utf-8")
    )
    validator = jsonschema.Draft202012Validator(schema)
    validator.validate(merged)
    both = {"notes": None, "superseded_on": "2026-11-28", **BLOCK}
    validator.validate({**merged, MATERIAL_AUDIT_KEY: both})
    for wrong in (
        {**BLOCK, "superseded_on": "2026-11-28"},
        {"datasets": {"example_data": {"notes": "Original."}}},
    ):
        assert not validator.is_valid({**merged, MATERIAL_AUDIT_KEY: wrong})


@pytest.mark.parametrize(
    ("block", "message"),
    [
        ({"datasets": []}, "datasets must be a non-empty object"),
        ({"datasets": {}}, "datasets must be a non-empty object"),
        ({"datasets": {"d": {}}}, "must be a non-empty object"),
        (
            {"datasets": {"d": {"label": "x", "superseded_on": "2026-11-29"}}},
            "unknown fields",
        ),
        (
            {"datasets": {"d": {"notes": 3, "superseded_on": "2026-11-29"}}},
            "notes must be a string or null",
        ),
        ({"datasets": {"d": {"notes": "x"}}}, "superseded_on must be an ISO date"),
        (
            {"datasets": {"d": {"superseded_on": "2026-11-29"}}},
            "names no superseded field",
        ),
        ({**BLOCK, "superseded_on": "2026-11-29"}, "dates the notes; none are kept"),
    ],
)
def test_an_invalid_dataset_block_is_rejected_inline_and_in_a_sidecar(block, message):
    with pytest.raises(EosmatError, match=message):
        convert_eosmat(standalone(superseded_material_text=block), version=3)
    records, sidecar = split_document(standalone(), add_check=False)
    sidecar[MATERIAL_AUDIT_KEY] = block
    with pytest.raises(EosmatError, match=message):
        merge_audit(records, sidecar)


def test_rewrite_keeps_originals_recovers_pre_split_and_reverts_exactly(tmp_path):
    material, identifier = find_dataset(has_both)
    root = _catalog_copy(tmp_path, [material])
    before = _files(root, [material])
    original_document = _document(root, material)
    original = _dataset(root, material, identifier)
    pre_split = pre_split_bytes(material, root=root)

    _rewrite(
        root, material, identifier, "2026-11-29", description=DESCRIPTION, notes=NOTES
    )
    document = _document(root, material)
    # Only the two dataset fields changed, each in place.
    expected = copy.deepcopy(original_document)
    for dataset in expected["datasets"]:
        if dataset["identifier"] == identifier:
            dataset.update(description=DESCRIPTION, notes=NOTES)
    assert document == expected
    assert list(_dataset(root, material, identifier)) == list(original)
    sidecar = _sidecar(root, material)
    assert sidecar[MATERIAL_AUDIT_KEY] == {
        "datasets": {
            identifier: {
                "description": original["description"],
                "notes": original["notes"],
                "superseded_on": "2026-11-29",
            }
        }
    }
    previous = json.loads(before[Path(f"peritheos/data/audits/{material}.audit.json")])
    assert sidecar["records"] == previous["records"]
    for path in (
        f"peritheos/data/materials/{material}.eosmat",
        f"peritheos/data/audits/{material}.audit.json",
    ):
        text = (root / path).read_text()
        formatter = format_audit if "audits" in path else format_eosmat
        assert formatter(json.loads(text)) == text
    receipt = json.loads((root / RECEIPT.relative_to(ROOT)).read_bytes())
    assert receipt["materials"][material][MATERIAL_AUDIT_KEY] is True
    assert "dataset" in receipt["material_text_revision"]
    assert pre_split_bytes(material, root=root) == pre_split
    assert verify_catalog(root) == 1
    merged = merge_audit(document, sidecar)
    view = pre_split_view(merged, root)
    assert MATERIAL_AUDIT_KEY not in view
    assert (
        next(d for d in view["datasets"] if d["identifier"] == identifier) == original
    )

    # The Python reader loads the revised files with their sidecar.
    loaded = load_eosmat(root / f"peritheos/data/materials/{material}.eosmat")
    assert loaded[MATERIAL_AUDIT_KEY] == sidecar[MATERIAL_AUDIT_KEY]
    exported = Material.from_eosmat(loaded, require_primary_validation=False)
    assert (
        exported.to_eosmat(format_version=5)[MATERIAL_AUDIT_KEY]
        == sidecar[MATERIAL_AUDIT_KEY]
    )
    if HAS_TEXT_BASE:
        checked, failures = tool.verify(root=root, read=_read_at_revision)
        assert failures == [] and checked >= 1

    # A second rewrite keeps the first originals and their date.
    _rewrite(root, material, identifier, "2026-11-30", notes="Second rewrite.")
    assert _sidecar(root, material)[MATERIAL_AUDIT_KEY] == sidecar[MATERIAL_AUDIT_KEY]
    # Material notes share the block with their own date; the dataset keeps its.
    notes = original_document.get("notes")
    plan = tool.Plan()
    plan.changes[material] = {tool.MATERIAL_KEY: {"notes": "Material rewrite."}}
    tool.apply_plan(plan, "2026-12-01", root)
    block = _sidecar(root, material)[MATERIAL_AUDIT_KEY]
    assert block["notes"] == notes and block["superseded_on"] == "2026-12-01"
    assert block["datasets"][identifier]["superseded_on"] == "2026-11-29"
    assert pre_split_bytes(material, root=root) == pre_split
    # A later dataset rewrite leaves the notes' date alone.
    _rewrite(root, material, identifier, "2026-12-02", notes="Third rewrite.")
    block = _sidecar(root, material)[MATERIAL_AUDIT_KEY]
    assert block["superseded_on"] == "2026-12-01"
    assert block["datasets"][identifier]["superseded_on"] == "2026-11-29"
    plan.changes[material] = {tool.MATERIAL_KEY: {"notes": notes}}
    tool.apply_plan(plan, "2026-12-03", root)
    block = _sidecar(root, material)[MATERIAL_AUDIT_KEY]
    assert "notes" not in block and "superseded_on" not in block
    # Returning to the originals removes the block and the binding flag.
    _rewrite(
        root,
        material,
        identifier,
        "2026-12-04",
        description=original["description"],
        notes=original["notes"],
    )
    assert _files(root, [material]) == before


def test_verify_reports_an_unrecorded_dataset_edit(tmp_path):
    if not HAS_TEXT_BASE:
        pytest.skip("the text base revision is not in this checkout")
    material, identifier = find_dataset(has_both)
    root = _catalog_copy(tmp_path, [material])
    document = _document(root, material)
    for dataset in document["datasets"]:
        if dataset["identifier"] == identifier:
            dataset["notes"] = "Edited by hand."
    (root / f"peritheos/data/materials/{material}.eosmat").write_text(
        format_eosmat(document)
    )
    _, failures = tool.verify(root=root, read=_read_at_revision)
    assert failures == [
        f"{material}/{identifier}: unrecorded change of dataset notes differs from "
        f"{tool.DEFAULT_REVISION}"
    ]


def test_added_notes_sit_after_the_description_and_an_original_is_never_removed(
    tmp_path,
):
    def described_without_notes(document, dataset):
        keys = list(dataset)
        return (
            "notes" not in dataset
            and "description" in dataset
            and keys.index("description") < len(keys) - 1
        )

    material, identifier = find_dataset(described_without_notes)
    root = _catalog_copy(tmp_path, [material])
    before = _files(root, [material])
    pre_split = pre_split_bytes(material, root=root)
    _rewrite(root, material, identifier, "2026-11-29", notes=NOTES)
    keys = list(_dataset(root, material, identifier))
    assert keys[keys.index("description") + 1] == "notes"
    block = _sidecar(root, material)[MATERIAL_AUDIT_KEY]
    assert block["datasets"] == {
        identifier: {"notes": None, "superseded_on": "2026-11-29"}
    }
    assert pre_split_bytes(material, root=root) == pre_split
    _rewrite(root, material, identifier, "2026-11-30", notes=None)
    assert _files(root, [material]) == before
    refusals, plan = _refusals(
        root, _change(root, material, identifier, description=None)
    )
    assert refusals == {(identifier, "dataset_removal")} and not plan.changes


@pytest.mark.parametrize(
    ("field", "text", "guard"),
    [
        ("notes", "A new value of 123.456789 GPa.", "numbers"),
        ("description", "x" * 301, "dataset_length"),
        ("notes", "x" * 601, "dataset_length"),
        ("notes", "See docs/eos-labels.md.", "forbidden_text"),
        ("description", "LitCurate import.", "forbidden_text"),
    ],
)
def test_each_dataset_guard_refuses_and_allow_overrides_it(
    tmp_path, field, text, guard
):
    material, identifier = find_dataset(has_both)
    root = _catalog_copy(tmp_path, [material])
    batches = _change(root, material, identifier, **{field: text})
    refusals, plan = _refusals(root, batches)
    assert (identifier, guard) in refusals and not plan.changes
    refusals, plan = _refusals(
        root, batches, allow=[f"{material}/{identifier}:{guard}"]
    )
    assert (identifier, guard) not in refusals
    assert any(guard in line for line in plan.allowed)


def test_an_over_long_text_may_be_reworded_without_growing(tmp_path):
    limit = tool.DATASET_TEXT_MAX_CHARACTERS["notes"]
    material, identifier = find_dataset(
        lambda document, d: isinstance(d.get("notes"), str) and len(d["notes"]) > limit
    )
    root = _catalog_copy(tmp_path, [material])
    length = len(_dataset(root, material, identifier)["notes"])
    refusals, plan = _refusals(
        root, _change(root, material, identifier, notes="x" * length)
    )
    assert refusals == set() and plan.changes
    refusals, _ = _refusals(
        root, _change(root, material, identifier, notes="x" * (length + 1))
    )
    assert refusals == {(identifier, "dataset_length")}


def _first_volume(document):
    value = document["eos_records"][0]["parameters"]["V0"]
    return value["value"] if isinstance(value, dict) else value


def test_dataset_numbers_come_from_the_dataset_not_the_rest_of_the_file(tmp_path):
    # A number of the material's first record that the dataset never states.
    def foreign_volume(document, dataset):
        return has_both(document, dataset) and not tool.known_number(
            repr(float(_first_volume(document))), tool.dataset_numbers(dataset)
        )

    material, identifier = find_dataset(foreign_volume)
    root = _catalog_copy(tmp_path, [material])
    volume = _first_volume(_document(root, material))
    dataset = _dataset(root, material, identifier)
    refusals, _ = _refusals(
        root, _change(root, material, identifier, notes=f"Fitted V0 = {volume} Å³.")
    )
    assert refusals == {(identifier, "numbers")}
    # Numbers of the dataset's own fields (its citation among them) pass.
    own = tool.text_numbers(
        json.dumps({k: v for k, v in dataset.items() if k != "rows"})
    )
    assert own
    refusals, plan = _refusals(
        root, _change(root, material, identifier, notes=f"See value {own[0]}.")
    )
    assert refusals == set() and plan.changes


def test_dataset_input_is_checked_against_the_file(tmp_path):
    material, identifier = find_dataset(has_both)
    root = _catalog_copy(tmp_path, [material])
    batches = _change(root, material, identifier, notes=NOTES)
    batches[material][KEY][identifier]["before"]["notes"] = "Different text."
    refusals, plan = _refusals(root, batches)
    assert refusals == {(identifier, "before_mismatch")} and not plan.changes
    batches = _change(root, material, identifier, notes=NOTES)
    del batches[material][KEY][identifier]["before"]["notes"]
    assert _refusals(root, batches)[0] == {(identifier, "before_missing")}
    batches = {material: {KEY: {"no_such_dataset": {"before": {}, "after": {}}}}}
    assert _refusals(root, batches)[0] == {("no_such_dataset", "unknown_dataset")}
    # Only description and notes may be rewritten.
    path = tmp_path / "label.json"
    path.write_text(
        json.dumps(
            {material: {KEY: {identifier: {"before": {"label": "x"}, "after": {}}}}}
        )
    )
    with pytest.raises(ValueError, match="description and notes only"):
        tool.read_batches([path], tool.Plan())
    # Two files naming one dataset differently are refused for that dataset.
    first, second = tmp_path / "first.json", tmp_path / "second.json"
    first.write_text(json.dumps(_change(root, material, identifier, notes=NOTES)))
    second.write_text(json.dumps(_change(root, material, identifier, notes="Other.")))
    plan = tool.Plan()
    assert KEY not in tool.read_batches([first, second], plan)[material]
    assert [(r.record, r.reason) for r in plan.refusals] == [(identifier, "conflict")]
    # A sidecar block the receipt does not bind is refused.
    sidecar = _sidecar(root, material)
    sidecar[MATERIAL_AUDIT_KEY] = copy.deepcopy(BLOCK)
    (root / f"peritheos/data/audits/{material}.audit.json").write_text(
        format_audit(sidecar)
    )
    refusals, _ = _refusals(root, _change(root, material, identifier, notes=NOTES))
    assert refusals == {(identifier, "predates_split")}


def test_a_material_without_records_is_refused():
    # A file loader finds the sidecar through the records' check.audit links.
    document = {
        "identifier": "example",
        "eos_records": [],
        "datasets": [{"identifier": "example_data", "notes": "Old."}],
    }
    entry = {"before": {"notes": "Old."}, "after": {"notes": NOTES}}
    plan = tool.Plan()
    changes = tool._plan_datasets(
        "example",
        document,
        {"records": {}},
        {"example_data": entry},
        None,
        set(),
        plan,
        {},
    )
    assert changes == {}
    assert [(r.record, r.reason) for r in plan.refusals] == [
        ("example_data", "no_records")
    ]


def _registry_dataset():
    """A copyable dataset with a reviewed observation view and its record."""
    entries = {
        (e["material_id"], e["dataset_id"]): e
        for e in observation_registry()["datasets"]
    }
    material, identifier = find_dataset(
        lambda document, d: (
            (document["identifier"], d["identifier"]) in entries
            and has_both(document, d)
        ),
        {m for m, _ in entries},
    )
    entry = entries[(material, identifier)]
    return material, identifier, entry["views"][0]["eos_records"][0]


def test_a_bound_declaration_is_refused_and_would_break_its_bindings(tmp_path, capsys):
    material, identifier, record = _registry_dataset()
    # In the repository the declaration is bound; the dry run refuses it.
    refusals, plan = _refusals(ROOT, _change(ROOT, material, identifier, notes=NOTES))
    assert refusals == {(identifier, "declaration_bound")} and not plan.changes
    detail = next(r.detail for r in plan.refusals)
    for path in (
        "peritheos/data/observation-views.json",
        "packages/peritheos-datasets/datasets.json",
        "docs/data/numerical-redistribution-review.json",
    ):
        assert path in detail
    batch = tmp_path / "batch.json"
    batch.write_text(json.dumps(_change(ROOT, material, identifier, notes=NOTES)))
    before = (MATERIALS / f"{material}.eosmat").read_bytes()
    assert tool.main([str(batch), "--check"]) == 1
    output = capsys.readouterr().out
    assert f"REFUSED {material}/{identifier}: declaration_bound" in output
    assert (MATERIALS / f"{material}.eosmat").read_bytes() == before

    # Without the binding files (a bare copy) the rewrite applies; the result
    # then fails the observation-view plan and the optional-package digest,
    # which is exactly what the refusal prevents.
    root = _catalog_copy(tmp_path / "copy", [material])
    _rewrite(root, material, identifier, "2026-11-29", notes=NOTES)
    document = convert_eosmat(
        load_eosmat(root / f"peritheos/data/materials/{material}.eosmat"), version=3
    )
    with pytest.raises(DatasetError, match="source binding changed"):
        plan_dataset_observations(document, record, identifier)
    # The package build hashes the declaration as the record file stores it.
    dataset = _dataset(root, material, identifier)
    policy = json.loads(POLICY.read_bytes())
    bound = next(
        e["declaration_sha256"]
        for e in policy["datasets"]
        if e["material"] == material and e["dataset"] == identifier
    )
    assert digest(dataset) != bound
    restored = {**dataset, "notes": _dataset(ROOT, material, identifier)["notes"]}
    assert digest(restored) == bound
    # The unchanged repository still resolves the same view.
    original = convert_eosmat(load_eosmat(MATERIALS / f"{material}.eosmat"), version=3)
    assert plan_dataset_observations(original, record, identifier)
