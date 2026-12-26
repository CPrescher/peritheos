"""Whole materials added after the audit split, and their historical removal."""

import copy
import json

import pytest

from scripts import catalog_additions as additions
from scripts.catalog_revisions import fingerprint, prior_revision_snapshot
from scripts.review_eos_structure_rights import POLICY, build_review
from scripts.scientific_source_snapshot import ROOT, scientific_snapshot

SNAPSHOT = scientific_snapshot()


def _walked():
    return copy.deepcopy(prior_revision_snapshot(SNAPSHOT) or SNAPSHOT)


def test_recorded_additions_match_the_catalog_and_are_all_removed():
    assert additions.verify() == []
    bound = {m for a in additions.read_additions() for m in a["materials"]}
    assert bound
    before = additions.prior_additions_snapshot(_walked())
    names = {d["identifier"] for d in before["documents"]}
    assert not names & bound
    assert names | bound == {d["identifier"] for d in SNAPSHOT["documents"]}
    assert additions.prior_additions_snapshot(before) is None


@pytest.mark.parametrize("change", ["value", "missing"])
def test_a_changed_or_missing_added_material_is_refused(change):
    snapshot = _walked()
    index = next(
        i for i, d in enumerate(snapshot["documents"]) if d["identifier"] == "pyrite"
    )
    if change == "value":
        record = snapshot["documents"][index]["eos_records"][0]
        record["parameters"]["K0"]["value"] += 0.1
        message = "Added material changed: pyrite"
    else:
        del snapshot["documents"][index]
        message = "Added materials are missing"
    with pytest.raises(ValueError, match=message):
        additions.prior_additions_snapshot(snapshot)


@pytest.mark.parametrize("change", ["reviewer", "swapped", "resealed", "emptied"])
def test_verify_refuses_an_edited_receipt(tmp_path, change):
    from scripts.apply_catalog_revision import copy_repository

    copy_repository(ROOT, tmp_path)
    path = tmp_path / additions.RECEIPT
    receipt = json.loads(path.read_bytes())
    entry = receipt["additions"][0]
    pyrite = next(iter(entry["materials"]["pyrite"]["records"].values()))
    greigite = next(iter(entry["materials"]["greigite"]["records"].values()))
    if change == "reviewer":
        entry["rights"]["reviewed_by"] = "Somebody else"
    elif change == "emptied":
        receipt["additions"] = []
    else:
        for key in ("reproduction", "refit_status"):
            pyrite[key], greigite[key] = greigite[key], pyrite[key]
    if change == "resealed":
        entry["content_sha256"] = additions.content_sha256(entry)
    path.write_bytes(additions._json_bytes(receipt))
    assert additions.verify(tmp_path)


def _request(**changes):
    return {
        "id": "t-add",
        "date": "2026-12-26",
        "reason": "Test.",
        "materials": ["pyrite"],
        "rights": {"reviewed_by": "Test", "date": "2026-12-26", "statement": "Test."},
        **changes,
    }


@pytest.fixture
def without_additions(tmp_path):
    """A catalog copy from before the additions, plus the added files."""
    from scripts.apply_catalog_revision import copy_repository

    copy_repository(ROOT, tmp_path)
    policy = json.loads((tmp_path / POLICY).read_bytes())
    recorded = additions.read_additions()
    for addition in recorded:
        for material in addition["materials"]:
            del policy["material_sha256"][f"peritheos/data/materials/{material}.eosmat"]
    snapshot = scientific_snapshot(tmp_path)
    bound = {m for a in recorded for m in a["materials"]}
    snapshot["documents"] = [
        d for d in snapshot["documents"] if d["identifier"] not in bound
    ]
    policy["catalog_scientific_sha256"] = fingerprint(snapshot)
    policy.pop("material_additions")
    (tmp_path / POLICY).write_bytes(additions._json_bytes(policy))
    (tmp_path / additions.RECEIPT).unlink()
    return tmp_path, bound


def test_add_pins_the_materials_and_rebuilds_the_review(without_additions):
    root, bound = without_additions
    additions.add(_request(materials=sorted(bound)), root)
    assert additions.verify(root) == []
    for name, content in build_review(root).items():
        assert (root / name).read_bytes() == content
    pins = json.loads((root / POLICY).read_bytes())["material_sha256"]
    assert pins == json.loads((ROOT / POLICY).read_bytes())["material_sha256"]


@pytest.mark.parametrize(
    "changes, message",
    [
        ({}, "the rest of the catalog is not the reviewed one"),
        ({"materials": ["gold"]}, "already reviewed"),
        ({"materials": ["no_such_material"]}, "not in the catalog"),
        ({"rights": {"reviewed_by": "", "date": "2026-12-26"}}, "rights has exactly"),
        ({"note": "x"}, "exactly the keys"),
    ],
)
def test_refused_requests_write_nothing(without_additions, changes, message):
    # Naming one of several new materials leaves the others unreviewed.
    root, _ = without_additions
    before = (root / POLICY).read_bytes()
    with pytest.raises(ValueError, match=message):
        additions.add(_request(**changes), root)
    assert (root / POLICY).read_bytes() == before
    assert not (root / additions.RECEIPT).exists()
