"""Catalog revisions: reversible, receipt-backed changes of bundled content.

Every test that changes data works on a temporary copy of the repository
parts the tool reads and writes, and picks its targets at run time (a record
lacking the field, a free identifier), so it passes in any ledger state. The
records written here are mechanism fixtures, not curated scientific claims.
"""

from __future__ import annotations

import copy
import csv
import hashlib
import io
import json
import os
import shutil
import time
from pathlib import Path

import pytest

from peritheos._eosmat_audit import RANGE_EVIDENCE_FIELDS, merge_audit
from scripts import apply_catalog_revision as tool
from scripts import catalog_revisions
from scripts.apply_check_text import apply_plan as apply_check_text
from scripts.apply_check_text import plan_changes as plan_check_text
from scripts.apply_check_text import verify as verify_check_text
from scripts.apply_record_text import DEFAULT_REVISION, _git_file
from scripts.apply_record_text import apply_plan as apply_record_text
from scripts.apply_record_text import plan_changes as plan_record_text
from scripts.apply_record_text import verify as verify_record_text
from scripts.catalog_revisions import (
    LEDGER,
    apply_operations,
    check_bindings,
    prior_revision_bytes,
    prior_revision_snapshot,
    read_ledger,
    verify_ledger,
)
from scripts.migrate_eosmat_v5 import prior_material_bytes
from scripts.review_eos_structure_rights import build_review
from scripts.scientific_source_snapshot import (
    assert_snapshot_lineage,
    scientific_snapshot,
)
from scripts.split_eosmat_audits import (
    LAYOUTS,
    RECEIPT,
    pre_split_bytes,
    split_added_materials,
    verify_catalog,
)
from scripts.text_revisions import LEDGER as TEXT_LEDGER
from scripts.text_revisions import verify as verify_text_revisions
from tests.conftest import TreeSnapshot

ROOT = Path(__file__).resolve().parents[1]
RECEIPT_PATH = RECEIPT.relative_to(ROOT).as_posix()
SIDERITE = "siderite_fe095mn005"
ONE_SIGMA = 0.6826894921370859
GARNET = json.loads(
    (
        ROOT / "docs/data/garnet-angel-2022/dataset-integration-2026-11-15.json"
    ).read_bytes()
)


def _sha(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _copy(target: Path) -> Path:
    tool.copy_repository(ROOT, target)
    return target


@pytest.fixture
def repo(tmp_path, monkeypatch):
    """A writable copy of everything a catalog revision reads or writes."""
    root = _copy(tmp_path / "repo")
    # assert_snapshot_lineage reads the revision ledger of this copy.
    monkeypatch.setattr(catalog_revisions, "ROOT", root)
    return root


@pytest.fixture(scope="session")
def pristine(tmp_path_factory):
    """A copy for tests that only plan (and are refused); never written."""
    return _copy(tmp_path_factory.mktemp("pristine") / "repo")


def _tree(root: Path) -> dict[str, bytes]:
    return TreeSnapshot({k: v.read_bytes() for k, v in tool._tree(root).items()})


def assert_tree_but_text_ledger(
    root: Path, original: dict[str, bytes], materials: list[str]
) -> None:
    """Every file as in ``original`` except the append-only text ledger.

    Rewording text and returning it to the original gives every other file
    back byte for byte; the ledger keeps its earlier entries unchanged and
    gains one entry per run, for ``materials``.
    """
    current = _tree(root)
    old = json.loads(original[TEXT_LEDGER])["revisions"]
    new = json.loads(current.pop(TEXT_LEDGER))["revisions"]
    assert current == TreeSnapshot(
        {k: v for k, v in original.items() if k != TEXT_LEDGER}
    )
    assert new[: len(old)] == old
    assert sorted(entry["material"] for entry in new[len(old) :]) == sorted(materials)
    assert verify_text_revisions(root) == []


def _records(root: Path, material: str) -> list[dict]:
    path = root / f"peritheos/data/materials/{material}.eosmat"
    return json.loads(path.read_bytes())["eos_records"]


def _identifiers(root: Path) -> set[str]:
    return {
        r["identifier"]
        for path in (root / "peritheos/data/materials").glob("*.eosmat")
        for r in json.loads(path.read_bytes())["eos_records"]
    }


def _common(identifier: str, material: str, kind: str) -> dict:
    return {
        "id": identifier,
        "material": material,
        "kind": kind,
        "date": "2026-11-20",
        "decided_by": "Test",
        "reason": "Mechanism test on a temporary copy.",
        "source": {"citation": "Test fixture", "location": "none"},
        "rights": {
            "reviewed_by": "Test",
            "date": "2026-11-20",
            "statement": "Test fixture; no third-party content is added.",
            **({"same_basis": True} if kind == "add_record" else {}),
        },
    }


def add_request(root: Path, revision: str = "t-add") -> dict:
    """A thermal BM3 record for siderite in the material's range form.

    The legacy form while siderite is not migrated, the single-range form
    once it is (a migrated material refuses the legacy form).
    """
    if _is_migrated(root, SIDERITE):
        return single_range_add_request(root, revision)
    return legacy_add_request(root, revision)


def _is_migrated(root: Path, material: str) -> bool:
    receipt = json.loads((root / RECEIPT_PATH).read_bytes())
    return "single_range" in receipt["materials"][material]


def legacy_add_request(root: Path, revision: str = "t-add") -> dict:
    """A thermal BM3 record for siderite, under a free identifier and label."""
    taken = _identifiers(root)
    number = next(n for n in range(1, 1000) if f"{SIDERITE}_test_{n}" not in taken)
    identifier = f"{SIDERITE}_test_{number}"
    sidecar = json.loads(
        (root / f"peritheos/data/audits/{SIDERITE}.audit.json").read_bytes()
    )
    first = _records(root, SIDERITE)[0]
    record = {
        "identifier": identifier,
        "label": f"Test fixture {number}, thermal BM3",
        "model": "BM3",
        "temperature_ref": 300.0,
        "parameters": {
            "V0": {"value": 293.4, "error": 0.1, "fixed": True},
            "K0": {"value": 120.0, "error": 2.0},
            "K0_prime": {"value": 3.57, "error": 0.09},
        },
        "thermal": {
            "model": "AlphaKT",
            "parameters": {
                "Tr": {"value": 300.0, "error": None, "fixed": True},
                "alpha0": {"value": 3.77e-05, "error": 0.09e-05},
                "alpha1": {"value": 0.06e-08, "error": 0.14e-08},
                "dK_dT": {"value": -0.015, "error": 0.001},
            },
            "thermal_expansion_law": "linear_temperature",
            "reference_volume_law": "integrated_expansivity",
        },
        "parameter_error_confidence": None,
        "experimental_pressure_range_gpa": [0.0, 33.01],
        "experimental_temperature_range_k": [300.0, 1673.0],
        "determination_method": "experimental",
        "record_kind": "published",
        "notes": "Mechanism test fixture.",
        "reference": copy.deepcopy(first["reference"]),
        "pressure_calibration": copy.deepcopy(
            sidecar["records"][first["identifier"]]["pressure_calibration"]
        ),
        "evidence": {
            "scientific_validation": {
                "status": "primary_source_validated",
                "audit_date": "2026-11-20",
                "primary_source_check": {"finding": "Test fixture: Table 1."},
                # The validator refits the bundled observations.
                "primary_data_check": {
                    "status": "bundled",
                    "dataset_identifiers": [
                        "siderite_fe095mn005_litasov_2013_table2_pvt"
                    ],
                    "finding": "Test fixture: Table 2 observations.",
                },
            },
            "parameter_provenance": {"parameters": "Test fixture: Table 1."},
        },
    }
    return {**_common(revision, SIDERITE, "add_record"), "record": record}


def set_request(revision, material, changes) -> dict:
    return {**_common(revision, material, "set_fields"), "changes": changes}


def change(record, path, expected, value) -> dict:
    result = {"record": record, "path": path, "value": value}
    if expected is catalog_revisions.ABSENT:
        result["expected_absent"] = True
    else:
        result["expected"] = expected
    return result


def lacking(root: Path, material: str, field: str) -> list[str]:
    """Records of a material without a top-level field."""
    return [r["identifier"] for r in _records(root, material) if field not in r]


def confidence_request(root: Path, revision: str = "t-confidence") -> dict:
    """Set the 1-sigma confidence on a record that lacks it.

    Prefers qandilite and larnite, whose refit-ledger rows are computed by the
    validator's generic path, then any material.
    """
    materials = sorted(
        p.stem for p in (root / "peritheos/data/materials").glob("*.eosmat")
    )
    for material in ["qandilite", "larnite", *materials]:
        records = lacking(root, material, "parameter_error_confidence")
        if records:
            return set_request(
                revision,
                material,
                [
                    change(
                        records[0],
                        ["parameter_error_confidence"],
                        catalog_revisions.ABSENT,
                        ONE_SIGMA,
                    )
                ],
            )
    raise AssertionError("every record has parameter_error_confidence")


def fixed_request(root: Path, revision: str = "t-fixed") -> dict:
    """Mark a larnite parameter fixed (mechanism only)."""
    for record in _records(root, "larnite"):
        for name, item in record["parameters"].items():
            if "fixed" not in item:
                return set_request(
                    revision,
                    "larnite",
                    [
                        change(
                            record["identifier"],
                            ["parameters", name, "fixed"],
                            catalog_revisions.ABSENT,
                            True,
                        )
                    ],
                )
    raise AssertionError("larnite has no parameter without a fixed flag")


def apply(root, request, derived=False):
    plan = tool.plan_revision(request, root, derived=derived)
    tool.apply_plan(plan, root)
    return plan


def undo(root, identifier, derived=False):
    plan = tool.plan_undo(identifier, root, derived=derived)
    tool.apply_plan(plan, root)
    return plan


_AT_REVISION: dict[str, bytes] = {}


def _read_at_revision(relative):
    # A file at a fixed commit never changes; one git call per file per run.
    # A failed read (None) is not kept, so a transient git failure is retried.
    if relative not in _AT_REVISION:
        data = _git_file(DEFAULT_REVISION, relative, ROOT)
        if data is None:
            return None
        _AT_REVISION[relative] = data
    return _AT_REVISION[relative]


# A shallow checkout (the routine CI job) does not hold the commit the record
# text is compared against; the comparison is then left to full checkouts.
HAS_TEXT_BASE = _read_at_revision("pyproject.toml") is not None


def record_text_failures(root):
    if not HAS_TEXT_BASE:
        return []
    return verify_record_text(root=root, read=_read_at_revision)[1]


def assert_history(root, materials):
    """Every historical check a content change must keep."""
    assert verify_ledger(root) == []
    assert check_bindings(root) == []
    assert verify_catalog(root) == len(
        json.loads((root / RECEIPT_PATH).read_bytes())["materials"]
    )
    receipt = json.loads((root / RECEIPT_PATH).read_bytes())
    for material in materials:
        reference = pre_split_bytes(material, root=root)
        binding = receipt["materials"][material]
        assert _sha(reference) == binding["catalog_revision_sha256"]
        original = prior_revision_bytes(reference, material, root)
        assert _sha(original) == binding["before_sha256"]
        assert prior_material_bytes(material, root=root) == prior_material_bytes(
            material, root=ROOT
        )
    for name, content in build_review(root).items():
        assert (root / name).read_bytes() == content
    snapshot = scientific_snapshot(root)
    assert_snapshot_lineage(snapshot, GARNET["scientific_sha256_before"])
    assert verify_check_text(root)[1] == []
    assert record_text_failures(root) == []


INVENTORY = "docs/data/hugoniot-material-inventory.csv"


def assert_inventory_counts(root: Path, plan: tool.Plan) -> None:
    """The revision rewrote the Hugoniot inventory, and it is current."""
    assert INVENTORY in plan.files
    rows = {
        row["material_identifier"]: row
        for row in csv.DictReader(
            io.StringIO((root / INVENTORY).read_bytes().decode("utf-8"))
        )
    }
    assert int(rows[SIDERITE]["eos_record_count"]) == len(_records(root, SIDERITE))
    tool._run(
        root, ["-m", "scripts.generate_hugoniot_material_inventory", "--check"], "check"
    )


# Ledger and zero revisions -------------------------------------------------


def test_the_bundled_ledger_verifies():
    assert verify_ledger() == []
    assert check_bindings() == []
    assert tool.main(["--verify"]) == 0


def test_zero_revisions_change_no_check(repo):
    (repo / LEDGER).write_bytes(
        catalog_revisions.ledger_text(catalog_revisions.empty_ledger()).encode("utf-8")
    )
    receipt = json.loads((repo / RECEIPT_PATH).read_bytes())
    for binding in receipt["materials"].values():
        binding.pop("catalog_revision_sha256", None)
        binding.pop(catalog_revisions.HEAD_KEY, None)
    receipt.pop(catalog_revisions.SPLIT_RECEIPT_STATEMENT[0], None)
    (repo / RECEIPT_PATH).write_bytes(
        (json.dumps(receipt, indent=2, ensure_ascii=False) + "\n").encode("utf-8")
    )
    policy = json.loads((repo / tool.POLICY).read_bytes())
    policy.pop("catalog_revisions", None)
    (repo / tool.POLICY).write_bytes(
        (json.dumps(policy, indent=2, ensure_ascii=False) + "\n").encode("utf-8")
    )
    data = b"any reference"
    assert prior_revision_bytes(data, SIDERITE, repo) is data
    assert prior_revision_snapshot({"documents": []}, repo) is None
    assert check_bindings(repo) == []
    assert verify_ledger(repo) == []


# Adding records and setting fields -----------------------------------------


def test_add_record_derives_its_content_and_undoes_exactly(repo):
    before = _tree(repo)
    request = add_request(repo)
    identifier = request["record"]["identifier"]
    plan = apply(repo, request, derived=True)
    assert_history(repo, [SIDERITE])
    # Derived, not written by hand: the assessment, check, refit-ledger row,
    # source-audit entry, manifest counts and generated documentation.
    sidecar = json.loads(
        (repo / f"peritheos/data/audits/{SIDERITE}.audit.json").read_bytes()
    )
    assessment = sidecar["records"][identifier]["evidence"]["reproduction"][
        "assessment"
    ]
    rows = {
        r["record_identifier"]: r
        for r in json.loads((repo / tool.REFITS).read_bytes())["records"]
    }
    from scripts.standardize_reconstruction_metadata import assessment_for_record

    merged = merge_audit(
        json.loads((repo / f"peritheos/data/materials/{SIDERITE}.eosmat").read_bytes()),
        sidecar,
    )
    record = next(r for r in merged["eos_records"] if r["identifier"] == identifier)
    assert record["evidence"]["reproduction"]["assessment"] == assessment_for_record(
        record, rows[identifier]
    )
    assert (
        assessment["status"]
        == record["evidence"]["reproduction"]["assessment"]["status"]
    )
    manifest = json.loads((repo / tool.MANIFEST).read_bytes())
    assert manifest["eos_records"] == len(_identifiers(repo))
    audit = json.loads((repo / tool.SOURCE_AUDIT).read_bytes())
    assert identifier in {e["record"] for e in audit["records"]}
    assert f"docs/reconstruction-reports/{SIDERITE}.md" in plan.files
    assert f"docs/reconstruction-reports/figures/{identifier}.svg" in plan.files
    assert f"docs/material-summaries/{SIDERITE}.md" in plan.files
    assert_inventory_counts(repo, plan)
    revision = read_ledger(repo)["revisions"][-1]
    assert set(revision["written_files"]) >= {
        tool.MANIFEST,
        tool.SOURCE_AUDIT,
        tool.REFITS,
    }
    assert list(revision["refit_rows"]) == [identifier]
    # The documented --add route is closed for an existing material.
    from peritheos._eosmat_format import format_eosmat

    path = repo / f"peritheos/data/materials/{SIDERITE}.eosmat"
    split = path.read_bytes()
    path.write_bytes(format_eosmat(merged).encode("utf-8"))
    with pytest.raises(ValueError, match="only for new materials"):
        split_added_materials([SIDERITE], root=repo, check_snapshot=False)
    path.write_bytes(split)
    undo(repo, request["id"], derived=True)
    assert _tree(repo) == before


def test_a_static_isothermal_record_may_state_zero_kelvin(pristine):
    record = {
        "parameters": {},
        "temperature_ref": 0,
        "determination_method": "theoretical",
    }
    tool._check_record(record, "static", complete=True)
    thermal = {**record, "thermal": {"model": "DebyeThermalPressure", "parameters": {}}}
    measured = {**record, "determination_method": "experimental"}
    shock = {**record, "model": "LinearUsUpHugoniot"}
    for refused, complete in (
        (record, False),
        (thermal, True),
        (measured, True),
        (shock, True),
    ):
        with pytest.raises(tool.Refused, match="temperature_ref must be a positive"):
            tool._check_record(refused, "static", complete=complete)
    with pytest.raises(tool.Refused, match="temperature_ref must be a positive"):
        tool._check_record({**record, "temperature_ref": -1}, "static", complete=True)


def dataset_request(root: Path, revision: str = "t-datasets") -> dict:
    """Two declarations for siderite, one of them with a resource file."""
    content = b"pressure_gpa\n1.0\n"
    (root / "peritheos/data/datasets/t-siderite.csv").write_bytes(content)
    column = {
        "name": "pressure_gpa",
        "quantity": "pressure",
        "unit": "GPa",
        "role": "value",
    }
    base = {
        "kind": "pressure_volume",
        "description": "Test table.",
        "reference": {"authors": ["Test"], "year": 2026, "source": "Test"},
        "source_location": "none",
        "columns": [column],
    }
    return {
        **_common(revision, SIDERITE, "add_datasets"),
        "datasets": [
            {
                "identifier": "t_inline",
                **base,
                "rows": [[1.0]],
                "used_by_eos_records": [_records(root, SIDERITE)[0]["identifier"]],
            },
            {
                "identifier": "t_file",
                **base,
                "resource": {
                    "path": "datasets/t-siderite.csv",
                    "sha256": _sha(content),
                    "media_type": "text/csv",
                },
                "used_by_eos_records": [],
            },
        ],
    }


def test_added_datasets_change_no_record_and_undo_exactly(repo):
    request = dataset_request(repo)
    before = _tree(repo)
    records = _records(repo, SIDERITE)
    apply(repo, request)
    path = repo / f"peritheos/data/materials/{SIDERITE}.eosmat"
    names = [d["identifier"] for d in json.loads(path.read_bytes())["datasets"]]
    assert names[-2:] == ["t_inline", "t_file"]
    assert _records(repo, SIDERITE) == records
    assert_history(repo, [SIDERITE])
    revision = read_ledger(repo)["revisions"][-1]
    assert set(revision["scientific"]["added_datasets"]) == {"t_inline", "t_file"}
    # The recorded fingerprint covers the bytes of the resource file.
    resource = repo / "peritheos/data/datasets/t-siderite.csv"
    content = resource.read_bytes()
    resource.write_bytes(b"pressure_gpa\n2.0\n")
    with pytest.raises(ValueError, match="added dataset changed"):
        prior_revision_snapshot(scientific_snapshot(repo), repo)
    resource.write_bytes(content)
    undo(repo, request["id"])
    assert _tree(repo) == before


@pytest.mark.parametrize(
    "change, reason",
    [
        (lambda d: d[1]["resource"].update(sha256="0" * 64), "resource"),
        (lambda d: d[1]["resource"].update(path="../outside.csv"), "resource"),
        (lambda d: d[1].update(resource="datasets/t-siderite.csv"), "resource"),
        (
            lambda d: d[1]["resource"].update(path=f"materials/{SIDERITE}.eosmat"),
            "resource",
        ),
        (
            lambda d: d[1].update(
                columns=[*d[1]["columns"], {**d[1]["columns"][0], "name": "second"}]
            ),
            "resource",
        ),
        (lambda d: d[0].update(used_by_eos_records=["nothing"]), "unknown_record"),
        (lambda d: d[0].update(identifier="t_file"), "request"),
        (lambda d: d.clear(), "request"),
    ],
)
def test_a_dataset_request_is_checked_against_the_files(repo, change, reason):
    request = dataset_request(repo)
    change(request["datasets"])
    with pytest.raises(tool.Refused) as error:
        tool.plan_revision(request, repo, derived=False)
    assert error.value.reason == reason


def test_set_a_snapshot_field_and_a_fixed_flag_on_two_materials(repo, monkeypatch):
    before = _tree(repo)

    def no_text_writes(*args, **kwargs):
        raise AssertionError("files are written as bytes with \\n line ends")

    # Every file the tool writes goes out as UTF-8 bytes, never newline-translated.
    monkeypatch.setattr(Path, "write_text", no_text_writes)
    confidence = confidence_request(repo)
    fixed = fixed_request(repo)
    apply(repo, confidence)
    apply(repo, fixed)
    assert_history(repo, sorted({confidence["material"], "larnite"}))
    target = confidence["changes"][0]["record"]
    material = confidence["material"]
    reference = json.loads(pre_split_bytes(material, root=repo))
    record = next(r for r in reference["eos_records"] if r["identifier"] == target)
    assert record["parameter_error_confidence"] == ONE_SIGMA
    original = json.loads(pre_split_bytes(material, root=ROOT))
    assert "parameter_error_confidence" not in next(
        r for r in original["eos_records"] if r["identifier"] == target
    )
    undo(repo, fixed["id"])
    undo(repo, confidence["id"])
    assert _tree(repo) == before


def test_one_request_changes_several_records(pristine):
    records = _records(pristine, "qandilite")
    changes = [
        change(
            record["identifier"],
            ["parameters", "V0", "error"],
            record["parameters"]["V0"]["error"],
            record["parameters"]["V0"]["error"] + 0.1,
        )
        for record in records
    ]
    plan = tool.plan_revision(
        set_request("t-many", "qandilite", changes), pristine, derived=False
    )
    for record in records:
        assert f"Record {record['identifier']} (changed):" in plan.shown


def test_a_headline_change_needs_an_exact_acknowledgement(pristine):
    """Adding the missing errors moves a published fit inside the combined
    error criterion; the headline change must be acknowledged exactly."""
    material, identifier = "coo", "coo_clendenen_1966_murnaghan_1"
    record = next(
        r for r in _records(pristine, material) if r["identifier"] == identifier
    )
    changes = [
        change(
            identifier,
            ["parameters", name, "error"],
            record["parameters"][name].get("error"),
            value,
        )
        for name, value in (("K0", 30.0), ("K0_prime", 3.0))
    ]
    request = set_request("t-ack", material, changes)
    with pytest.raises(tool.Refused, match="check_change") as refusal:
        tool.plan_revision(request, pristine, derived=False)
    expected = {
        identifier: {
            "reproduction": {"from": record["check"]["reproduction"], "to": "close"}
        }
    }
    assert json.dumps(expected) in str(refusal.value)
    request[tool.ACKNOWLEDGE] = {
        identifier: {"reproduction": {"from": "x", "to": "close"}}
    }
    with pytest.raises(tool.Refused, match="check_change"):
        tool.plan_revision(request, pristine, derived=False)
    request[tool.ACKNOWLEDGE] = expected
    plan = tool.plan_revision(request, pristine, derived=False)
    assert plan.revision[tool.ACKNOWLEDGE] == expected
    assert any(
        line.strip().startswith("CHECK CHANGE reproduction") for line in plan.shown
    )
    # The acknowledgement is part of the digest the binding pins.
    altered = {**plan.revision, tool.ACKNOWLEDGE: {}}
    assert catalog_revisions.content_sha256(altered) != plan.revision["content_sha256"]


def test_a_row_that_does_not_take_the_stored_values_is_refused(pristine):
    """The validator takes this record's published values from a fixed table,
    so its row and ``why`` would keep the old error; refuse instead."""
    material, identifier = (
        "akimotoite",
        "akimotoite_dorogokupets_2015_298k_rydberg_stacey",
    )
    record = next(
        r for r in _records(pristine, material) if r["identifier"] == identifier
    )
    current = record["parameters"]["K0"].get("error", catalog_revisions.ABSENT)
    request = set_request(
        "t-row",
        material,
        [change(identifier, ["parameters", "K0", "error"], current, 7.0)],
    )
    with pytest.raises(tool.Refused, match="row_disagrees") as refusal:
        tool.plan_revision(request, pristine, derived=False)
    assert "pinned in scripts/" in str(refusal.value)


# Bare parameters, validity bounds and objects, molar mass -------------------

# The example records are picked at run time: a curated revision may give any
# particular record the object form, a validity object or a corrected molar
# mass, after which it no longer serves as an example of the bare case.

ABSENT = catalog_revisions.ABSENT
#: Tests of revisions that set the legacy experimental ranges, or create a
#: validity on a record that still states them: there is no such bundled
#: record once the catalog is in the single-range form, where a legacy field
#: is refused (test_a_migrated_material_keeps_one_range_form).
LEGACY_FORM = pytest.mark.skipif(
    any(
        "single_range" in binding
        for binding in json.loads((ROOT / RECEIPT_PATH).read_bytes())[
            "materials"
        ].values()
    ),
    reason="the bundled catalog is in the single-range form",
)
#: The single-range counterparts: they need records in that form, which the
#: bundled catalog has once it is migrated.
SINGLE_FORM = pytest.mark.skipif(
    not any(
        "single_range" in binding
        for binding in json.loads((ROOT / RECEIPT_PATH).read_bytes())[
            "materials"
        ].values()
    ),
    reason="the bundled catalog is not yet in the single-range form",
)
RANGE_FIELDS = {
    "pressure_gpa": "experimental_pressure_range_gpa",
    "temperature_k": "experimental_temperature_range_k",
}
RANGE_WORDS = {
    "pressure_gpa": ("pressure", "GPa"),
    "temperature_k": ("temperature", "K"),
}
# Whether a candidate request plans, by (material file digest, changes).
_PLANS: dict[tuple[str, str], bool] = {}
# Where parallel workers share those answers (set once per session).
_SHARED_PLANS: list[Path] = []


@pytest.fixture(scope="session", autouse=True)
def _shared_plans(request, tmp_path_factory):
    base = tmp_path_factory.getbasetemp()
    # Only a real xdist worker shares its parent: the run's base temporary
    # directory, made fresh for each run (a worker's own is popen-<id> in it).
    # Anywhere else (no workers, or a nested run that merely inherited
    # PYTEST_XDIST_WORKER) the answers stay in this session's own directory.
    worker = getattr(request.config, "workerinput", {}).get("workerid")
    real = worker is not None and base.name == f"popen-{worker}"
    shared = base.parent if real else base
    directory = shared / "candidate-plans"
    directory.mkdir(exist_ok=True)
    _SHARED_PLANS[:] = [directory]


def _number_only(value) -> bool:
    return isinstance(value, (int, float)) and not isinstance(value, bool)


def _record(root: Path, material: str, identifier: str) -> dict:
    return next(r for r in _records(root, material) if r["identifier"] == identifier)


def _catalog(root: Path):
    """(material, record) pairs, sorted by material and identifier."""
    for path in sorted((root / "peritheos/data/materials").glob("*.eosmat")):
        records = json.loads(path.read_bytes())["eos_records"]
        for record in sorted(records, key=lambda r: r["identifier"]):
            yield path.stem, record


def _plans(root: Path, material: str, changes: list[dict]) -> bool:
    """Whether a request plans; a record the refit ledger pins is refused.

    Remembered per material file content, because planning stages a copy of
    the repository and every copy in a run starts from the same files; with
    parallel workers the answer is shared through a file.
    """
    content = (root / f"peritheos/data/materials/{material}.eosmat").read_bytes()
    key = (_sha(content), json.dumps(changes, sort_keys=True))
    if key in _PLANS:
        return _PLANS[key]
    shared = None
    if _SHARED_PLANS:
        shared = _SHARED_PLANS[0] / f"{_sha(json.dumps(key).encode())}.json"
        known = _read_shared_plan(shared)
        if known is not None:
            _PLANS[key] = known
            return known
    try:
        tool.plan_revision(
            set_request("t-find", material, changes), root, derived=False
        )
        _PLANS[key] = True
    except tool.Refused as refusal:
        # A staged library or validator run that fails is a broken tool, not
        # a record that cannot take the change (it hid a Python 3.9 crash).
        if refusal.reason in ("not_loadable", "refit_ledger"):
            raise
        _PLANS[key] = False
    if shared is not None:
        _publish_shared_plan(shared, _PLANS[key])
    return _PLANS[key]


def _while_another_worker_holds_it(action, attempts=5, pause=0.02):
    """``action()``, retried briefly while Windows refuses a file another
    worker has open (PermissionError); that error again after the last try."""
    for attempt in range(attempts):
        try:
            return action()
        except PermissionError:
            if attempt == attempts - 1:
                raise
            time.sleep(pause * (attempt + 1))


def _read_shared_plan(shared: Path) -> bool | None:
    """Another worker's answer, or None to compute it here.

    The file appears by an atomic replace, so what is read is a whole answer.
    A file that stays unreadable is treated as absent, never as an answer.
    """
    try:
        return json.loads(_while_another_worker_holds_it(shared.read_bytes))
    except (FileNotFoundError, PermissionError):
        return None


def _publish_shared_plan(shared: Path, answer: bool) -> None:
    """Share ``answer``; give up quietly if another worker holds the file
    (that worker computed the same answer from the same content)."""
    partial = shared.with_name(f"{shared.stem}.{os.getpid()}.tmp")
    partial.write_bytes(json.dumps(answer).encode())
    try:
        _while_another_worker_holds_it(lambda: os.replace(partial, shared))
    except PermissionError:
        partial.unlink(missing_ok=True)


def test_a_shared_plan_file_another_worker_holds_is_retried_then_skipped(
    tmp_path, monkeypatch
):
    shared = tmp_path / "plan.json"
    monkeypatch.setattr(time, "sleep", lambda seconds: None)
    assert _read_shared_plan(shared) is None
    _publish_shared_plan(shared, False)
    assert _read_shared_plan(shared) is False and list(tmp_path.iterdir()) == [shared]
    replace, read_bytes, calls = os.replace, Path.read_bytes, []

    def held(times, real):
        def action(*arguments):
            calls.append(real.__name__)
            if len(calls) <= times:
                raise PermissionError(13, "held by another process")
            return real(*arguments)

        return action

    # Held twice, then free: the read and the replace both succeed.
    monkeypatch.setattr(Path, "read_bytes", held(2, read_bytes))
    assert _read_shared_plan(shared) is False and len(calls) == 3
    calls.clear()
    monkeypatch.setattr(os, "replace", held(2, replace))
    _publish_shared_plan(shared, True)
    monkeypatch.setattr(Path, "read_bytes", read_bytes)
    assert _read_shared_plan(shared) is True and len(calls) == 3
    # Held throughout: no answer is taken from the file and none is written.
    calls.clear()
    monkeypatch.setattr(Path, "read_bytes", held(99, read_bytes))
    assert _read_shared_plan(shared) is None and len(calls) == 5
    calls.clear()
    monkeypatch.setattr(os, "replace", held(99, replace))
    _publish_shared_plan(shared, False)
    monkeypatch.setattr(Path, "read_bytes", read_bytes)
    assert _read_shared_plan(shared) is True and list(tmp_path.iterdir()) == [shared]


def bare_parameter(
    root: Path, *, thermal: bool = False, layouts=None, unpinned: bool = True
) -> tuple[str, str, list[str], float]:
    """A parameter stored as a bare number that a revision may change.

    Marking it fixed must plan. With ``unpinned`` its refit-ledger row must
    also not pin it, so adding an error plans too (a pinned row refuses the
    change it does not record with row_disagrees).
    Returns (material, record, path, value). ``thermal`` picks a thermal
    parameter instead of a reference-isotherm one; ``layouts`` restricts the
    audit-split layout of the material's pre-split reference.
    """
    receipt = json.loads((root / RECEIPT_PATH).read_bytes())["materials"]
    for material, record in _catalog(root):
        if layouts is not None and receipt[material].get("layout") not in layouts:
            continue
        base = ["thermal", "parameters"] if thermal else ["parameters"]
        holder = record.get("thermal") if thermal else record
        parameters = holder.get("parameters") if isinstance(holder, dict) else None
        for name, value in sorted((parameters or {}).items()):
            path = [*base, name]
            if _number_only(value) and all(
                _plans(
                    root,
                    material,
                    [change(record["identifier"], [*path, field], ABSENT, new)],
                )
                for field, new in (("error", 0.5), ("fixed", True))
                if unpinned or field == "fixed"
            ):
                return material, record["identifier"], path, value
    kind = "thermal" if thermal else "reference-isotherm"
    raise AssertionError(f"no plannable bare {kind} parameter (layouts {layouts})")


def bare_fixed_request(root: Path, revision: str = "t-bare") -> dict:
    material, identifier, path, _ = bare_parameter(root)
    return set_request(
        revision, material, [change(identifier, [*path, "fixed"], ABSENT, True)]
    )


def _validity_changes(identifier: str, record: dict) -> list[dict]:
    pressure = record["experimental_pressure_range_gpa"]
    low, high = record["experimental_temperature_range_k"]
    return [
        change(identifier, ["validity", "pressure_gpa"], ABSENT, pressure),
        change(identifier, ["validity", "temperature_k"], ABSENT, [low - 10.0, high]),
    ]


def without_validity(root: Path) -> tuple[str, str]:
    """A record with stated pressure and temperature ranges, the temperature
    range of nonzero width, and no validity object."""
    for material, record in _catalog(root):
        temperature = record.get("experimental_temperature_range_k")
        if (
            "validity" not in record
            and record.get("experimental_pressure_range_gpa")
            and temperature
            and temperature[1] > temperature[0]
            and _plans(root, material, _validity_changes(record["identifier"], record))
        ):
            return material, record["identifier"]
    raise AssertionError("no record with stated ranges lacks a validity object")


def validity_request(root: Path, revision: str = "t-validity") -> dict:
    material, identifier = without_validity(root)
    record = _record(root, material, identifier)
    return set_request(revision, material, _validity_changes(identifier, record))


def lacking_bound(root: Path) -> tuple[str, str, str]:
    """A validity object without a bound whose stated range the record has.

    Returns (material, record, bound).
    """
    for material, record in _catalog(root):
        validity = record.get("validity")
        if not isinstance(validity, dict):
            continue
        for bound, field in RANGE_FIELDS.items():
            if (
                bound not in validity
                and record.get(field)
                and _plans(
                    root,
                    material,
                    [
                        change(
                            record["identifier"],
                            ["validity", bound],
                            ABSENT,
                            record[field],
                        )
                    ],
                )
            ):
                return material, record["identifier"], bound
    raise AssertionError("every validity object has the bounds of its stated ranges")


def bound_request(root: Path, revision: str = "t-bound") -> dict:
    material, identifier, bound = lacking_bound(root)
    span = _record(root, material, identifier)[RANGE_FIELDS[bound]]
    return set_request(
        revision, material, [change(identifier, ["validity", bound], ABSENT, span)]
    )


def _volume_basis_record(root: Path) -> tuple[str, dict]:
    """A non-Hugoniot record with a molar mass that can be corrected."""
    for material, record in _catalog(root):
        basis = record.get("volume_basis")
        if (
            isinstance(basis, dict)
            and "molar_mass_g_mol" in basis
            and "initial_state" not in record
            and _plans(root, material, _molar_mass_changes(record))
        ):
            return material, record
    raise AssertionError("no correctable record with volume_basis.molar_mass_g_mol")


def _molar_mass_changes(record: dict) -> list[dict]:
    mass = record["volume_basis"]["molar_mass_g_mol"]
    return [
        change(
            record["identifier"],
            ["volume_basis", "molar_mass_g_mol"],
            mass,
            mass + 0.001,
        )
    ]


def molar_mass_request(root: Path, revision: str = "t-molar") -> dict:
    material, record = _volume_basis_record(root)
    return set_request(revision, material, _molar_mass_changes(record))


def test_bare_parameters_and_molar_mass_undo_exactly(repo):
    before = _tree(repo)
    material, identifier, path, value = bare_parameter(repo)
    bare = bare_fixed_request(repo)
    molar = molar_mass_request(repo)
    requests = (bare, molar)
    plans = [apply(repo, request) for request in requests]
    assert_history(repo, sorted({request["material"] for request in requests}))
    # A bare number takes the object form with the same value, also in the
    # pre-split reference; the published value is unchanged.
    reference = json.loads(pre_split_bytes(material, root=repo))
    for document in ({"eos_records": _records(repo, material)}, reference):
        record = next(
            r for r in document["eos_records"] if r["identifier"] == identifier
        )
        assert catalog_revisions.read_path(record, path) == {
            "value": value,
            "fixed": True,
        }
    operation = plans[0].revision["forward"][0]
    assert operation["path"] == path
    assert operation["before"] == value
    for request in reversed(requests):
        undo(repo, request["id"])
    assert _tree(repo) == before


@LEGACY_FORM
def test_legacy_bound_and_new_validity_undo_exactly(repo):
    before = _tree(repo)
    bound_material, bound_record, bound = lacking_bound(repo)
    created_material, created_record = without_validity(repo)
    stored_validity = _record(repo, bound_material, bound_record)["validity"]
    bound_change = bound_request(repo)
    created = validity_request(repo)
    requests = (bound_change, created)
    plans = [None, *(apply(repo, request) for request in requests)]
    assert_history(repo, sorted({request["material"] for request in requests}))
    # The bound is inserted at its canonical place (before any notes) and
    # becomes the enforced range.
    validity = _record(repo, bound_material, bound_record)["validity"]
    assert list(validity) == sorted([*stored_validity, bound], key=VALIDITY_ORDER.index)
    if "notes" in validity:
        assert list(validity)[-1] == "notes"
    word, unit = RANGE_WORDS[bound]
    low, high = validity[bound]
    assert any(
        "-> pressure [" in line and f"{word} [{low!r}, {high!r}] {unit}" in line
        for line in plans[1].shown
    )
    # A new validity object holds the bounds in their order.
    validity = _record(repo, created_material, created_record)["validity"]
    assert list(validity) == ["pressure_gpa", "temperature_k"]
    assert plans[2].revision["forward"][0]["path"] == ["validity"]
    assert plans[2].revision["forward"][0]["before_present"] is False
    for request in reversed(requests):
        undo(repo, request["id"])
    assert _tree(repo) == before


def test_a_moved_pressure_basis_keeps_the_range_evidence_order(repo):
    # The order the single-range migration writes, which replaying it from the
    # pre-split file reproduces (tests/test_eosmat_audit_split.py).
    assert catalog_revisions.RANGE_EVIDENCE_ORDER == RANGE_EVIDENCE_FIELDS
    before = _tree(repo)
    rows = _saved_rows(repo)
    material, record = _single_form_record(
        repo,
        lambda r: (
            "pressure_basis" in (r.get("validity") or {})
            and "legacy_validity" in r.get("range_evidence", {})
            and r["validity"].get("pressure_gpa")
            == r["range_evidence"].get("data_pressure_gpa")
            and r["identifier"] in rows
        ),
    )
    low, high = record["validity"]["pressure_gpa"]
    request = set_request(
        "t-basis",
        material,
        [
            change(
                record["identifier"],
                ["validity", "pressure_gpa"],
                [low, high],
                [low, high + 1],
            )
        ],
    )
    apply(repo, request)
    evidence = _merged(repo, material)[1][record["identifier"]]["range_evidence"]
    assert evidence["pressure_basis"] == record["validity"]["pressure_basis"]
    assert list(evidence) == [k for k in RANGE_EVIDENCE_FIELDS if k in evidence]
    undo(repo, "t-basis")
    assert _tree(repo) == before


def _hugoniot_record(root: Path) -> tuple[str, dict]:
    """(material, record) of a bundled Hugoniot record with a refit row."""
    rows = _saved_rows(root)
    return next(
        (path.stem, record)
        for path in sorted((root / "peritheos/data/materials").glob("*.eosmat"))
        for record in json.loads(path.read_bytes())["eos_records"]
        if record.get("equation_kind") == "hugoniot" and record["identifier"] in rows
    )


def test_a_branch_domain_interval_is_corrected_and_undone_exactly(repo):
    before = _tree(repo)
    material, record = _hugoniot_record(repo)
    path = ["branch_domain", "particle_velocity_km_s"]
    low, high = record["branch_domain"]["particle_velocity_km_s"]
    value = [low, high + 0.125]
    request = set_request(
        "t-domain", material, [change(record["identifier"], path, [low, high], value)]
    )
    plan = apply(repo, request)
    revised = _record(repo, material, record["identifier"])
    assert revised["branch_domain"] == {
        **record["branch_domain"],
        "particle_velocity_km_s": value,
    }
    assert list(revised["branch_domain"]) == list(record["branch_domain"])
    assert revised.get("validity") == record.get("validity")
    assert any(f"{'.'.join(path)}: " in line for line in plan.shown)
    assert_history(repo, [material])
    undo(repo, "t-domain")
    assert _tree(repo) == before


@pytest.mark.parametrize(
    ("value", "reason"),
    [
        ([-0.1, 2.0], "outside"),
        ([0.5, 101.0], "outside"),
        ([2.0, 0.5], "finite numbers"),
        ([0.5, float("nan")], "finite numbers"),
    ],
)
def test_a_branch_domain_interval_is_validated(pristine, value, reason):
    material, record = _hugoniot_record(pristine)
    current = record["branch_domain"]["particle_velocity_km_s"]
    path = ["branch_domain", "particle_velocity_km_s"]
    request = set_request(
        "t", material, [change(record["identifier"], path, current, value)]
    )
    with pytest.raises(tool.Refused, match=reason):
        tool.plan_revision(request, pristine, derived=False)


def test_only_the_interval_of_an_existing_branch_domain_is_settable(pristine):
    material, record = _hugoniot_record(pristine)
    identifier = record["identifier"]
    domain = record["branch_domain"]
    for changes in (
        change(identifier, ["branch_domain", "kind"], domain["kind"], "recommended"),
        change(identifier, ["branch_domain"], domain, {}),
    ):
        with pytest.raises(tool.Refused, match="protected_field"):
            tool.plan_revision(
                set_request("t", material, [changes]), pristine, derived=False
            )
    removal = {
        "record": identifier,
        "path": ["branch_domain", "particle_velocity_km_s"],
        "expected": domain["particle_velocity_km_s"],
        "remove": True,
    }
    with pytest.raises(tool.Refused, match="cannot be removed"):
        tool.plan_revision(
            set_request("t", material, [removal]), pristine, derived=False
        )
    isothermal = _records(pristine, "qandilite")[0]["identifier"]
    added = change(
        isothermal, ["branch_domain", "particle_velocity_km_s"], ABSENT, [0.5, 1.0]
    )
    with pytest.raises(tool.Refused, match="protected_field"):
        tool.plan_revision(
            set_request("t", "qandilite", [added]), pristine, derived=False
        )


def _single_form(root: Path):
    """(material, record merged with its sidecar entry) of single-form records."""
    for path in sorted((root / "peritheos/data/materials").glob("*.eosmat")):
        sidecar = root / f"peritheos/data/audits/{path.stem}.audit.json"
        entries = (
            json.loads(sidecar.read_bytes())["records"] if sidecar.exists() else {}
        )
        for record in json.loads(path.read_bytes())["eos_records"]:
            if not set(RANGE_FIELDS.values()) & set(record) and (
                "pressure_range_status" not in record
            ):
                yield path.stem, {**record, **entries.get(record["identifier"], {})}


def _single_form_record(root: Path, accept) -> tuple[str, dict]:
    return next((m, r) for m, r in _single_form(root) if accept(r))


@SINGLE_FORM
def test_a_single_form_bound_and_new_validity_undo_exactly(repo):
    before = _tree(repo)
    # A bound added to an existing validity takes its canonical place.
    material, record = _single_form_record(
        repo,
        lambda r: (
            "notes" in (r.get("validity") or {}) and "volume_ratio" not in r["validity"]
        ),
    )
    identifier = record["identifier"]
    added = set_request(
        "t-single-bound",
        material,
        [change(identifier, ["validity", "volume_ratio"], ABSENT, [0.8, 1.0])],
    )
    plan = apply(repo, added)
    validity = _record(repo, material, identifier)["validity"]
    assert list(validity) == sorted(
        [*record["validity"], "volume_ratio"], key=VALIDITY_ORDER.index
    )
    assert list(validity)[-1] == "notes"
    assert any("V/V0 [0.8, 1.0]" in line for line in plan.shown)
    # A new validity object on a record without one.
    created_material, created = _single_form_record(
        repo, lambda r: "validity" not in r and r["identifier"] != identifier
    )
    new = set_request(
        "t-single-new",
        created_material,
        [change(created["identifier"], ["validity", "pressure_gpa"], ABSENT, [0, 10])],
    )
    plan = apply(repo, new)
    operation = plan.revision["forward"][0]
    assert operation["path"] == ["validity"] and operation["before_present"] is False
    assert _record(repo, created_material, created["identifier"])["validity"] == {
        "pressure_gpa": [0, 10]
    }
    assert_history(repo, sorted({material, created_material}))
    undo(repo, "t-single-new")
    undo(repo, "t-single-bound")
    assert _tree(repo) == before


def _thermal_without_temperature_bound(root: Path) -> tuple[str, dict]:
    """A thermal single-form record whose validity has no temperature bound
    but whose data span (range_evidence) states one."""
    return _single_form_record(
        root,
        lambda r: (
            "thermal" in r
            and isinstance(r.get("validity"), dict)
            and "temperature_k" not in r["validity"]
            and "data_temperature_k" in (r.get("range_evidence") or {})
        ),
    )


@SINGLE_FORM
def test_an_added_bound_must_contain_the_data_span(pristine):
    material, record = _thermal_without_temperature_bound(pristine)
    identifier = record["identifier"]
    low, high = record["range_evidence"]["data_temperature_k"]
    reference = record["temperature_ref"]
    narrower = set_request(
        "t",
        material,
        [
            change(
                identifier,
                ["validity", "temperature_k"],
                ABSENT,
                # Leaves the low end of the data span outside.
                [low + 1.0, high + 100.0],
            )
        ],
    )
    with pytest.raises(tool.Refused, match="validity_narrower.*data_temperature_k"):
        tool.plan_revision(narrower, pristine, derived=False)
    wider = set_request(
        "t",
        material,
        [
            change(
                identifier,
                ["validity", "temperature_k"],
                ABSENT,
                [min(low, reference) - 10.0, high + 10.0],
            )
        ],
    )
    plan = tool.plan_revision(wider, pristine, derived=False)
    # The dry run shows the widened enforced range.
    assert any(
        f"temperature [{min(low, reference) - 10.0!r}, {high + 10.0!r}] K" in line
        for line in plan.shown
    )


@SINGLE_FORM
def test_a_single_form_bound_shows_the_widened_range(pristine, tmp_path, capsys):
    material, record = _thermal_without_temperature_bound(pristine)
    low, high = record["range_evidence"]["data_temperature_k"]
    widened = [min(low, record["temperature_ref"]) - 10.0, high + 10.0]
    path = tmp_path / "request.json"
    path.write_bytes(
        json.dumps(
            set_request(
                "t",
                material,
                [
                    change(
                        record["identifier"],
                        ["validity", "temperature_k"],
                        ABSENT,
                        widened,
                    )
                ],
            )
        ).encode("utf-8")
    )
    assert tool.main([str(path), "--check"], root=pristine, derived=False) == 0
    output = capsys.readouterr().out
    assert f"validity.temperature_k: absent -> {json.dumps(widened)}" in output
    assert f"temperature [{widened[0]!r}, {widened[1]!r}] K" in output


@SINGLE_FORM
def test_a_reference_temperature_outside_a_thermal_range_is_refused(pristine):
    """A thermal record's validity.temperature_k must contain temperature_ref."""

    def accepts(record):
        thermal = record.get("thermal") or {}
        tr = (thermal.get("parameters") or {}).get("Tr")
        # temperature_ref must also equal a stored Tr value; a bare Tr is not.
        return (
            bool(thermal)
            and "temperature_k" in (record.get("validity") or {})
            and not isinstance(tr, dict)
        )

    material, record = _single_form_record(pristine, accepts)
    high = record["validity"]["temperature_k"][1]
    request = set_request(
        "t",
        material,
        [
            change(
                record["identifier"],
                ["temperature_ref"],
                record["temperature_ref"],
                high + 100.0,
            )
        ],
    )
    with pytest.raises(tool.Refused, match="outside validity.temperature_k"):
        tool.plan_revision(request, pristine, derived=False)


def test_a_validity_bound_or_note_is_not_set_or_removed_freely(pristine):
    material, record = next(
        (material, record)
        for material, record in _catalog(pristine)
        if "pressure_gpa" in (record.get("validity") or {})
    )
    removal = set_request(
        "t",
        material,
        [
            _removal(
                record["identifier"],
                ["validity", "pressure_gpa"],
                record["validity"]["pressure_gpa"],
            )
        ],
    )
    with pytest.raises(tool.Refused, match="cannot be removed"):
        tool.plan_revision(removal, pristine, derived=False)
    notes = set_request(
        "t",
        material,
        [change(record["identifier"], ["validity", "notes"], ABSENT, ["Why."])],
    )
    with pytest.raises(tool.Refused, match="protected_field"):
        tool.plan_revision(notes, pristine, derived=False)


def test_removing_the_last_field_returns_the_bare_number(repo):
    before = _tree(repo)
    material, identifier, path, _ = bare_parameter(repo)
    record_path = repo / f"peritheos/data/materials/{material}.eosmat"
    original = record_path.read_bytes()
    apply(repo, bare_fixed_request(repo))
    removal = set_request(
        "t-bare-remove",
        material,
        [_removal(identifier, [*path, "fixed"], True)],
    )
    apply(repo, removal)
    assert record_path.read_bytes() == original
    assert_history(repo, [material])
    undo(repo, "t-bare-remove")
    undo(repo, "t-bare")
    assert _tree(repo) == before


@pytest.mark.parametrize(
    ("field", "make", "reason"),
    [
        # make(stored number) gives the request's (expected, value).
        ("value", lambda bare: (bare, bare + 0.5), "published_value"),
        (None, lambda bare: (bare, {"value": bare}), "protected_field"),
        ("fixed", lambda bare: (bare, True), "expected_mismatch"),
        ("error", lambda bare: (ABSENT, -1.0), "value"),
        ("frobnicate", lambda bare: (ABSENT, 1), "protected_field"),
    ],
)
def test_a_bare_parameter_keeps_its_published_value(pristine, field, make, reason):
    material, identifier, path, bare = bare_parameter(pristine)
    expected, value = make(bare)
    target = path if field is None else [*path, field]
    request = set_request("t", material, [change(identifier, target, expected, value)])
    with pytest.raises(tool.Refused, match=reason):
        tool.plan_revision(request, pristine, derived=False)
    removal = set_request(
        "t",
        material,
        [
            {
                "record": identifier,
                "path": [*path, "fixed"],
                "expected_absent": True,
                "remove": True,
            }
        ],
    )
    with pytest.raises(tool.Refused, match="no_change"):
        tool.plan_revision(removal, pristine, derived=False)


@LEGACY_FORM
def test_a_new_validity_object_bounds_and_contains_every_stated_range(pristine):
    request = validity_request(pristine)
    only_pressure = copy.deepcopy(request)
    del only_pressure["changes"][1]
    with pytest.raises(tool.Refused, match="validity_incomplete"):
        tool.plan_revision(only_pressure, pristine, derived=False)
    narrower = copy.deepcopy(request)
    low, high = narrower["changes"][1]["value"]
    narrower["changes"][1]["value"] = [(low + high) / 2, high]
    with pytest.raises(tool.Refused, match="validity_narrower"):
        tool.plan_revision(narrower, pristine, derived=False)
    other = copy.deepcopy(request)
    other["changes"][1]["path"] = ["validity", "notes"]
    with pytest.raises(tool.Refused, match="protected_field"):
        tool.plan_revision(other, pristine, derived=False)
    # A bound of an existing object cannot be removed by a request.
    material, record = next(
        (material, record)
        for material, record in _catalog(pristine)
        if "pressure_gpa" in (record.get("validity") or {})
    )
    removal = set_request(
        "t",
        material,
        [
            _removal(
                record["identifier"],
                ["validity", "pressure_gpa"],
                record["validity"]["pressure_gpa"],
            )
        ],
    )
    with pytest.raises(tool.Refused, match="cannot be removed"):
        tool.plan_revision(removal, pristine, derived=False)


@LEGACY_FORM
def test_a_new_validity_object_shows_the_widened_range(pristine, tmp_path, capsys):
    path = tmp_path / "request.json"
    path.write_bytes(json.dumps(validity_request(pristine)).encode("utf-8"))
    assert tool.main([str(path), "--check"], root=pristine, derived=False) == 0
    output = capsys.readouterr().out
    assert "validity: absent -> {" in output
    assert "validity.temperature_k: absent -> [" in output
    record = _record(pristine, *without_validity(pristine))
    low, high = record["experimental_temperature_range_k"]
    assert f"temperature [{low!r}, {high!r}] K" in output
    assert f"temperature [{low - 10.0!r}, {high!r}] K" in output


@pytest.mark.parametrize(
    ("value", "reason"),
    [(-1.0, "value"), (0.0, "value"), (float("nan"), "value"), (2e4, "value")],
)
def test_molar_mass_is_a_positive_finite_number(pristine, value, reason):
    request = molar_mass_request(pristine)
    request["changes"][0]["value"] = value
    with pytest.raises(tool.Refused, match=reason):
        tool.plan_revision(request, pristine, derived=False)


def test_molar_mass_is_settable_only_where_a_record_carries_it(pristine):
    record = next(r for r in _records(pristine, "qandilite") if "volume_basis" not in r)
    request = set_request(
        "t",
        "qandilite",
        [
            change(
                record["identifier"],
                ["volume_basis", "molar_mass_g_mol"],
                ABSENT,
                100.0,
            )
        ],
    )
    with pytest.raises(tool.Refused, match="protected_field"):
        tool.plan_revision(request, pristine, derived=False)


PARAMETER_ORDER = catalog_revisions.PARAMETER_ORDER
VALIDITY_ORDER = catalog_revisions.VALIDITY_ORDER


def _is_in_order(keys: list[str], order: tuple[str, ...]) -> bool:
    return all(k in order for k in keys) and keys == sorted(keys, key=order.index)


def test_bundled_parameter_and_validity_objects_keep_the_canonical_key_order():
    # A field added or re-added by a revision (or its undo) is inserted at its
    # canonical place, which restores the stored order only if every stored
    # object already follows it.
    for path in sorted((ROOT / "peritheos/data/materials").glob("*.eosmat")):
        for record in json.loads(path.read_bytes())["eos_records"]:
            thermal = record.get("thermal")
            for parameters in (
                record.get("parameters") or {},
                (thermal.get("parameters") if isinstance(thermal, dict) else None)
                or {},
            ):
                for name, item in parameters.items():
                    if isinstance(item, dict):
                        where = (path.stem, record["identifier"], name, list(item))
                        assert _is_in_order(list(item), PARAMETER_ORDER), where
            validity = record.get("validity")
            if isinstance(validity, dict):
                where = (path.stem, record["identifier"], list(validity))
                assert _is_in_order(list(validity), VALIDITY_ORDER), where


def _removal(identifier, path, expected) -> dict:
    return {"record": identifier, "path": path, "expected": expected, "remove": True}


def test_a_field_removed_from_the_middle_of_a_parameter_undoes_exactly(repo):
    # Three revisions on a bare parameter, each undone in order back to the
    # exact tree it started from.
    material, identifier, path, value = bare_parameter(repo)
    steps = [
        ("t-bare-fixed", change(identifier, [*path, "fixed"], ABSENT, True)),
        ("t-bare-error", change(identifier, [*path, "error"], ABSENT, 0.5)),
        ("t-bare-unfix", _removal(identifier, [*path, "fixed"], True)),
    ]
    expected = [
        {"value": value, "fixed": True},
        {"value": value, "error": 0.5, "fixed": True},
        {"value": value, "error": 0.5},
    ]
    trees = []
    for (revision, step), item in zip(steps, expected):
        trees.append(_tree(repo))
        apply(repo, set_request(revision, material, [step]))
        stored = catalog_revisions.read_path(_record(repo, material, identifier), path)
        assert stored == item and list(stored) == list(item)
    assert_history(repo, [material])
    for (revision, _), tree in zip(reversed(steps), reversed(trees)):
        undo(repo, revision)
        assert _tree(repo) == tree


def test_a_middle_field_removed_and_re_added_restores_the_file(repo):
    # A native {"value", "error", "fixed"} parameter: removing the error and
    # adding it again gives the original record file byte for byte.
    material, identifier = "aluminum", "aluminum_dewaele_2004_vinet_1"
    path = ["parameters", "V0", "error"]
    record_path = repo / f"peritheos/data/materials/{material}.eosmat"
    original = record_path.read_bytes()
    item = _record(repo, material, identifier)["parameters"]["V0"]
    assert list(item) == ["value", "error", "fixed"] and item["error"] is None
    trees = [_tree(repo)]
    apply(repo, set_request("t-v0-drop", material, [_removal(identifier, path, None)]))
    assert list(_record(repo, material, identifier)["parameters"]["V0"]) == [
        "value",
        "fixed",
    ]
    trees.append(_tree(repo))
    apply(
        repo,
        set_request("t-v0-readd", material, [change(identifier, path, ABSENT, None)]),
    )
    assert record_path.read_bytes() == original
    assert_history(repo, [material])
    undo(repo, "t-v0-readd")
    assert _tree(repo) == trees[1]
    undo(repo, "t-v0-drop")
    assert _tree(repo) == trees[0]


def test_an_order_losing_reverse_is_refused_in_memory(pristine, monkeypatch):
    # With fields appended instead of placed, removing a middle field could not
    # be undone exactly; the order-sensitive check refuses it before staging.
    def appended(path, keys):
        return list(keys) if path[-1] in keys else [*keys, path[-1]]

    monkeypatch.setattr(catalog_revisions, "ordered_keys", appended)
    request = set_request(
        "t",
        "aluminum",
        [
            _removal(
                "aluminum_dewaele_2004_vinet_1", ["parameters", "V0", "error"], None
            )
        ],
    )
    with pytest.raises(tool.Refused, match="not_reversible"):
        tool.plan_revision(request, pristine, derived=False)


def test_thermal_and_native_v5_bare_parameters_undo_exactly(repo):
    # A bare thermal parameter of a material with a v4-layout reference, and a
    # bare parameter of a material whose reference has the native v5 layout.
    cases = [
        bare_parameter(repo, thermal=True, layouts={"v4"}, unpinned=False),
        bare_parameter(repo, layouts={None}, unpinned=False),
    ]
    assert cases[0][0] != cases[1][0]
    before = _tree(repo)
    for number, (material, identifier, path, value) in enumerate(cases):
        apply(
            repo,
            set_request(
                f"t-bare-{number}",
                material,
                [change(identifier, [*path, "fixed"], ABSENT, True)],
            ),
        )
        reference = json.loads(pre_split_bytes(material, root=repo))
        for document in ({"eos_records": _records(repo, material)}, reference):
            record = next(
                r for r in document["eos_records"] if r["identifier"] == identifier
            )
            assert catalog_revisions.read_path(record, path) == {
                "value": value,
                "fixed": True,
            }
    assert tool.verify(repo) == []
    assert_history(repo, [material for material, _, _, _ in cases])
    for number in reversed(range(len(cases))):
        undo(repo, f"t-bare-{number}")
    assert _tree(repo) == before


@pytest.mark.parametrize(
    "changes",
    [
        [("error", None)],
        [("fixed", False)],
        [("error", None), ("fixed", False)],
    ],
)
def test_a_no_op_on_a_bare_number_is_refused(pristine, changes):
    material, identifier, path, _ = bare_parameter(pristine)
    request = set_request(
        "t",
        material,
        [change(identifier, [*path, field], ABSENT, value) for field, value in changes],
    )
    with pytest.raises(tool.Refused, match="no_change"):
        tool.plan_revision(request, pristine, derived=False)


@LEGACY_FORM
def test_an_added_bound_must_contain_the_stated_range(pristine):
    request = bound_request(pristine)
    material, identifier, _ = lacking_bound(pristine)
    low, high = request["changes"][0]["value"]
    # Each is a valid range that leaves part of the stated range outside: one
    # disjoint, one missing the low end, one missing the high end.
    step = (high - low) / 2 or 1.0
    for value in (
        [high + 10.0, high + 20.0],
        [low + step, high + step],
        [low, high - step] if high > low else [low - step, high - step],
    ):
        narrower = copy.deepcopy(request)
        narrower["changes"][0]["value"] = value
        with pytest.raises(tool.Refused, match="validity_narrower"):
            tool.plan_revision(narrower, pristine, derived=False)
    # A bound with no matching stated range is accepted.
    ratio = set_request(
        "t",
        material,
        [change(identifier, ["validity", "volume_ratio"], ABSENT, [0.6, 1.0])],
    )
    plan = tool.plan_revision(ratio, pristine, derived=False)
    assert any("V/V0 [0.6, 1.0]" in line for line in plan.shown)


def test_a_changed_bound_that_leaves_data_outside_is_shown(pristine):
    material, identifier = "akimotoite", "akimotoite_zhou_2014_300k_bm3"
    record = _record(pristine, material, identifier)
    bound = record["validity"]["pressure_gpa"]
    # The data span: the legacy field, or range_evidence in the sidecar.
    span = record.get("experimental_pressure_range_gpa")
    name = "experimental_pressure_range_gpa"
    if span is None:
        span = _evidence(pristine, material, identifier)["data_pressure_gpa"]
        name = "range_evidence.data_pressure_gpa"
    assert bound[0] <= span[0] and span[1] <= bound[1]
    request = set_request(
        "t",
        material,
        [
            change(
                identifier,
                ["validity", "pressure_gpa"],
                bound,
                [bound[0], span[1] - 5.0],
            )
        ],
    )
    plan = tool.plan_revision(request, pristine, derived=False)
    assert any(
        line.startswith("  NOTE validity.pressure_gpa")
        and f"no longer contains {name}" in line
        for line in plan.shown
    )


@LEGACY_FORM
def test_a_created_validity_object_takes_a_volume_ratio(pristine):
    material, identifier = without_validity(pristine)
    request = validity_request(pristine)
    request["changes"].append(
        change(identifier, ["validity", "volume_ratio"], ABSENT, [0.8, 1.0])
    )
    plan = tool.plan_revision(request, pristine, derived=False)
    content = plan.files[f"peritheos/data/materials/{material}.eosmat"]
    record = next(
        r for r in json.loads(content)["eos_records"] if r["identifier"] == identifier
    )
    assert list(record["validity"]) == ["pressure_gpa", "temperature_k", "volume_ratio"]
    assert record["validity"]["volume_ratio"] == [0.8, 1.0]
    assert any("V/V0 [0.8, 1.0]" in line for line in plan.shown)
    assert plan.revision["reverse"][-1] == {
        "op": "set",
        "record": identifier,
        "path": ["validity"],
        "before_present": True,
        "before": {"pressure_gpa": request["changes"][0]["value"]},
        "after_present": False,
        "after": None,
    }


# Text revisions and undo ----------------------------------------------------


def _text_change(root, material, identifier, field, value):
    record = next(r for r in _records(root, material) if r["identifier"] == identifier)
    current = record.get(field) if field == "notes" else None
    batches = {
        material: {identifier: {"before": {field: current}, "after": {field: value}}}
    }
    plan = plan_record_text(batches, {}, root=root)
    assert not plan.refusals, plan.refusals
    apply_record_text(plan, "2026-11-20", root)


def _check_text_change(root, material, identifier, note):
    plan = plan_check_text({material: {identifier: {"source_note": note}}}, root=root)
    assert not plan.refusals, plan.refusals
    apply_check_text(plan, root)


def test_text_then_content_then_text_then_undo_all(repo):
    original = _tree(repo)
    sidecar = json.loads(
        (repo / f"peritheos/data/audits/{SIDERITE}.audit.json").read_bytes()
    )
    # A record whose notes already have a stored original, so returning to
    # the earlier text changes neither the stored original nor its date.
    first = next(
        r["identifier"]
        for r in _records(repo, SIDERITE)
        if "notes"
        in sidecar["records"].get(r["identifier"], {}).get("superseded_record_text", {})
        and r.get("notes")
    )
    earlier = next(r for r in _records(repo, SIDERITE) if r["identifier"] == first)[
        "notes"
    ]
    _text_change(repo, SIDERITE, first, "notes", "Rewritten before a content revision.")
    request = add_request(repo, "t-c1")
    added = request["record"]["identifier"]
    apply(repo, request)
    _check_text_change(repo, SIDERITE, added, "Checked against Table 1 of the paper.")
    _text_change(repo, SIDERITE, added, "notes", "Rewritten note of the added record.")
    _text_change(
        repo, SIDERITE, first, "notes", "Rewritten after the content revision."
    )
    assert_history(repo, [SIDERITE])
    revision = read_ledger(repo)["revisions"][-1]
    # The pre-split reference at each stage.
    binding = json.loads((repo / RECEIPT_PATH).read_bytes())["materials"][SIDERITE]
    from peritheos._eosmat_format import format_eosmat

    reference = pre_split_bytes(SIDERITE, root=repo)
    assert _sha(reference) == revision["reference_sha256"]["after"]
    document = json.loads(reference)
    apply_operations(document["eos_records"], revision["reverse"], "reference")
    reference = format_eosmat(document, layout=LAYOUTS[binding.get("layout")]).encode()
    assert _sha(reference) == revision["reference_sha256"]["before"]
    assert reference == pre_split_bytes(SIDERITE, root=ROOT)
    # Undo goes through the later text revisions; they stay on other records.
    plan = undo(repo, "t-c1")
    assert any("later text revisions" in line for line in plan.shown)
    assert added not in _identifiers(repo)
    assert_history(repo, [])
    _text_change(repo, SIDERITE, first, "notes", earlier)
    # Five rewording runs, and the undo's entry binding the removed record's
    # reworded fields as absent.
    assert_tree_but_text_ledger(repo, original, [SIDERITE] * 6)


def test_undo_keeps_a_later_notes_rewrite_of_a_record_whose_row_changed(repo):
    """A changed comparison rewrites the refit row; a later notes rewrite only
    touches the row's text copy, so undo goes through and keeps it."""
    material, identifier = "qandilite", "qandilite_lv_2016_bm3"
    record = next(r for r in _records(repo, material) if r["identifier"] == identifier)
    error = record["parameters"]["K0"]["error"]
    request = set_request(
        "t-row",
        material,
        [change(identifier, ["parameters", "K0", "error"], error, None)],
    )
    try:
        tool.plan_revision(request, repo, derived=False)
    except tool.Refused as refusal:
        assert refusal.reason == "check_change"
        request[tool.ACKNOWLEDGE] = json.loads(
            refusal.detail.split("changes ", 1)[1].split("; the request", 1)[0]
        )
    apply(repo, request)
    assert identifier in read_ledger(repo)["revisions"][-1]["refit_rows"]
    _text_change(repo, material, identifier, "notes", "Rewritten after the revision.")
    plan = undo(repo, "t-row")
    assert any("later text revisions" in line for line in plan.shown)
    record = next(r for r in _records(repo, material) if r["identifier"] == identifier)
    assert record["notes"] == "Rewritten after the revision."
    assert record["parameters"]["K0"]["error"] == error
    rows = {
        r["record_identifier"]: r
        for r in json.loads((repo / tool.REFITS).read_bytes())["records"]
    }
    original = {
        r["record_identifier"]: r
        for r in json.loads((ROOT / tool.REFITS).read_bytes())["records"]
    }
    assert rows[identifier]["source_notes"] == "Rewritten after the revision."
    assert tool._without_text(rows[identifier]) == tool._without_text(
        original[identifier]
    )
    assert_history(repo, [])


# Tampering ------------------------------------------------------------------


def _build_once(tmp_path_factory, name, build) -> Path:
    """Build a read-only tree once per test run, also across parallel workers.

    Without workers the tree is simply built. With pytest-xdist the workers
    share the parent of their base temporary directories: the worker that
    creates the directory builds the tree and the others wait for its marker.
    """
    if not os.environ.get("PYTEST_XDIST_WORKER"):
        root = tmp_path_factory.mktemp(name) / "repo"
        build(root)
        return root
    shared = tmp_path_factory.getbasetemp().parent / name
    root = shared / "repo"
    try:
        shared.mkdir()
    except FileExistsError:
        deadline = time.monotonic() + 1800
        while not (shared / "done").exists():
            if (shared / "failed").exists():
                pytest.fail(f"another worker failed to build the shared {name} tree")
            if time.monotonic() > deadline:
                pytest.fail(f"timed out waiting for the shared {name} tree")
            time.sleep(0.5)
        return root
    try:
        build(root)
    except BaseException:
        (shared / "failed").touch()
        raise
    (shared / "done").touch()
    return root


@pytest.fixture(scope="module")
def revised(tmp_path_factory):
    """A copy with two revisions of siderite: an added record, then a field of it.

    Tests read it or copy it; none may write into it.
    """
    return _build_once(tmp_path_factory, "revised", _build_revised)


def _build_revised(root: Path) -> None:
    _copy(root)
    saved = catalog_revisions.ROOT
    catalog_revisions.ROOT = root
    try:
        request = add_request(root, "t-c1")
        apply(root, request)
        added = request["record"]["identifier"]
        apply(
            root,
            set_request(
                "t-c2",
                SIDERITE,
                [change(added, ["parameter_error_confidence"], None, ONE_SIGMA)],
            ),
        )
    finally:
        catalog_revisions.ROOT = saved


@pytest.mark.parametrize(
    "edit",
    [
        "reverse_value",
        "consistent_value",
        "hash",
        "metadata_of_latest",
        "reorder",
        "delete_first",
        "delete_last",
        # Every stored hash of the latest revision is covered by its digest.
        ("files", 0, "before"),
        ("files", 1, "after"),
        ("document_sha256", "before"),
        ("scientific", "catalog_before"),
        ("scientific", "catalog_after"),
        ("policy", "material_sha256", "before"),
        ("policy", "catalog_scientific_sha256", "after"),
        ("written_files",),
        ("split_binding", "before", "after_record_sha256"),
        ("refit_rows",),
    ],
)
def test_a_tampered_ledger_is_detected_everywhere(revised, tmp_path, monkeypatch, edit):
    root = tmp_path / "repo"
    shutil.copytree(revised, root)
    monkeypatch.setattr(catalog_revisions, "ROOT", root)
    snapshot = scientific_snapshot(root)
    ledger = json.loads((root / LEDGER).read_bytes())
    revisions = ledger["revisions"]
    # The fixture's two revisions are the last two, whatever came before.
    first, second = len(revisions) - 2, len(revisions) - 1
    if edit == "reverse_value":
        revisions[second]["reverse"][0]["after"] = 0.95
    elif edit == "consistent_value":
        revisions[second]["forward"][0]["before"] = 0.95
        revisions[second]["reverse"][0]["after"] = 0.95
        revisions[second]["content_sha256"] = catalog_revisions.content_sha256(
            revisions[second]
        )
    elif edit == "hash":
        revisions[first]["reference_sha256"]["after"] = "0" * 64
    elif edit == "metadata_of_latest":
        revisions[second]["decided_by"] = "Someone else"
    elif edit == "reorder":
        revisions[first], revisions[second] = revisions[second], revisions[first]
    elif edit == "delete_first":
        del revisions[first]
    elif edit == "delete_last":
        del revisions[second]
    else:
        node = revisions[second]
        for key in edit[:-1]:
            node = node[list(node)[key]] if isinstance(key, int) else node[key]
        last = edit[-1]
        if last in ("written_files", "refit_rows"):
            node[last] = (
                []
                if last == "written_files"
                else {"tampered": {"before": None, "after": None}}
            )
        else:
            node[last] = "0" * 64
    (root / LEDGER).write_bytes(catalog_revisions.ledger_text(ledger).encode("utf-8"))
    assert verify_ledger(root)
    assert tool.main(["--verify"], root=root) == 1
    with pytest.raises(ValueError):
        verify_catalog(root)
    with pytest.raises(ValueError):
        prior_material_bytes(SIDERITE, root=root)
    from scripts.review_eos_structure_rights import build_review as review

    if edit not in ("hash", "delete_first"):  # the latest revision changed
        with pytest.raises(ValueError):
            review(root)
    if isinstance(edit, str) and edit not in ("hash", "metadata_of_latest"):
        with pytest.raises((ValueError, AssertionError)):
            assert_snapshot_lineage(snapshot, GARNET["scientific_sha256_before"])


def test_only_the_latest_revision_of_a_material_is_undone(revised):
    first = read_ledger(revised)["revisions"][-2]["id"]
    with pytest.raises(tool.Refused, match="out_of_order"):
        tool.plan_undo(first, revised)


def test_a_binding_without_its_ledger_fails_every_verify(
    revised, tmp_path, monkeypatch
):
    root = tmp_path / "repo"
    shutil.copytree(revised, root)
    monkeypatch.setattr(catalog_revisions, "ROOT", root)
    for content in (
        catalog_revisions.ledger_text(catalog_revisions.empty_ledger()),
        None,
    ):
        if content is None:
            (root / LEDGER).unlink()
        else:
            (root / LEDGER).write_bytes(content.encode("utf-8"))
        message = "names a catalog revision"
        with pytest.raises(ValueError, match=message):
            verify_catalog(root)
        assert any(message in f for f in verify_check_text(root)[1])
        if HAS_TEXT_BASE:
            assert any(message in f for f in record_text_failures(root))
        with pytest.raises(ValueError, match=message):
            build_review(root)


def test_a_change_no_revision_accounts_for_still_fails(revised, tmp_path, monkeypatch):
    root = tmp_path / "repo"
    shutil.copytree(revised, root)
    monkeypatch.setattr(catalog_revisions, "ROOT", root)
    snapshot = scientific_snapshot(root)
    for document in snapshot["documents"]:
        if document["identifier"] == SIDERITE:
            document["eos_records"][0]["parameters"]["K0"]["value"] += 1
    with pytest.raises(ValueError, match="snapshot changed"):
        assert_snapshot_lineage(snapshot, GARNET["scientific_sha256_before"])
    # A material no revision touches: its change fails the lineage hash.
    revised_materials = {r["material"] for r in read_ledger(root)["revisions"]}
    snapshot = scientific_snapshot(root)
    unrevised = next(
        d["identifier"]
        for d in snapshot["documents"]
        if d["identifier"] not in revised_materials
        and "K0" in d["eos_records"][0]["parameters"]
    )
    for document in snapshot["documents"]:
        if document["identifier"] == unrevised:
            document["eos_records"][0]["parameters"]["K0"]["value"] += 1
    with pytest.raises(AssertionError):
        assert_snapshot_lineage(snapshot, GARNET["scientific_sha256_before"])
    path = root / f"peritheos/data/materials/{SIDERITE}.eosmat"
    path.write_bytes(path.read_bytes().replace(b'"value": 120.0', b'"value": 121.0', 1))
    with pytest.raises(ValueError, match="record file changed"):
        prior_material_bytes(SIDERITE, root=root)


def test_a_hand_edited_added_record_text_is_caught(revised, tmp_path, monkeypatch):
    root = tmp_path / "repo"
    shutil.copytree(revised, root)
    monkeypatch.setattr(catalog_revisions, "ROOT", root)
    added = _records(root, SIDERITE)[-1]["identifier"]
    _text_change(root, SIDERITE, added, "notes", "Rewritten note of the added record.")
    assert record_text_failures(root) == []
    path = root / f"peritheos/data/materials/{SIDERITE}.eosmat"
    path.write_bytes(
        path.read_bytes().replace(
            b"Rewritten note of the added record.", b"Silently edited note."
        )
    )
    receipt = json.loads((root / RECEIPT_PATH).read_bytes())
    receipt["materials"][SIDERITE]["after_record_sha256"] = _sha(path.read_bytes())
    (root / RECEIPT_PATH).write_bytes(
        (json.dumps(receipt, indent=2, ensure_ascii=False) + "\n").encode("utf-8")
    )
    if HAS_TEXT_BASE:
        failures = record_text_failures(root)
        assert any("differ in docs/data/primary-eos-refits.json" in f for f in failures)


# Refusals ---------------------------------------------------------------------


@pytest.mark.parametrize(
    ("path", "value", "reason"),
    [
        (["model"], "BM3", "protected_field"),
        (["validity"], {"pressure_range_gpa": [0, 1]}, "protected_field"),
        # record_kind only becomes refit (see the refit tests below).
        (["record_kind"], "diagnostic", "value"),
        (["evidence", "parameter_provenance"], {}, "protected_field"),
        (["frobnicate"], 1, "protected_field"),
        (["aliases"], ["mgo_b1_tange_2009_vinet"], "protected_field"),
        (["catalog_access"], "explicit_selection", "protected_field"),
        (["fit_datasets"], [], "protected_field"),
        (["reference"], "x", "protected_field"),
        (["determination_method"], "theoretical", "protected_field"),
        (["label"], "x", "protected_field"),
        (["notes"], "x", "protected_field"),
        (["validity", "notes"], ["x"], "protected_field"),
        (["thermal", "model"], "MGD", "protected_field"),
        (["parameters", "Q", "error"], 1.0, "protected_field"),
        # A published coefficient is never replaced by a revision.
        (["parameters", "K0", "value"], 176.797, "published_value"),
        (["parameters", "K0_prime", "value"], 5.148, "published_value"),
        (["thermal", "parameters", "Tr", "value"], 298.0, "published_value"),
        (["parameters", "K0", "error"], -1, "value"),
        (["parameter_error_confidence"], 1.5, "value"),
        # The convention text is settable only where a record carries it.
        (["parameter_uncertainty_convention"], "1 sigma.", "protected_field"),
        (["experimental_pressure_range_gpa"], [5, 1], "range"),
    ],
)
def test_set_fields_refuses_paths_outside_the_allow_list(pristine, path, value, reason):
    record = _records(pristine, "qandilite")[0]
    try:
        expected = catalog_revisions.read_path(record, path)
    except ValueError:
        expected = catalog_revisions.ABSENT
    request = set_request(
        "t", "qandilite", [change(record["identifier"], path, expected, value)]
    )
    with pytest.raises(tool.Refused, match=reason) as refusal:
        tool.plan_revision(request, pristine, derived=False)
    if reason == "protected_field" and path[0] not in ("label", "notes", "validity"):
        assert "settable:" in str(refusal.value)


# record_kind refit and fit_provenance ----------------------------------------

# Candidates are found at run time: a curated revision may make any particular
# record a refit, after which it no longer serves as an example.


def _saved_rows(root: Path) -> dict[str, dict]:
    rows = json.loads((root / tool.REFITS).read_bytes())["records"]
    return {r["record_identifier"]: r for r in rows}


def _merged(root: Path, material: str) -> tuple[dict, dict[str, dict]]:
    document = json.loads(
        (root / f"peritheos/data/materials/{material}.eosmat").read_bytes()
    )
    sidecar = json.loads(
        (root / f"peritheos/data/audits/{material}.audit.json").read_bytes()
    )
    merged = merge_audit(document, sidecar)
    return document, {r["identifier"]: r for r in merged["eos_records"]}


def _split_matches(record: dict) -> bool:
    """Whether a record's fit_provenance lists exactly its free/fixed split."""
    provenance = record["evidence"]["fit_provenance"]
    items = tool._parameter_items(record)
    free = {n for n, i in items.items() if not i.get("fixed")}
    fixed = {n for n, i in items.items() if i.get("fixed")}
    return tool._bare_names(provenance.get("refined_parameters")) == free and (
        "fixed_parameters" not in provenance
        or tool._bare_names(provenance["fixed_parameters"]) == fixed
    )


def published_candidate(
    root: Path, statuses: tuple[str, ...], *, with_provenance: bool
) -> tuple[str, dict]:
    """A published record whose saved row has one of ``statuses``.

    ``with_provenance``: it already carries a fit_provenance that lists its
    free/fixed split; otherwise it has none. Small materials first.
    """
    rows = _saved_rows(root)
    paths = sorted(
        (root / "peritheos/data/materials").glob("*.eosmat"),
        key=lambda p: p.stat().st_size,
    )
    for path in paths:
        _, records = _merged(root, path.stem)
        for identifier, record in records.items():
            has = "fit_provenance" in record.get("evidence", {})
            if (
                record.get("record_kind", "published") == "published"
                and (rows.get(identifier) or {}).get("status") in statuses
                and has == with_provenance
                and (not has or _split_matches(record))
            ):
                return path.stem, record
    raise AssertionError(f"no published record with a {statuses} row")


def refit_request(revision, material, record, value=None) -> dict:
    identifier = record["identifier"]
    kind = record.get("record_kind", catalog_revisions.ABSENT)
    changes = [change(identifier, ["record_kind"], kind, "refit")]
    if value is not None:
        changes.append(
            change(
                identifier, tool.FIT_PROVENANCE_PATH, catalog_revisions.ABSENT, value
            )
        )
    return set_request(revision, material, changes)


def test_a_published_fit_with_a_reproducing_refit_is_not_made_a_refit(pristine):
    """A published record whose parity refit reproduces its coefficients only
    within a similarity criterion, and whose sidecar cites the paper, keeps
    its kind: nothing shows the stored coefficients are a Peritheos fit."""
    material, record = published_candidate(pristine, ("parity",), with_provenance=True)
    refusal = _refused(pristine, refit_request("t", material, record), "not_a_refit")
    assert "Peritheos fit" in str(refusal) or "reproduce the stored" in str(refusal)


def test_a_refit_needs_rows_that_prove_the_stored_coefficients():
    """Each check of a record made a refit, on its fresh row."""

    def record(provenance_text="Peritheos refit of Table 1", k0=160.0):
        return {
            "identifier": "x",
            "parameters": {"V0": {"value": 74.7, "fixed": True}, "K0": {"value": k0}},
            "evidence": {
                "fit_provenance": {"dataset": "d"},
                "parameter_provenance": {"K0": provenance_text},
                "scientific_validation": {
                    "primary_data_check": {"dataset_identifiers": ["d"]}
                },
            },
        }

    def row(**changes):
        return {
            "status": "parity",
            "dataset_identifiers": ["d"],
            "parameters": [{"parameter": "K0", "published": 160.0, "refit": 160.0001}],
            **changes,
        }

    def check(source, fresh):
        tool._check_refit_rows(
            tool.RefitChecks(made=["x"]), {"eos_records": [source]}, {"x": fresh}
        )

    check(record(), row())  # 6e-7 relative: the stored values are the refit
    for source, fresh, words in (
        (record(), row(status="not_refittable"), "not a refit of observations"),
        (record(), row(dataset_identifiers=["e"]), "is not both"),
        (record("Table 2 of the paper"), row(), "Peritheos fit"),
        # Within a similarity criterion, not the same fit.
        (record(k0=161.0), row(), "does not reproduce the stored"),
        (record(), row(parameters=[]), "does not reproduce the stored"),
    ):
        with pytest.raises(tool.Refused, match="not_a_refit") as refusal:
            check(source, fresh)
        assert words in str(refusal.value)


def test_an_added_provenance_states_only_what_the_files_back(pristine):
    material, record = published_candidate(pristine, ("parity",), with_provenance=False)
    identifier = record["identifier"]
    dataset = _saved_rows(pristine)[identifier]["dataset_identifiers"][0]
    items = tool._parameter_items(record)
    value = {
        "dataset": dataset,
        "refined_parameters": [n for n, i in items.items() if not i.get("fixed")],
        "fixed_parameters": [n for n, i in items.items() if i.get("fixed")],
    }
    # A refit needs a provenance; a provenance needs a refit.
    _refused(pristine, refit_request("t", material, record), "fit_provenance")
    only = set_request(
        "t",
        material,
        [change(identifier, tool.FIT_PROVENANCE_PATH, catalog_revisions.ABSENT, value)],
    )
    _refused(pristine, only, "fit_provenance")
    for wrong in (
        {**value, "dataset": "no_such_dataset"},
        {**value, "refined_parameters": [*value["refined_parameters"], "Q"]},
        {**value, "fixed_parameters": [*value["fixed_parameters"], "Q"]},
        # Nothing in the files records software, weights or free text.
        {**value, "software": {"name": "Peritheos", "version": "0"}},
        {**value, "weights": "equal"},
        {**value, "selection": "all rows"},
        {**value, "selection": {"rows": 3}},
        {"objective": "pressure_residuals"},
        "text",
    ):
        _refused(
            pristine, refit_request("t", material, record, wrong), "fit_provenance"
        )
    # The backed keys alone do not satisfy the EOSMAT schema, which requires
    # software and statistics: such a provenance cannot be added.
    refusal = _refused(pristine, refit_request("t", material, record, value), "invalid")
    assert "schema" in str(refusal)


def test_record_kind_only_becomes_refit_from_published(pristine):
    material, record = published_candidate(pristine, ("parity",), with_provenance=True)
    identifier = record["identifier"]
    kind = record.get("record_kind", catalog_revisions.ABSENT)
    for target in ("diagnostic", "published", "derived"):
        request = set_request(
            "t", material, [change(identifier, ["record_kind"], kind, target)]
        )
        _refused(pristine, request, "value")
    removal = {
        "record": identifier,
        "path": ["record_kind"],
        "expected": "refit",
        "remove": True,
    }
    _refused(pristine, set_request("t", material, [removal]), "value")
    # A derived record stays derived (docs/hugoniots.md).
    for path in sorted((pristine / "peritheos/data/materials").glob("*.eosmat")):
        derived = [
            r
            for r in _records(pristine, path.stem)
            if r.get("record_kind") == "derived"
        ]
        if derived:
            request = set_request(
                "t",
                path.stem,
                [change(derived[0]["identifier"], ["record_kind"], "derived", "refit")],
            )
            _refused(pristine, request, "value")
            break
    else:
        raise AssertionError("no derived record")


def test_an_existing_fit_provenance_is_not_replaced(pristine):
    material, record = published_candidate(pristine, ("parity",), with_provenance=True)
    current = record["evidence"]["fit_provenance"]
    request = set_request(
        "t",
        material,
        [
            change(
                record["identifier"],
                tool.FIT_PROVENANCE_PATH,
                current,
                {**current, "objective": "other"},
            )
        ],
    )
    _refused(pristine, request, "protected_field")


def test_a_first_stage_provenance_list_matches_the_fixed_flags():
    """refined_parameters are the final-stage free coefficients; a first-stage
    list names coefficients the record holds fixed, and with fixed_parameters
    gives every fixed one."""
    document = {"datasets": [{"identifier": "d"}]}

    def record(provenance):
        return {
            "parameters": {
                "V0": {"value": 1.0, "fixed": True},
                "K0": {"value": 2.0, "fixed": True},
                "q": {"value": 3.0},
            },
            "evidence": {"fit_provenance": {"dataset": "d", **provenance}},
        }

    tool._check_fit_provenance(
        record(
            {
                "refined_parameters": ["q"],
                "first_stage_refined_parameters": ["K0"],
                "fixed_parameters": ["V0"],
            }
        ),
        document,
        "x",
    )
    for wrong in (
        # The provenance still lists K0 as refined in the final regression.
        {"refined_parameters": ["K0", "q"], "fixed_parameters": ["V0"]},
        # K0 is neither listed as first-stage nor as fixed throughout.
        {"refined_parameters": ["q"], "fixed_parameters": ["V0"]},
        # A first-stage coefficient the record does not hold fixed.
        {"refined_parameters": ["q"], "first_stage_refined_parameters": ["q"]},
        # Listed both as fixed throughout and as first-stage.
        {
            "refined_parameters": ["q"],
            "first_stage_refined_parameters": ["K0"],
            "fixed_parameters": ["V0", "K0"],
        },
    ):
        with pytest.raises(tool.Refused, match="fit_provenance"):
            tool._check_fit_provenance(record(wrong), document, "x")


def test_convention_text_is_settable_where_a_record_carries_it(pristine):
    material = "ferrous_ringwoodite"
    path = ["parameter_uncertainty_convention"]
    record = next(r for r in _records(pristine, material) if path[0] in r)

    def request(value):
        return set_request(
            "t", material, [change(record["identifier"], path, record[path[0]], value)]
        )

    tool.plan_revision(
        request("Printed error; level not stated."), pristine, derived=False
    )
    with pytest.raises(tool.Refused, match="value"):
        tool.plan_revision(request("  "), pristine, derived=False)


def _covariance_record(root: Path) -> tuple[str, dict]:
    """A record whose covariance names free parameters (picked at run time)."""
    for path in sorted((root / "peritheos/data/materials").glob("*.eosmat")):
        for record in json.loads(path.read_bytes())["eos_records"]:
            covariance = record.get("parameter_covariance")
            if (
                isinstance(covariance, dict)
                and len(covariance.get("parameter_order", [])) == 2
                and all(
                    n in record["parameters"] for n in covariance["parameter_order"]
                )
                and not record.get("thermal")
            ):
                return path.stem, record
    raise AssertionError("no record with a two-parameter covariance")


@pytest.mark.parametrize(
    ("edit", "reason"),
    [
        (lambda c: c.update(parameter_order=["K0", "Q"]), "not a parameter"),
        (lambda c: c.update(matrix=[[1.0, 0.0]]), "must be 2x2"),
        (lambda c: c.update(matrix=[[1.0, 0.5], [0.4, 1.0]]), "not symmetric"),
        (lambda c: c.update(matrix=[[1.0, 2.0], [2.0, 1.0]]), "positive semidefinite"),
        (lambda c: c.update(matrix=[[1.0, "x"], ["x", 1.0]]), "finite numbers"),
    ],
)
def test_a_covariance_is_checked_before_staging(pristine, edit, reason):
    material, record = _covariance_record(pristine)
    covariance = copy.deepcopy(record["parameter_covariance"])
    edit(covariance)
    request = set_request(
        "t",
        material,
        [
            change(
                record["identifier"],
                ["parameter_covariance"],
                record["parameter_covariance"],
                covariance,
            )
        ],
    )
    with pytest.raises(tool.Refused, match=reason):
        tool.plan_revision(request, pristine, derived=False)


def test_fixing_a_covariance_parameter_is_refused(pristine):
    material, record = _covariance_record(pristine)
    name = record["parameter_covariance"]["parameter_order"][0]
    current = record["parameters"][name].get("fixed", catalog_revisions.ABSENT)
    request = set_request(
        "t",
        material,
        [change(record["identifier"], ["parameters", name, "fixed"], current, True)],
    )
    with pytest.raises(tool.Refused, match="is fixed, not a free parameter"):
        tool.plan_revision(request, pristine, derived=False)


@pytest.mark.parametrize(
    ("path", "value", "reason"),
    [
        pytest.param(
            ["experimental_pressure_range_gpa"], [0, 3000], "outside", marks=LEGACY_FORM
        ),
        pytest.param(
            ["experimental_pressure_range_gpa"],
            [0, float("inf")],
            "finite numbers",
            marks=LEGACY_FORM,
        ),
        pytest.param(
            ["experimental_temperature_range_k"], [0, 300], "outside", marks=LEGACY_FORM
        ),
        pytest.param(
            ["pressure_range_status"],
            "approximately",
            "is not one of",
            marks=LEGACY_FORM,
        ),
        (["parameters", "K0", "error"], float("nan"), "value"),
        # An isothermal record in the single-range form states no temperature
        # range for temperature_ref to leave.
        pytest.param(
            ["temperature_ref"],
            310.0,
            "outside the stated temperature range",
            marks=LEGACY_FORM,
        ),
    ],
)
def test_ranges_and_values_are_validated(pristine, path, value, reason):
    record = _records(pristine, "qandilite")[0]
    try:
        expected = catalog_revisions.read_path(record, path)
    except ValueError:
        expected = catalog_revisions.ABSENT
    request = set_request(
        "t", "qandilite", [change(record["identifier"], path, expected, value)]
    )
    with pytest.raises(tool.Refused, match=reason):
        tool.plan_revision(request, pristine, derived=False)


@SINGLE_FORM
@pytest.mark.parametrize(
    ("bound", "value", "reason"),
    [
        ("pressure_gpa", [0, 3000], "outside"),
        ("pressure_gpa", [0, float("inf")], "finite numbers"),
        ("temperature_k", [0, 300], "outside"),
        # A thermal range must contain temperature_ref.
        ("temperature_k", "above_reference", "outside validity.temperature_k"),
    ],
)
def test_single_form_ranges_are_validated(pristine, bound, value, reason):
    material, record = _single_form_record(
        pristine,
        lambda r: "thermal" in r and "temperature_k" in (r.get("validity") or {}),
    )
    current = record["validity"][bound] if bound in record["validity"] else ABSENT
    if value == "above_reference":
        value = [record["temperature_ref"] + 100.0, record["temperature_ref"] + 500.0]
    request = set_request(
        "t",
        material,
        [change(record["identifier"], ["validity", bound], current, value)],
    )
    with pytest.raises(tool.Refused, match=reason):
        tool.plan_revision(request, pristine, derived=False)


def test_an_added_record_is_validated_like_a_change(pristine):
    cases = [
        (
            add_request,
            lambda r: r.update(temperature_ref=298.0),
            "differs from thermal Tr",
        ),
        (
            add_request,
            lambda r: r["parameters"]["K0"].update(error=-2.0),
            "error must be",
        ),
        (
            single_range_add_request,
            lambda r: r["validity"].update(pressure_gpa=[0.0, 5000.0]),
            "outside",
        ),
        (
            single_range_add_request,
            lambda r: r["validity"].update(pressure_basis="roughly"),
            "one of",
        ),
    ]
    if not _is_migrated(pristine, SIDERITE):
        cases += [
            (
                legacy_add_request,
                lambda r: r.update(experimental_pressure_range_gpa=[0.0, 5000.0]),
                "outside",
            ),
            (
                legacy_add_request,
                lambda r: r.update(pressure_range_status="roughly"),
                "is not one of",
            ),
        ]
    for build, edit, reason in cases:
        request = build(pristine)
        edit(request["record"])
        with pytest.raises(tool.Refused, match=reason):
            tool.plan_revision(request, pristine, derived=False)


def single_range_add_request(root: Path, revision: str = "t-add-single") -> dict:
    """:func:`legacy_add_request` with its range in the single-range form."""
    request = legacy_add_request(root, revision)
    record = request["record"]
    pressure = record.pop("experimental_pressure_range_gpa")
    temperature = record.pop("experimental_temperature_range_k")
    record["validity"] = {
        "pressure_gpa": pressure,
        "temperature_k": temperature,
        "pressure_basis": "reported_exactly",
    }
    record["range_evidence"] = {"data_pressure_gpa": pressure}
    return request


def test_add_record_takes_the_single_range_form_and_undoes_exactly(repo):
    before = _tree(repo)
    request = single_range_add_request(repo)
    identifier = request["record"]["identifier"]
    apply(repo, request)
    assert_history(repo, [SIDERITE])
    record = _record(repo, SIDERITE, identifier)
    assert record["validity"] == request["record"]["validity"]
    assert not set(RANGE_FIELDS.values()) & set(record)
    assert "range_evidence" not in record
    sidecar = json.loads(
        (repo / f"peritheos/data/audits/{SIDERITE}.audit.json").read_bytes()
    )
    assert sidecar["records"][identifier]["range_evidence"] == {
        "data_pressure_gpa": [0.0, 33.01]
    }
    undo(repo, request["id"])
    assert _tree(repo) == before


@pytest.mark.parametrize(
    ("edit", "reason"),
    [
        # Mixed forms.
        (
            lambda r: r.update(experimental_pressure_range_gpa=[0.0, 33.01]),
            "mixed range forms|mixed_range_forms",
        ),
        (
            lambda r: (
                r.pop("range_evidence"),
                r["validity"].pop("pressure_basis"),
                r.update(pressure_range_status="reported_exactly"),
            ),
            "legacy range form needs|mixed_range_forms",
        ),
        # No range stated.
        (lambda r: r["validity"].pop("pressure_gpa"), "states its range"),
        (lambda r: r.pop("validity"), "states its range"),
        # Temperature rules of the single-range form.
        (lambda r: r["validity"].update(temperature_k=[400.0, 1673.0]), "outside"),
        (
            lambda r: (
                r.pop("thermal"),
                r["validity"].update(temperature_k=[300.0, 300.0]),
            ),
            "accepts only temperature_ref",
        ),
    ],
)
def test_a_single_range_record_is_refused_where_its_range_is_unclear(
    pristine, edit, reason
):
    request = single_range_add_request(pristine)
    edit(request["record"])
    with pytest.raises(tool.Refused, match=reason):
        tool.plan_revision(request, pristine, derived=False)


#: A thermal record whose validity the single-range migration creates from
#: its legacy ranges, with pressure_range_status moving into validity.
CREATED = ("thorianite", "thorianite_chidester_2018_bm3_linear_thermal")


def _migrated(root: Path, material: str) -> None:
    """Run the single-range migration on one material of a repository copy."""
    from scripts.migrate_single_range import migrate

    if _is_migrated(root, material):
        return  # the bundled catalog is already migrated
    report = migrate(root, materials=[material], generators=False)
    assert report["migrated_materials"] == [material]


def test_a_migrated_material_keeps_one_range_form(repo):
    material, identifier = CREATED
    _migrated(repo, material)
    validity = _record(repo, material, identifier)["validity"]
    # A legacy range field would mix the two forms in one bundled file.
    legacy = set_request(
        "t-mixed",
        material,
        [
            change(
                identifier,
                ["experimental_pressure_range_gpa"],
                ABSENT,
                validity["pressure_gpa"],
            )
        ],
    )
    with pytest.raises(tool.Refused, match="mixed_range_forms"):
        tool.plan_revision(legacy, repo, derived=False)
    added = legacy_add_request(repo)
    added["material"] = material
    with pytest.raises(tool.Refused, match="mixed_range_forms"):
        tool.plan_revision(added, repo, derived=False)


def _evidence(root: Path, material: str, identifier: str) -> dict:
    sidecar = json.loads(
        (root / f"peritheos/data/audits/{material}.audit.json").read_bytes()
    )
    return sidecar["records"][identifier].get("range_evidence", {})


def _v3(root: Path, material: str, identifier: str) -> dict:
    """The record's entry in the v3 export of the material document."""
    from peritheos.eosmat import convert_eosmat

    document = merge_audit(
        json.loads((root / f"peritheos/data/materials/{material}.eosmat").read_bytes()),
        json.loads(
            (root / f"peritheos/data/audits/{material}.audit.json").read_bytes()
        ),
    )
    exported = convert_eosmat(document, version=3, legacy_uncertainty_units=False)
    return next(r for r in exported["eos_records"] if r["identifier"] == identifier)


def _single_range_entry(root: Path, material: str, identifier: str) -> dict:
    binding = json.loads((root / RECEIPT_PATH).read_bytes())["materials"][material]
    index = [r["identifier"] for r in _records(root, material)].index(identifier)
    return dict(binding["single_range"])[index]


def test_a_bound_of_a_migration_created_validity_is_revised_and_undone(repo):
    material, identifier = CREATED
    _migrated(repo, material)
    validity = _record(repo, material, identifier)["validity"]
    assert _single_range_entry(repo, material, identifier) == {"created": True}
    assert _evidence(repo, material, identifier)["legacy_validity"] == {"created": True}
    reference = json.loads(pre_split_bytes(material, root=repo))
    original = next(
        r for r in reference["eos_records"] if r["identifier"] == identifier
    )
    assert "validity" not in original
    # Before any revision the v3 export is the record before the migration.
    assert "validity" not in _v3(repo, material, identifier)
    before = _tree(repo)
    pressure = [validity["pressure_gpa"][0], validity["pressure_gpa"][1] + 2]
    request = set_request(
        "t-created",
        material,
        [
            change(
                identifier,
                ["validity", "pressure_gpa"],
                validity["pressure_gpa"],
                pressure,
            ),
            change(identifier, ["validity", "volume_ratio"], ABSENT, [0.8, 1.0]),
        ],
    )
    apply(repo, request)
    assert_history(repo, [material])
    # Recovery keeps the revised object whole.
    assert _single_range_entry(repo, material, identifier) == {}
    revised = next(
        r
        for r in json.loads(pre_split_bytes(material, root=repo))["eos_records"]
        if r["identifier"] == identifier
    )
    # The reference states the record file's enforced range; its legacy
    # fields keep their values.
    assert revised["validity"] == {
        "pressure_gpa": pressure,
        "temperature_k": validity["temperature_k"],
        "volume_ratio": [0.8, 1.0],
    }
    assert {k: v for k, v in revised.items() if k != "validity"} == original
    # pressure_basis now describes the data span, not the revised bound.
    assert "pressure_basis" not in _record(repo, material, identifier)["validity"]
    sidecar = json.loads(
        (repo / f"peritheos/data/audits/{material}.audit.json").read_bytes()
    )
    evidence = sidecar["records"][identifier]["range_evidence"]
    assert evidence["pressure_basis"] == validity["pressure_basis"]
    assert evidence["data_pressure_gpa"] == validity["pressure_gpa"]
    # The export bookkeeping goes with the binding's created flag, so the v3
    # export shows the revised stated range, never the stale data span.
    assert "legacy_validity" not in evidence
    exported = _v3(repo, material, identifier)
    assert exported["validity"] == revised["validity"]
    assert exported["experimental_pressure_range_gpa"] == validity["pressure_gpa"]
    assert exported["pressure_range_status"] == validity["pressure_basis"]
    forward = read_ledger(repo)["revisions"][-1]["forward"]
    assert forward[0]["single_range"] == {"before": {"created": True}, "after": {}}
    assert forward[0]["reference"]["path"] == ["validity"]
    assert [o["path"] for o in forward[1:]] == [
        ["validity", "volume_ratio"],
        ["validity", "pressure_basis"],
        ["range_evidence", "pressure_basis"],
        ["range_evidence", "legacy_validity"],
    ]
    assert all(o["reference"] is None for o in forward[1:])
    # The bound set back to the data span takes pressure_basis back; the
    # object, no longer created, stays in the reference.
    back = set_request(
        "t-created-back",
        material,
        [
            change(
                identifier,
                ["validity", "pressure_gpa"],
                pressure,
                validity["pressure_gpa"],
            )
        ],
    )
    apply(repo, back)
    assert_history(repo, [material])
    assert (
        _record(repo, material, identifier)["validity"]["pressure_basis"]
        == (validity["pressure_basis"])
    )
    assert "single_range" not in read_ledger(repo)["revisions"][-1]["forward"][0]
    undo(repo, "t-created-back")
    undo(repo, "t-created")
    assert _tree(repo) == before


def _spanned_record(root: Path) -> tuple[str, dict]:
    """A record whose stated range no migration created from its data span."""
    rows = _saved_rows(root)
    return _single_form_record(
        root,
        lambda r: (
            r["identifier"] in rows
            and "pressure_basis" in (r.get("validity") or {})
            and "created" not in r.get("range_evidence", {}).get("legacy_validity", {})
            and r["validity"].get("pressure_gpa")
            == r.get("range_evidence", {}).get("data_pressure_gpa")
        ),
    )


def test_a_data_span_is_corrected_with_its_range_and_undone_exactly(repo):
    material, record = _spanned_record(repo)
    identifier = record["identifier"]
    before = _tree(repo)
    low, high = record["validity"]["pressure_gpa"]
    stated, span = [low, high + 1], [low, high + 3]
    request = set_request(
        "t-span",
        material,
        [
            change(identifier, ["validity", "pressure_gpa"], [low, high], stated),
            change(
                identifier, ["range_evidence", "data_pressure_gpa"], [low, high], span
            ),
        ],
    )
    plan = apply(repo, request)
    assert any("range_evidence.data_pressure_gpa: " in line for line in plan.shown)
    evidence = _evidence(repo, material, identifier)
    assert evidence == {
        **record["range_evidence"],
        "data_pressure_gpa": span,
        "pressure_basis": record["validity"]["pressure_basis"],
    }
    assert list(evidence) == [k for k in RANGE_EVIDENCE_FIELDS if k in evidence]
    # The pre-split reference and a v3 export hold it as the legacy range.
    reference = json.loads(pre_split_bytes(material, root=repo))
    legacy = "experimental_pressure_range_gpa"
    assert {r["identifier"]: r for r in reference["eos_records"]}[identifier][
        legacy
    ] == span
    assert _v3(repo, material, identifier)[legacy] == span
    assert _v3(repo, material, identifier)["validity"]["pressure_gpa"] == stated
    assert_history(repo, [material])
    # A later revision may correct the span alone. The enforced range stays,
    # and pressure_basis returns to it once both are equal.
    follow_up = set_request(
        "t-span-alone",
        material,
        [change(identifier, ["range_evidence", "data_pressure_gpa"], span, stated)],
    )
    apply(repo, follow_up)
    assert _record(repo, material, identifier)["validity"] == {
        **record["validity"],
        "pressure_gpa": stated,
    }
    assert "pressure_basis" not in _evidence(repo, material, identifier)
    assert_history(repo, [material])
    undo(repo, "t-span-alone")
    undo(repo, "t-span")
    assert _tree(repo) == before


def test_a_span_behind_a_migration_created_validity_is_corrected_with_it(repo):
    material, identifier = CREATED
    _migrated(repo, material)
    before = _tree(repo)
    validity = _record(repo, material, identifier)["validity"]
    old = validity["pressure_gpa"]
    new = [old[0], old[1] + 2]
    span = change(identifier, ["range_evidence", "data_pressure_gpa"], old, new)
    with pytest.raises(tool.Refused, match="stated_range_unchanged"):
        tool.plan_revision(
            set_request("t-span-only", material, [span]), repo, derived=False
        )
    bound = change(identifier, ["validity", "pressure_gpa"], old, new)
    apply(repo, set_request("t-span-both", material, [bound, span]))
    assert _record(repo, material, identifier)["validity"] == {
        **validity,
        "pressure_gpa": new,
    }
    assert _evidence(repo, material, identifier)["data_pressure_gpa"] == new
    assert _v3(repo, material, identifier)["experimental_pressure_range_gpa"] == new
    assert_history(repo, [material])
    undo(repo, "t-span-both")
    assert _tree(repo) == before


def test_only_an_existing_data_span_is_settable(pristine):
    material, record = _spanned_record(pristine)
    identifier, span = record["identifier"], record["validity"]["pressure_gpa"]
    path = ["range_evidence", "data_pressure_gpa"]
    lacking_material, lacking_record = _single_form_record(
        pristine, lambda r: "data_temperature_k" not in r.get("range_evidence", {})
    )
    cases = [
        (material, change(identifier, path, span, [0, 3000]), "outside"),
        (material, change(identifier, path, span, [2.0, 1.0]), "finite numbers"),
        (material, change(identifier, path, span, span), "no_change"),
        (material, change(identifier, path, [-1.0, 1.0], [0, 1]), "expected_mismatch"),
        (
            material,
            {"record": identifier, "path": path, "expected": span, "remove": True},
            "cannot be removed",
        ),
        (
            material,
            change(identifier, ["range_evidence", "pressure_basis"], ABSENT, "x"),
            "protected_field",
        ),
        (
            material,
            change(
                identifier, ["range_evidence"], record["range_evidence"], {"a": [0, 1]}
            ),
            "protected_field",
        ),
        (
            lacking_material,
            change(
                lacking_record["identifier"],
                ["range_evidence", "data_temperature_k"],
                ABSENT,
                [300.0, 400.0],
            ),
            "does not add one",
        ),
    ]
    for name, item, reason in cases:
        with pytest.raises(tool.Refused, match=reason):
            tool.plan_revision(set_request("t", name, [item]), pristine, derived=False)


def test_a_note_on_a_migration_created_validity_keeps_the_reference(repo):
    material, identifier = CREATED
    _migrated(repo, material)
    reference = pre_split_bytes(material, root=repo)
    note = ["Mechanism test note."]
    plan = plan_record_text(
        {
            material: {
                identifier: {
                    "before": {"validity_notes": None},
                    "after": {"validity_notes": note},
                }
            }
        },
        {},
        root=repo,
    )
    assert not plan.refusals, plan.refusals
    apply_record_text(plan, "2026-11-20", repo)
    assert _record(repo, material, identifier)["validity"]["notes"] == note
    assert pre_split_bytes(material, root=repo) == reference
    assert verify_catalog(repo)
    # A bound revised after the note: the reference gains the object without
    # the note (its stored original is none), and the undo is exact.
    before = _tree(repo)
    validity = _record(repo, material, identifier)["validity"]
    request = set_request(
        "t-created-note",
        material,
        [change(identifier, ["validity", "volume_ratio"], ABSENT, [0.8, 1.0])],
    )
    apply(repo, request)
    assert_history(repo, [material])
    revised = next(
        r
        for r in json.loads(pre_split_bytes(material, root=repo))["eos_records"]
        if r["identifier"] == identifier
    )
    assert revised["validity"] == {
        "pressure_gpa": validity["pressure_gpa"],
        "temperature_k": validity["temperature_k"],
        "volume_ratio": [0.8, 1.0],
    }
    undo(repo, "t-created-note")
    assert _tree(repo) == before


def test_an_isothermal_record_takes_no_temperature_bound(pristine):
    record = _record(
        pristine, "argon_fcc", "argon_fcc_ross_1986_errandonea_2006_bm3_refit"
    )
    assert "thermal" not in record
    current = (record.get("validity") or {}).get("temperature_k", ABSENT)
    for value in ([300.0, 300.0], [200.0, 400.0]):
        request = set_request(
            "t",
            "argon_fcc",
            [
                change(
                    record["identifier"], ["validity", "temperature_k"], current, value
                )
            ],
        )
        with pytest.raises(tool.Refused, match="accepts only temperature_ref"):
            tool.plan_revision(request, pristine, derived=False)


def test_an_added_validity_states_a_bound(pristine):
    request = add_request(pristine)
    request["record"]["validity"] = {"notes": ["No range."]}
    request["record"].pop("range_evidence", None)
    request["record"].setdefault("experimental_pressure_range_gpa", [0.0, 33.01])
    request["record"].setdefault("experimental_temperature_range_k", [300.0, 1673.0])
    if _is_migrated(pristine, SIDERITE):
        request["record"].pop("experimental_pressure_range_gpa")
        request["record"].pop("experimental_temperature_range_k")
    with pytest.raises(tool.Refused, match="at least one bound|states its range"):
        tool.plan_revision(request, pristine, derived=False)


def test_removing_or_emptying_validity_is_refused(pristine):
    for material in sorted(
        p.stem for p in (pristine / "peritheos/data/materials").glob("*.eosmat")
    ):
        record = next(
            (
                r
                for r in _records(pristine, material)
                if isinstance(r.get("validity"), dict)
            ),
            None,
        )
        if record is not None:
            break
    validity = record["validity"]
    for change_ in (
        {
            "record": record["identifier"],
            "path": ["validity"],
            "expected": validity,
            "remove": True,
        },
        {
            "record": record["identifier"],
            "path": ["validity"],
            "expected": validity,
            "value": {},
        },
    ):
        with pytest.raises(tool.Refused, match="protected_field"):
            tool.plan_revision(
                set_request("t", material, [change_]), pristine, derived=False
            )


def test_values_compare_numerically_and_no_ops_are_refused(pristine):
    record = next(
        r
        for r in _records(pristine, "qandilite")
        if isinstance(r["parameters"]["K0"].get("error"), float)
        and r["parameters"]["K0"]["error"].is_integer()
    )
    error = record["parameters"]["K0"]["error"]
    path = ["parameters", "K0", "error"]
    # An integer expectation matches the stored float...
    request = set_request(
        "t", "qandilite", [change(record["identifier"], path, int(error), error)]
    )
    # ...and setting the same number again changes nothing.
    with pytest.raises(tool.Refused, match="no_change"):
        tool.plan_revision(request, pristine, derived=False)
    request["changes"][0]["value"] = int(error)
    with pytest.raises(tool.Refused, match="no_change"):
        tool.plan_revision(request, pristine, derived=False)
    for expected in (error + 1, catalog_revisions.ABSENT):
        request = set_request(
            "t",
            "qandilite",
            [change(record["identifier"], path, expected, error + 2)],
        )
        with pytest.raises(tool.Refused, match="expected_mismatch"):
            tool.plan_revision(request, pristine, derived=False)


@pytest.mark.parametrize(
    ("mutation", "reason"),
    [
        (lambda r: r.pop("pressure_calibration"), "record"),
        (lambda r: r["evidence"].pop("parameter_provenance"), "record"),
        (
            lambda r: r["evidence"]["scientific_validation"].pop(
                "primary_source_check"
            ),
            "record",
        ),
        (
            lambda r: r["evidence"].update(
                reproduction={"assessment": {"status": "parity"}}
            ),
            "derived_field",
        ),
        (lambda r: r.update(frobnicate=1), "record"),
        (lambda r: r.update(check={}), "record"),
        (lambda r: r.update(default=True), "undeclared_change"),
        (lambda r: r.update(identifier="qandilite_lv_2016_bm2"), "identifier_taken"),
        (lambda r: r.update(aliases=["mgo_b1_tange_2009_vinet"]), "identifier_taken"),
        (lambda r: r.update(model="NoSuchModel"), "invalid|not_loadable"),
    ],
)
def test_add_record_refuses_what_the_catalog_rejects(pristine, mutation, reason):
    request = add_request(pristine)
    mutation(request["record"])
    with pytest.raises(tool.Refused, match=reason):
        tool.plan_revision(request, pristine, derived=False)


@pytest.mark.parametrize(
    "edit",
    [
        lambda r: r["parameters"]["V0"].update(value=-5.0),
        lambda r: r["parameters"]["K0"].update(value=1e-10),
        lambda r: r["parameters"]["K0_prime"].update(value=-50.0),
    ],
)
def test_an_unusable_record_is_refused_without_a_traceback(
    pristine, tmp_path, capsys, edit
):
    request = add_request(pristine)
    edit(request["record"])
    with pytest.raises(tool.Refused):
        tool.plan_revision(request, pristine, derived=False)
    path = tmp_path / "request.json"
    path.write_bytes(json.dumps(request).encode("utf-8"))
    assert tool.main([str(path), "--check"], root=pristine) == 1
    assert capsys.readouterr().out.startswith("REFUSED ")


def test_add_on_a_bundled_material_is_a_clean_refusal():
    import subprocess
    import sys

    result = subprocess.run(
        [sys.executable, "scripts/split_eosmat_audits.py", "--add", "qandilite"],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=False,
        encoding="utf-8",
    )
    assert result.returncode == 1
    assert result.stdout.startswith("REFUSED ")
    assert "Traceback" not in result.stderr


def test_a_digest_pinned_record_keeps_its_pin_after_a_revision():
    """The pin is checked on the record as it was before any revision."""
    from scripts.reconstruct_similar_eos_uncertainties import (
        INPUT,
        verify_preserved_sources,
    )

    pinned = json.loads(INPUT.read_bytes())["source_record_sha256"]
    revised = {
        operation["record"]
        for revision in read_ledger(ROOT)["revisions"]
        for operation in revision["forward"]
        if operation["op"] == "set"
    }
    assert "rbcl_b2_farla_2025_bm3_mgd_cscl" in revised & set(pinned)
    verify_preserved_sources()


def test_a_stale_refit_row_is_refused_with_its_difference(repo):
    from scripts.validate_primary_eos_refits import render_markdown

    request = confidence_request(repo)
    identifier = request["changes"][0]["record"]
    ledger = json.loads((repo / tool.REFITS).read_bytes())
    row = next(r for r in ledger["records"] if r["record_identifier"] == identifier)
    entry = next(e for e in row["parameters"] if isinstance(e.get("refit"), float))
    entry["refit"] *= 1.001
    (repo / tool.REFITS).write_bytes(tool._json_bytes(ledger))
    (repo / tool.REFITS_PAGE).write_bytes(
        render_markdown(ledger, root=repo).encode("utf-8")
    )
    with pytest.raises(tool.Refused, match="refit_ledger_stale") as refusal:
        tool.plan_revision(request, repo, derived=False)
    assert "calculated value differs" in str(refusal.value)
    assert "on this machine" in str(refusal.value)


def reassess_request(revision, material, records) -> dict:
    return {**_common(revision, material, "reassess"), "records": records}


def _stale_row(root: Path) -> tuple[str, str, float]:
    """Make one generic refit-ledger row differ from a fresh computation.

    Stands in for a changed reproduction: the saved refit of the record's first
    float coefficient moves by 0.1%. Returns material, record and the value
    a fresh computation gives back (the saved one before the change).
    """
    from scripts.validate_primary_eos_refits import render_markdown

    request = confidence_request(root)
    identifier = request["changes"][0]["record"]
    ledger = json.loads((root / tool.REFITS).read_bytes())
    row = next(r for r in ledger["records"] if r["record_identifier"] == identifier)
    entry = next(e for e in row["parameters"] if isinstance(e.get("refit"), float))
    original = entry["refit"]
    entry["refit"] *= 1.001
    (root / tool.REFITS).write_bytes(tool._json_bytes(ledger))
    (root / tool.REFITS_PAGE).write_bytes(
        render_markdown(ledger, root=root).encode("utf-8")
    )
    return request["material"], identifier, original


def _saved_row(root: Path, identifier: str) -> dict:
    ledger = json.loads((root / tool.REFITS).read_bytes())
    return next(r for r in ledger["records"] if r["record_identifier"] == identifier)


def test_reassess_recomputes_a_stale_row_and_undoes_exactly(repo):
    material, identifier, original = _stale_row(repo)
    before = _tree(repo)
    request = reassess_request("t-reassess", material, [identifier])
    plan = apply(repo, request)
    revision = plan.revision
    assert revision["kind"] == "reassess"
    # Only derived operations: no record field changes.
    assert all(o.get("derived") for o in revision["forward"])
    pair = revision["refit_rows"][identifier]
    stale = next(
        e for e in pair["before"]["parameters"] if isinstance(e.get("refit"), float)
    )
    fresh = next(
        e
        for e in _saved_row(repo, identifier)["parameters"]
        if e["parameter"] == stale["parameter"]
    )
    assert fresh["refit"] == pytest.approx(original, rel=1e-6)
    assert _saved_row(repo, identifier) == pair["after"]
    assert_history(repo, [material])
    # A second reassessment finds nothing to change.
    with pytest.raises(tool.Refused, match="no_change"):
        tool.plan_revision(
            reassess_request("t-reassess-2", material, [identifier]),
            repo,
            derived=False,
        )
    undo(repo, "t-reassess")
    assert _tree(repo) == before


def test_a_reassessment_and_a_default_change_undo_in_order(repo):
    material, identifier, _ = _stale_row(repo)
    before = _tree(repo)
    apply(repo, reassess_request("t-reassess", material, [identifier]))
    named, record = _default_change(repo, material)
    apply(repo, default_request("t-default", material, record, named))
    assert_history(repo, [material])
    assert tool.verify(repo) == []
    with pytest.raises(tool.Refused, match="out_of_order"):
        tool.plan_undo("t-reassess", repo, derived=False)
    undo(repo, "t-default")
    assert_history(repo, [material])
    undo(repo, "t-reassess")
    assert _tree(repo) == before


def _bound_qualifications(root: Path) -> tuple[str, str]:
    """A record whose check_text binding holds assessment_qualifications."""
    bindings = json.loads((root / RECEIPT_PATH).read_bytes())["materials"]
    for material, binding in sorted(bindings.items()):
        for index, fields in binding.get("check_text", []):
            if "assessment_qualifications" in fields:
                return material, _records(root, material)[index]["identifier"]
    raise AssertionError("no bound assessment_qualifications")


EXTRA_QUALIFICATION = "Reassessed in a mechanism test on a temporary copy."


def _derive_with_extra(monkeypatch, identifier: str) -> None:
    """The derived assessment of ``identifier`` gains one qualification."""
    from scripts import standardize_reconstruction_metadata as metadata

    derive = metadata.assessment_for_record

    def changed(record, row):
        result = derive(record, row)
        if record.get("identifier") == identifier:
            result = {
                **result,
                "qualifications": [
                    *(result.get("qualifications") or []),
                    EXTRA_QUALIFICATION,
                ],
            }
        return result

    monkeypatch.setattr(metadata, "assessment_for_record", changed)


@pytest.mark.parametrize("kind", ["reassess", "set_fields"])
def test_a_derived_bound_qualification_is_bound_on_apply_and_undo(
    repo, monkeypatch, kind
):
    """A revision re-deriving bound check text appends text-ledger entries.

    No bundled path changes a bound ``assessment_qualifications`` today, so a
    changed derivation stands in for changed reproduction code.
    """
    from scripts import text_revisions

    material, identifier = _bound_qualifications(repo)
    before = _tree(repo)
    _derive_with_extra(monkeypatch, identifier)
    if kind == "reassess":
        request = reassess_request("t-bound-qualification", material, [identifier])
    else:
        request = set_request(
            "t-bound-qualification",
            material,
            [
                change(
                    identifier,
                    ["parameter_error_confidence"],
                    catalog_revisions.ABSENT,
                    ONE_SIGMA,
                )
            ],
        )
    apply(repo, request)
    entry = text_revisions.read_ledger(repo)["revisions"][-1]
    assert (entry["material"], entry["tool"], entry["date"]) == (
        material,
        text_revisions.REVISION_TOOL,
        request["date"],
    )
    assert [(f["target"], f["identifier"], f["field"]) for f in entry["fields"]] == [
        ("check", identifier, "assessment_qualifications")
    ]
    assert verify_text_revisions(repo) == []
    assert_history(repo, [material])
    undo(repo, "t-bound-qualification")
    assert_history(repo, [])
    # Every other file returns byte for byte; the append-only ledger keeps
    # both entries, the last binding the restored qualifications.
    assert_tree_but_text_ledger(repo, before, [material, material])


@pytest.mark.parametrize("notes", [None, "Re-added with other notes."])
def test_a_removed_record_with_reworded_text_can_be_added_again(repo, notes):
    """The undo binds the removed record's fields as absent; a re-add rebinds."""
    from scripts import text_revisions

    request = add_request(repo, "t-readd")
    added = request["record"]["identifier"]
    apply(repo, request)
    _check_text_change(repo, SIDERITE, added, "Checked against Table 1 of the paper.")
    _text_change(repo, SIDERITE, added, "notes", "Rewritten note of the added record.")
    undo(repo, "t-readd")
    assert added not in _identifiers(repo)
    assert verify_text_revisions(repo) == []
    last = text_revisions.read_ledger(repo)["revisions"][-1]
    assert last["tool"] == text_revisions.REVISION_TOOL
    assert {(f["identifier"], f["field"]) for f in last["fields"]} == {
        (added, "notes"),
        (added, "record_note"),
    }
    assert {f["sha256"] for f in last["fields"]} == {text_revisions.text_sha256(None)}
    again = add_request(repo, "t-readd")
    if notes is not None:
        again["record"]["notes"] = notes
    apply(repo, again)
    assert verify_text_revisions(repo) == []
    assert_history(repo, [SIDERITE])
    _text_change(repo, SIDERITE, added, "notes", "Rewritten once more.")
    assert verify_text_revisions(repo) == []
    assert_history(repo, [SIDERITE])


def _hand_edit_qualifications(root: Path, material: str, identifier: str) -> None:
    from peritheos._eosmat_format import format_audit

    path = root / f"peritheos/data/audits/{material}.audit.json"
    sidecar = json.loads(path.read_bytes())
    assessment = sidecar["records"][identifier]["evidence"]["reproduction"][
        "assessment"
    ]
    assessment["qualifications"] = [*assessment["qualifications"], "Edited by hand."]
    path.write_bytes(format_audit(sidecar).encode("utf-8"))


def test_a_revision_and_its_undo_refuse_a_hand_edited_bound_field(repo, monkeypatch):
    material, identifier = _bound_qualifications(repo)
    named = f"{material}/{identifier}: check text assessment_qualifications"
    audit = repo / f"peritheos/data/audits/{material}.audit.json"
    clean = audit.read_bytes()
    _hand_edit_qualifications(repo, material, identifier)
    # A reassessment would derive the qualifications again and overwrite it.
    with pytest.raises(tool.Refused, match="text_binding") as refused:
        tool.plan_revision(
            reassess_request("t-hand", material, [identifier]), repo, derived=False
        )
    assert named in str(refused.value)
    audit.write_bytes(clean)
    _derive_with_extra(monkeypatch, identifier)
    apply(repo, reassess_request("t-hand", material, [identifier]))
    _hand_edit_qualifications(repo, material, identifier)
    with pytest.raises(tool.Refused, match="text_binding") as refused:
        tool.plan_undo("t-hand", repo, derived=False)
    assert named in str(refused.value)


def test_reassess_keeps_saved_roundoff_and_takes_what_changed():
    from scripts.validate_primary_eos_refits import retain_saved_values

    saved = {
        "status": "similar",
        "parameters": [
            {"parameter": "V0", "refit": 74.70000000001, "relative_difference": 0.0},
            {"parameter": "K0", "refit": 160.0, "relative_difference": 0.0},
        ],
        "fixed_parameters": ["K0"],
    }
    current = {
        "status": "parity",
        "parameters": [
            {"parameter": "V0", "refit": 74.7, "relative_difference": 0.0},
            {"parameter": "K0", "refit": 161.0, "relative_difference": 0.00625},
        ],
        "fixed_parameters": ["V0"],
        "similar_criterion": "published_error",
    }
    merged = retain_saved_values(saved, current)
    # Roundoff keeps the saved digits; a changed entry is taken whole.
    assert merged["parameters"][0] == saved["parameters"][0]
    assert merged["parameters"][1] == current["parameters"][1]
    assert merged["status"] == "parity"
    assert merged["fixed_parameters"] == ["V0"]
    assert merged["similar_criterion"] == "published_error"
    # A renamed block keeps its saved values where they agree.
    renamed = retain_saved_values(
        {"stage": {"fixed_parameters": {"K0": 26.88910688628862}, "q": 0.5}},
        {"stage": {"cold_stage_parameters": {"K0": 26.88910684272275}, "q": 0.5}},
    )
    assert renamed == {
        "stage": {"cold_stage_parameters": {"K0": 26.88910688628862}, "q": 0.5}
    }


def test_reassess_requests_are_checked(pristine):
    material = confidence_request(pristine)["material"]
    with pytest.raises(tool.Refused, match="records must be"):
        tool.check_request(reassess_request("t-r", material, []))
    with pytest.raises(tool.Refused, match="records must be"):
        tool.check_request(reassess_request("t-r", material, ["a", "a"]))
    with pytest.raises(tool.Refused, match="unknown_record"):
        tool.plan_revision(
            reassess_request("t-r", material, ["not_a_record"]), pristine, derived=False
        )
    with pytest.raises(tool.Refused, match="undeclared_change"):
        tool.check_request({**reassess_request("t-r", material, ["x"]), "changes": []})


def test_requests_need_a_complete_rights_statement(pristine):
    request = add_request(pristine)
    del request["rights"]
    with pytest.raises(tool.Refused, match=r"^rights: missing \['rights'\]"):
        tool.check_request(request)
    request = add_request(pristine)
    del request["rights"]["same_basis"]
    with pytest.raises(tool.Refused, match=r"^rights: add_record needs"):
        tool.check_request(request)
    request = add_request(pristine)
    request["rights"]["same_basis"] = False
    with pytest.raises(tool.Refused, match="differences"):
        tool.check_request(request)
    request["rights"]["differences"] = "A different table of the same article."
    tool.check_request(request)
    request = confidence_request(pristine)
    del request["rights"]["statement"]
    with pytest.raises(tool.Refused, match=r"^rights: set_fields needs"):
        tool.check_request(request)
    request = add_request(pristine)
    request["default_records"] = {}
    with pytest.raises(tool.Refused, match="undeclared_change"):
        tool.check_request(request)


# Default records ---------------------------------------------------------------


def default_request(
    revision, material, record, expected=None, category="equilibrium", **extra
) -> dict:
    return {
        **_common(revision, material, "set_default"),
        "default": {"category": category, "expected": expected, "record": record},
        **extra,
    }


def _documents(root: Path):
    """Every bundled record file with its audit-split binding."""
    receipt = json.loads((root / RECEIPT_PATH).read_bytes())["materials"]
    for path in sorted((root / "peritheos/data/materials").glob("*.eosmat")):
        yield path.stem, json.loads(path.read_bytes()), receipt[path.stem]


def _candidates(document: dict, category: str = "equilibrium") -> list[dict]:
    """Records of a category that may be its default (no variants, none
    reserved for explicit selection)."""
    from peritheos._eosmat_v4 import default_category

    return [
        r
        for r in document["eos_records"]
        if default_category(r) == category
        and "pressure_scale_variant_of" not in r
        and r.get("catalog_access") != "explicit_selection"
    ]


def _unwarned(records: list[dict]) -> list[str]:
    return [r["identifier"] for r in records if r["check"].get("warning") is None]


def _held(document: dict) -> bool:
    hold = document.get("recommendation_hold") or {}
    return hold.get("scope") == "equilibrium_default"


def without_default(root: Path, flagged: bool) -> tuple[str, str]:
    """A material naming no equilibrium default and its first such record.

    ``flagged``: its pre-split file flags some records ``default: false``.
    """
    for material, document, binding in _documents(root):
        records = _candidates(document)
        if (
            "default_records" not in document
            and not _held(document)
            and len(records) > 1
            and _unwarned(records[:1])
            and bool(binding.get("default_flags")) == flagged
        ):
            return material, records[0]["identifier"]
    raise AssertionError("every material names its equilibrium default")


def with_default(root: Path) -> tuple[str, str, str, str]:
    """A material naming an equilibrium default, and another unwarned record.

    The last item is a record whose notes have a stored original, so a text
    rewrite and its return leave the sidecar as it was.
    """
    for material, document, _ in _documents(root):
        named = (document.get("default_records") or {}).get("equilibrium")
        others = [i for i in _unwarned(_candidates(document)) if i != named]
        sidecar = json.loads(
            (root / f"peritheos/data/audits/{material}.audit.json").read_bytes()
        )
        texts = [
            r["identifier"]
            for r in document["eos_records"]
            if r.get("notes")
            and "notes"
            in sidecar["records"]
            .get(r["identifier"], {})
            .get("superseded_record_text", {})
        ]
        if named is not None and others and texts and not _held(document):
            return material, named, others[0], texts[0]
    raise AssertionError("no material names a default with an alternative")


def _reference_flags(root: Path, material: str) -> dict[str, dict]:
    reference = json.loads(pre_split_bytes(material, root=root))
    return {
        r["identifier"]: catalog_revisions.record_flags(r)
        for r in reference["eos_records"]
    }


def _check_default(root: Path, material: str, category: str, identifier: str):
    from peritheos._eosmat_v4 import collect_default_records
    from scripts.split_eosmat_audits import merged_document, pre_split_view

    document = json.loads(
        (root / f"peritheos/data/materials/{material}.eosmat").read_bytes()
    )
    assert document["default_records"][category] == identifier
    # The v5 map is what the revised reference's flags give. The pre-split
    # view of the current files keeps the original flags (frozen
    # fingerprints); asked for the revised defaults it spells the reference's.
    reference = json.loads(pre_split_bytes(material, root=root))
    collected = collect_default_records(copy.deepcopy(reference))
    assert collected["default_records"] == document["default_records"]
    merged = merged_document(material, root)

    def flags(view):
        return {
            r["identifier"]: catalog_revisions.record_flags(r)
            for r in view["eos_records"]
        }

    assert flags(pre_split_view(merged, root)) == _reference_flags(ROOT, material)
    assert flags(pre_split_view(merged, root, revised_defaults=True)) == (
        _reference_flags(root, material)
    )


def test_a_default_is_named_where_none_was_and_undone_exactly(repo):
    before = _tree(repo)
    plain, first = without_default(repo, flagged=False)
    flagged, flagged_first = without_default(repo, flagged=True)
    original = {m: _reference_flags(repo, m) for m in (plain, flagged)}
    plan = apply(repo, default_request("t-default-1", plain, first))
    assert "(unchanged)" in plan.shown[2]
    apply(repo, default_request("t-default-2", flagged, flagged_first))
    assert_history(repo, [plain, flagged])
    assert tool.verify(repo) == []
    for material, identifier in ((plain, first), (flagged, flagged_first)):
        _check_default(repo, material, "equilibrium", identifier)
        flags = _reference_flags(repo, material)
        assert flags[identifier] == {"default_for": "equilibrium"}
        assert {k: v for k, v in flags.items() if k != identifier} == {
            k: v for k, v in original[material].items() if k != identifier
        }
        binding = json.loads((repo / RECEIPT_PATH).read_bytes())["materials"][material]
        split = json.loads((ROOT / RECEIPT_PATH).read_bytes())["materials"][material]
        # The split-time flags stay; the revised reference's flags follow them.
        for key in ("added_default_records", "default_flags"):
            assert binding.get(key) == split.get(key)
        keys = list(binding)
        anchor = (
            "default_flags" if "default_flags" in keys else "generic_qualifications"
        )
        assert keys.index("revised_default_flags") == keys.index(anchor) + 1
        assert binding["revised_default_flags"] == [
            [index, f] for index, f in enumerate(flags.values()) if f
        ]
        # Records, check blocks and the scientific snapshot are unchanged.
        revision = read_ledger(repo)["revisions"][-1 if material == flagged else -2]
        scientific = revision["scientific"]
        assert scientific["records_before"] == scientific["records_after"]
        assert revision["refit_rows"] == {}
    undo(repo, "t-default-2")
    undo(repo, "t-default-1")
    assert _tree(repo) == before


def test_a_default_changes_around_a_text_rewrite_and_a_later_revision(repo):
    before = _tree(repo)
    material, named, other, text = with_default(repo)
    earlier = next(r for r in _records(repo, material) if r["identifier"] == text)
    original = _reference_flags(repo, material)
    reference = pre_split_bytes(material, root=repo)
    apply(repo, default_request("t-default-a", material, other, named))
    flags = _reference_flags(repo, material)
    # The file's own spelling moves between the two records.
    assert flags[other] == original[named]
    assert flags[named] == original[other]
    _check_default(repo, material, "equilibrium", other)
    _text_change(repo, material, text, "notes", "Rewritten after a default change.")
    assert_history(repo, [material])
    # A later revision of the same material: the default goes back.
    apply(repo, default_request("t-default-b", material, named, other))
    assert pre_split_bytes(material, root=repo) == reference
    _check_default(repo, material, "equilibrium", named)
    # Back at the original flags, the binding holds no revised list.
    binding = json.loads((repo / RECEIPT_PATH).read_bytes())["materials"][material]
    assert "revised_default_flags" not in binding
    assert_history(repo, [material])
    assert tool.verify(repo) == []
    with pytest.raises(tool.Refused, match="out_of_order"):
        tool.plan_undo("t-default-a", repo, derived=False)
    undo(repo, "t-default-b")
    plan = undo(repo, "t-default-a")
    assert any("later text revisions" in line for line in plan.shown)
    assert f"  default_records.equilibrium returns to {json.dumps(named)}" in plan.shown
    assert_history(repo, [])
    record = next(r for r in _records(repo, material) if r["identifier"] == text)
    assert record["notes"] == "Rewritten after a default change."
    _text_change(repo, material, text, "notes", earlier["notes"])
    assert_tree_but_text_ledger(repo, before, [material] * 2)


#: Materials read by frozen historical fingerprints (pre_split_view,
#: historical_reconstruction_view, verify_preserved_sources) and the checks
#: that read them; each must pass unchanged after a set_default.
FROZEN_MATERIALS = (
    "ca_perovskite_tetragonal",
    "ca_perovskite",
    "gold",
    "iron",
    "mgo",
    "pyrope",
    "brucite",
)
FROZEN_TESTS = (
    "tests/test_casio3_validation_metadata.py",
    "tests/test_wang_1996_casio3.py::"
    "test_thermal_addition_preserves_all_previous_scientific_content",
    "tests/test_eosmat_reconstruction.py::"
    "test_historical_calibration_fingerprint_ignores_only_added_assessment",
    "tests/test_q_compromise_debye.py::test_source_and_structural_preservation",
    # Its other tests pin brucite's current default, which this test changes.
    "tests/test_brucite.py::"
    "test_catalog_brucite_published_ranges_and_qualified_source_records",
)
_FROZEN_VIEWS = """
import hashlib, json, sys
from peritheos import get_material_document
from scripts.reconstruct_similar_eos_uncertainties import verify_preserved_sources
from scripts.run_eosmat_audit import historical_reconstruction_view
verify_preserved_sources()
print(json.dumps({
    m: hashlib.sha256(json.dumps(
        historical_reconstruction_view(get_material_document(m)), sort_keys=True
    ).encode()).hexdigest()
    for m in sys.argv[1:]
}))
"""


def _run_in(root: Path, arguments: list[str]):
    import subprocess
    import sys

    return subprocess.run(
        [sys.executable, *arguments],
        cwd=root,
        env={**os.environ, "PYTHONPATH": str(root), "MPLBACKEND": "Agg"},
        capture_output=True,
        text=True,
        check=False,
        encoding="utf-8",
    )


def _default_change(root: Path, material: str) -> tuple[str | None, str]:
    """A default change of ``material``: (named now, record to name)."""
    document = json.loads(
        (root / f"peritheos/data/materials/{material}.eosmat").read_bytes()
    )
    named = (document.get("default_records") or {}).get("equilibrium")
    others = [i for i in _unwarned(_candidates(document)) if i != named]
    return named, others[0]


def test_frozen_fingerprints_ignore_set_default(repo):
    """Every frozen pre-split consumer passes unchanged after set_default."""
    # The fingerprint tests and the staged brucite candidate they read.
    for name in ("tests", "output"):
        shutil.copytree(ROOT / name, repo / name, ignore=tool._IGNORED)
    views = ("gold", "iron", "mgo", "ca_perovskite")
    before = _run_in(repo, ["-c", _FROZEN_VIEWS, *views])
    assert before.returncode == 0, before.stderr
    for number, material in enumerate(FROZEN_MATERIALS):
        named, record = _default_change(repo, material)
        apply(repo, default_request(f"t-frozen-{number}", material, record, named))
    assert_history(repo, list(FROZEN_MATERIALS))
    # The gold and iron audits read historical_reconstruction_view.
    after = _run_in(repo, ["-c", _FROZEN_VIEWS, *views])
    assert after.returncode == 0, after.stderr
    assert json.loads(after.stdout) == json.loads(before.stdout)
    result = _run_in(
        repo, ["-m", "pytest", "-q", "-p", "no:cacheprovider", *FROZEN_TESTS]
    )
    assert result.returncode == 0, result.stdout[-3000:]


def test_recorded_record_key_orders_place_default_flags_by_the_layout():
    """A flag removed and re-added by set_default returns to its place."""
    receipt = json.loads((ROOT / RECEIPT_PATH).read_bytes())["materials"]
    for binding in receipt.values():
        for ordering in binding.get("object_orders", []):
            if len(ordering["path"]) != 2:
                continue
            present = {
                k: True for k in ("default", "default_for") if k in ordering["keys"]
            }
            assert (
                tool._flag_key_order(ordering["keys"], present, binding)
                == (ordering["keys"])
            )
            stripped = tool._flag_key_order(ordering["keys"], {}, binding)
            assert (
                tool._flag_key_order(stripped, present, binding) == (ordering["keys"])
            )


def test_a_hand_edited_default_is_caught_by_the_split_verify(repo):
    material, named, other, _ = with_default(repo)
    path = repo / f"peritheos/data/materials/{material}.eosmat"
    document = json.loads(path.read_bytes())
    document["default_records"]["equilibrium"] = other
    from peritheos._eosmat_format import format_eosmat

    data = format_eosmat(document).encode("utf-8")
    path.write_bytes(data)
    receipt = json.loads((repo / RECEIPT_PATH).read_bytes())
    receipt["materials"][material]["after_record_sha256"] = _sha(data)
    (repo / RECEIPT_PATH).write_bytes(
        (json.dumps(receipt, indent=2, ensure_ascii=False) + "\n").encode("utf-8")
    )
    # The recovered reference is unchanged: only the map check sees it.
    assert pre_split_bytes(material, root=repo) == pre_split_bytes(material)
    with pytest.raises(ValueError, match=f"default_records of {material}"):
        verify_catalog(repo)


def _refused(root: Path, request: dict, reason: str) -> tool.Refused:
    with pytest.raises(tool.Refused) as caught:
        tool.plan_revision(request, root, derived=False)
    assert caught.value.reason == reason, caught.value
    return caught.value


def test_a_default_request_is_checked_before_staging(pristine):
    material, named, other, _ = with_default(pristine)
    _refused(
        pristine,
        default_request("t-d", material, f"{material}_no_such_record", named),
        "unknown_record",
    )
    _refused(
        pristine, default_request("t-d", material, other, None), "expected_mismatch"
    )
    _refused(pristine, default_request("t-d", material, named, named), "no_change")
    _refused(
        pristine,
        default_request("t-d", material, other, None, category="hugoniot"),
        "wrong_category",
    )
    request = default_request("t-d", material, other, named)
    request["default"]["extra"] = True
    with pytest.raises(tool.Refused, match="^request"):
        tool.check_request(request)
    # A Hugoniot record cannot hold the equilibrium slot, nor a variant any.
    for material, document, _ in _documents(pristine):
        hugoniot = _candidates(document, "hugoniot")
        if hugoniot:
            named = (document.get("default_records") or {}).get("equilibrium")
            _refused(
                pristine,
                default_request("t-d", material, hugoniot[0]["identifier"], named),
                "wrong_category",
            )
            break
    for material, document, _ in _documents(pristine):
        variants = [
            r for r in document["eos_records"] if "pressure_scale_variant_of" in r
        ]
        if variants:
            named = (document.get("default_records") or {}).get("equilibrium")
            _refused(
                pristine,
                default_request("t-d", material, variants[0]["identifier"], named),
                "wrong_category",
            )
            break
    for material, document, _ in _documents(pristine):
        explicit = [
            r
            for r in document["eos_records"]
            if r.get("catalog_access") == "explicit_selection"
            and r not in _candidates(document)
            and "pressure_scale_variant_of" not in r
            and r.get("model") != "LinearUsUpHugoniot"
        ]
        if explicit and not _held(document):
            named = (document.get("default_records") or {}).get("equilibrium")
            _refused(
                pristine,
                default_request("t-d", material, explicit[0]["identifier"], named),
                "explicit_selection",
            )
            break
    for material, document, _ in _documents(pristine):
        if _held(document) and len(_candidates(document)) > 1:
            named = (document.get("default_records") or {}).get("equilibrium")
            record = _candidates(document)[0]["identifier"]
            _refused(
                pristine,
                default_request("t-d", material, record, named),
                "recommendation_hold",
            )
            break


def test_a_warned_default_needs_the_exact_warning(pristine):
    for material, document, _ in _documents(pristine):
        named = (document.get("default_records") or {}).get("equilibrium")
        warned = [
            r
            for r in _candidates(document)
            if r["check"].get("warning") is not None and r["identifier"] != named
        ]
        if warned and not _held(document):
            break
    else:
        raise AssertionError("no warned record outside a default")
    identifier, warning = warned[0]["identifier"], warned[0]["check"]["warning"]
    _refused(pristine, default_request("t-w", material, identifier, named), "warning")
    _refused(
        pristine,
        default_request(
            "t-w", material, identifier, named, acknowledge_warning=warning + " x"
        ),
        "warning",
    )
    unwarned = _unwarned(_candidates(document))
    if unwarned and unwarned[0] != named:
        _refused(
            pristine,
            default_request(
                "t-w", material, unwarned[0], named, acknowledge_warning=warning
            ),
            "undeclared_change",
        )
    plan = tool.plan_revision(
        default_request(
            "t-w", material, identifier, named, acknowledge_warning=warning
        ),
        pristine,
        derived=False,
    )
    assert plan.revision["forward"][0]["acknowledged_warning"] == warning
    assert "acknowledged_warning" not in plan.revision["reverse"][0]


# Command line ------------------------------------------------------------------


def test_command_line_check_apply_verify_and_undo(repo, tmp_path, capsys):
    before = _tree(repo)
    path = tmp_path / "request.json"
    request = confidence_request(repo)
    path.write_bytes(json.dumps(request).encode("utf-8"))
    assert tool.main([str(path), "--check"], root=repo, derived=False) == 0
    output = capsys.readouterr().out
    assert "parameter_error_confidence: absent -> 0.6826894921370859" in output
    assert "check block (record file):" in output
    assert output.count('"reproduction"') == 1
    assert _tree(repo) == before
    assert tool.main([str(path)], root=repo, derived=False) == 0
    assert tool.main(["--verify"], root=repo) == 0
    assert tool.main(["--undo", request["id"]], root=repo, derived=False) == 0
    assert "returns to absent" in capsys.readouterr().out
    assert _tree(repo) == before


def test_bad_input_is_refused_without_a_traceback(repo, tmp_path, capsys):
    assert tool.main([str(tmp_path / "missing.json")], root=repo) == 1
    assert "REFUSED request: cannot read" in capsys.readouterr().out
    (tmp_path / "bad.json").write_bytes(("{").encode("utf-8"))
    assert tool.main([str(tmp_path / "bad.json")], root=repo) == 1
    assert "not valid JSON" in capsys.readouterr().out
    request = confidence_request(repo)
    (tmp_path / "ok.json").write_bytes(json.dumps(request).encode("utf-8"))
    ledger = (repo / LEDGER).read_bytes()
    (repo / LEDGER).write_bytes(("[]").encode("utf-8"))
    assert tool.main([str(tmp_path / "ok.json")], root=repo, derived=False) == 1
    assert "REFUSED" in capsys.readouterr().out
    (repo / LEDGER).write_bytes(ledger)
    before = _tree(repo)
    material = repo / f"peritheos/data/materials/{request['material']}.eosmat"
    os.chmod(material, 0o444)
    try:
        assert tool.main([str(tmp_path / "ok.json")], root=repo, derived=False) == 1
        assert "REFUSED not_writable" in capsys.readouterr().out
    finally:
        os.chmod(material, 0o644)
    assert _tree(repo) == before
