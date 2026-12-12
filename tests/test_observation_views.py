"""Observation contracts preserve source evidence while making coordinates explicit."""

import copy
import importlib.util
import json
import subprocess
from pathlib import Path

import jsonschema
import numpy as np
import pytest

from peritheos import (
    DatasetError,
    EosmatError,
    get_material_document,
    observation_registry,
    plan_dataset_observations,
    resolve_dataset_observations,
    validate_eosmat_document,
)
from peritheos.datasets import Dataset
from peritheos.observations import (
    CELL_UNIT,
    observation_material_fingerprint,
    observation_source_fingerprint,
    validate_observation_view,
)

ROOT = Path(__file__).resolve().parents[1]
SCHEMA = json.loads(
    (ROOT / "peritheos/data/observation-view-v1.schema.json").read_text(
        encoding="utf-8"
    )
)
EMPTY_REGISTRY = {"datasets": []}


def test_entire_packaged_registry_is_bound_valid_unambiguous_and_resolves():
    registry = observation_registry()
    pairs = set()
    assert len(registry["datasets"]) >= 300
    for entry in registry["datasets"]:
        document = get_material_document(entry["material_id"])
        dataset = next(
            (d for d in document["datasets"] if d["identifier"] == entry["dataset_id"]),
            None,
        )
        assert dataset is not None, (entry["material_id"], entry["dataset_id"])
        assert observation_source_fingerprint(dataset) == entry["declaration_sha256"]
        assert (
            observation_material_fingerprint(document)
            == entry["material_identity_sha256"]
        )
        for view in entry["views"]:
            jsonschema.validate(view, SCHEMA)
            validate_observation_view(
                view, dataset, {r["identifier"] for r in document["eos_records"]}
            )
            for record in view["eos_records"]:
                pair = (entry["material_id"], entry["dataset_id"], record)
                assert pair not in pairs
                pairs.add(pair)
            # Resolve each distinct coordinate interpretation through real packaged data.
            data = resolve_dataset_observations(
                document, view["eos_records"][0], entry["dataset_id"], registry=registry
            )
            assert len(data.row_indices) > 0, pair
            assert np.isfinite(data.pressure_gpa).all()
            assert (data.volume_a3 > 0).all()
            assert not data.pressure_gpa.flags.writeable


@pytest.mark.parametrize(
    "alias,source,pressure,volume,power,factor,count",
    [
        (
            "gold_sakai_2025_dewaele_2004_au_input",
            "gold_dewaele_2004_table1_compression",
            "ruby_pressure_revised_gpa",
            "atomic_volume_a3",
            1,
            4,
            37,
        ),
        (
            "gold_sakai_2025_takemura_2008_au_input",
            "gold_takemura_2008_table3_compression",
            "ruby_pressure_dorogokupets_gpa",
            "lattice_111_angstrom",
            3,
            1,
            86,
        ),
        (
            "gold_sakai_2025_hirose_2008_au_mgo_input",
            "gold_hirose_2008_table1",
            "pressure_gpa",
            "volume_a3",
            1,
            1,
            21,
        ),
    ],
)
def test_sakai_gold_aliases_retain_source_tables_and_reported_coordinates(
    alias, source, pressure, volume, power, factor, count
):
    document = get_material_document("gold")
    datasets = {d["identifier"]: d for d in document["datasets"]}
    original, declaration = datasets[source], datasets[alias]
    assert declaration["provenance"]["reused_dataset_identifier"] == source
    # A different EOS association must not rewrite source metadata or duplicate CSVs.
    association_fields = {
        "identifier",
        "used_by_eos_records",
        "description",
        "notes",
        "provenance",
        "pressure_reductions",
    }
    for key, value in original.items():
        if key not in association_fields:
            assert declaration[key] == value, key
    for key, value in original.get("provenance", {}).items():
        assert declaration["provenance"][key] == value, key
    data = resolve_dataset_observations(
        document, "gold_sakai_2025_rydberg_stacey_1", alias
    )
    source_data = Dataset.from_mapping(original)
    assert data.dataset.checksum_verified and source_data.checksum_verified
    assert len(data.dataset) == len(source_data) == count
    for column in original["columns"]:
        name = column["name"]
        np.testing.assert_equal(data.dataset[name], source_data[name])
    np.testing.assert_equal(data.row_indices, np.arange(count))
    np.testing.assert_allclose(data.pressure_gpa, source_data[pressure])
    np.testing.assert_allclose(data.volume_a3, factor * source_data[volume] ** power)
    if source == "gold_hirose_2008_table1":
        np.testing.assert_equal(data.temperature_k, source_data["temperature_k"])
        np.testing.assert_equal(
            data.pressure_uncertainty, source_data["pressure_gpa_uncertainty"]
        )
        np.testing.assert_equal(
            data.volume_uncertainty, source_data["volume_uncertainty_a3"]
        )
        assert data.pressure_uncertainty_role == "uncertainty"
        assert data.volume_uncertainty_role == "uncertainty"


@pytest.mark.parametrize(
    "material,record,count,fit_count",
    [
        ("nacl_b1", "nacl_b1_shen_2026_vinet_1", 67, 55),
        ("nacl_b2", "nacl_b2_shen_2026_vinet_2", 131, 125),
    ],
)
def test_shen_nacl_uses_cu_with_exact_run_pairs_and_unknown_sample_temperature(
    material, record, count, fit_count
):
    document = get_material_document(material)
    original = copy.deepcopy(document)
    data = resolve_dataset_observations(
        document, record, "shen_smith_2026_table_s1_simultaneous_volumes"
    )
    assert len(data.row_indices) == count
    assert data.selected_for_fit.sum() == fit_count
    assert np.isnan(data.temperature_k).all()
    assert np.isnan(data.pressure_uncertainty).all()
    assert data.volume_uncertainty_role == "standard_error"
    assert data.provenance["calibration"]["temperature_k"] == 298
    for i, j in zip(data.row_indices, data.calibrant_row_indices):
        assert data.dataset["experiment"][i] == data.dataset["experiment"][j]
        assert data.dataset["run_number"][i] == data.dataset["run_number"][j]
        assert data.dataset["phase"][j] == "Cu"
    if material == "nacl_b2":
        # Independent numerical checkpoint retained from the full Cu-record replay.
        np.testing.assert_allclose(
            data.pressure_gpa[:3], [32.93748324, 33.32140952, 33.66751048], atol=5e-9
        )
    assert document == original


def fixture():
    document = get_material_document("coesite")
    record = document["eos_records"][0]["identifier"]
    dataset = {
        "identifier": "fixture",
        "kind": "pressure_volume",
        "reference": "isolated fixture",
        "source_location": "fixture",
        "used_by_eos_records": [record],
        "columns": [
            {"name": "p", "quantity": "pressure", "unit": "kbar", "role": "value"},
            {
                "name": "v",
                "quantity": "unit_cell_volume",
                "unit": CELL_UNIT,
                "role": "value",
            },
            {"name": "t", "quantity": "temperature", "unit": "degC", "role": "value"},
            {
                "name": "dv",
                "quantity": "unit_cell_volume",
                "unit": CELL_UNIT,
                "role": "standard_error",
                "of": "v",
            },
            {
                "name": "branch",
                "quantity": "phase_identifier",
                "unit": "dimensionless",
                "role": "flag",
            },
        ],
        "rows": [
            [10, 100, None, 0.2, 1],
            [20, 90, 20, 0.3, 1],
            [30, 80, 30, 0.4, 2],
            [None, 70, 40, 0.5, 1],
        ],
    }
    view = {
        "identifier": "fixture_view",
        "eos_records": [record],
        "evidence_kind": "experimental",
        "notes": "The source explicitly identifies branch 1.",
        "phase_reviewed": True,
        "row_selection": [{"column": "branch", "values": [1]}],
        "coordinates": {
            "pressure": {"kind": "column", "column": "p"},
            "volume": {"kind": "column", "column": "v", "unit": CELL_UNIT},
            "temperature": {"column": "t"},
        },
        "uncertainties": {"volume": "dv"},
    }
    dataset["observation_views"] = [view]
    document["datasets"] = [dataset]
    return document, record, dataset, view


def test_phase_filter_unit_conversion_and_missing_temperature_do_not_drop_pv():
    document, record, _, _ = fixture()
    data = resolve_dataset_observations(
        document, record, "fixture", registry=EMPTY_REGISTRY
    )
    np.testing.assert_equal(data.row_indices, [0, 1])
    np.testing.assert_allclose(data.pressure_gpa, [1, 2])
    np.testing.assert_allclose(data.temperature_k, [np.nan, 293.15])
    np.testing.assert_allclose(data.volume_uncertainty, [0.2, 0.3])
    assert data.volume_uncertainty_role == "standard_error"
    assert data.omissions == ({"row_index": 3, "reason": "invalid_pressure_or_volume"},)


def test_no_fallback_to_selected_eos_v0_or_automatic_phase_selection():
    document, record, dataset, _ = fixture()
    del dataset["observation_views"]
    assert (
        plan_dataset_observations(document, record, "fixture", registry=EMPTY_REGISTRY)[
            "reason"
        ]
        == "sample_or_phase_selection_required"
    )
    dataset["columns"].pop()
    for row in dataset["rows"]:
        row.pop()
    dataset["columns"][1].update(quantity="volume_ratio", unit="dimensionless")
    assert (
        plan_dataset_observations(document, record, "fixture", registry=EMPTY_REGISTRY)[
            "reason"
        ]
        == "coordinate_binding_required"
    )


def test_stale_source_or_material_binding_fails_closed():
    document = get_material_document("nacl_b1")
    document["formula_units_per_cell"] = 8
    with pytest.raises(DatasetError, match="source binding changed"):
        resolve_dataset_observations(
            document,
            "nacl_b1_shen_2026_vinet_1",
            "shen_smith_2026_table_s1_simultaneous_volumes",
        )


@pytest.mark.parametrize(
    "record,dataset",
    [
        ("gold_fei_2007_vinet_2", "gold_fei_2007_figure1_digitized"),
        ("gold_hirose_2008_bm3_fit2", "gold_hirose_2008_table1"),
    ],
)
def test_changed_gold_calibration_requires_review_before_resolving(record, dataset):
    document = get_material_document("gold")
    declaration = next(r for r in document["eos_records"] if r["identifier"] == record)
    declaration["pressure_calibration"]["recalculation"]["notes"] += " Changed."
    with pytest.raises(DatasetError, match="pressure calibration changed"):
        resolve_dataset_observations(document, record, dataset)


@pytest.mark.parametrize(
    "mutation",
    [
        lambda v: v.update(evidence_kind="observations"),
        lambda v: v["coordinates"]["volume"].update(factor=0),
        lambda v: v["coordinates"]["volume"].update(
            factor=4
        ),  # Missing conversion reference.
        lambda v: v["coordinates"]["pressure"].update(column="missing"),
        lambda v: v["uncertainties"].update(pressure="dv"),
    ],
)
def test_embedded_schema_validator_rejects_bad_bindings(mutation):
    document, _, _, view = fixture()
    mutation(view)
    with pytest.raises(EosmatError):
        validate_eosmat_document(document)


def test_lattice_and_reciprocal_density_conversion_preserve_error_meaning():
    document, record, dataset, view = fixture()
    volume = view["coordinates"]["volume"]
    volume.update(
        factor=1000, reciprocal=True, reference="Explicit source mass/basis conversion"
    )
    data = resolve_dataset_observations(
        document, record, "fixture", registry=EMPTY_REGISTRY
    )
    np.testing.assert_allclose(data.volume_a3, [10, 1000 / 90])
    np.testing.assert_allclose(data.volume_uncertainty, [0.02, 1000 * 0.3 / 90**2])
    dataset["columns"][1].update(quantity="lattice_parameter_a", unit="angstrom")
    del view["uncertainties"]
    view["coordinates"]["volume"] = {
        "kind": "lattice",
        "unit": CELL_UNIT,
        "columns": {"a": "v"},
        "constraints": {"b": "a", "c": "a", "alpha": 90, "beta": 90, "gamma": 90},
        "reference": "Explicit cubic conventional setting",
    }
    data = resolve_dataset_observations(
        document, record, "fixture", registry=EMPTY_REGISTRY
    )
    np.testing.assert_allclose(data.volume_a3, [100**3, 90**3])
    assert np.isnan(data.volume_uncertainty).all()


def test_duplicate_calibrants_are_omitted_without_averaging():
    document = get_material_document("nacl_b1")
    registry = observation_registry()
    entry = next(
        e
        for e in registry["datasets"]
        if e["material_id"] == "nacl_b1" and "shen" in e["dataset_id"]
    )
    dataset = next(
        d for d in document["datasets"] if d["identifier"] == entry["dataset_id"]
    )
    view = entry["views"][0]
    # Long-table join on one deliberately nonunique key is still rejected per row.
    view["coordinates"]["pressure"]["pair_by"] = ["experiment"]
    dataset["observation_views"] = [view]
    data = resolve_dataset_observations(
        document, view["eos_records"][0], dataset["identifier"], registry=EMPTY_REGISTRY
    )
    assert not len(data.row_indices)
    assert len(data.omissions) == 67
    assert {x["reason"] for x in data.omissions} == {"ambiguous_calibrant"}


def test_immutable_export_includes_embedded_views_without_a_registry_entry(
    tmp_path, monkeypatch
):
    document, _, _, _ = fixture()
    material = tmp_path / "peritheos/data/materials/coesite.eosmat"
    material.parent.mkdir(parents=True)
    material.write_bytes(json.dumps(document).encode("utf-8"))
    registry = tmp_path / "peritheos/data/observation-views.json"
    registry.write_bytes(
        json.dumps(
            {
                "format": "peritheos.observation-views",
                "format_version": 1,
                "datasets": [],
            }
        ).encode("utf-8")
    )
    subprocess.run(["git", "init", "-q", str(tmp_path)], check=True)
    subprocess.run(["git", "-C", str(tmp_path), "add", "."], check=True)
    subprocess.run(
        [
            "git",
            "-C",
            str(tmp_path),
            "-c",
            "user.name=Fixture",
            "-c",
            "user.email=fixture@example.invalid",
            "commit",
            "-qm",
            "isolated observation fixture",
        ],
        check=True,
    )
    spec = importlib.util.spec_from_file_location(
        "observation_export_fixture", ROOT / "scripts/export_observation_views.py"
    )
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    monkeypatch.setattr(module, "ROOT", tmp_path)
    result = module.export_observation_views("HEAD")
    assert len(result["datasets"]) == 1
    assert (
        result["datasets"][0]["views"] == document["datasets"][0]["observation_views"]
    )
    assert not result["incompatible_datasets"]
    assert result["view_registry_origin"].startswith("immutable Peritheos commit")


@pytest.mark.parametrize(
    "path,value",
    [
        ("row_selections", []),
        ("coordinates.temperatures", {"column": "t"}),
        ("coordinates.pressure.columns", "p"),
        ("coordinates.volume.factors", 10),
        ("row_selection.0.condition", "wrong"),
        ("coordinates.temperature", None),
        ("coordinates.temperature", []),
        ("coordinates.temperature", "t"),
        ("uncertainties", None),
        ("fit_selection", None),
        ("fit_selection", {"row_selections": []}),
    ],
)
def test_malformed_or_misspelled_view_metadata_fails_before_resolving(path, value):
    document, record, dataset, view = fixture()
    target = view
    keys = path.split(".")
    for key in keys[:-1]:
        target = target[int(key) if isinstance(target, list) else key]
    target[keys[-1]] = value
    with pytest.raises(jsonschema.ValidationError):
        jsonschema.validate(view, SCHEMA)
    with pytest.raises(EosmatError):
        validate_observation_view(view, dataset, {record})
    with pytest.raises(EosmatError):
        resolve_dataset_observations(
            document, record, "fixture", registry=EMPTY_REGISTRY
        )


def test_partial_material_export_trims_shared_views_and_keeps_view_only_links():
    from peritheos import Material

    document, first, dataset, view = fixture()
    source = next(r for r in document["eos_records"] if r["identifier"] == first)
    second, third = first + "_second", first + "_third"
    document["eos_records"] = [
        source,
        {**copy.deepcopy(source), "identifier": second},
        {**copy.deepcopy(source), "identifier": third},
    ]
    view["eos_records"] = [first, second]
    another = copy.deepcopy(view)
    another["identifier"] += "_third"
    another["eos_records"] = [third]
    dataset["observation_views"].append(another)
    # The selected record's only link is the embedded view, rather than legacy backlinks.
    dataset["used_by_eos_records"] = [second, third]
    original = copy.deepcopy(document)
    exported = Material.from_eosmat(document, record_identifiers=[first]).to_eosmat()
    validate_eosmat_document(exported)
    retained = exported["datasets"][0]
    assert retained["used_by_eos_records"] == []
    assert len(retained["observation_views"]) == 1
    assert retained["observation_views"][0]["eos_records"] == [first]
    data = resolve_dataset_observations(
        exported, first, "fixture", registry=EMPTY_REGISTRY
    )
    assert len(data.row_indices) == 2
    assert document == original


def test_provenance_only_table_s4_is_retained_without_an_observation_binding():
    identifier = "iron_carbide_fe7c3_prescher_2015_table_s4_compression"
    document = get_material_document("iron_carbide_fe7c3")
    source = next(d for d in document["datasets"] if d["identifier"] == identifier)
    assert source["usage_recommendation"] == "do_not_use_for_scientific_calculations"
    assert source["used_by_eos_records"] == []
    assert all(
        e["dataset_id"] != identifier for e in observation_registry()["datasets"]
    )


@pytest.mark.parametrize("material", ["silver", "nickel"])
def test_historical_metal_alias_retains_its_audited_mao_pressure_coordinate(material):
    entry = next(
        e
        for e in observation_registry()["datasets"]
        if e["dataset_id"] == f"{material}_dewaele_2008_table2_compression"
    )
    view = next(
        v
        for v in entry["views"]
        if v["eos_records"] == [f"{material}_dewaele_2008_vinet_1"]
    )
    assert view["coordinates"]["pressure"] == {
        "kind": "column",
        "column": "ruby_pressure_mao_gpa",
    }
