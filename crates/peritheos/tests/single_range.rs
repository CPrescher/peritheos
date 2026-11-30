//! One stated range per record: the shared validation and write cases and
//! the historical export of the pressure basis and the data span.
//! `tests/test_single_range.py` runs the same cases in Python.

use std::fs;
use std::path::Path;

use serde_json::{json, Value};

use peritheos::{export_eosmat_v3, serialize_eosmat, validate_eosmat_document};

fn cases() -> Vec<Value> {
    let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/single_range_cases.json");
    let payload: Value = serde_json::from_str(&fs::read_to_string(path).unwrap()).unwrap();
    payload["cases"].as_array().unwrap().clone()
}

#[test]
fn shared_cases_validate_and_write_as_in_python() {
    for case in cases() {
        let name = case["name"].as_str().unwrap();
        let document = &case["document"];
        let validated = validate_eosmat_document(document);
        match case["validate"].as_str() {
            None => assert!(validated.is_ok(), "{name}: {validated:?}"),
            Some(message) => {
                let error = validated.expect_err(name).to_string();
                assert!(error.contains(message), "{name}: {error}");
                continue;
            }
        }
        let written = serialize_eosmat(document);
        match case["write"].as_str() {
            None => assert!(written.is_ok(), "{name}: {written:?}"),
            Some(message) => {
                let error = written.expect_err(name).to_string();
                assert!(error.contains(message), "{name}: {error}");
            }
        }
    }
}

/// Every bundled material loads with its sidecar. `PERITHEOS_CATALOG_ROOT`
/// names another repository root, such as the output of
/// `scripts/migrate_single_range.py --output-root`, to check that copy.
#[test]
fn bundled_materials_load_with_their_range_fields() {
    let root = std::env::var_os("PERITHEOS_CATALOG_ROOT").map_or_else(
        || Path::new(env!("CARGO_MANIFEST_DIR")).join("../.."),
        std::path::PathBuf::from,
    );
    let directory = root.join("peritheos/data/materials");
    let Ok(entries) = fs::read_dir(&directory) else {
        eprintln!("skipping: {} is not available", directory.display());
        return;
    };
    let mut loaded = 0;
    for entry in entries {
        let path = entry.unwrap().path();
        if path.extension().is_some_and(|ext| ext == "eosmat") {
            peritheos::load_eosmat(&path)
                .unwrap_or_else(|error| panic!("{}: {error}", path.display()));
            loaded += 1;
        }
    }
    assert!(loaded > 0);
}

#[test]
fn historical_export_restores_pressure_range_status() {
    let document = json!({
        "format_version": 5,
        "identifier": "example_oxide",
        "formula": "MgO",
        "eos_records": [{
            "identifier": "example_oxide_bm3",
            "model": "BM3",
            "temperature_ref": 300,
            "parameters": {"V0": 74.7, "K0": 160, "K0_prime": 4},
            "validity": {"pressure_gpa": [0, 30], "pressure_basis": "reported_exactly"}
        }, {
            "identifier": "example_oxide_vinet",
            "model": "Vinet",
            "temperature_ref": 300,
            "parameters": {"V0": 74.7, "K0": 160, "K0_prime": 4},
            "validity": {"pressure_gpa": [0, 40]},
            "range_evidence": {
                "data_pressure_gpa": [1, 30],
                "data_temperature_k": [300, 300],
                "pressure_basis": "reported_qualitatively"
            }
        }]
    });
    let exported = export_eosmat_v3(&document).unwrap();
    let record = &exported["eos_records"][0];
    assert_eq!(record["pressure_range_status"], json!("reported_exactly"));
    assert_eq!(record["validity"], json!({"pressure_gpa": [0, 30]}));
    // The data span returns to the legacy fields it came from.
    let record = &exported["eos_records"][1];
    assert!(record.get("range_evidence").is_none());
    assert_eq!(record["experimental_pressure_range_gpa"], json!([1, 30]));
    assert_eq!(
        record["experimental_temperature_range_k"],
        json!([300, 300])
    );
    assert_eq!(
        record["pressure_range_status"],
        json!("reported_qualitatively")
    );
    assert_eq!(record["validity"], json!({"pressure_gpa": [0, 40]}));
}

/// The export bookkeeping of the single-range migration restores `validity`
/// as it was: a created object leaves, a dropped temperature bound returns.
#[test]
fn historical_export_restores_the_validity_before_the_migration() {
    let record = |identifier: &str, validity: Value, evidence: Value| {
        json!({
            "identifier": identifier,
            "model": "BM3",
            "temperature_ref": 300,
            "parameters": {"V0": 74.7, "K0": 160, "K0_prime": 4},
            "validity": validity,
            "range_evidence": evidence
        })
    };
    let document = json!({
        "format_version": 5,
        "identifier": "example_oxide",
        "formula": "MgO",
        "eos_records": [
            record(
                "example_oxide_created",
                json!({"pressure_gpa": [0, 30], "pressure_basis": "reported_exactly"}),
                json!({
                    "data_pressure_gpa": [0, 30],
                    "data_temperature_k": [300, 300],
                    "legacy_validity": {"created": true}
                }),
            ),
            record(
                "example_oxide_dropped",
                json!({"pressure_gpa": [0, 40], "notes": ["Why."]}),
                json!({"legacy_validity": {"temperature_k": [300, 300]}}),
            ),
        ]
    });
    let exported = export_eosmat_v3(&document).unwrap();
    let created = &exported["eos_records"][0];
    assert!(created.get("validity").is_none());
    assert_eq!(created["experimental_pressure_range_gpa"], json!([0, 30]));
    assert_eq!(
        created["experimental_temperature_range_k"],
        json!([300, 300])
    );
    assert_eq!(created["pressure_range_status"], json!("reported_exactly"));
    let dropped = &exported["eos_records"][1];
    assert_eq!(
        dropped["validity"],
        json!({"pressure_gpa": [0, 40], "temperature_k": [300, 300], "notes": ["Why."]})
    );
}
