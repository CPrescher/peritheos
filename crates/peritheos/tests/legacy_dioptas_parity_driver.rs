//! Rust side of the repository-only legacy Dioptas parity check.
//!
//! `tests/test_legacy_dioptas_parity.py` runs this ignored test with
//! `PERITHEOS_LEGACY_DIOPTAS_DIR` (a directory of unmodified Dioptas 0.10.0
//! format-2 `*.json` material files) and `PERITHEOS_LEGACY_DIOPTAS_OUTCOMES`
//! (an output JSON path) set. It loads every file with `load_eosmat` and
//! records the load error, or each record's pressure on a small volume and
//! temperature grid, for comparison with the Python importer. Run on its own
//! the test does nothing.

use std::path::PathBuf;

use peritheos::{load_eosmat, EosRecord};
use serde_json::{json, Value};

/// Pressures at `V/V0` 1, 0.95 and 0.85; thermal records also at 1000 K and 2000 K.
fn record_grid(record: &EosRecord) -> Value {
    let reference_temperature = record.reference_temperature;
    let temperatures: Vec<f64> = if record.eos.is_thermal() {
        vec![reference_temperature, 1000.0, 2000.0]
    } else {
        vec![reference_temperature]
    };
    let mut states = Vec::new();
    for ratio in [1.0, 0.95, 0.85] {
        let volume = record.reference_volume() * ratio;
        for &temperature in &temperatures {
            let pressure = match record.pressure(volume, temperature) {
                Ok(value) if value.is_finite() => json!(value),
                Ok(value) => json!(format!("nonfinite: {value}")),
                Err(error) => json!(format!("{}: {error}", error.code())),
            };
            states
                .push(json!({"volume": volume, "temperature": temperature, "pressure": pressure}));
        }
    }
    json!({
        "identifier": record.identifier,
        "reference_volume": record.reference_volume(),
        "reference_temperature": reference_temperature,
        "states": states,
    })
}

#[test]
#[ignore = "driven by tests/test_legacy_dioptas_parity.py"]
fn legacy_dioptas_pressures() {
    let (Ok(directory), Ok(output)) = (
        std::env::var("PERITHEOS_LEGACY_DIOPTAS_DIR"),
        std::env::var("PERITHEOS_LEGACY_DIOPTAS_OUTCOMES"),
    ) else {
        return;
    };
    let mut paths: Vec<PathBuf> = std::fs::read_dir(directory)
        .unwrap()
        .map(|entry| entry.unwrap().path())
        .filter(|path| {
            path.extension()
                .is_some_and(|extension| extension == "json")
        })
        .collect();
    paths.sort();
    let mut outcomes = serde_json::Map::new();
    for path in paths {
        let name = path.file_name().unwrap().to_string_lossy().into_owned();
        let outcome = match load_eosmat(&path) {
            Ok(material) => json!({
                "outcome": "ok",
                "records": material.eos_records.iter().map(record_grid).collect::<Vec<_>>(),
            }),
            Err(error) => {
                json!({"outcome": "error", "detail": format!("{}: {error}", error.code())})
            }
        };
        outcomes.insert(name, outcome);
    }
    std::fs::write(
        output,
        serde_json::to_vec(&Value::Object(outcomes)).unwrap(),
    )
    .unwrap();
}
