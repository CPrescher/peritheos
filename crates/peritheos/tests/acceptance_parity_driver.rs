//! Rust side of the repository-only Rust/Python input-acceptance comparison.
//!
//! `scripts/compare_rust_python_acceptance.py` writes a case file, runs this
//! ignored test with `PERITHEOS_ACCEPTANCE_CASES` and
//! `PERITHEOS_ACCEPTANCE_OUTCOMES` set, and compares the recorded outcomes
//! with the pure-Python `EOSRecord`. Run on its own the test does nothing.
//!
//! Arguments are strings so that `nan` and `inf` survive JSON.

use std::collections::HashMap;

use peritheos::{load_eosmat, EosRecord, Material};
use serde_json::{json, Value};

fn number(value: &Value) -> f64 {
    value
        .as_str()
        .expect("arguments are strings")
        .parse()
        .expect("arguments parse as f64")
}

fn call(record: &EosRecord, method: &str, args: &[f64]) -> Result<f64, String> {
    let result = match (method, args) {
        ("pressure", [volume, temperature]) => record.pressure(*volume, *temperature),
        ("volume", [pressure, temperature]) => record.volume(*pressure, *temperature),
        ("thermal_pressure_increment", [volume, temperature]) => {
            record.thermal_pressure_increment(*volume, *temperature)
        }
        ("dac_thermal_pressure", [volume, temperature, f_dac]) => {
            record.dac_thermal_pressure(*volume, *temperature, *f_dac)
        }
        ("volume_with_dac_confinement", [pressure, temperature, f_dac]) => {
            record.volume_with_dac_confinement(*pressure, *temperature, *f_dac)
        }
        _ => panic!("unknown method {method} with {} arguments", args.len()),
    };
    result.map_err(|error| format!("{}: {error}", error.code()))
}

fn outcome(result: Result<f64, String>) -> Value {
    match result {
        Ok(value) if value.is_finite() => json!({"outcome": "ok", "value": value}),
        Ok(value) => json!({"outcome": "nonfinite", "detail": value.to_string()}),
        Err(detail) => json!({"outcome": "error", "detail": detail}),
    }
}

#[test]
#[ignore = "driven by scripts/compare_rust_python_acceptance.py"]
fn record_acceptance_outcomes() {
    let (Ok(cases), Ok(output)) = (
        std::env::var("PERITHEOS_ACCEPTANCE_CASES"),
        std::env::var("PERITHEOS_ACCEPTANCE_OUTCOMES"),
    ) else {
        return;
    };
    let cases: Value = serde_json::from_slice(&std::fs::read(cases).unwrap()).unwrap();
    let mut materials: HashMap<String, Result<Material, String>> = HashMap::new();
    let mut load = |path: &str| {
        materials
            .entry(path.to_owned())
            .or_insert_with(|| {
                load_eosmat(path).map_err(|error| format!("{}: {error}", error.code()))
            })
            .clone()
    };
    let loads: Vec<Value> = cases["loads"]
        .as_array()
        .unwrap()
        .iter()
        .map(|path| match load(path.as_str().unwrap()) {
            Ok(_) => json!({"outcome": "ok"}),
            Err(detail) => json!({"outcome": "error", "detail": detail}),
        })
        .collect();
    let calls: Vec<Value> = cases["calls"]
        .as_array()
        .unwrap()
        .iter()
        .map(|case| {
            let Ok(material) = load(case["file"].as_str().unwrap()) else {
                return json!({"outcome": "not loaded"});
            };
            let Some(record) = material.record(case["record"].as_str().unwrap()) else {
                return json!({"outcome": "no such record"});
            };
            let args: Vec<f64> = case["args"]
                .as_array()
                .unwrap()
                .iter()
                .map(number)
                .collect();
            outcome(call(record, case["method"].as_str().unwrap(), &args))
        })
        .collect();
    std::fs::write(
        output,
        serde_json::to_vec(&json!({"loads": loads, "calls": calls})).unwrap(),
    )
    .unwrap();
}
