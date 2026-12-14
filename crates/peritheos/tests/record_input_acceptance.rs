//! Inputs that an `EosRecord` and the `.eosmat` reader reject, as the Python
//! package does for the same record and call.
//!
//! `scripts/compare_rust_python_acceptance.py` (repository only) compares the
//! two implementations over every bundled record; these are its reduced cases.

use peritheos::{
    load_eosmat_str, EosErrorKind, EosmatErrorKind, REFERENCE_TEMPERATURE_TOLERANCE_K,
};
use serde_json::{json, Value};

fn isothermal(temperature_ref: f64) -> Value {
    json!({
        "format_version": 5,
        "identifier": "acceptance_isothermal",
        "formula": "X",
        "eos_records": [{
            "identifier": "acceptance_bm3",
            "model": "BM3",
            "temperature_ref": temperature_ref,
            "parameters": {"V0": 74.7, "K0": 160.0, "K0_prime": 4.0},
            "reference": "Synthetic acceptance case"
        }]
    })
}

fn thermal() -> Value {
    json!({
        "format_version": 5,
        "identifier": "acceptance_thermal",
        "formula": "X",
        "formula_units_per_cell": 4,
        "eos_records": [{
            "identifier": "acceptance_mgd",
            "model": "BM3",
            "temperature_ref": 300,
            "parameters": {"V0": 60.0, "K0": 120.0, "K0_prime": 4.5},
            "thermal": {
                "model": "MieGruneisenDebye",
                "parameters": {"Tr": 300, "theta0": 500, "gamma0": 1.4, "q": 1, "n": 2}
            },
            "reference": "Synthetic acceptance case"
        }]
    })
}

fn load(document: &Value) -> Result<peritheos::Material, peritheos::EosmatError> {
    load_eosmat_str(&document.to_string())
}

#[test]
fn isothermal_record_rejects_a_temperature_other_than_its_reference() {
    let material = load(&isothermal(300.0)).unwrap();
    let record = &material.eos_records[0];
    let tolerance = REFERENCE_TEMPERATURE_TOLERANCE_K;
    for temperature in [300.0, 300.0 + 0.5 * tolerance, 300.0 - 0.5 * tolerance] {
        let pressure = record.pressure(70.0, temperature).unwrap();
        assert_eq!(pressure, record.pressure(70.0, 300.0).unwrap());
        assert_eq!(
            record.volume(pressure, temperature).unwrap(),
            record.volume(pressure, 300.0).unwrap()
        );
        record.bulk_modulus(70.0, temperature).unwrap();
    }
    for temperature in [
        300.0 + 2.0 * tolerance,
        1_000.0,
        0.0,
        -1.0,
        f64::NAN,
        f64::INFINITY,
        f64::NEG_INFINITY,
    ] {
        for error in [
            record.pressure(70.0, temperature).unwrap_err(),
            record.volume(10.0, temperature).unwrap_err(),
            record.bulk_modulus(70.0, temperature).unwrap_err(),
        ] {
            assert_eq!(error.kind(), EosErrorKind::InvalidState, "{temperature}");
            assert_eq!(error.field(), Some("temperature"));
        }
    }
    let message = record.pressure(70.0, 1_000.0).unwrap_err().to_string();
    assert!(message.contains("temperature_ref"), "{message}");
}

#[test]
fn static_zero_kelvin_isothermal_record_accepts_only_zero_kelvin() {
    let material = load(&isothermal(0.0)).unwrap();
    let record = &material.eos_records[0];
    assert!(record.pressure(70.0, 0.0).unwrap().is_finite());
    assert!(record.pressure(70.0, 300.0).is_err());
    assert!(record.pressure(70.0, -1.0e-9).is_err());
}

#[test]
fn reader_rejects_a_parameter_the_model_does_not_take() {
    let mut document = isothermal(300.0);
    document["eos_records"][0]["parameters"]["K0_double_prime"] = json!(-0.03);
    let error = load(&document).unwrap_err();
    assert_eq!(error.kind(), EosmatErrorKind::InvalidRecord);
    let message = error.to_string();
    assert!(message.contains("K0_double_prime"), "{message}");
    assert!(message.contains("K0_prime"), "{message}");

    let mut document = thermal();
    document["eos_records"][0]["thermal"]["parameters"]["extra"] = json!(1.0);
    let message = load(&document).unwrap_err().to_string();
    assert!(message.contains("extra"), "{message}");

    // The optional parameters a model reads remain accepted.
    let mut document = thermal();
    document["eos_records"][0]["thermal"]["parameters"]["Cvmax"] = json!(74.8);
    load(&document).unwrap();
}

#[test]
fn reader_rejects_a_temperature_ref_that_is_not_a_number() {
    for value in [Value::Null, json!("300"), json!(true)] {
        let mut document = isothermal(300.0);
        document["eos_records"][0]["temperature_ref"] = value.clone();
        let message = load(&document).unwrap_err().to_string();
        assert!(
            message.contains("temperature_ref") || message.contains("f64"),
            "{message}"
        );
    }
    let mut document = thermal();
    document["eos_records"][0]["temperature_ref"] = Value::Null;
    assert!(load(&document).is_err());
    document["eos_records"][0]["temperature_ref"] = json!(0.0);
    assert!(load(&document).is_err());
    // Omitting it still selects the default.
    document["eos_records"][0]
        .as_object_mut()
        .unwrap()
        .remove("temperature_ref");
    assert_eq!(
        load(&document).unwrap().eos_records[0].reference_temperature,
        300.0
    );
}

fn bundled(filename: &str) -> Option<peritheos::Material> {
    let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../peritheos/data/materials")
        .join(filename);
    // The crates.io archive does not contain the bundled catalog.
    path.is_file()
        .then(|| peritheos::load_eosmat(path).unwrap())
}

#[test]
fn thermal_record_rejects_a_temperature_that_is_not_positive_and_finite() {
    let synthetic = load(&thermal()).unwrap();
    let mut records = vec![synthetic.eos_records[0].clone()];
    // The model of this record accepted 0 K before the record checked it.
    if let Some(diamond) = bundled("diamond.eosmat") {
        records.push(
            diamond
                .record("diamond_correa_2008_double_debye_log_moment_5")
                .unwrap()
                .clone(),
        );
    }
    for record in &records {
        let volume = 0.95 * record.reference_volume();
        assert!(record.pressure(volume, 1_000.0).unwrap().is_finite());
        for temperature in [0.0, -1.0, f64::NAN, f64::INFINITY] {
            for error in [
                record.pressure(volume, temperature).unwrap_err(),
                record.volume(1.0, temperature).unwrap_err(),
                record.bulk_modulus(volume, temperature).unwrap_err(),
                record
                    .thermal_pressure_increment(volume, temperature)
                    .unwrap_err(),
                record
                    .dac_thermal_pressure(volume, temperature, 0.5)
                    .unwrap_err(),
                record
                    .volume_with_dac_confinement(1.0, temperature, 0.5)
                    .unwrap_err(),
            ] {
                assert_eq!(error.field(), Some("temperature"), "{}", record.identifier);
            }
        }
    }
}

#[test]
fn zero_kelvin_model_still_accepts_zero_kelvin() {
    let Some(gold) = bundled("gold.eosmat") else {
        return;
    };
    let record = gold.record("gold_yokoo_2009_pvt_reconstruction").unwrap();
    let volume = 0.95 * record.reference_volume();
    assert!(record.pressure(volume, 0.0).unwrap().is_finite());
    assert!(record.pressure(volume, -1.0).is_err());
    assert!(record.pressure(volume, f64::NAN).is_err());
}

fn hugoniot() -> Value {
    json!({
        "format": "peritheos.material",
        "format_version": 3,
        "identifier": "shock_test",
        "name": "Shock test",
        "formula": "X",
        "phase": "alpha",
        "formula_units_per_cell": 1.0,
        "units": {
            "pressure": "GPa",
            "temperature": "K",
            "volume": "angstrom^3/conventional_unit_cell"
        },
        "eos_records": [{
            "identifier": "shock_alpha",
            "label": "Alpha principal Hugoniot",
            "equation_kind": "hugoniot",
            "loading_path": "principal",
            "branch_kind": "untransformed",
            "initial_state": {
                "phase": "alpha",
                "material_identifier": "shock_test",
                "temperature_k": 298.15,
                "pressure_gpa": 0.0,
                "density_g_cm3": 8.0
            },
            "volume_basis": {
                "kind": "formula_units",
                "formula_units": 1.0,
                "molar_mass_g_mol": 48.177_126_08
            },
            "branch_domain": {
                "particle_velocity_km_s": [0.0, 3.0],
                "kind": "phase_stability",
                "boundary_status": "reported_exactly"
            },
            "reference": "Synthetic acceptance case",
            "eos": {
                "type": "LinearUsUpHugoniot",
                "model": "linear_us_up_hugoniot",
                "parameters": {"V0": 10.0, "rho0": 8.0, "c0": 4.0, "s": 1.5, "P0": 0.0}
            },
            "parameter_errors": {},
            "fixed_parameters": [],
            "scientific_validation": {"status": "primary_source_validated"}
        }]
    })
}

#[test]
fn hugoniot_record_uses_the_absolute_reference_temperature_tolerance() {
    let material = load(&hugoniot()).unwrap();
    let record = &material.eos_records[0];
    let reference = record.reference_temperature;
    let pressure = record.pressure(8.0, reference).unwrap();
    for offset in [1.0e-10, 5.0e-9, -5.0e-9] {
        assert_eq!(record.pressure(8.0, reference + offset).unwrap(), pressure);
        record.volume(pressure, reference + offset).unwrap();
    }
    for temperature in [
        reference + 2.0e-8,
        reference - 2.0e-8,
        f64::INFINITY,
        f64::NAN,
    ] {
        for error in [
            record.pressure(8.0, temperature).unwrap_err(),
            record.volume(pressure, temperature).unwrap_err(),
        ] {
            assert_eq!(error.field(), Some("temperature"), "{temperature}");
        }
    }
}
