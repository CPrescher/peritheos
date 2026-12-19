use std::error::Error;
use std::fs;
use std::path::{Path, PathBuf};

use serde_json::{json, Value};

use peritheos::{
    load_eosmat, load_eosmat_str, save_eosmat, serialize_eosmat, validate_eosmat_document,
    EosmatError, EosmatErrorKind, Material,
};

fn materials_directory() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../peritheos/data/materials")
}

fn load_bundled_material(filename: &str) -> Option<Material> {
    let path = materials_directory().join(filename);
    if !path.is_file() {
        eprintln!(
            "skipping bundled-material integration test because {} is not packaged with the Rust crate",
            path.display()
        );
        return None;
    }
    Some(load_eosmat(path).unwrap())
}

fn simple_document() -> &'static str {
    r#"{
        "format": "peritheos.material",
        "format_version": 3,
        "identifier": "test_material",
        "name": "Test material",
        "formula": "X",
        "units": {
            "pressure": "GPa",
            "temperature": "K",
            "volume": "angstrom^3/conventional_unit_cell"
        },
        "extension": {"preserved": true},
        "eos_records": [{
            "identifier": "test_bm3",
            "label": "Test BM3",
            "default": true,
            "reference": "Synthetic test record",
            "eos": {
                "type": "BM3",
                "model": "birch_murnaghan_3",
                "parameters": {"V0": 10.0, "K0": 160.0, "K0_prime": 4.0}
            },
            "parameter_errors": {},
            "fixed_parameters": [],
            "scientific_validation": {"status": "primary_source_validated"},
            "record_extension": 42
        }]
    }"#
}

#[test]
fn canonical_documents_validate_serialize_and_round_trip_without_losing_extensions() {
    let document = serde_json::from_str(simple_document()).unwrap();
    validate_eosmat_document(&document).unwrap();

    let serialized = serialize_eosmat(&document).unwrap();
    assert!(serialized.ends_with('\n'));
    let reloaded = load_eosmat_str(&serialized).unwrap();
    assert_eq!(reloaded.document, document);
    assert_eq!(reloaded.document["extension"]["preserved"], true);
    assert_eq!(reloaded.eos_records[0].document["record_extension"], 42);

    let unique = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .unwrap()
        .as_nanos();
    let path = std::env::temp_dir().join(format!(
        "peritheos-eosmat-roundtrip-{}-{unique}.eosmat",
        std::process::id()
    ));
    save_eosmat(&path, &document).unwrap();
    let saved = load_eosmat(&path).unwrap();
    fs::remove_file(path).unwrap();
    assert_eq!(saved.document, document);

    saved.validate().unwrap();
    assert!(saved.to_json().unwrap().ends_with('\n'));
    let path = std::env::temp_dir().join(format!(
        "peritheos-eosmat-method-save-{}-{unique}.eosmat",
        std::process::id()
    ));
    saved.save(&path).unwrap();
    fs::remove_file(path).unwrap();
}

#[test]
fn parameter_error_units_are_explicit_and_negative_errors_are_rejected() {
    let original: Value = serde_json::from_str(simple_document()).unwrap();
    for basis in ["public", "model"] {
        let mut document = original.clone();
        document["eos_records"][0]["parameter_error_volume_basis"] = json!(basis);
        document["eos_records"][0]["parameter_errors"] = json!({"V0": 0.0});
        document["eos_records"][0]["parameter_covariance"] = json!({
            "volume_basis": basis, "parameter_order": ["V0"], "matrix": [[0.0]]
        });
        validate_eosmat_document(&document).unwrap();
        let serialized = serialize_eosmat(&document).unwrap();
        assert_eq!(load_eosmat_str(&serialized).unwrap().document, document);
    }
    let mut negative = original.clone();
    negative["eos_records"][0]["parameter_errors"] = json!({"V0": -0.01});
    assert!(validate_eosmat_document(&negative)
        .unwrap_err()
        .to_string()
        .contains("nonnegative"));
    let mut thermal = original.clone();
    thermal["formula_units_per_cell"] = json!(4);
    thermal["eos_records"][0]["thermal"] = json!({
        "type": "MieGruneisenDebye", "model": "mie_gruneisen_debye",
        "parameters": {"Tr": 300.0, "theta0": 761.0, "gamma0": 1.442, "q": 1.0, "n": 2.0},
        "parameter_errors": {"gamma0": -0.01}, "fixed_parameters": []
    });
    assert!(validate_eosmat_document(&thermal)
        .unwrap_err()
        .to_string()
        .contains("nonnegative"));
    // Native v4 annotations take the same thermal validation path.
    let native = json!({
        "format_version": 4, "identifier": "test_material", "formula": "X",
        "formula_units_per_cell": 4,
        "eos_records": [{
            "identifier": "test_bm3", "model": "BM3",
            "parameters": {"V0": 10.0, "K0": 160.0, "K0_prime": 4.0},
            "thermal": {"model": "MieGruneisenDebye", "parameters": {
                "Tr": 300.0, "theta0": 761.0,
                "gamma0": {"value": 1.442, "error": -0.01}, "q": 1.0, "n": 2.0
            }}
        }]
    });
    assert!(validate_eosmat_document(&native)
        .unwrap_err()
        .to_string()
        .contains("nonnegative"));
    for bad in [json!("unknown"), Value::Null, json!({}), json!([])] {
        let mut document = original.clone();
        document["eos_records"][0]["parameter_error_volume_basis"] = bad.clone();
        assert!(validate_eosmat_document(&document).is_err());
        let mut document = original.clone();
        document["eos_records"][0]["parameter_covariance"] = json!({
            "volume_basis": bad, "parameter_order": ["V0"], "matrix": [[0.01]]
        });
        assert!(validate_eosmat_document(&document).is_err());
    }
}

#[test]
fn pressure_scale_variants_are_explicit_references_and_round_trip_losslessly() {
    let mut document: Value = serde_json::from_str(simple_document()).unwrap();
    let mut variant = document["eos_records"][0].clone();
    variant["identifier"] = json!("alternate_scale_bm3");
    variant["label"] = json!("Published alternative pressure scale");
    variant["default"] = json!(false);
    variant["pressure_scale_variant_of"] = json!("test_bm3");
    variant["eos"]["parameters"]["K0"] = json!(170.0);
    document["eos_records"]
        .as_array_mut()
        .unwrap()
        .push(variant);
    let material = load_eosmat_str(&document.to_string()).unwrap();
    assert_eq!(material.source_records().count(), 1);
    assert_eq!(material.equilibrium_records().count(), 1);
    assert_eq!(material.reference_variants().count(), 1);
    let reference = material.record("alternate_scale_bm3").unwrap();
    assert_eq!(reference.pressure_scale_variant_of(), Some("test_bm3"));
    assert!(reference.pressure(9.0, 300.0).unwrap().is_finite());
    assert_eq!(material.default_record().unwrap().identifier, "test_bm3");
    validate_eosmat_document(&document).unwrap();

    for bad in [
        Value::Null,
        json!(""),
        json!("missing"),
        json!("alternate_scale_bm3"),
    ] {
        let mut malformed = document.clone();
        malformed["eos_records"][1]["pressure_scale_variant_of"] = bad;
        assert!(validate_eosmat_document(&malformed).is_err());
    }
    let mut malformed = document.clone();
    malformed["eos_records"][1]["default"] = json!(true);
    assert!(validate_eosmat_document(&malformed).is_err());
    let mut malformed = document.clone();
    malformed["eos_records"][0]["pressure_scale_variant_of"] = json!("alternate_scale_bm3");
    assert!(validate_eosmat_document(&malformed).is_err());
    let mut malformed = document.clone();
    malformed["eos_records"][1]["fixed_parameters"] = json!(["K0"]);
    assert!(validate_eosmat_document(&malformed).is_err());
    let serialized = serialize_eosmat(&document).unwrap();
    assert_eq!(load_eosmat_str(&serialized).unwrap().document, document);
}

#[test]
fn small_thermal_coefficients_preserve_float_bits_through_json() {
    let mut document: serde_json::Value = serde_json::from_str(simple_document()).unwrap();
    let coefficient = 3.966_480_264_994_109_7e-10_f64;
    document["eos_records"][0]["coefficient_extension"] = serde_json::json!(coefficient);
    let serialized = serialize_eosmat(&document).unwrap();
    let reloaded = load_eosmat_str(&serialized).unwrap();
    assert_eq!(
        reloaded.document["eos_records"][0]["coefficient_extension"]
            .as_f64()
            .unwrap()
            .to_bits(),
        coefficient.to_bits()
    );
    assert_eq!(reloaded.document, document);
}

#[test]
fn static_isothermal_record_accepts_zero_kelvin_reference_temperature() {
    let source = simple_document().replace(
        "\"default\": true,",
        "\"default\": true, \"equation_kind\": \"isothermal\", \"temperature_ref\": 0.0,",
    );
    let material = load_eosmat_str(&source).unwrap();
    let record = material.record("test_bm3").unwrap();

    assert!(record.reference_temperature.abs() < f64::EPSILON);
    assert!(record.pressure(9.0, 0.0).unwrap().is_finite());

    let error =
        load_eosmat_str(&source.replace("\"temperature_ref\": 0.0", "\"temperature_ref\": -1.0"))
            .unwrap_err();
    assert!(error.to_string().contains("static 0 K isothermal"));
}

#[test]
fn loaded_thermal_record_exposes_dac_forward_state_in_cell_units() {
    let Some(material) = load_bundled_material("diamond.eosmat") else {
        return;
    };
    let record = material
        .record("diamond_benedict_2014_double_debye_4")
        .unwrap();
    let cold_pressure = 60.0;
    let temperature = 2000.0;
    let f_dac = 0.25;

    let heated_volume = record
        .volume_with_dac_confinement(cold_pressure, temperature, f_dac)
        .unwrap();
    let thermal_increment = record
        .thermal_pressure_increment(heated_volume, temperature)
        .unwrap();
    let confinement_pressure = record
        .dac_thermal_pressure(heated_volume, temperature, f_dac)
        .unwrap();

    assert_close(confinement_pressure, f_dac * thermal_increment, 1.0e-12);
    assert_close(
        record.pressure(heated_volume, temperature).unwrap(),
        cold_pressure + confinement_pressure,
        1.0e-10,
    );

    let isothermal = material.record("diamond_dewaele_2008_vinet_2").unwrap();
    assert!(isothermal
        .thermal_pressure_increment(40.0, temperature)
        .is_err());
    assert!(isothermal
        .dac_thermal_pressure(40.0, temperature, f_dac)
        .is_err());
    assert!(isothermal
        .volume_with_dac_confinement(cold_pressure, temperature, f_dac)
        .is_err());
}

#[test]
fn bundled_ma_2024_kcl_scale_preserves_molar_units_and_source_metadata() {
    let Some(material) = load_bundled_material("kcl.eosmat") else {
        return;
    };
    let record = material.record("kcl_b2_ma_2024_bm3_mgd").unwrap();
    let cell_per_molar = 1e24 / 6.022_140_76e23;
    assert_close(record.reference_volume(), 32.48 * cell_per_molar, 1e-12);
    // Independent BM3 and Debye quadrature at a compressed, heated state.
    assert_close(
        record.pressure(15.0 * cell_per_molar, 300.0).unwrap(),
        111.121_801_384_307_69,
        2e-7,
    );
    assert_close(
        record.pressure(15.0 * cell_per_molar, 2000.0).unwrap(),
        115.941_740_825_198_25,
        2e-7,
    );
    let volume = record.volume(100.0, 2000.0).unwrap();
    assert_close(record.pressure(volume, 2000.0).unwrap(), 100.0, 1e-8);
    // Bundled files name defaults in the material default_records map.
    assert!(record.document.get("default").is_none());
    assert!(!record.is_default);
    let restored = load_eosmat_str(&material.to_json().unwrap()).unwrap();
    assert_eq!(restored.document, material.document);
}

#[test]
fn morard_fes_accepted_source_round_trips_and_matches_independent_quadrature() {
    let Some(material) = load_bundled_material("fes_vi.eosmat") else {
        return;
    };
    // Acceptance is based on parameter agreement. Preserve its separate
    // residual qualification while checking the unchanged source equation.
    let record = material.record("fes_vi_morard_2026_bm3_mgd").unwrap();
    let cell_per_molar = 4e24 / 6.022_140_76e23;
    assert_close(record.reference_volume(), 15.4 * cell_per_molar, 1e-12);
    assert_close(
        record.pressure(12.0 * cell_per_molar, 1500.0).unwrap(),
        62.807_965_574_214_904,
        2e-7,
    );
    let volume = record.volume(100.0, 2000.0).unwrap();
    assert_close(record.pressure(volume, 2000.0).unwrap(), 100.0, 1e-8);
    assert_eq!(
        material.document["eos_records"][0]["evidence"]["scientific_validation"]["status"],
        "primary_source_validated"
    );
    assert_eq!(
        material.document["eos_records"][0]["evidence"]["scientific_validation"]
            ["residual_discrepancy_blocks_use"],
        false
    );
    let restored = load_eosmat_str(&material.to_json().unwrap()).unwrap();
    assert_eq!(restored.document, material.document);
}

#[test]
fn bundled_dewaele_2006_iron_scale_loads_and_reproduces_fischer_pressure() {
    let Some(material) = load_bundled_material("iron.eosmat") else {
        return;
    };
    let record = material.record("iron_dewaele_2006_vinet_thermal").unwrap();

    assert_close(record.reference_volume(), 22.428, 1.0e-14);
    assert_close(record.pressure(22.428, 300.0).unwrap(), 0.0, 1.0e-14);
    assert_close(
        record.pressure(17.212_159_365_268_64, 1442.66).unwrap(),
        95.195_764_136_542_34,
        1.0e-12,
    );
}

#[test]
fn bundled_crichton_vanadium_preserves_absolute_temperature_expansivity() {
    let Some(material) = load_bundled_material("vanadium_bcc.eosmat") else {
        return;
    };
    let record = material
        .record("vanadium_bcc_crichton_2016_bm3_thermal")
        .unwrap();
    // Independently digitized Figure 2 high-P, high-T curve, in its original
    // pre-relaxation volume normalization (different from the fitted V0).
    let pressure = 11.356_521_74;
    let volume = record.volume(pressure, 1000.0).unwrap();
    assert_close(volume / (27.995 / 1.005), 0.952_121_21, 0.001);
    assert_close(record.pressure(volume, 1000.0).unwrap(), pressure, 1e-9);
    let restored = load_eosmat_str(&material.to_json().unwrap()).unwrap();
    assert_eq!(restored.document, material.document);
}

#[test]
fn bundled_suzuki_epsilon_feooh_uses_reference_temperature_expansivity() {
    let Some(material) = load_bundled_material("e_feooh.eosmat") else {
        return;
    };
    let record = material
        .record("e_feooh_suzuki_2016_bm3_thermal_2")
        .unwrap();

    assert_close(record.pressure(66.278, 300.0).unwrap(), 0.0, 1.0e-12);
    assert_close(
        record.pressure(62.63, 700.0).unwrap(),
        10.833_562_803_310_029,
        1.0e-11,
    );
}

#[test]
fn bundled_anzellini_iridium_uses_bm3_holland_powell_thermal_pressure() {
    let Some(material) = load_bundled_material("iridium.eosmat") else {
        return;
    };
    let record = material.record("iridium_anzellini_2025_bm3_1").unwrap();

    assert_eq!(
        record.eos.isothermal_model_identifier(),
        "birch_murnaghan_3"
    );
    assert_eq!(
        record.eos.thermal_model_identifier(),
        Some("holland_powell_thermal_pressure")
    );
    assert_close(record.pressure(56.62, 300.0).unwrap(), 0.0, 1.0e-12);
    assert_close(
        record.pressure(52.0, 2000.0).unwrap(),
        46.256_015_001_654_87,
        1.0e-11,
    );
}

#[test]
fn qin_2023_calcium_ferrite_records_load_and_reproduce_high_pressure_states() {
    let cases = [
        (
            "na093al102si100o4_calcium_ferrite.eosmat",
            "na093al102si100o4_calcium_ferrite_qin_2023_bm3_1",
            207.3,
            40.609_612_068_923_79,
        ),
        (
            "na088al099fe013si094o4_calcium_ferrite.eosmat",
            "na088al099fe013si094o4_calcium_ferrite_qin_2023_bm3_1",
            206.6,
            43.209_378_809_850_9,
        ),
    ];

    for (filename, identifier, volume, expected_pressure) in cases {
        let Some(material) = load_bundled_material(filename) else {
            return;
        };
        let record = material.record(identifier).unwrap();

        assert_eq!(
            record.eos.isothermal_model_identifier(),
            "birch_murnaghan_3"
        );
        assert_close(
            record.pressure(volume, 293.0).unwrap(),
            expected_pressure,
            1.0e-12,
        );
        assert_close(
            record.volume(expected_pressure, 293.0).unwrap(),
            volume,
            1.0e-12,
        );
    }
}

#[test]
fn luo_mgo_eosmat_preserves_absolute_thermal_pressure() {
    let Some(material) = load_bundled_material("mgo.eosmat") else {
        return;
    };
    let record = material.record("mgo_b1_luo_2023_vinet_thermal_5").unwrap();
    let ambient_cell_volume = 74.569_767_758_6;
    let table_volume = ambient_cell_volume * (1.0 - 0.42);

    assert_eq!(record.eos.isothermal_model_identifier(), "vinet");
    assert_eq!(
        record.eos.thermal_model_identifier(),
        Some("second_order_taylor_thermal_pressure")
    );
    assert_close(
        record.pressure(table_volume, 8500.0).unwrap(),
        342.01,
        1.5 / 342.01,
    );

    let cold_reference_volume = 74.074_102_512_3;
    let baseline = record.pressure(cold_reference_volume, 300.0).unwrap();
    assert!(baseline.abs() > 1.0e-3);
    assert_close(
        record
            .thermal_pressure_increment(table_volume, 300.0)
            .unwrap(),
        0.0,
        1.0e-12,
    );
}

#[test]
fn double_debye_eosmat_reference_temperature_anchors_the_dewaele_isotherm() {
    let Some(material) = load_bundled_material("diamond.eosmat") else {
        return;
    };
    let reference = material.record("diamond_dewaele_2008_vinet_2").unwrap();
    let cases = [
        (
            "diamond_benedict_2014_double_debye_4",
            "diamond_benedict_2014_dewaele_anchored",
        ),
        (
            "diamond_correa_2008_double_debye_log_moment_5",
            "diamond_correa_2008_dewaele_anchored",
        ),
    ];
    let volume = 40.0;
    let temperature = 3000.0;

    for (absolute_identifier, anchored_identifier) in cases {
        let absolute = material.record(absolute_identifier).unwrap();
        let anchored = material.record(anchored_identifier).unwrap();
        let reference_pressure = reference.pressure(volume, 298.0).unwrap();
        let expected = reference_pressure + absolute.pressure(volume, temperature).unwrap()
            - absolute.pressure(volume, 298.0).unwrap();

        assert_close(
            anchored.pressure(volume, 298.0).unwrap(),
            reference_pressure,
            1.0e-12,
        );
        assert_close(
            anchored.pressure(volume, temperature).unwrap(),
            expected,
            1.0e-12,
        );
    }
}

fn assert_close(actual: f64, expected: f64, relative_tolerance: f64) {
    assert!(
        (actual - expected).abs() <= relative_tolerance * expected.abs().max(1.0),
        "actual {actual:.17e} differs from expected {expected:.17e}"
    );
}

#[test]
fn decoding_and_io_errors_retain_kinds_codes_and_sources() {
    let json_error = load_eosmat_str("{").unwrap_err();
    assert_eq!(json_error.kind(), EosmatErrorKind::Json);
    assert_eq!(json_error.code(), "eosmat.json");
    assert!(json_error.source().is_some());
    assert_eq!(json_error.record_identifier(), None);
    assert!(json_error.to_string().contains("invalid eosmat JSON"));

    let missing = std::env::temp_dir().join(format!(
        "peritheos-missing-{}-never-created.eosmat",
        std::process::id()
    ));
    let io_error = load_eosmat(missing).unwrap_err();
    assert_eq!(io_error.kind(), EosmatErrorKind::Io);
    assert_eq!(io_error.code(), "eosmat.io");
    assert!(io_error.source().is_some());
    assert_eq!(io_error.record_identifier(), None);
}

#[test]
fn public_validation_rejects_ambiguous_defaults_and_covariance_shapes() {
    let mut document: serde_json::Value = serde_json::from_str(simple_document()).unwrap();
    let duplicate = document["eos_records"][0].clone();
    document["eos_records"]
        .as_array_mut()
        .unwrap()
        .push(duplicate);
    let error = validate_eosmat_document(&document).unwrap_err();
    assert_eq!(error.kind(), EosmatErrorKind::InvalidDocument);
    assert_eq!(error.code(), "eosmat.invalid_document");
    assert!(error
        .to_string()
        .contains("duplicate EOS record identifier"));

    let mut document: serde_json::Value = serde_json::from_str(simple_document()).unwrap();
    document["eos_records"][0]["parameter_covariance"] = serde_json::json!({
        "parameter_order": ["K0", "K0_prime"],
        "matrix": [[1.0, 0.0]]
    });
    let error = validate_eosmat_document(&document).unwrap_err();
    assert!(error.to_string().contains("square matrix"));

    let mut document: serde_json::Value = serde_json::from_str(simple_document()).unwrap();
    document["eos_records"][0]["record_kind"] = serde_json::json!("refit");
    let error = validate_eosmat_document(&document).unwrap_err();
    assert!(error.to_string().contains("refit records require"));
}

#[test]
fn public_validation_reports_each_document_section_with_context() {
    let base: serde_json::Value = serde_json::from_str(simple_document()).unwrap();
    let mut invalid_documents = Vec::new();

    for (pointer, replacement, expected) in [
        ("/format", serde_json::json!("unknown"), "supported formats"),
        ("/name", serde_json::Value::Null, "name must be a string"),
        ("/identifier", serde_json::json!(""), "non-empty identifier"),
        (
            "/eos_records",
            serde_json::json!({}),
            "eos_records must be a JSON array",
        ),
        (
            "/eos_records/0/label",
            serde_json::Value::Null,
            "label must be a string",
        ),
        (
            "/eos_records/0/identifier",
            serde_json::json!(""),
            "identifier must be a non-empty string",
        ),
        (
            "/eos_records/0/reference",
            serde_json::json!(7),
            "reference must be a string or object",
        ),
        (
            "/eos_records/0/parameter_errors",
            serde_json::json!([]),
            "parameter_errors must be a JSON object",
        ),
        (
            "/eos_records/0/fixed_parameters",
            serde_json::json!({}),
            "fixed_parameters must be a JSON array",
        ),
        (
            "/eos_records/0/scientific_validation/status",
            serde_json::json!("unknown"),
            "scientific_validation.status is invalid",
        ),
    ] {
        let mut document = base.clone();
        *document.pointer_mut(pointer).unwrap() = replacement;
        invalid_documents.push((document, expected));
    }

    assert!(matches!(
        validate_eosmat_document(&serde_json::Value::Null),
        Err(EosmatError::InvalidDocument(_))
    ));
    for (document, expected) in invalid_documents {
        let error = validate_eosmat_document(&document).unwrap_err();
        assert!(
            error.to_string().contains(expected),
            "expected {expected:?} in {error}"
        );
    }
}

#[test]
fn public_validation_reports_optional_material_and_record_sections() {
    let base: serde_json::Value = serde_json::from_str(simple_document()).unwrap();
    let mut invalid_documents = Vec::new();

    for (field, replacement, expected) in [
        (
            "formula_units_per_cell",
            serde_json::json!(0.0),
            "must be greater than zero",
        ),
        ("aliases", serde_json::json!({}), "must be a JSON array"),
        ("lattice", serde_json::json!({}), "lattice.a is required"),
    ] {
        let mut document = base.clone();
        document[field] = replacement;
        invalid_documents.push((document, expected));
    }

    for (field, replacement, expected) in [
        (
            "parameter_error_confidence",
            serde_json::json!(1.0),
            "must lie between zero and one",
        ),
        (
            "volume",
            serde_json::json!([]),
            "volume must be a JSON object",
        ),
        (
            "parameter_covariance",
            serde_json::json!({"parameter_order": ["K0"]}),
            "matrix is required",
        ),
        (
            "thermal",
            serde_json::json!([]),
            "thermal must be a JSON object",
        ),
        (
            "experimental_pressure_range_gpa",
            serde_json::json!([2.0, 1.0]),
            "must be ordered",
        ),
        (
            "validity",
            serde_json::json!([]),
            "validity must be a JSON object",
        ),
    ] {
        let mut document = base.clone();
        document["eos_records"][0][field] = replacement;
        invalid_documents.push((document, expected));
    }

    for (document, expected) in invalid_documents {
        let error = validate_eosmat_document(&document).unwrap_err();
        assert!(
            error.to_string().contains(expected),
            "expected {expected:?} in {error}"
        );
    }

    let mut document: serde_json::Value = serde_json::from_str(simple_document()).unwrap();
    document["phase"] = serde_json::json!(7);
    assert!(validate_eosmat_document(&document)
        .unwrap_err()
        .to_string()
        .contains("phase must be a string"));

    let mut document: serde_json::Value = serde_json::from_str(simple_document()).unwrap();
    document["eos_records"][0]["validity"] = serde_json::json!({
        "pressure_gpa": [0.0],
        "temperature_k": [300.0, 300.0],
        "notes": []
    });
    assert!(validate_eosmat_document(&document)
        .unwrap_err()
        .to_string()
        .contains("must contain two values"));

    let mut document: serde_json::Value = serde_json::from_str(simple_document()).unwrap();
    document["eos_records"][0]
        .as_object_mut()
        .unwrap()
        .remove("parameter_errors");
    assert!(validate_eosmat_document(&document)
        .unwrap_err()
        .to_string()
        .contains("parameter_errors is required"));

    let mut document: serde_json::Value = serde_json::from_str(simple_document()).unwrap();
    document["eos_records"][0]["fixed_parameters"] = serde_json::json!([7]);
    assert!(validate_eosmat_document(&document)
        .unwrap_err()
        .to_string()
        .contains("fixed_parameters must contain strings"));
}

#[test]
fn public_validation_reports_pressure_calibration_errors() {
    let mut base: serde_json::Value = serde_json::from_str(simple_document()).unwrap();
    base["eos_records"][0]["pressure_calibration"] = serde_json::json!({
        "status": "resolved",
        "methods": [{
            "kind": "ruby_fluorescence",
            "reference": "Synthetic ruby calibration",
            "reference_calibration_record": "ruby_mao_1986",
            "source_location": "Methods"
        }],
        "recalculation": {"status": "missing_calibrant_observations"}
    });
    validate_eosmat_document(&base).unwrap();

    let mut cases = Vec::new();
    for (pointer, replacement, expected) in [
        (
            "/eos_records/0/pressure_calibration/status",
            serde_json::json!("invalid"),
            "status is invalid",
        ),
        (
            "/eos_records/0/pressure_calibration/methods",
            serde_json::json!({}),
            "methods must be a JSON array",
        ),
        (
            "/eos_records/0/pressure_calibration/methods/0/kind",
            serde_json::json!("invalid"),
            "kind is invalid",
        ),
        (
            "/eos_records/0/pressure_calibration/methods/0/source_location",
            serde_json::json!(""),
            "source_location must be a non-empty string",
        ),
        (
            "/eos_records/0/pressure_calibration/methods/0/reference",
            serde_json::json!([]),
            "reference must be a string or object",
        ),
        (
            "/eos_records/0/pressure_calibration/methods/0/reference_calibration_record",
            serde_json::json!(""),
            "reference_calibration_record must be a non-empty string",
        ),
        (
            "/eos_records/0/pressure_calibration/recalculation",
            serde_json::json!([]),
            "recalculation must be a JSON object",
        ),
        (
            "/eos_records/0/pressure_calibration/recalculation/status",
            serde_json::json!("invalid"),
            "recalculation.status is invalid",
        ),
    ] {
        let mut document = base.clone();
        *document.pointer_mut(pointer).unwrap() = replacement;
        cases.push((document, expected));
    }

    let mut document = base.clone();
    document["eos_records"][0]["pressure_calibration"]["methods"] = serde_json::json!([]);
    cases.push((document, "methods must not be empty"));

    let mut document = base.clone();
    let method = &mut document["eos_records"][0]["pressure_calibration"]["methods"][0];
    method["reference_eos_record"] = serde_json::json!("");
    cases.push((document, "reference_eos_record must be a non-empty string"));

    let mut document = base.clone();
    let method = &mut document["eos_records"][0]["pressure_calibration"]["methods"][0];
    method["reference_eos_record"] = serde_json::json!("test_bm3");
    cases.push((document, "requires an equation_of_state method"));

    let mut document = base.clone();
    let method = &mut document["eos_records"][0]["pressure_calibration"]["methods"][0];
    method["kind"] = serde_json::json!("ambient_pressure");
    cases.push((document, "requires a ruby_fluorescence method"));

    let mut document = base.clone();
    let method = &mut document["eos_records"][0]["pressure_calibration"]["methods"][0];
    method["kind"] = serde_json::json!("equation_of_state");
    method.as_object_mut().unwrap().remove("reference");
    method
        .as_object_mut()
        .unwrap()
        .remove("reference_calibration_record");
    cases.push((document, "reference is required for an EOS method"));

    for (document, expected) in cases {
        let error = validate_eosmat_document(&document).unwrap_err();
        assert!(
            error.to_string().contains(expected),
            "expected {expected:?} in {error}"
        );
    }
}

#[test]
fn canonical_document_loads_as_an_executable_model_and_preserves_extensions() {
    let material = load_eosmat_str(simple_document()).unwrap();
    assert_eq!(material.identifier, "test_material");
    assert_eq!(material.document["extension"]["preserved"], true);

    let record = material.default_record().unwrap();
    assert_eq!(material.hugoniot_records().count(), 0);
    assert_eq!(material.equilibrium_records().count(), 1);
    assert_eq!(record.identifier, "test_bm3");
    assert_eq!(
        record.eos.isothermal_model_identifier(),
        "birch_murnaghan_3"
    );
    assert_eq!(record.eos.thermal_model_identifier(), None);
    assert_eq!(record.document["record_extension"], 42);
    assert!((record.reference_volume() - 10.0).abs() < f64::EPSILON);
    assert!(record.pressure(10.0, 300.0).unwrap().abs() < f64::EPSILON);
    // An isothermal record has no thermal correction for another temperature.
    assert!(record.pressure(10.0, 900.0).is_err());
    assert!(record.pressure(9.0, 300.0).unwrap() > 0.0);

    let pressure = record.pressure(8.5, 300.0).unwrap();
    let recovered = record.volume(pressure, 300.0).unwrap();
    assert!((recovered - 8.5).abs() < 1.0e-10);
}

#[test]
fn legacy_dioptas_format_two_is_accepted_and_identifiers_are_generated() {
    let source = r#"{
        "format_version": 2,
        "name": "Legacy Test",
        "formula": "X",
        "eos_records": [{
            "label": "Legacy Vinet",
            "eos": {
                "type": "Vinet",
                "parameters": {"V0": 12.0, "K0": 150.0, "K0_prime": 4.2}
            },
            "thermal": {
                "type": "LinearThermalPressure",
                "parameters": {"Tr": 300.0, "alpha_KT": 0.005}
            }
        }]
    }"#;
    let material = load_eosmat_str(source).unwrap();
    assert_eq!(material.identifier, "legacy_test");
    assert_eq!(material.eos_records[0].identifier, "legacy_vinet");
    assert_eq!(
        material.eos_records[0].eos.thermal_model_identifier(),
        Some("linear_thermal_pressure")
    );
    assert!((material.eos_records[0].reference_volume() - 12.0).abs() < f64::EPSILON);
    assert!((material.eos_records[0].pressure(12.0, 500.0).unwrap() - 1.0).abs() < 1.0e-12);

    // A parameter the model does not take is rejected in legacy files too.
    let extra = source.replace(
        "\"K0_prime\": 4.2",
        "\"K0_prime\": 4.2, \"K0_double_prime\": 0.0",
    );
    let error = load_eosmat_str(&extra).unwrap_err().to_string();
    assert!(error.contains("K0_double_prime"), "{error}");
}

/// A legacy Dioptas format-2 material with one record of the given components.
fn legacy_document(eos: &Value, thermal: &Value) -> String {
    json!({
        "format_version": 2,
        "name": "Legacy Thermal",
        "formula": "MgO",
        "formula_units_per_cell": 4,
        "eos_records": [{"label": "Legacy record", "eos": eos, "thermal": thermal}]
    })
    .to_string()
}

fn legacy_error(eos: &Value, thermal: &Value) -> String {
    load_eosmat_str(&legacy_document(eos, thermal))
        .expect_err("the legacy record omits a required parameter")
        .to_string()
}

#[test]
fn legacy_dioptas_records_missing_a_parameter_name_the_type_and_the_dioptas_fallback() {
    // Dioptas 0.10.0 fills these omissions from the formula or a default
    // temperature when it builds a phase; Peritheos does not, as in Python.
    let bm3 = json!({"type": "BM3", "parameters": {"V0": 70.0, "K0": 160.0, "K0_prime": 5.0}});
    let mgd = json!({"type": "MieGruneisenDebye",
                     "parameters": {"Tr": 300.0, "theta0": 700.0, "gamma0": 1.5, "q": 1.0}});
    let message = legacy_error(&bm3, &mgd);
    assert!(
        message.contains("thermal type \"MieGruneisenDebye\" requires parameter n"),
        "{message}"
    );
    assert!(
        message.contains("counts the atoms of the material formula"),
        "{message}"
    );

    let sokolova = json!({"type": "Sokolova2016", "parameters": {
        "Tr": 298.15, "QE1o": 700.0, "mE1": 3.0, "QE2o": 400.0, "mE2": 3.0,
        "delta": -0.2, "t": 0.3, "a_0": 0.0, "m": 0.0, "g": 0.0, "e_0": 0.0}});
    let holzapfel_without_z = json!({"type": "Holzapfel", "parameters": {"V0": 75.0, "K0": 160.0, "K0_prime": 4.0, "n": 2.0}});
    let message = legacy_error(&holzapfel_without_z, &sokolova);
    assert!(
        message.contains("eos type \"Holzapfel\" requires parameter Z"),
        "{message}"
    );
    assert!(
        message.contains("sums the atomic numbers of the material formula"),
        "{message}"
    );
    assert!(message.contains("state eos.parameters.Z"), "{message}");

    let cases = [
        // Dioptas takes a missing Holzapfel n from the thermal component.
        (
            json!({"type": "Holzapfel", "parameters": {"V0": 75.0, "K0": 160.0, "K0_prime": 4.0, "Z": 20.0}}),
            {
                let mut thermal = sokolova.clone();
                thermal["parameters"]["n"] = json!(2.0);
                thermal
            },
            "Dioptas 0.10.0 uses the thermal component's n; Peritheos applies no \
             Dioptas fallback, so state eos.parameters.n",
        ),
        // Dioptas refuses Sokolova2016 on another reference.
        (
            bm3.clone(),
            sokolova.clone(),
            "Dioptas 0.10.0 refuses Sokolova2016 without a Holzapfel reference",
        ),
        (
            bm3.clone(),
            json!({"type": "MieGruneisenDebye",
                   "parameters": {"Tr": 300.0, "theta0": 700.0, "gamma0": 1.5, "n": 2.0}}),
            "Dioptas 0.10.0 uses q = 1.0; Peritheos applies no Dioptas fallback, so \
             state thermal.parameters.q",
        ),
        (
            json!({"type": "BM3", "parameters": {"K0": 160.0, "K0_prime": 5.0}}),
            json!(null),
            "Dioptas 0.10.0 derives V0 from the lattice parameters",
        ),
        (
            json!({"type": "BM3", "parameters": {"V0": 70.0, "K0": null, "K0_prime": 5.0}}),
            json!(null),
            "eos type \"BM3\" parameter K0 must be a number, not null",
        ),
    ];
    for (eos, thermal, expected) in cases {
        let message = legacy_error(&eos, &thermal);
        assert!(message.contains(expected), "{message}");
    }

    // A canonical record gets the plain message, without the Dioptas note.
    let canonical = simple_document().replace(", \"K0_prime\": 4.0", "");
    let message = load_eosmat_str(&canonical).unwrap_err().to_string();
    assert!(
        message.ends_with(
            "eos model \"birch_murnaghan_3\" requires parameter K0_prime, \
             which the record does not state"
        ),
        "{message}"
    );
}

#[test]
fn legacy_dioptas_alpha_kt_is_an_unsupported_feature() {
    // Dioptas evaluates AlphaKT with its own fixed-298 K effective-pressure
    // correction, not the Peritheos thermal_reference_state model.
    let bm3 = json!({"type": "BM3", "parameters": {"V0": 70.0, "K0": 160.0, "K0_prime": 5.0}});
    let alpha_kt = json!({"type": "AlphaKT",
                          "parameters": {"Tr": 298.0, "alpha0": 4.0e-5, "dK_dT": -0.01}});
    let message = legacy_error(&bm3, &alpha_kt);
    assert!(
        message.contains("legacy Dioptas thermal type \"AlphaKT\" is not supported"),
        "{message}"
    );
    assert!(message.contains("fixed 298 K reference"), "{message}");
    assert!(
        message.contains("thermal_reference_state in current-format files is a different model"),
        "{message}"
    );
    assert!(!message.contains("state thermal.parameters"), "{message}");
}

#[test]
fn legacy_dioptas_documents_keep_their_conventions() {
    let base = json!({
        "format_version": 2,
        "name": "Legacy Case",
        "formula": "X",
        "eos_records": [{
            "label": "Legacy BM3",
            "eos": {"type": "BM3", "parameters": {"V0": 70.0, "K0": 160.0, "K0_prime": 5.0}}
        }]
    });
    let error = |mutate: &dyn Fn(&mut Value)| {
        let mut document = base.clone();
        mutate(&mut document);
        load_eosmat_str(&document.to_string()).map(|material| material.identifier)
    };

    // Format 2 states no units; the legacy convention itself is accepted.
    let units = json!({"pressure": "GPa", "temperature": "K",
                       "volume": "angstrom^3/conventional_unit_cell"});
    assert_eq!(
        error(&|document| document["units"] = units.clone()).unwrap(),
        "legacy_case"
    );
    for value in [
        json!(null),
        json!({"pressure": "GPa", "temperature": "K",
                                      "volume": "angstrom^3/atom"}),
    ] {
        let message = error(&|document| document["units"] = value.clone())
            .unwrap_err()
            .to_string();
        assert!(
            message.contains("legacy Dioptas format 2 has no units field"),
            "{message}"
        );
    }

    // A stated validation status is kept, as in a format-3 file.
    assert!(error(&|document| {
        document["eos_records"][0]["scientific_validation"] =
            json!({"status": "primary_source_validated"});
    })
    .is_ok());

    let message = error(&|document| {
        let mut second = document["eos_records"][0].clone();
        second["label"] = json!("Legacy-BM3");
        document["eos_records"].as_array_mut().unwrap().push(second);
    })
    .unwrap_err()
    .to_string();
    assert!(
        message.contains(
            "EOS records \"Legacy BM3\" and \"Legacy-BM3\" both have identifier \"legacy_bm3\""
        ),
        "{message}"
    );

    // An empty material identifier is treated as absent, as in Python.
    assert_eq!(
        error(&|document| document["identifier"] = json!("")).unwrap(),
        "legacy_case"
    );
    let message = error(&|document| {
        document["eos_records"][0]
            .as_object_mut()
            .unwrap()
            .remove("label");
    })
    .unwrap_err()
    .to_string();
    assert!(
        message.contains("eos_records[0].label must be a string"),
        "{message}"
    );
}

#[test]
fn multi_oscillator_atom_count_defaults_to_the_holzapfel_reference_n() {
    // As the Python model and MultiOscillatorGruneisen::new: a thermal
    // component without n takes the Holzapfel reference's atom count.
    let holzapfel = json!({"type": "Holzapfel",
                           "parameters": {"V0": 75.0, "K0": 160.0, "K0_prime": 4.0, "n": 2.0, "Z": 20.0}});
    let mut sokolova = json!({"type": "Sokolova2016", "parameters": {
        "Tr": 298.15, "QE1o": 700.0, "mE1": 3.0, "QE2o": 400.0, "mE2": 3.0,
        "delta": -0.2, "t": 0.3, "a_0": 0.0, "m": 0.0, "g": 0.0, "e_0": 0.0}});
    let implicit = load_eosmat_str(&legacy_document(&holzapfel, &sokolova)).unwrap();
    sokolova["parameters"]["n"] = json!(2.0);
    let explicit = load_eosmat_str(&legacy_document(&holzapfel, &sokolova)).unwrap();
    for (volume, temperature) in [(75.0, 298.15), (70.0, 1000.0), (64.0, 2500.0)] {
        let implicit = implicit.eos_records[0]
            .pressure(volume, temperature)
            .unwrap();
        let explicit = explicit.eos_records[0]
            .pressure(volume, temperature)
            .unwrap();
        assert_eq!(
            implicit.to_bits(),
            explicit.to_bits(),
            "{volume} {temperature}"
        );
    }

    // Another reference states no atom count, so n stays required.
    let bm3 = json!({"type": "BM3", "parameters": {"V0": 75.0, "K0": 160.0, "K0_prime": 4.0}});
    sokolova["parameters"].as_object_mut().unwrap().remove("n");
    let message = legacy_error(&bm3, &sokolova);
    assert!(
        message.contains("thermal type \"Sokolova2016\" requires parameter n"),
        "{message}"
    );
}

#[test]
fn wrong_type_model_pair_is_rejected() {
    let source = simple_document().replace("\"type\": \"BM3\"", "\"type\": \"Vinet\"");
    let error = load_eosmat_str(&source).unwrap_err();
    assert!(matches!(error, EosmatError::InvalidRecord { .. }));
    assert!(error.to_string().contains("requires type \"BM3\""));
}

#[test]
#[allow(clippy::too_many_lines)]
fn canonical_hugoniot_record_loads_as_an_executable_eos_path() {
    let source = r#"{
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
            "default_for": "hugoniot",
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
                "molar_mass_g_mol": 48.17712608
            },
            "branch_domain": {
                "particle_velocity_km_s": [0.0, 3.0],
                "kind": "phase_stability",
                "boundary_status": "reported_exactly"
            },
            "reference": "Synthetic test record",
            "eos": {
                "type": "LinearUsUpHugoniot",
                "model": "linear_us_up_hugoniot",
                "parameters": {
                    "V0": 10.0,
                    "rho0": 8.0,
                    "c0": 4.0,
                    "s": 1.5,
                    "P0": 0.0
                }
            },
            "parameter_errors": {},
            "fixed_parameters": [],
            "scientific_validation": {"status": "primary_source_validated"}
        }]
    }"#;
    let material = load_eosmat_str(source).unwrap();
    let record = material.default_record().unwrap();
    assert_eq!(material.hugoniot_records().count(), 1);
    assert_eq!(material.equilibrium_records().count(), 0);
    assert!(record.eos.is_hugoniot());
    assert!(!record.eos.is_thermal());
    assert_eq!(record.eos.model_identifier(), "linear_us_up_hugoniot");
    assert!((record.reference_temperature - 298.15).abs() < f64::EPSILON);
    let pressure = record.pressure(8.0, 298.15).unwrap();
    assert!(record.pressure(8.0, 300.0).is_err());
    // An infinite temperature once passed the relative comparison.
    assert!(record.pressure(8.0, f64::INFINITY).is_err());
    assert!(record.volume(pressure, f64::INFINITY).is_err());
    assert!(record.pressure(8.0, f64::NAN).is_err());
    assert!(pressure > 0.0);
    assert!((record.volume(pressure, 298.15).unwrap() - 8.0).abs() < 1.0e-10);
    assert!(record.bulk_modulus(8.0, 298.15).is_err());
    let typed = material.default_hugoniot_record().unwrap();
    assert_eq!(
        typed.metadata.loading_path,
        peritheos::HugoniotLoadingPath::Principal
    );
    assert!((typed.density(8.0).unwrap() - 10.0).abs() < 1.0e-12);
    assert!(typed.shock_velocity(8.0).unwrap() > 0.0);
    assert!(typed.particle_velocity(8.0).unwrap() > 0.0);
    assert!(typed.specific_internal_energy_change(8.0).unwrap() > 0.0);
    assert!(typed.tangent_modulus(8.0).unwrap() > 0.0);
    let state = typed.state_from_particle_velocity(1.0).unwrap();
    assert!((state.particle_velocity - 1.0).abs() < f64::EPSILON);
    assert!(typed.state_from_particle_velocity(3.1).is_err());

    let mut mixed: serde_json::Value = serde_json::from_str(simple_document()).unwrap();
    let hugoniot_document: serde_json::Value = serde_json::from_str(source).unwrap();
    mixed["identifier"] = "shock_test".into();
    mixed["phase"] = "alpha".into();
    mixed["formula_units_per_cell"] = 1.0.into();
    mixed["eos_records"]
        .as_array_mut()
        .unwrap()
        .push(hugoniot_document["eos_records"][0].clone());
    let mixed = load_eosmat_str(&mixed.to_string()).unwrap();
    assert!(!mixed.default_record().unwrap().eos.is_hugoniot());
    assert!(mixed.default_equilibrium_record().is_some());
    assert!(mixed.default_hugoniot_record().is_some());

    let mut derived = hugoniot_document.clone();
    derived["eos_records"][0]["record_kind"] = "derived".into();
    assert!(validate_eosmat_document(&derived).is_err());
    derived["eos_records"][0]["derivation"] = serde_json::json!({
        "source_kind": "sesame_table",
        "source_identifier": "SESAME 1234, release 2026-01",
        "method": "sampled the principal Hugoniot and fit linear Us-up coefficients"
    });
    validate_eosmat_document(&derived).unwrap();

    let mut precompressed_transformed = hugoniot_document;
    precompressed_transformed["identifier"] = "shock_beta".into();
    precompressed_transformed["phase"] = "beta".into();
    precompressed_transformed["eos_records"][0]["loading_path"] = "precompressed".into();
    precompressed_transformed["eos_records"][0]["branch_kind"] = "transformed".into();
    precompressed_transformed["eos_records"][0]["initial_state"]["material_identifier"] =
        "shock_alpha".into();
    precompressed_transformed["eos_records"][0]["initial_state"]["pressure_gpa"] = 5.0.into();
    precompressed_transformed["eos_records"][0]["eos"]["parameters"]["P0"] = 5.0.into();
    let precompressed_transformed =
        load_eosmat_str(&precompressed_transformed.to_string()).unwrap();
    let metadata = &precompressed_transformed
        .default_hugoniot_record()
        .unwrap()
        .metadata;
    assert_eq!(
        metadata.loading_path,
        peritheos::HugoniotLoadingPath::Precompressed
    );
    assert_eq!(
        metadata.branch_kind,
        peritheos::HugoniotBranchKind::Transformed
    );

    for (old, new, expected) in [
        (
            "\"density_g_cm3\": 8.0",
            "\"density_g_cm3\": 7.9",
            "must match eos.parameters.rho0",
        ),
        (
            "\"formula_units\": 1.0,",
            "\"formula_units\": 2.0,",
            "must match formula_units_per_cell",
        ),
        (
            "\"loading_path\": \"principal\"",
            "\"loading_path\": \"reshock\"",
            "supported loading_path",
        ),
    ] {
        let error = load_eosmat_str(&source.replace(old, new)).unwrap_err();
        assert!(error.to_string().contains(expected));
    }
}

#[test]
#[allow(clippy::too_many_lines)]
fn all_bundled_material_records_load_and_round_trip_through_rust() {
    let materials_directory = materials_directory();
    if !materials_directory.is_dir() {
        // The crates.io archive deliberately contains the reusable loader but
        // not the Python distribution's complete material catalog.
        return;
    }
    let mut paths = fs::read_dir(&materials_directory)
        .unwrap()
        .map(|entry| entry.unwrap().path())
        .filter(|path| {
            path.extension()
                .is_some_and(|extension| extension == "eosmat")
        })
        .collect::<Vec<_>>();
    paths.sort();

    let mut records = 0;
    let mut thermal_records = 0;
    let mut expected_thermal_records = 0;
    for path in &paths {
        let material = load_eosmat(path)
            .unwrap_or_else(|error| panic!("{} failed to load: {error}", path.display()));
        let serialized = material
            .to_json()
            .unwrap_or_else(|error| panic!("{} failed to serialize: {error}", path.display()));
        let round_tripped = load_eosmat_str(&serialized)
            .unwrap_or_else(|error| panic!("{} failed to round trip: {error}", path.display()));
        assert_eq!(round_tripped.document, material.document);
        expected_thermal_records += material.document["eos_records"]
            .as_array()
            .unwrap()
            .iter()
            .filter(|record| {
                record
                    .get("thermal")
                    .is_some_and(serde_json::Value::is_object)
                    || record["equation_kind"] == "thermal"
            })
            .count();
        records += material.eos_records.len();
        thermal_records += material
            .eos_records
            .iter()
            .filter(|record| record.eos.is_thermal())
            .count();
        for record in &material.eos_records {
            let reference_volume = record.reference_volume();
            let evaluation_volume = record.as_hugoniot().map_or(reference_volume, |hugoniot| {
                let [lower, upper] = hugoniot.metadata.branch_domain.particle_velocity_km_s;
                hugoniot
                    .state_from_particle_velocity(0.5 * (lower + upper))
                    .unwrap_or_else(|error| {
                        panic!(
                            "{} / {} failed inside its declared Hugoniot branch: {error}",
                            material.identifier, record.identifier
                        )
                    })
                    .volume
            });
            let pressure = record
                .pressure(evaluation_volume, record.reference_temperature)
                .unwrap_or_else(|error| {
                    panic!(
                        "{} / {} failed at its catalog validation state: {error}",
                        material.identifier, record.identifier
                    )
                });
            if record.as_hugoniot().is_some() {
                assert!(pressure.is_finite());
                assert!(pressure > 0.0);
                continue;
            }
            if record.eos.isothermal_model_identifier() == "birch_murnaghan_2_reference" {
                let reference_pressure = record.document["parameters"]["P0"]["value"]
                    .as_f64()
                    .expect("explicit reference pressure");
                assert_close(pressure, reference_pressure, 1.0e-8);
                continue;
            }
            if record
                .document
                .pointer("/thermal/thermal_pressure_reference")
                .and_then(serde_json::Value::as_str)
                == Some("absolute_zero")
                || matches!(
                    record.eos.thermal_model_identifier(),
                    Some(
                        "debye_anharmonic_helmholtz"
                            | "maltby_2024_published"
                            | "asymptotic_debye_tabulated_pressure"
                    )
                )
            {
                assert!(pressure.is_finite());
                assert!(pressure > 0.0);
                continue;
            }
            match (
                record.identifier.as_str(),
                record.eos.thermal_model_identifier(),
            ) {
                ("diamond_benedict_2014_double_debye_4", Some("double_debye_helmholtz")) => {
                    assert!(pressure.is_finite());
                    assert!(pressure > 0.0);
                    let pressure = record
                        .pressure(8.0 * 4.654_270_411_587_497, 3000.0)
                        .unwrap();
                    assert!((pressure - 150.0).abs() < 1.0e-7);
                }
                (
                    "diamond_correa_2008_double_debye_log_moment_5",
                    Some("double_debye_log_moment_helmholtz"),
                ) => {
                    assert!(pressure.is_finite());
                    assert!(pressure > 0.0);
                    let pressure = record.pressure(8.0 * 4.43, 5000.0).unwrap();
                    assert!((pressure - 202.628_115_197_741_86).abs() < 1.0e-7);
                }
                (
                    "mgo_b1_luo_2023_vinet_thermal_5",
                    Some("second_order_taylor_thermal_pressure"),
                ) => {
                    assert_close(pressure, 0.785_335_88, 1.0e-8);
                }
                ("argon_fcc_grimsditch_1986_density_polynomial", None) => {
                    assert_close(pressure, 1.23, 1.0e-12);
                }
                (_, _) => {
                    assert!(pressure.abs() < 1.0e-8, "reference pressure was {pressure}");
                }
            }
        }
    }

    let manifest: serde_json::Value = serde_json::from_str(
        &fs::read_to_string(materials_directory.join("manifest.json")).unwrap(),
    )
    .unwrap();
    assert_eq!(paths.len() as u64, manifest["materials"].as_u64().unwrap());
    assert_eq!(records as u64, manifest["eos_records"].as_u64().unwrap());
    assert_eq!(thermal_records, expected_thermal_records);
}

#[test]
fn datchi_cbn_absolute_mgd_reproduces_table_vi_volume() {
    let Some(material) = load_bundled_material("boron_nitride.eosmat") else {
        return;
    };
    let record = material
        .eos_records
        .iter()
        .find(|record| record.identifier == "boron_nitride_datchi_2007_vinet_mgd_2")
        .unwrap();

    let atomic_volume = record.volume(0.0, 300.0).unwrap() / 8.0;
    assert!((atomic_volume - 5.9055).abs() < 1.0e-5);
    assert_eq!(
        record
            .document
            .pointer("/thermal/thermal_pressure_reference")
            .and_then(serde_json::Value::as_str),
        Some("absolute_zero")
    );
}

#[test]
fn sueda_cf_mgal2o4_thermal_records_reproduce_table1() {
    let Some(material) = load_bundled_material("mgal2o4_cafe2o4.eosmat") else {
        return;
    };
    for (identifier, expected) in [
        ("mgal2o4_cafe2o4_sueda_2009_htbm_2", 32.004_483_561_762_335),
        ("mgal2o4_cafe2o4_sueda_2009_mgd_3", 31.978_129_992_817_028),
    ] {
        let record = material
            .eos_records
            .iter()
            .find(|record| record.identifier == identifier)
            .unwrap();
        // Independent SI-cell reference calculation and the first Table 1 state.
        let pressure = record.pressure(218.9, 1800.0).unwrap();
        assert_close(pressure, expected, 1.0e-9);
        assert!((pressure - 32.4).abs() < 0.6);
        assert_close(record.volume(pressure, 1800.0).unwrap(), 218.9, 1.0e-7);
        assert_close(record.pressure(240.1, 300.0).unwrap(), 0.0, 1.0e-9);
        assert!((record.volume(0.0001, 836.0).unwrap() - 243.8).abs() < 0.3);
    }
}

#[test]
fn mosenfelder_ppv_reference_isentrope_record_is_executable() {
    let Some(material) = load_bundled_material("mgsio3_post_perovskite.eosmat") else {
        return;
    };
    let record = material
        .eos_records
        .iter()
        .find(|record| record.identifier == "mgsio3_post_perovskite_mosenfelder_2009_bm3_1")
        .unwrap();

    assert_close(
        record.pressure(123.0, 300.0).unwrap(),
        111.014_526_940_989_33,
        2.0e-8,
    );
    assert_eq!(
        record
            .document
            .pointer("/thermal/thermal_pressure_reference")
            .and_then(serde_json::Value::as_str),
        Some("reference_isentrope")
    );
    assert_eq!(
        record
            .document
            .pointer("/thermal/parameters/Cvmax/value")
            .and_then(serde_json::Value::as_f64),
        Some(103.901_062_5)
    );
}

#[test]
fn cubic_vinet_and_excess_debye_catalog_records_match_python() {
    for (file, identifier, volume, temperature, expected) in [
        (
            "copper.eosmat",
            "copper_fratanduono_2020_vinet3_298k",
            37.774_468_038_976_8,
            298.0,
            52.920_275_050_890_2,
        ),
        (
            "gold.eosmat",
            "gold_zhu_2025_pvt",
            54.28,
            2000.0,
            80.543_884_929_631_94,
        ),
        (
            "platinum.eosmat",
            "platinum_zhu_2025_pvt",
            48.304,
            2000.0,
            121.001_850_523_676_92,
        ),
        (
            "mgo.eosmat",
            "mgo_zhu_2025_pvt",
            59.768,
            2000.0,
            65.725_774_181_661_35,
        ),
    ] {
        let Some(material) = load_bundled_material(file) else {
            return;
        };
        let record = material
            .eos_records
            .iter()
            .find(|record| record.identifier == identifier)
            .unwrap();
        assert_close(
            record.pressure(volume, temperature).unwrap(),
            expected,
            1.0e-10,
        );
        assert_close(
            record.volume(expected, temperature).unwrap(),
            volume,
            1.0e-9,
        );
    }
}

#[test]
fn supporting_datasets_allow_empty_record_links_but_reject_dangling_links() {
    let mut document: serde_json::Value = serde_json::from_str(simple_document()).unwrap();
    document["datasets"] = serde_json::json!([{
        "identifier": "supporting_observations",
        "kind": "pressure_volume",
        "source_location": "Synthetic supporting table",
        "used_by_eos_records": [],
        "reference": "Test observations",
        "columns": [{"name": "pressure", "quantity": "pressure", "unit": "GPa", "role": "value"}],
        "rows": [[2.0]]
    }]);
    validate_eosmat_document(&document).unwrap();
    let material = load_eosmat_str(&document.to_string()).unwrap();
    assert_eq!(material.eos_records.len(), 1);
    document["datasets"][0]["used_by_eos_records"] = serde_json::json!(["missing_record"]);
    assert!(validate_eosmat_document(&document).is_err());
    document["datasets"][0]["used_by_eos_records"] = serde_json::Value::Null;
    assert!(validate_eosmat_document(&document).is_err());
}

#[test]
fn source_data_refit_does_not_require_a_parent_eos_record() {
    let mut document: serde_json::Value = serde_json::from_str(simple_document()).unwrap();
    document["eos_records"][0]["record_kind"] = "refit".into();
    document["datasets"] = serde_json::json!([{
        "identifier": "primary_observations",
        "label": "Synthetic compression data",
        "kind": "compression",
        "source_location": "Synthetic test table",
        "used_by_eos_records": ["test_bm3"],
        "reference": "Test observations",
        "columns": [{"name": "pressure", "quantity": "pressure", "unit": "GPa", "role": "value"}],
        "rows": [[0.0]]
    }]);
    document["eos_records"][0]["fit_provenance"] =
        serde_json::json!({"dataset": "primary_observations"});
    validate_eosmat_document(&document).unwrap();
    let material = load_eosmat_str(&document.to_string()).unwrap();
    assert_eq!(material.eos_records.len(), 1);
    document["eos_records"][0]["fit_provenance"] = serde_json::Value::Null;
    assert!(validate_eosmat_document(&document).is_err());
}

#[test]
fn cubic_vinet_reduces_to_vinet_and_excess_pressure_has_the_published_limit() {
    use peritheos::isothermal::{Vinet, Vinet3};
    use peritheos::thermal::{
        AsymptoticPowerLawMieGruneisenDebye, AsymptoticPowerLawMieGruneisenDebyeExcess,
    };
    use peritheos::{IsothermalEos, ThermalEos};

    let reference = Vinet::new(1.0, 160.0, 4.0).unwrap();
    let cubic = Vinet3::new(1.0, 160.0, 4.5, 0.0, 0.0).unwrap();
    for volume in [0.5, 0.8, 1.0, 1.1] {
        assert_close(
            cubic.pressure(volume).unwrap(),
            reference.pressure(volume).unwrap(),
            1.0e-12,
        );
        assert_close(
            cubic.bulk_modulus(volume).unwrap(),
            reference.bulk_modulus(volume).unwrap(),
            1.0e-12,
        );
    }
    assert!(cubic.pressure(0.0).is_err());
    assert!(cubic.bulk_modulus(f64::NAN).is_err());
    assert!(Vinet3::new(1.0, 160.0, f64::NAN, 0.0, 0.0).is_err());
    let debye =
        AsymptoticPowerLawMieGruneisenDebye::new(reference, 300.0, 700.0, 1.5, 0.1, 4.0, 2.0)
            .unwrap();
    let excess = AsymptoticPowerLawMieGruneisenDebyeExcess::new(debye, 0.01, 2.0).unwrap();
    // At V/V0=0.8, beta0=0.01 and m=2, the analytic excess term is 0.728 GPa.
    assert_close(
        excess.thermal_pressure(0.8, 1000.0).unwrap()
            - debye.thermal_pressure(0.8, 1000.0).unwrap(),
        0.728,
        1.0e-12,
    );
    assert_close(excess.thermal_pressure(0.8, 300.0).unwrap(), 0.0, 1.0e-12);
    assert!(excess.pressure(0.0, 1000.0).is_err());
    assert!(excess.pressure(0.8, -1.0).is_err());
    assert!(AsymptoticPowerLawMieGruneisenDebyeExcess::new(debye, f64::NAN, 2.0).is_err());
}

#[test]
fn optional_family_metadata_preserves_external_ids_without_changing_eos() {
    let original = load_eosmat_str(simple_document()).unwrap();
    assert_eq!(original.family_id(), None);
    let mut document = original.document.clone();
    document["family_id"] = "external_family".into();
    let imported = load_eosmat_str(&serialize_eosmat(&document).unwrap()).unwrap();
    assert_eq!(imported.family_id(), Some("external_family"));
    assert_eq!(imported.eos_records, original.eos_records);
    assert_eq!(imported.document, document);
    assert_eq!(
        load_eosmat_str(&imported.to_json().unwrap())
            .unwrap()
            .family_id(),
        Some("external_family")
    );
}

#[test]
fn malformed_family_ids_are_rejected() {
    for value in [
        serde_json::Value::Null,
        serde_json::json!(42),
        serde_json::json!([]),
        serde_json::json!(""),
        serde_json::json!("Upper"),
        serde_json::json!("two words"),
        serde_json::json!("a__b"),
        serde_json::json!("a_"),
        serde_json::json!("é"),
    ] {
        let mut document: serde_json::Value = serde_json::from_str(simple_document()).unwrap();
        document["family_id"] = value;
        let error = validate_eosmat_document(&document).unwrap_err();
        assert!(error.to_string().contains("family_id"));
    }
}

#[test]
fn double_debye_bm_reference_survives_eosmat_round_trip() {
    use peritheos::eosmat::material_from_value;
    use serde_json::json;

    for order in [2, 3, 4] {
        for log_moment in [false, true] {
            for tr in [None, Some(298.0)] {
                let mut document: serde_json::Value =
                    serde_json::from_str(simple_document()).unwrap();
                let record = &mut document["eos_records"][0];
                record["eos"]["type"] = json!(format!("BM{order}"));
                record["eos"]["model"] = json!(format!("birch_murnaghan_{order}"));
                if order == 2 {
                    record["eos"]["parameters"]
                        .as_object_mut()
                        .unwrap()
                        .remove("K0_prime");
                } else {
                    record["eos"]["parameters"]["K0_prime"] = json!(4.6);
                }
                if order == 4 {
                    record["eos"]["parameters"]["K0_double_prime"] = json!(-0.02);
                }
                record["volume"] = json!({
                    "reference_value": 10.0, "public_to_model_scale": 0.11,
                    "model_unit": "J bar^-1 mol^-1"
                });
                let mut parameters = json!({
                    "Vp": 1.1, "theta_a0": 1000.0, "a_a": 0.1, "b_a": 0.8,
                    "theta_b0": 2000.0, "a_b": 0.2, "b_b": 1.2,
                    "n": 2.0, "phi0": -1200.0, "Tr": tr
                });
                let (name, model) = if log_moment {
                    parameters["theta_0_0"] = json!(1400.0);
                    parameters["a_0"] = json!(0.15);
                    parameters["b_0"] = json!(1.0);
                    parameters["anharmonic_a"] = json!(3.8e-5);
                    (
                        "DoubleDebyeLogMomentHelmholtz",
                        "double_debye_log_moment_helmholtz",
                    )
                } else {
                    parameters["theta_1_0"] = json!(1500.0);
                    parameters["a_1"] = json!(0.15);
                    parameters["b_1"] = json!(1.0);
                    parameters["alpha0"] = json!(3.8e-5);
                    parameters["Ve"] = json!(1.1);
                    parameters["kappa"] = json!(0.5);
                    ("DoubleDebyeHelmholtz", "double_debye_helmholtz")
                };
                record["thermal"] = json!({"type": name, "model": model, "parameters": parameters});
                let material = material_from_value(document.clone()).unwrap();
                let loaded = load_eosmat_str(&material.to_json().unwrap()).unwrap();
                assert_eq!(loaded.document, document);
                let record = &loaded.eos_records[0];
                assert_eq!(
                    record.eos.isothermal_model_identifier(),
                    format!("birch_murnaghan_{order}")
                );
                let pressure = record.pressure(9.0, 2400.0).unwrap();
                assert_close(record.volume(pressure, 2400.0).unwrap(), 9.0, 1e-9);
                if let Some(temperature) = tr {
                    assert_close(record.pressure(10.0, temperature).unwrap(), 0.0, 1e-12);
                }
                // Unsupported families still fail at construction, not during evaluation.
                document["eos_records"][0]["eos"] = json!({
                    "type": "Murnaghan", "model": "murnaghan",
                    "parameters": {"V0": 10.0, "K0": 160.0, "K0_prime": 4.6}
                });
                let error = material_from_value(document).unwrap_err();
                assert!(error
                    .to_string()
                    .contains("Vinet, BM2, BM2Reference, BM3, or BM4"));
            }
        }
    }
}

#[test]
fn determination_method_validation_legacy_default_and_round_trip() {
    let mut document: serde_json::Value = serde_json::from_str(simple_document()).unwrap();
    let legacy = load_eosmat_str(&document.to_string()).unwrap();
    assert_eq!(legacy.eos_records[0].determination_method(), "unknown");
    for method in ["experimental", "theoretical", "hybrid", "unknown"] {
        document["eos_records"][0]["determination_method"] = method.into();
        validate_eosmat_document(&document).unwrap();
        let material = load_eosmat_str(&document.to_string()).unwrap();
        assert_eq!(material.eos_records[0].determination_method(), method);
        let exported = material.to_json().unwrap();
        let reloaded = load_eosmat_str(&exported).unwrap();
        assert_eq!(reloaded.eos_records[0].determination_method(), method);
    }
    for invalid in [
        serde_json::json!("Experimental"),
        serde_json::json!("computed"),
        serde_json::json!(""),
        serde_json::json!(null),
        serde_json::json!(true),
        serde_json::json!(1),
        serde_json::json!([]),
        serde_json::json!({}),
    ] {
        document["eos_records"][0]["determination_method"] = invalid;
        let error = validate_eosmat_document(&document).unwrap_err();
        assert!(error.to_string().contains("determination_method"));
        assert!(load_eosmat_str(&document.to_string()).is_err());
    }
}

#[test]
fn bundled_argon_fcc_retains_absolute_cold_curve_and_volume_basis() {
    let Some(material) = load_bundled_material("argon_fcc.eosmat") else {
        return;
    };
    let record = material.record("argon_fcc_dewaele_2021_vinet_mgd").unwrap();
    assert_close(record.reference_volume(), 152.0, 1e-14);
    assert_close(
        record.pressure(131.608_127_337_796_87, 296.0).unwrap(),
        1.396_999_258_050_067_6,
        1e-11,
    );
    assert_close(
        record.thermal_pressure_increment(100.0, 296.0).unwrap(),
        0.0,
        1e-14,
    );
    let ono = material.record("argon_fcc_ono_2020_vinet").unwrap();
    assert_close(
        ono.pressure(47.26, 300.0).unwrap(),
        135.465_048_984_257_38,
        1e-12,
    );
}

#[test]
fn maltby_published_is_executable_without_claiming_reproduction() {
    let Some(material) = load_bundled_material("argon_fcc.eosmat") else {
        return;
    };
    let record = material
        .eos_records
        .iter()
        .find(|r| r.identifier == "argon_fcc_maltby_2024_published")
        .unwrap();
    let scale = 0.060_221_407_6 / 4.0;
    assert!(record.eos.is_thermal());
    assert_eq!(record.eos.model_identifier(), "maltby_2024_published");
    assert!((record.pressure(2.397 / scale, 70.0).unwrap() + 0.004_225_979_65).abs() < 2e-9);
    assert!((record.volume(0.001, 70.0).unwrap() * scale * 10.0 - 23.890_427_534_2).abs() < 1e-7);
    assert!(
        record
            .thermal_pressure_increment(2.0 / scale, 300.0)
            .unwrap()
            .abs()
            < f64::EPSILON
    );
    let raw = material.document["eos_records"]
        .as_array()
        .unwrap()
        .iter()
        .find(|r| r["identifier"] == record.identifier)
        .unwrap();
    assert_eq!(
        raw["evidence"]["scientific_validation"]["status"],
        "not_reproduced"
    );
    assert!(raw.get("default").is_none());
    assert!(!record.is_default);
}

#[test]
fn dataset_pressure_metadata_shared_validation_and_roundtrip() {
    let fixture: serde_json::Value =
        serde_json::from_str(include_str!("data/dataset-pressure.json")).unwrap();
    let document = &fixture["document"];
    validate_eosmat_document(document).unwrap();
    let serialized = serialize_eosmat(document).unwrap();
    assert_eq!(load_eosmat_str(&serialized).unwrap().document, *document);
    for case in fixture["invalid_cases"].as_array().unwrap() {
        let mut invalid = document.clone();
        let path = case["path"].as_str().unwrap();
        // Support both replacement and an extra field absent in the base fixture.
        let (parent, key) = path.rsplit_once('/').unwrap();
        if let Some(object) = invalid.pointer_mut(parent).unwrap().as_object_mut() {
            object.insert(key.to_string(), case["value"].clone());
        } else {
            *invalid.pointer_mut(path).unwrap() = case["value"].clone();
        }
        assert!(
            validate_eosmat_document(&invalid).is_err(),
            "{}",
            case["name"]
        );
    }
    let mut legacy = document.clone();
    legacy["datasets"][0]
        .as_object_mut()
        .unwrap()
        .remove("pressure_reductions");
    legacy["datasets"][0]["columns"][0]
        .as_object_mut()
        .unwrap()
        .remove("pressure_scale");
    validate_eosmat_document(&legacy).unwrap();
}

#[test]
fn migrated_pressure_coordinates_survive_rust_exports() {
    for metal in [
        "aluminum", "copper", "gold", "platinum", "tantalum", "tungsten",
    ] {
        let Some(material) = load_bundled_material(&format!("{metal}.eosmat")) else {
            continue;
        };
        let serialized = serialize_eosmat(&material.document).unwrap();
        let reloaded = load_eosmat_str(&serialized).unwrap();
        assert_eq!(material.document["datasets"], reloaded.document["datasets"]);
    }
}

#[test]
fn bounded_pressure_tables_match_matsui_and_yokoo_source_checks() {
    let Some(pt) = load_bundled_material("platinum.eosmat") else {
        return;
    };
    let matsui = pt
        .eos_records
        .iter()
        .find(|r| r.identifier == "platinum_matsui_2009_vinet_mgd_electronic")
        .unwrap();
    // Matsui Table III at ambient volume and 3000 K, including electronic pressure.
    assert_close(matsui.pressure(60.38, 3000.0).unwrap(), 21.54, 0.005);
    assert!(matsui.pressure(60.38, 5001.0).is_err());
    for (file, identifier, ambient, checkpoints) in [
        (
            "gold.eosmat",
            "gold_yokoo_2009_pvt_reconstruction",
            67.72,
            [
                69.720_076_658_271_85,
                71.045_230_266_322_45,
                78.801_967_309_069_2,
                88.633_669_794_408_9,
            ],
        ),
        (
            "platinum.eosmat",
            "platinum_yokoo_2009_pvt_reconstruction",
            60.55,
            [
                108.482_827_657_309_4,
                109.845_055_977_973_37,
                118.330_845_005_259_92,
                129.260_813_829_075_37,
            ],
        ),
    ] {
        let material = load_bundled_material(file).unwrap();
        let record = material
            .eos_records
            .iter()
            .find(|r| r.identifier == identifier)
            .unwrap();
        let volume = 0.8 * ambient;
        // Independent Python quadrature checks archived beside the source-table outputs.
        for (temperature, expected) in [0.0, 300.0, 1500.0, 3000.0].into_iter().zip(checkpoints) {
            let pressure = record.pressure(volume, temperature).unwrap();
            assert_close(pressure, expected, 2e-9);
            assert_close(record.volume(pressure, temperature).unwrap(), volume, 1e-8);
        }
        assert!(record.pressure(ambient * 1.01, 300.0).is_err());
        assert!(record.pressure(volume, -1.0).is_err());
        assert!(record.pressure(volume, 5001.0).is_err());
        assert!(record.volume(-100.0, 1500.0).is_err());
        assert_close(
            record.thermal_pressure_increment(volume, 300.0).unwrap(),
            0.0,
            1e-12,
        );
        assert_close(
            record
                .volume_with_dac_confinement(record.pressure(volume, 1500.0).unwrap(), 1500.0, 0.0)
                .unwrap(),
            volume,
            1e-8,
        );
    }
}

#[test]
fn bounded_tables_have_derivatives_on_their_closed_domain() {
    use peritheos::{IsothermalEos, LoadedEos, ThermalEos, ThermalModel};
    fn assert_relative(actual: f64, expected: f64, tolerance: f64) {
        assert!(
            ((actual - expected) / expected).abs() <= tolerance,
            "actual {actual:.17e} differs from expected {expected:.17e}"
        );
    }
    // Python AsymptoticDebyeTabulatedPressure values at the stated bounds
    // (V/V0 = 0.6 and 1.0, 0 and 3000 K); the two use independent Debye
    // quadratures, and the edge stencil is the same second-order formula.
    for (file, identifier, ambient, expected) in [
        (
            "gold.eosmat",
            "gold_yokoo_2009_pvt_reconstruction",
            67.72,
            [
                (
                    0.6,
                    1_742.189_598_530_785_6,
                    1_752.786_393_325_323,
                    4.161_430_127_728_264e-6,
                ),
                (
                    1.0,
                    170.235_158_770_348_82,
                    150.301_892_714_921_37,
                    4.824_062_813_119_534_4e-5,
                ),
            ],
        ),
        (
            "platinum.eosmat",
            "platinum_yokoo_2009_pvt_reconstruction",
            60.55,
            [
                (
                    0.6,
                    2_405.046_626_108_742,
                    2_418.795_864_116_419,
                    3.475_997_560_002_334_3e-6,
                ),
                (
                    1.0,
                    279.478_483_641_737_45,
                    256.939_502_387_254_55,
                    3.081_426_046_197_685e-5,
                ),
            ],
        ),
    ] {
        let Some(material) = load_bundled_material(file) else {
            return;
        };
        let record = material
            .eos_records
            .iter()
            .find(|r| r.identifier == identifier)
            .unwrap();
        let LoadedEos::Thermal(ThermalModel::AsymptoticDebyeTabulatedPressure(model)) = &record.eos
        else {
            panic!("{identifier} is not the asymptotic tabulated model");
        };
        for (ratio, cold, hot, alpha) in expected {
            let volume = ratio * ambient;
            // A 1e-6 volume step turns 1e-15 pressure differences into ~1e-9 in K.
            assert_relative(record.bulk_modulus(volume, 0.0).unwrap(), cold, 1e-8);
            assert_relative(record.bulk_modulus(volume, 3000.0).unwrap(), hot, 1e-8);
            // Four-atom fcc cell in angstrom^3 to J/bar/mol, the record's volume_scale.
            let molar = volume * 0.015_055_351_9;
            assert_relative(
                model.thermal_expansivity(molar, 3000.0, 1e-5).unwrap(),
                alpha,
                1e-8,
            );
            // Just inside the bound the centred rule is unchanged and agrees.
            let inside = molar * (1.0 + if ratio < 0.8 { 1e-5 } else { -1e-5 });
            let centred = model.bulk_modulus(inside, 3000.0, 1e-6).unwrap();
            let edge = model.bulk_modulus(molar, 3000.0, 1e-6).unwrap();
            assert_relative(edge, centred, 1e-4);
        }
        // States beyond the closed domain are still refused.
        assert!(record
            .bulk_modulus(0.6 * ambient * (1.0 - 1e-9), 300.0)
            .is_err());
        assert!(record.bulk_modulus(ambient * (1.0 + 1e-9), 300.0).is_err());
        assert!(record.bulk_modulus(0.8 * ambient, 3000.1).is_err());
        assert!(record.bulk_modulus(0.8 * ambient, -1.0).is_err());
    }
    let Some(pt) = load_bundled_material("platinum.eosmat") else {
        return;
    };
    let matsui = pt
        .eos_records
        .iter()
        .find(|r| r.identifier == "platinum_matsui_2009_vinet_mgd_electronic")
        .unwrap();
    let LoadedEos::Thermal(ThermalModel::DebyeTabulatedThermalPressure(model)) = &matsui.eos else {
        panic!("Matsui record is not the Debye tabulated model");
    };
    let volume = model.debye.rt_eos.reference_volume();
    // Python DebyeTabulatedThermalPressure at the 5000 K table end point.
    assert_relative(
        model.thermal_expansivity(volume, 5000.0, 1e-5).unwrap(),
        3.197_579_612_031_390_4e-5,
        1e-8,
    );
    assert!(model.thermal_expansivity(volume, 5000.1, 1e-5).is_err());
}

#[test]
fn speziale_mgo_thermal_record_matches_integrated_equation_benchmarks() {
    let Some(material) = load_bundled_material("mgo.eosmat") else {
        return;
    };
    let record = material.record("mgo_speziale_2001_bm3_2").unwrap();
    assert_eq!(
        record.eos.isothermal_model_identifier(),
        "birch_murnaghan_3"
    );
    assert_eq!(
        record.eos.thermal_model_identifier(),
        Some("variable_q_mie_gruneisen_debye")
    );
    // Independent analytic-theta/adaptive-Debye audit, in cell A^3 and kelvin.
    for (volume, temperature, expected) in [
        (74.71, 1100.0, 4.964_239_704_415_689),
        (67.239, 1100.0, 25.685_905_931_292_062),
        (59.768, 2000.0, 67.450_231_976_855_73),
        (47.8144, 3663.0, 203.397_700_341_661_1),
    ] {
        let pressure = record.pressure(volume, temperature).unwrap();
        assert!(
            (pressure - expected).abs() < 1.0e-6,
            "{pressure} != {expected}"
        );
        assert!((record.volume(pressure, temperature).unwrap() - volume).abs() < 1.0e-8);
        assert!(
            record
                .thermal_pressure_increment(volume, 300.0)
                .unwrap()
                .abs()
                < 1.0e-12
        );
    }
    let output = serialize_eosmat(&material.document).unwrap();
    let reloaded = load_eosmat_str(&output).unwrap();
    assert_eq!(
        reloaded
            .record("mgo_speziale_2001_bm3_2")
            .unwrap()
            .eos
            .thermal_model_identifier(),
        Some("variable_q_mie_gruneisen_debye")
    );
}

#[test]
fn integrated_ferrous_ringwoodite_preserves_static_source_checks() {
    let Some(material) = load_bundled_material("ferrous_ringwoodite.eosmat") else {
        return;
    };
    assert_eq!(material.eos_records.len(), 1);
    let record = material
        .record("ferrous_ringwoodite_finger_1979_bm2_ambient_cell_reconstruction")
        .unwrap();
    // Independent BM2 evaluations of the two compressed Finger Table 2 states.
    for (volume, expected) in [(553.5, 1.867_379_040_453_365), (547.7, 4.055_607_673_803_6)] {
        let pressure = record.pressure(volume, 296.15).unwrap();
        assert_close(pressure, expected, 1e-10);
        assert_close(record.volume(pressure, 296.15).unwrap(), volume, 1e-8);
    }
    assert_eq!(record.eos.thermal_model_identifier(), None);
}
