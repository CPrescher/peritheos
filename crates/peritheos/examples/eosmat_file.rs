//! Read a standalone `.eosmat` file from disk, evaluate one record and write
//! a format-3 compatibility copy.
//!
//! Run with `cargo run -p peritheos --example eosmat_file`, or pass the path
//! of an existing file (for example a bundled material of the repository,
//! `peritheos/data/materials/mgo.eosmat`) as the first argument.

use std::path::{Path, PathBuf};

use peritheos::hugoniot::Hugoniot;
use peritheos::{
    export_eosmat_v3, load_eosmat, save_eosmat, EosRecord, EosmatError, LoadedEos,
    REFERENCE_TEMPERATURE_TOLERANCE_K,
};
use serde_json::Value;

/// A fictional EOSMAT v5 file with one thermal record. The material and its
/// coefficients are invented for illustration; no experimental validation is
/// claimed.
const STANDALONE_FILE: &str = r#"{
  "format_version": 5,
  "identifier": "teaching_thermal",
  "name": "Fictional thermal teaching material",
  "formula": "X",
  "formula_units_per_cell": 4,
  "eos_records": [{
    "identifier": "teaching_thermal_bm3",
    "model": "BM3",
    "temperature_ref": 300,
    "parameters": {"V0": 60.0, "K0": 120, "K0_prime": 4.5},
    "thermal": {
      "model": "MieGruneisenDebye",
      "parameters": {"Tr": 300, "theta0": 500, "gamma0": 1.4, "q": 1, "n": 2}
    },
    "validity": {"pressure_gpa": [0, 30], "temperature_k": [300, 2000]},
    "reference": "Fictional teaching coefficients; no experimental validation."
  }]
}"#;

/// Whether a state lies inside the record's stated range, as defined in the
/// EOSMAT reference ("The stated range") and checked by the Python method
/// `EOSRecord.within_calibration_range`.
///
/// The crate has no typed validity API yet, so this reads the record's JSON.
/// Bounds are closed with the Python tolerance (see [`within_bounds`]); an
/// unstated bound is not a restriction. Records without `validity` fall back
/// to the legacy experimental ranges. Evaluation does not enforce the range,
/// so a caller that must not extrapolate checks it itself.
///
/// Like Python, an isothermal or Hugoniot record evaluated away from its
/// `temperature_ref` is an error, not a state outside the range.
/// `record.pressure` rejects such a temperature itself; the check here also
/// covers the Hugoniot branch equation evaluated below.
fn inside_stated_range(
    record: &EosRecord,
    volume: f64,
    temperature: f64,
) -> Result<bool, Box<dyn std::error::Error>> {
    let at_reference =
        (temperature - record.reference_temperature).abs() <= REFERENCE_TEMPERATURE_TOLERANCE_K;
    if !record.eos.is_thermal() && !at_reference {
        return Err(format!(
            "{} is not a thermal record; its temperature must equal temperature_ref = {} K, \
             not {temperature} K",
            record.identifier, record.reference_temperature
        )
        .into());
    }
    let pressure = match &record.eos {
        // A Hugoniot volume outside the declared branch domain still has a
        // pressure on the branch's equation, which Python compares with the
        // stated range (`check_domain=False`). `record.pressure` rejects such
        // volumes, so evaluate the model itself; its volume unit is
        // `V0_model / V0_cell` times the cell volume.
        LoadedEos::Hugoniot(model) => {
            let scale = model.reference_volume() / record.reference_volume();
            model.pressure(volume * scale)?
        }
        _ => record.pressure(volume, temperature)?,
    };
    let document = &record.document;
    let validity = &document["validity"];
    let (pressure_range, temperature_range, ratio_range) = if validity.is_object() {
        let ratio = &validity["volume_ratio"];
        (&validity["pressure_gpa"], &validity["temperature_k"], ratio)
    } else {
        let legacy_temperature = &document["experimental_temperature_range_k"];
        let none = &Value::Null;
        (
            &document["experimental_pressure_range_gpa"],
            legacy_temperature,
            none,
        )
    };
    Ok(within_bounds(temperature_range, temperature)
        && within_bounds(pressure_range, pressure)
        && within_bounds(ratio_range, volume / record.reference_volume()))
}

/// Closed-interval test with the tolerance of Python's `_closed_interval`
/// (`peritheos/materials.py`): a value within `1e-6 * max(1, |bound|)` of a
/// bound counts as inside, so a pressure or `volume_ratio` bound solved from
/// the other and stored to six decimals or finer does not exclude the state at
/// the other bound. A missing bound is not a restriction; indexing missing
/// JSON yields `Null`, so it never panics.
fn within_bounds(range: &Value, value: f64) -> bool {
    let tolerance = |bound: f64| 1.0e-6 * bound.abs().max(1.0);
    let above_lower = range[0]
        .as_f64()
        .is_none_or(|lower| value >= lower - tolerance(lower));
    let below_upper = range[1]
        .as_f64()
        .is_none_or(|upper| value <= upper + tolerance(upper));
    above_lower && below_upper
}

fn report(path: &Path) -> Result<(), Box<dyn std::error::Error>> {
    // A file load also merges audit sidecars named by `check.audit`.
    let material = load_eosmat(path)?;
    println!("{} ({})", material.name, material.formula);

    let record = material
        .default_equilibrium_record()
        .or_else(|| material.eos_records.first())
        .ok_or("the file has no EOS record")?;
    // `V0` and `temperature_ref` define the record's reference state. For
    // most records the pressure there is zero; for a model built on a 0 K
    // cold curve it is the thermal pressure at `temperature_ref`, and a
    // Hugoniot may reject the initial state as outside its branch domain.
    let reference_temperature = record.reference_temperature;
    let v0 = record.reference_volume();
    println!(
        "{}: model {}",
        record.identifier,
        record.eos.model_identifier()
    );
    println!("V0 = {v0:.3} A^3 per cell, temperature_ref = {reference_temperature} K");
    match record.pressure(v0, reference_temperature) {
        Ok(pressure) => println!("P(V0, temperature_ref) = {pressure:.4} GPa"),
        Err(error) => println!("P(V0, temperature_ref) is not evaluated: {error}"),
    }
    println!(
        "reproduction: {} ({})",
        record.reproduction(),
        record.compared()
    );

    // Volumes are conventional-cell volumes in angstrom^3, pressures GPa.
    let volume = 0.95 * v0;
    let pressure = record.pressure(volume, reference_temperature)?;
    let bulk_modulus = record.bulk_modulus(volume, reference_temperature)?;
    let recovered = record.volume(pressure, reference_temperature)?;
    println!("P({volume:.3} A^3) = {pressure:.3} GPa, K_T = {bulk_modulus:.2} GPa");
    assert!((recovered - volume).abs() < 1.0e-8 * volume);

    if record.eos.is_thermal() {
        let hot = reference_temperature + 1_000.0;
        let increment = record.thermal_pressure_increment(volume, hot)?;
        let total = record.pressure(volume, hot)?;
        println!("thermal pressure at {hot} K: {increment:.3} GPa (total {total:.3} GPa)");
        println!(
            "inside the stated range at {hot} K: {}",
            inside_stated_range(record, volume, hot)?
        );
    }
    println!(
        "inside the stated range at {reference_temperature} K: {}",
        inside_stated_range(record, volume, reference_temperature)?
    );

    // Invalid states are reported as errors that name the variable.
    let error = record
        .pressure(-1.0, reference_temperature)
        .expect_err("a negative volume is rejected");
    println!("negative volume: {error} [{}]", error.code());
    Ok(())
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    if let Some(path) = std::env::args_os().nth(1) {
        return report(Path::new(&path));
    }

    let directory: PathBuf =
        std::env::temp_dir().join(format!("peritheos-eosmat-file-{}", std::process::id()));
    std::fs::create_dir_all(&directory)?;
    let source = directory.join("teaching-thermal.eosmat");
    std::fs::write(&source, STANDALONE_FILE)?;
    report(&source)?;

    // Compatibility export: the same record for readers of format 3.
    let material = load_eosmat(&source)?;
    let legacy_path = directory.join("teaching-thermal-v3.eosmat");
    save_eosmat(&legacy_path, &export_eosmat_v3(&material.document)?)?;
    let legacy = load_eosmat(&legacy_path)?;
    assert_eq!(legacy.document["format_version"], 3);
    let (native, exported) = (&material.eos_records[0], &legacy.eos_records[0]);
    assert_eq!(
        native.pressure(57.0, 1_500.0)?.to_bits(),
        exported.pressure(57.0, 1_500.0)?.to_bits()
    );
    println!("format-3 copy gives the same pressure");

    // A missing file is an error that names the path.
    let missing = directory.join("missing.eosmat");
    match load_eosmat(&missing) {
        Err(error @ EosmatError::Io(_)) => println!("{error}"),
        other => return Err(format!("expected an I/O error, got {other:?}").into()),
    }

    std::fs::remove_file(&source)?;
    std::fs::remove_file(&legacy_path)?;
    std::fs::remove_dir(&directory)?;
    Ok(())
}
