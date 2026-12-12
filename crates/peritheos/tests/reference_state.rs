//! The reference state of a record: `V0` and `temperature_ref`, and the
//! pressure evaluated there, which is not zero for every model.

use peritheos::{load_eosmat, Material};
use std::path::Path;

fn argon() -> Material {
    let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/argon_fcc.eosmat");
    load_eosmat(path).unwrap()
}

#[test]
fn isothermal_record_has_zero_pressure_at_v0_and_temperature_ref() {
    let material = argon();
    let record = material.record("argon_fcc_ono_2020_vinet").unwrap();
    assert!(!record.eos.is_thermal());
    let pressure = record
        .pressure(record.reference_volume(), record.reference_temperature)
        .unwrap();
    assert!(pressure.abs() < 1.0e-12, "{pressure}");
}

#[test]
fn cold_curve_record_has_its_thermal_pressure_at_v0_and_temperature_ref() {
    let material = argon();
    let record = material.record("argon_fcc_dewaele_2021_vinet_mgd").unwrap();
    let (v0, reference_temperature) = (record.reference_volume(), record.reference_temperature);
    assert!((v0 - 152.0).abs() < 1.0e-12);
    assert!((reference_temperature - 296.0).abs() < 1.0e-12);
    // V0 is the 0 K cold-curve volume; at 296 K the Debye thermal pressure
    // remains, and `temperature_ref` only sets the zero of the increment.
    let pressure = record.pressure(v0, reference_temperature).unwrap();
    assert!((pressure - 0.7725).abs() < 5.0e-4, "{pressure}");
    let increment = record
        .thermal_pressure_increment(v0, reference_temperature)
        .unwrap();
    assert!(increment.abs() < 1.0e-12, "{increment}");
}
