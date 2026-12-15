//! Equations of state, thermodynamic properties, inversion, and material files.
//!
//! `peritheos` is the Rust API behind Peritheos. It combines checked EOS
//! calculations, ordered batch evaluation, executable `.eosmat` models,
//! fitting, and uncertainty propagation without a Python runtime.
//!
//! # Quick start: construct, evaluate, and invert
//!
//! Model constructors validate their parameters. Evaluation and inversion use
//! the common [`IsothermalEos`] trait, so changing equation families does not
//! change the calling pattern.
//!
//! ```
//! use peritheos::{isothermal::BM3, IsothermalEos};
//!
//! let eos = BM3::new(10.0, 160.0, 4.0)?;
//! let pressure = eos.pressure(9.0)?;
//! let recovered_volume = eos.volume(pressure)?;
//!
//! assert!(pressure > 0.0);
//! assert!((recovered_volume - 9.0).abs() < 1.0e-10);
//! # Ok::<(), peritheos::EosError>(())
//! ```
//!
//! # Thermal and caloric calculations
//!
//! Thermal models wrap a reference isotherm. The [`ThermalEos`] trait provides
//! total pressure and both P-T-to-V and P-V-to-T inversion; [`CaloricEos`]
//! adds heat capacities and related quantities when the model defines them.
//!
//! ```
//! use peritheos::{
//!     isothermal::BM3,
//!     thermal::MieGruneisenDebye,
//!     CaloricEos, ThermalEos,
//! };
//!
//! let reference = BM3::new(1.02, 165.0, 5.0)?;
//! let eos = MieGruneisenDebye::new(reference, 300.0, 170.0, 2.9, 1.0, 1.0)?;
//! let pressure = eos.pressure(0.95, 1_500.0)?;
//! let recovered_volume = eos.volume(pressure, 1_500.0)?;
//! let heat_capacity = eos.molar_heat_capacity_v(0.95, 1_500.0)?;
//!
//! assert!((recovered_volume - 0.95).abs() < 1.0e-9);
//! assert!(heat_capacity > 0.0);
//! # Ok::<(), peritheos::EosError>(())
//! ```
//!
//! # Material records instead of handwritten parameters
//!
//! [`load_eosmat`] (a file) and [`load_eosmat_str`] (a string) parse and
//! validate native EOSMAT v5 and v4, Peritheos format-3 and legacy Dioptas
//! format-2 documents. A loaded [`EosRecord`] is runtime dispatched and takes
//! the volume of the conventional unit cell in `angstrom^3`, whatever volume
//! unit its model uses internally. This complete example reads a small
//! standalone EOSMAT v5 document, evaluates it, reads its stated range and
//! exports a format-3 compatibility document:
//!
//! ```
//! use peritheos::{export_eosmat_v3, load_eosmat_str};
//!
//! // A fictional material; no experimental validation is claimed.
//! let material = load_eosmat_str(
//!     r#"{
//!       "format_version": 5,
//!       "identifier": "example",
//!       "formula": "X",
//!       "eos_records": [{
//!         "identifier": "example_bm3",
//!         "model": "BM3",
//!         "temperature_ref": 300,
//!         "parameters": {"V0": 74.7, "K0": 160.0, "K0_prime": 4.0},
//!         "validity": {"pressure_gpa": [0.0, 50.0]},
//!         "reference": "Synthetic documentation example"
//!       }]
//!     }"#,
//! )?;
//! let record = material.record("example_bm3").expect("record exists");
//!
//! let pressure = record.pressure(70.0, 300.0)?; // GPa at 70 angstrom^3
//! let volume = record.volume(pressure, 300.0)?; // angstrom^3 per cell
//! let bulk_modulus = record.bulk_modulus(70.0, 300.0)?; // GPa
//! assert!((volume - 70.0).abs() < 1.0e-9);
//! assert!(bulk_modulus > 160.0);
//!
//! // `validity` is the record's stated range. It is data of the record;
//! // evaluation does not enforce it.
//! let limits = &record.document["validity"]["pressure_gpa"];
//! assert_eq!(limits[1].as_f64(), Some(50.0));
//!
//! // Compatibility export for readers of the older format 3.
//! let legacy = export_eosmat_v3(&material.document)?;
//! assert_eq!(legacy["format_version"], 3);
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
//!
//! The crate contains the reader and every built-in model, but not the
//! curated material database: its `.eosmat` files and audit sidecars are
//! distributed with the Python package and in the repository
//! (`peritheos/data/materials` and `peritheos/data/audits`). Point
//! [`load_eosmat`] at such a file; it resolves the sidecars relative to it.
//!
//! ```no_run
//! use peritheos::load_eosmat;
//!
//! let material = load_eosmat("peritheos/data/materials/mgo.eosmat")?;
//! let record = material
//!     .default_equilibrium_record()
//!     .expect("material has a default equilibrium EOS");
//! let pressure = record.pressure(60.0, 300.0)?;
//! println!("{} / {}: {pressure:.3} GPa", material.name, record.identifier);
//! println!("{} ({})", record.reproduction(), record.compared());
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
//!
//! # Ordered batch evaluation
//!
//! Import the extension traits from [`batch`] when inputs already live in
//! slices. Batch methods preserve input order and return the first scalar
//! error; they intentionally do not impose an array or threading framework.
//!
//! ```
//! use peritheos::{batch::IsothermalEosBatch, isothermal::Vinet};
//!
//! let eos = Vinet::new(10.0, 160.0, 4.0)?;
//! let pressures = eos.pressures(&[10.0, 9.5, 9.0])?;
//! assert_eq!(pressures.len(), 3);
//! assert!(pressures.windows(2).all(|pair| pair[0] < pair[1]));
//! # Ok::<(), peritheos::EosError>(())
//! ```
//!
//! # Fitting and uncertainty
//!
//! The [`fit`] module provides bounded robust least squares, EOS-specific
//! observation types, covariance estimation, and local or Monte Carlo
//! uncertainty propagation. Its high-level routines accept model factories,
//! so the same fitting workflow works with any model implementing these
//! traits. See [`fit`] for complete examples.
//!
//! # Units and conventions
//!
//! - Pressure and bulk modulus use `GPa`.
//! - Temperature uses kelvin and must be positive.
//! - Volumes must be positive. Isothermal models accept any volume unit that
//!   is used consistently with `V0`; the result of [`IsothermalEos::volume`]
//!   is in that unit. The exceptions need `J bar^-1 mol^-1`:
//!   [`isothermal::Holzapfel`], whose Fermi-gas term converts `V0` to
//!   `cm^3 mol^-1`, and [`isothermal::ReferenceEnergyEos`], which returns
//!   energies in `J mol^-1`.
//! - Thermal models that evaluate a thermal energy (Debye, Einstein and
//!   Helmholtz models) need the molar volume of one formula unit in
//!   `J bar^-1 mol^-1` (`1 J bar^-1 mol^-1 = 10 cm^3 mol^-1`). A cell volume
//!   in `angstrom^3` with `Z` formula units converts as
//!   `V_cell * 0.0602214076 / Z`. Heat capacities are in `J mol^-1 K^-1` and
//!   energies in `J mol^-1` of that formula unit.
//! - An [`EosRecord`] always takes and returns the conventional-cell volume in
//!   `angstrom^3` and applies this conversion itself.
//! - `V0` is the reference volume of a model's reference curve. For most
//!   isothermal models it is the zero-pressure volume, and a thermal model
//!   built on its reference-temperature isotherm has zero pressure at `V0`
//!   and [`ThermalEos::reference_temperature`]. Models with an explicit
//!   reference pressure, a `V0` that only normalises the volume, or a 0 K cold
//!   curve differ; [`EosRecord`] names them. Evaluating the pressure at `V0`
//!   and the reference temperature tells the cases apart.
//! - Inversion returns the supported branch nearest the reference state.
//!
//! # Errors and panics
//!
//! Constructors and calculations validate their inputs and return
//! [`EosError`], `.eosmat` functions return [`EosmatError`] and fitting
//! returns [`fit::FitError`]. Each has a stable `kind()` and `code()`.
//! Invalid input is returned as an error; a panic is a bug. A closure passed to a
//! fitting routine is user code and is called with slices of the documented
//! length.
//!
//! # Capability boundaries
//!
//! The Python package additionally provides the bundled material catalog and
//! its search, datasets and observation views, the pressure-calibration
//! library beyond the ruby and diamond-Raman scales, typed validity ranges,
//! a fitting front end that selects fixed parameters by name, unit-conversion
//! helpers, and EOSMAT authoring and conversion to v5. These have no Rust
//! counterpart; the repository's `docs/rust-api.md` lists the boundary.
//!
//! Browse [`isothermal`], [`thermal`], and [`fit`] for the main API families,
//! or start with the complete examples shipped with the crate.

#![warn(missing_docs)]

mod error;
mod quadrature;
mod root;
mod validation;

pub mod batch;
pub mod eosmat;
pub mod experimental;
pub mod fit;
pub mod hugoniot;
pub mod isothermal;
pub mod pressure_calibration;
pub mod thermal;

pub use batch::{CaloricEosBatch, IsothermalEosBatch, ThermalEosBatch};
pub use eosmat::{
    derive_eosmat_check, export_eosmat_v3, load_eosmat, load_eosmat_reader, load_eosmat_str,
    load_eosmat_str_with_audit, load_eosmat_without_audit, material_from_value, merge_eosmat_audit,
    merge_referenced_eosmat_audits, save_eosmat, serialize_eosmat, validate_eosmat_document,
    Compared, EosRecord, EosmatError, EosmatErrorKind, HugoniotBoundaryStatus,
    HugoniotBranchDomain, HugoniotBranchKind, HugoniotDomainKind, HugoniotInitialState,
    HugoniotLoadingPath, HugoniotModel, HugoniotRecord, HugoniotRecordMetadata, HugoniotState,
    HugoniotVolumeBasis, IsothermalModel, LoadedEos, Material, Reproduction, SourceCheck,
    ThermalModel, AUDIT_RECORD_KEYS, EOSMAT_AUDIT_FORMAT, EOSMAT_FORMAT, EOSMAT_FORMAT_VERSION,
    RECORD_NOTE_MAX_LENGTH, REFERENCE_TEMPERATURE_TOLERANCE_K, WARNING_REASON_MAX_LENGTH,
    WHY_MAX_LENGTH,
};
pub use error::{EosError, EosErrorKind};
pub use pressure_calibration::{
    diamond_raman_calibration, recalculate_diamond_raman_pressure, recalculate_ruby_pressure,
    ruby_calibration, DiamondRamanCalibration, DiamondRamanCalibrationModel, RubyCalibrationModel,
    RubyFluorescenceCalibration, DIAMOND_RAMAN_CALIBRATIONS, RUBY_CALIBRATIONS,
};

/// Convenient result alias for EOS construction and evaluation.
pub type EosResult<T> = Result<T, EosError>;

/// Common behavior of an isothermal equation of state.
pub trait IsothermalEos {
    /// Reference volume `V0` of the model, in the volume unit it was
    /// constructed with.
    fn reference_volume(&self) -> f64;

    /// Pressure in `GPa` at a positive finite volume in the unit of `V0`.
    ///
    /// # Errors
    ///
    /// Returns an error when the volume is invalid, outside the model domain,
    /// or produces a non-finite result.
    fn pressure(&self, volume: f64) -> EosResult<f64>;

    /// Isothermal bulk modulus `-V dP/dV` in `GPa` at a positive finite volume.
    ///
    /// # Errors
    ///
    /// Returns an error when the volume is invalid, outside the model domain,
    /// or produces a non-finite result.
    fn bulk_modulus(&self, volume: f64) -> EosResult<f64>;

    /// Dimensionless pressure derivative of the bulk modulus, `dK/dP`.
    ///
    /// The default uses the same centered relative-volume convention as the
    /// public Python fallback, with the step `relative_step * volume`.
    /// `relative_step` must lie in `(0, 1)`; the Python default is `1e-6`.
    /// Models with a stable analytical expression may override it.
    ///
    /// # Errors
    ///
    /// Returns an error for invalid states, step sizes, or derivatives.
    fn bulk_modulus_derivative(&self, volume: f64, relative_step: f64) -> EosResult<f64> {
        let volume = validation::positive_state(volume, "volume")?;
        let relative_step = validation::positive_state(relative_step, "relative_step")?;
        if relative_step >= 1.0 {
            return Err(EosError::InvalidState {
                name: "relative_step",
                reason: "must be smaller than one",
            });
        }
        let step = relative_step * volume;
        let pressure_difference = self.pressure(volume + step)? - self.pressure(volume - step)?;
        if pressure_difference == 0.0 {
            return Err(EosError::OutsideInvertibleRange);
        }
        validation::finite_result(
            (self.bulk_modulus(volume + step)? - self.bulk_modulus(volume - step)?)
                / pressure_difference,
        )
    }

    /// Volume derivative of the bulk modulus, `dK/dV`, in `GPa` per unit of
    /// `V0`; `-V dK/dV` equals `K dK/dP`.
    ///
    /// The default is the fourth-order central difference
    /// `[8(K(V+h) - K(V-h)) - (K(V+2h) - K(V-2h))] / (12h)` with
    /// `h = 2e-4 V`, accurate to about 1e-12 relative for a smooth isotherm
    /// (truncation and rounding are both near that level). `Holzapfel`, `BM2`,
    /// `BM2Reference`, `BM3`, `BM4`, `Murnaghan` and `Vinet` override it with
    /// their exact derivative. [`thermal::MultiOscillatorGruneisen`] uses it
    /// for `K K'` in its Gruneisen parameter.
    ///
    /// # Errors
    ///
    /// Returns an error for an invalid volume, a volume within `2h` of where
    /// the model cannot be evaluated, or a non-finite derivative.
    fn bulk_modulus_volume_derivative(&self, volume: f64) -> EosResult<f64> {
        let volume = validation::positive_state(volume, "volume")?;
        let step = 2.0e-4 * volume;
        let near = self.bulk_modulus(volume + step)? - self.bulk_modulus(volume - step)?;
        let far =
            self.bulk_modulus(volume + 2.0 * step)? - self.bulk_modulus(volume - 2.0 * step)?;
        validation::finite_result((8.0 * near - far) / (12.0 * step))
    }

    /// Volume, in the unit of `V0`, at a pressure in `GPa` on the invertible
    /// branch nearest the reference volume.
    ///
    /// # Errors
    ///
    /// Returns an error when pressure is invalid or the requested root cannot
    /// be bracketed and converged on the supported branch.
    fn volume(&self, pressure: f64) -> EosResult<f64> {
        root::solve_volume(self, pressure)
    }
}

/// Common mechanical behavior of a thermal equation of state.
///
/// Pressures are in `GPa` and temperatures in kelvin. Volumes use the unit of
/// the reference isotherm's `V0`; models that evaluate a thermal energy
/// require the molar volume in `J bar^-1 mol^-1` (see the crate-level units).
pub trait ThermalEos {
    /// Isothermal reference model used by the thermal model.
    type Reference: IsothermalEos;

    /// Reference EOS instance.
    fn reference_eos(&self) -> &Self::Reference;

    /// Reference temperature in kelvin.
    fn reference_temperature(&self) -> f64;

    /// Thermal pressure in `GPa` that the model adds to its reference isotherm.
    ///
    /// It can be non-zero at the reference temperature in every model whose
    /// [`Self::thermal_pressure_increment`] subtracts the reference-temperature
    /// value: models referenced to a 0 K cold curve or to an isentrope, and
    /// models with a constant term
    /// (Mie-Gruneisen-Debye in isentrope or absolute mode, `Dewaele2006` in
    /// absolute mode, both double-Debye models, `DebyeAnharmonicHelmholtz`,
    /// `AsymptoticDebyeTabulatedPressure` and
    /// `SecondOrderTaylorThermalPressure`). Use
    /// [`Self::thermal_pressure_increment`], which is zero there, for the
    /// increase above the reference-temperature isotherm.
    ///
    /// # Errors
    ///
    /// Returns an error for invalid states, model-domain failures, or
    /// non-finite results.
    fn thermal_pressure(&self, volume: f64, temperature: f64) -> EosResult<f64>;

    /// Thermal-pressure increase above the reference-temperature isotherm.
    ///
    /// For reference-isotherm models this is identical to
    /// [`Self::thermal_pressure`]. Absolute free-energy models override it to
    /// remove their non-zero reference-temperature pressure contribution.
    ///
    /// # Errors
    ///
    /// Returns an error for invalid states, model-domain failures, or
    /// non-finite results.
    fn thermal_pressure_increment(&self, volume: f64, temperature: f64) -> EosResult<f64> {
        self.thermal_pressure(volume, temperature)
    }

    /// Total pressure in `GPa` at a volume and temperature.
    ///
    /// # Errors
    ///
    /// Returns an error from either component EOS or when their sum is not
    /// finite.
    fn pressure(&self, volume: f64, temperature: f64) -> EosResult<f64> {
        let thermal = self.thermal_pressure(volume, temperature)?;
        let reference = self.reference_eos().pressure(volume)?;
        let result = reference + thermal;
        if result.is_finite() {
            Ok(result)
        } else {
            Err(EosError::NonFiniteResult)
        }
    }

    /// Isothermal bulk modulus in `GPa` from the same centered relative-volume
    /// derivative convention as the Python API.
    ///
    /// The volume step is `relative_step * volume`; the Python default and the
    /// value used by the derived quantities of this trait is `1e-6`.
    ///
    /// # Errors
    ///
    /// Returns an error for invalid states, step sizes, or model evaluation.
    fn bulk_modulus(&self, volume: f64, temperature: f64, relative_step: f64) -> EosResult<f64> {
        let volume = validation::positive_state(volume, "volume")?;
        let temperature = validation::positive_state(temperature, "temperature")?;
        let relative_step = validation::positive_state(relative_step, "relative_step")?;
        let step = relative_step * volume;
        let derivative = (self.pressure(volume + step, temperature)?
            - self.pressure(volume - step, temperature)?)
            / (2.0 * step);
        validation::finite_result(-volume * derivative)
    }

    /// Isothermal compressibility in `GPa^-1`.
    ///
    /// # Errors
    ///
    /// Returns an error when bulk-modulus evaluation fails or is non-finite.
    fn isothermal_compressibility(&self, volume: f64, temperature: f64) -> EosResult<f64> {
        validation::finite_result(1.0 / self.bulk_modulus(volume, temperature, 1.0e-6)?)
    }

    /// Volumetric thermal expansivity in `K^-1`.
    ///
    /// The temperature step is `relative_step * temperature`, limited to
    /// `0.49 * temperature`; the Python default is `1e-5`.
    ///
    /// # Errors
    ///
    /// Returns an error for invalid states, step sizes, or model evaluation.
    fn thermal_expansivity(
        &self,
        volume: f64,
        temperature: f64,
        relative_step: f64,
    ) -> EosResult<f64> {
        let volume = validation::positive_state(volume, "volume")?;
        let temperature = validation::positive_state(temperature, "temperature")?;
        let relative_step = validation::positive_state(relative_step, "relative_step")?;
        let step = (relative_step * temperature).min(0.49 * temperature);
        let pressure_derivative = (self.pressure(volume, temperature + step)?
            - self.pressure(volume, temperature - step)?)
            / (2.0 * step);
        validation::finite_result(
            pressure_derivative / self.bulk_modulus(volume, temperature, 1.0e-6)?,
        )
    }

    /// Volume on the invertible branch nearest the reference volume.
    ///
    /// # Errors
    ///
    /// Returns an error when the requested root cannot be bracketed and
    /// converged on the supported branch.
    fn volume(&self, pressure: f64, temperature: f64) -> EosResult<f64> {
        let temperature = validation::positive_state(temperature, "temperature")?;
        root::solve_volume_function(
            |volume| self.pressure(volume, temperature),
            pressure,
            self.reference_eos().reference_volume(),
        )
    }

    /// Heated volume for a cold pressure and retained DAC thermal pressure.
    ///
    /// Solves `P(V,T) = P_cold + f_dac * Delta P_thermal(V,T)` on the
    /// invertible branch nearest the reference volume. The total hot pressure
    /// is available by evaluating [`Self::pressure`] at the returned state.
    ///
    /// # Errors
    ///
    /// Returns an error for invalid pressure, temperature, or confinement
    /// fraction, or when the volume root cannot be bracketed and converged.
    fn volume_with_dac_confinement(
        &self,
        cold_pressure: f64,
        temperature: f64,
        f_dac: f64,
    ) -> EosResult<f64> {
        let temperature = validation::positive_state(temperature, "temperature")?;
        let f_dac = validation::finite_state(f_dac, "f_dac")?;
        if !(0.0..1.0).contains(&f_dac) {
            return Err(EosError::InvalidState {
                name: "f_dac",
                reason: "must lie in [0, 1)",
            });
        }
        root::solve_volume_function(
            |volume| {
                Ok(self.pressure(volume, temperature)?
                    - self.dac_thermal_pressure(volume, temperature, f_dac)?)
            },
            cold_pressure,
            self.reference_eos().reference_volume(),
        )
    }

    /// Temperature in kelvin at a pressure in `GPa` and a volume: the
    /// positive-temperature root nearest the reference temperature.
    ///
    /// # Errors
    ///
    /// Returns an error when the state is invalid or a positive-temperature
    /// root cannot be bracketed and converged.
    fn temperature(&self, pressure: f64, volume: f64) -> EosResult<f64> {
        let pressure = validation::finite_state(pressure, "pressure")?;
        let volume = validation::positive_state(volume, "volume")?;
        let target_thermal_pressure = pressure - self.reference_eos().pressure(volume)?;
        root::solve_temperature_function(
            |temperature| self.thermal_pressure(volume, temperature),
            target_thermal_pressure,
            self.reference_temperature(),
        )
    }

    /// Effective pressure contribution in `GPa` retained by a DAC confinement
    /// fraction: `f_dac` times [`Self::thermal_pressure_increment`].
    ///
    /// # Errors
    ///
    /// Returns an error unless `f_dac` is finite and lies in `[0, 1)`.
    fn dac_thermal_pressure(&self, volume: f64, temperature: f64, f_dac: f64) -> EosResult<f64> {
        let f_dac = validation::finite_state(f_dac, "f_dac")?;
        if !(0.0..1.0).contains(&f_dac) {
            return Err(EosError::InvalidState {
                name: "f_dac",
                reason: "must lie in [0, 1)",
            });
        }
        validation::finite_result(f_dac * self.thermal_pressure_increment(volume, temperature)?)
    }

    /// Infer a heated-state temperature in kelvin from ambient and heated
    /// volumes.
    ///
    /// Solves `P_ref(V_ambient) - P_ref(V_heated) = (1 - f_dac) * P_thermal(V_heated, T)`
    /// for `T` at or above the reference temperature.
    ///
    /// # Errors
    ///
    /// Returns an error for invalid volumes, confinement fraction, an
    /// unbracketed root, or a root below the reference temperature.
    fn temperature_from_volumes(
        &self,
        ambient_volume: f64,
        heated_volume: f64,
        f_dac: f64,
    ) -> EosResult<f64> {
        let ambient_volume = validation::positive_state(ambient_volume, "volume")?;
        let heated_volume = validation::positive_state(heated_volume, "volume")?;
        let f_dac = validation::finite_state(f_dac, "f_dac")?;
        if !(0.0..1.0).contains(&f_dac) {
            return Err(EosError::InvalidState {
                name: "f_dac",
                reason: "must lie in [0, 1)",
            });
        }
        let target = (self.reference_eos().pressure(ambient_volume)?
            - self.reference_eos().pressure(heated_volume)?)
            / (1.0 - f_dac);
        if target < 0.0 {
            return Err(EosError::OutsideInvertibleRange);
        }
        let temperature = root::solve_temperature_function(
            |value| self.thermal_pressure(heated_volume, value),
            target,
            self.reference_temperature(),
        )?;
        let tolerance = 1.0e-10 * self.reference_temperature().max(1.0);
        if temperature < self.reference_temperature() - tolerance {
            Err(EosError::OutsideInvertibleRange)
        } else {
            Ok(temperature)
        }
    }
}

/// Caloric quantities supplied by thermal models with a defined potential.
///
/// Volumes are molar volumes of one formula unit in `J bar^-1 mol^-1`, and
/// heat capacities refer to one mole of that formula unit.
pub trait CaloricEos: ThermalEos {
    /// Constant-volume molar heat capacity in J mol^-1 K^-1.
    ///
    /// # Errors
    ///
    /// Returns an error for invalid states, unavailable model domains, or
    /// non-finite results.
    fn molar_heat_capacity_v(&self, volume: f64, temperature: f64) -> EosResult<f64>;

    /// Constant-pressure molar heat capacity in J mol^-1 K^-1.
    ///
    /// # Errors
    ///
    /// Returns an error when any required thermoelastic quantity fails.
    fn molar_heat_capacity_p(&self, volume: f64, temperature: f64) -> EosResult<f64> {
        let cv = self.molar_heat_capacity_v(volume, temperature)?;
        let alpha = self.thermal_expansivity(volume, temperature, 1.0e-5)?;
        let bulk_modulus = self.bulk_modulus(volume, temperature, 1.0e-6)?;
        validation::finite_result(cv + alpha * alpha * bulk_modulus * volume * temperature * 1.0e4)
    }

    /// Dimensionless thermodynamic Gruneisen parameter `alpha * K_T * V / C_V`.
    ///
    /// # Errors
    ///
    /// Returns an error when any required thermoelastic quantity fails.
    fn gruneisen_parameter(&self, volume: f64, temperature: f64) -> EosResult<f64> {
        let alpha = self.thermal_expansivity(volume, temperature, 1.0e-5)?;
        let bulk_modulus = self.bulk_modulus(volume, temperature, 1.0e-6)?;
        let cv = self.molar_heat_capacity_v(volume, temperature)?;
        validation::finite_result(alpha * bulk_modulus * volume * 1.0e4 / cv)
    }

    /// Adiabatic bulk modulus in `GPa`.
    ///
    /// # Errors
    ///
    /// Returns an error when any required thermoelastic quantity fails.
    fn adiabatic_bulk_modulus(&self, volume: f64, temperature: f64) -> EosResult<f64> {
        let kt = self.bulk_modulus(volume, temperature, 1.0e-6)?;
        let cv = self.molar_heat_capacity_v(volume, temperature)?;
        let cp = self.molar_heat_capacity_p(volume, temperature)?;
        validation::finite_result(kt * cp / cv)
    }
}

#[cfg(test)]
mod tests {
    use super::{EosError, EosErrorKind};

    #[test]
    fn errors_have_descriptive_categories() {
        let error = EosError::InvalidParameter {
            name: "V0",
            reason: "must be positive and finite",
        };
        assert_eq!(
            error.to_string(),
            "invalid parameter V0: must be positive and finite"
        );
        assert_eq!(error.kind(), EosErrorKind::InvalidParameter);
        assert_eq!(error.code(), "eos.invalid_parameter");
        assert_eq!(error.field(), Some("V0"));
        assert!(error.is_validation());

        let cases = [
            (
                EosError::InvalidState {
                    name: "temperature",
                    reason: "must be positive and finite",
                },
                EosErrorKind::InvalidState,
                "eos.invalid_state",
                Some("temperature"),
                true,
            ),
            (
                EosError::OutsideInvertibleRange,
                EosErrorKind::OutsideInvertibleRange,
                "eos.outside_invertible_range",
                None,
                true,
            ),
            (
                EosError::BracketingFailed,
                EosErrorKind::BracketingFailed,
                "eos.bracketing_failed",
                None,
                true,
            ),
            (
                EosError::ConvergenceFailed,
                EosErrorKind::ConvergenceFailed,
                "eos.convergence_failed",
                None,
                false,
            ),
            (
                EosError::NonFiniteResult,
                EosErrorKind::NonFiniteResult,
                "eos.non_finite_result",
                None,
                false,
            ),
        ];
        for (error, kind, code, field, validation) in cases {
            assert_eq!(error.kind(), kind);
            assert_eq!(error.code(), code);
            assert_eq!(error.field(), field);
            assert_eq!(error.is_validation(), validation);
            assert_ne!(error.to_string(), "");
        }
    }
}
