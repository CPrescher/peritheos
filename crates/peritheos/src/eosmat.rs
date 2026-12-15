//! Validation, round-trip serialization, and executable evaluation of
//! Peritheos `.eosmat` material files.
//!
//! The loader accepts native EOSMAT v5 and v4, canonical Peritheos format 3
//! and legacy Dioptas format 2 documents. JSON extensions are retained in
//! [`Material::document`] and [`EosRecord::document`], while equation
//! construction is restricted to the built-in model registry.
//!
//! EOSMAT v5 records may carry a `check` headline whose evidence lives in an
//! audit sidecar. [`load_eosmat`] merges sidecars named by `check.audit`
//! relative to the file; string, reader and value loads keep the document as
//! given (see [`load_eosmat_str_with_audit`] and [`merge_eosmat_audit`]).
//! [`EosRecord::reproduction`] and [`EosRecord::warning`] are available either
//! way.

use crate::experimental::maltby_2024::Maltby2024Published;
mod audit;
mod native_v4;
mod parameter_units;
mod uncertainty_units;

pub use audit::{
    Compared, Reproduction, SourceCheck, AUDIT_RECORD_KEYS, EOSMAT_AUDIT_FORMAT,
    RECORD_NOTE_MAX_LENGTH, WARNING_REASON_MAX_LENGTH, WHY_MAX_LENGTH,
};

use std::cell::RefCell;
use std::collections::{BTreeSet, HashMap};
use std::error::Error;
use std::fmt::{self, Display, Formatter};
use std::fs::File;
use std::io::{BufReader, Read, Write};
use std::path::{Path, PathBuf};

use serde::Deserialize;
use serde_json::Value;

use crate::hugoniot::{Hugoniot, LinearUsUpHugoniot};
use crate::isothermal::{
    BM2Reference, Baonza, DensityPolynomial3, Holzapfel, ModifiedTait, Morse3, Murnaghan,
    NaturalStrain2, NaturalStrain3, NaturalStrain4, OddInversePower, ReferenceEnergyEos,
    RydbergStacey, SecondOrderMurnaghan, SunMorse3, SunMorse4, Vinet, Vinet3, BM2, BM3, BM4,
};
use crate::thermal::{
    AsymptoticDebyeTabulatedPressure, AsymptoticPowerLawMieGruneisenDebye,
    AsymptoticPowerLawMieGruneisenDebyeExcess, DebyeAnharmonicHelmholtz,
    DebyeQuadraticThermalPressure, DebyeTabulatedThermalPressure, DebyeTemperatureLaw, Dewaele2006,
    DorogokupetsOganov2007, DorogokupetsOganov2007Parameters, DoubleDebyeHelmholtz,
    DoubleDebyeLogMomentHelmholtz, HollandPowellThermalPressure, LinearThermalPressure,
    LogVolumeThermalPressure, MieGruneisenDebye, MieGruneisenEinstein, MultiOscillatorGruneisen,
    PressureTable, QCompromiseDebye, ReferenceStateEos, ReferenceVolumeLaw,
    SecondOrderTaylorThermalPressure, SokolovaParameters, ThermalExpansionLaw, ThermalModifiedTait,
    ThermalPressureReference, ThermalReferenceState, VariableQMieGruneisenDebye,
};
use crate::{EosError, EosResult, IsothermalEos, ThermalEos};

/// Canonical `.eosmat` format discriminator.
pub const EOSMAT_FORMAT: &str = "peritheos.material";
/// Current canonical `.eosmat` format version.
pub const EOSMAT_FORMAT_VERSION: u64 = 5;
/// Largest difference in kelvin between the temperature passed to an
/// isothermal or Hugoniot [`EosRecord`] and its `temperature_ref`, as in the
/// Python `EOSRecord`. A larger difference is an [`EosError::InvalidState`].
pub const REFERENCE_TEMPERATURE_TOLERANCE_K: f64 = 1.0e-8;
const PREVIOUS_FORMAT_VERSION: u64 = 3;
const LEGACY_FORMAT_VERSION: u64 = 2;
const CELL_ANGSTROM3_TO_FORMULA_MOLAR_J_PER_BAR: f64 = 0.060_221_407_6;
const HUGONIOT_MASS_BASIS_RELATIVE_TOLERANCE: f64 = 1.0e-3;

/// Machine-readable category for an [`EosmatError`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum EosmatErrorKind {
    /// The underlying filesystem operation failed.
    Io,
    /// JSON decoding or typed deserialization failed.
    Json,
    /// The document structure, format, or units are invalid.
    InvalidDocument,
    /// An individual EOS record cannot be constructed.
    InvalidRecord,
    /// An audit sidecar named by a record's `check.audit` reference is missing.
    MissingAudit,
}

/// Errors encountered while decoding or constructing an `.eosmat` material.
#[derive(Debug)]
#[non_exhaustive]
pub enum EosmatError {
    /// The file could not be opened, read, or written.
    Io(std::io::Error),
    /// The file is not valid JSON or does not match the expected JSON types.
    Json(serde_json::Error),
    /// The material-level document is invalid or uses an unsupported format.
    InvalidDocument(String),
    /// An EOS record could not be converted to an executable model.
    InvalidRecord {
        /// Stable identifier, or a generated identifier for legacy records.
        identifier: String,
        /// Human-readable validation or construction failure.
        reason: String,
    },
    /// The audit sidecar named by a record's `check.audit` reference is missing.
    ///
    /// The record file alone does not contain the record's evidence.
    MissingAudit {
        /// Resolved sidecar path.
        path: PathBuf,
        /// First record whose `check.audit` names the sidecar.
        record: String,
        /// Underlying file-opening error.
        source: std::io::Error,
    },
}

impl EosmatError {
    /// Return the machine-readable error category.
    #[must_use]
    pub const fn kind(&self) -> EosmatErrorKind {
        match self {
            Self::Io(_) => EosmatErrorKind::Io,
            Self::Json(_) => EosmatErrorKind::Json,
            Self::InvalidDocument(_) => EosmatErrorKind::InvalidDocument,
            Self::InvalidRecord { .. } => EosmatErrorKind::InvalidRecord,
            Self::MissingAudit { .. } => EosmatErrorKind::MissingAudit,
        }
    }

    /// Return a stable, language-independent error code.
    #[must_use]
    pub const fn code(&self) -> &'static str {
        match self {
            Self::Io(_) => "eosmat.io",
            Self::Json(_) => "eosmat.json",
            Self::InvalidDocument(_) => "eosmat.invalid_document",
            Self::InvalidRecord { .. } => "eosmat.invalid_record",
            Self::MissingAudit { .. } => "eosmat.audit_missing",
        }
    }

    /// Return the invalid EOS record identifier, when the error is record-local.
    #[must_use]
    pub fn record_identifier(&self) -> Option<&str> {
        match self {
            Self::InvalidRecord { identifier, .. }
            | Self::MissingAudit {
                record: identifier, ..
            } => Some(identifier),
            Self::Io(_) | Self::Json(_) | Self::InvalidDocument(_) => None,
        }
    }
}

impl Display for EosmatError {
    fn fmt(&self, formatter: &mut Formatter<'_>) -> fmt::Result {
        match self {
            Self::Io(error) => write!(formatter, "could not access eosmat file: {error}"),
            Self::Json(error) => write!(formatter, "invalid eosmat JSON: {error}"),
            Self::InvalidDocument(reason) => write!(formatter, "invalid eosmat document: {reason}"),
            Self::InvalidRecord { identifier, reason } => {
                write!(formatter, "invalid EOS record {identifier:?}: {reason}")
            }
            Self::MissingAudit { path, record, .. } => write!(
                formatter,
                "audit sidecar {} referenced by EOS record {record:?} is missing; the record file alone does not contain its evidence",
                path.display()
            ),
        }
    }
}

impl Error for EosmatError {
    fn source(&self) -> Option<&(dyn Error + 'static)> {
        match self {
            Self::Io(error) => Some(error),
            Self::Json(error) => Some(error),
            Self::MissingAudit { source, .. } => Some(source),
            Self::InvalidDocument(_) | Self::InvalidRecord { .. } => None,
        }
    }
}

impl From<std::io::Error> for EosmatError {
    fn from(error: std::io::Error) -> Self {
        Self::Io(error)
    }
}

impl From<serde_json::Error> for EosmatError {
    fn from(error: serde_json::Error) -> Self {
        Self::Json(error)
    }
}

/// Runtime-dispatched built-in isothermal model.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub enum IsothermalModel {
    /// Baonza pseudospinodal EOS (beta = 0.85).
    Baonza(Baonza),
    /// Cubic polynomial in mass density.
    DensityPolynomial3(DensityPolynomial3),
    /// Second-order Birch--Murnaghan EOS.
    BM2(BM2),
    /// Second-order Birch--Murnaghan law referenced to a finite pressure.
    BM2Reference(BM2Reference),
    /// Third-order Birch--Murnaghan EOS.
    BM3(BM3),
    /// Fourth-order Birch--Murnaghan EOS.
    BM4(BM4),
    /// Holzapfel EOS.
    Holzapfel(Holzapfel),
    /// Modified Tait EOS.
    ModifiedTait(ModifiedTait),
    /// Murnaghan EOS.
    Murnaghan(Murnaghan),
    /// Second-order Murnaghan cold curve with static offset.
    SecondOrderMurnaghan(SecondOrderMurnaghan),
    /// Odd inverse-volume polynomial.
    OddInversePower(OddInversePower),
    /// Three-dimensional Morse-potential EOS.
    Morse3(Morse3),
    /// Second-order natural-strain EOS.
    NaturalStrain2(NaturalStrain2),
    /// Third-order natural-strain EOS.
    NaturalStrain3(NaturalStrain3),
    /// Fourth-order natural-strain EOS.
    NaturalStrain4(NaturalStrain4),
    /// Generalized Rydberg--Stacey EOS.
    RydbergStacey(RydbergStacey),
    /// Sun Jiu-Xun--Morse EOS with n=3.
    SunMorse3(SunMorse3),
    /// Sun Jiu-Xun--Morse EOS with n=4.
    SunMorse4(SunMorse4),
    /// Vinet EOS.
    Vinet(Vinet),
    /// Cubic-exponent Vinet EOS.
    Vinet3(Vinet3),
}

impl IsothermalModel {
    /// Stable mechanism-oriented `.eosmat` model identifier.
    #[must_use]
    pub const fn model_identifier(&self) -> &'static str {
        match self {
            Self::Baonza(_) => "baonza",
            Self::DensityPolynomial3(_) => "density_polynomial_3",
            Self::BM2(_) => "birch_murnaghan_2",
            Self::BM2Reference(_) => "birch_murnaghan_2_reference",
            Self::BM3(_) => "birch_murnaghan_3",
            Self::BM4(_) => "birch_murnaghan_4",
            Self::Holzapfel(_) => "holzapfel",
            Self::ModifiedTait(_) => "modified_tait",
            Self::Murnaghan(_) => "murnaghan",
            Self::SecondOrderMurnaghan(_) => "second_order_murnaghan",
            Self::OddInversePower(_) => "odd_inverse_power",
            Self::Morse3(_) => "morse_3",
            Self::NaturalStrain2(_) => "natural_strain_2",
            Self::NaturalStrain3(_) => "natural_strain_3",
            Self::NaturalStrain4(_) => "natural_strain_4",
            Self::RydbergStacey(_) => "rydberg_stacey",
            Self::SunMorse3(_) => "sun_morse_3",
            Self::SunMorse4(_) => "sun_morse_4",
            Self::Vinet(_) => "vinet",
            Self::Vinet3(_) => "vinet_3",
        }
    }

    /// Application-facing model name used by `.eosmat`.
    #[must_use]
    pub const fn model_name(&self) -> &'static str {
        match self {
            Self::Baonza(_) => "Baonza",
            Self::DensityPolynomial3(_) => "DensityPolynomial3",
            Self::BM2(_) => "BM2",
            Self::BM2Reference(_) => "BM2Reference",
            Self::BM3(_) => "BM3",
            Self::BM4(_) => "BM4",
            Self::Holzapfel(_) => "Holzapfel",
            Self::ModifiedTait(_) => "ModifiedTait",
            Self::Murnaghan(_) => "Murnaghan",
            Self::SecondOrderMurnaghan(_) => "SecondOrderMurnaghan",
            Self::OddInversePower(_) => "OddInversePower",
            Self::Morse3(_) => "Morse3",
            Self::NaturalStrain2(_) => "NaturalStrain2",
            Self::NaturalStrain3(_) => "NaturalStrain3",
            Self::NaturalStrain4(_) => "NaturalStrain4",
            Self::RydbergStacey(_) => "RydbergStacey",
            Self::SunMorse3(_) => "SunMorse3",
            Self::SunMorse4(_) => "SunMorse4",
            Self::Vinet(_) => "Vinet",
            Self::Vinet3(_) => "Vinet3",
        }
    }
}

macro_rules! dispatch_isothermal {
    ($self:expr, $model:ident => $expression:expr) => {
        match $self {
            IsothermalModel::Baonza($model) => $expression,
            IsothermalModel::DensityPolynomial3($model) => $expression,
            IsothermalModel::BM2($model) => $expression,
            IsothermalModel::BM2Reference($model) => $expression,
            IsothermalModel::BM3($model) => $expression,
            IsothermalModel::BM4($model) => $expression,
            IsothermalModel::Holzapfel($model) => $expression,
            IsothermalModel::ModifiedTait($model) => $expression,
            IsothermalModel::Murnaghan($model) => $expression,
            IsothermalModel::SecondOrderMurnaghan($model) => $expression,
            IsothermalModel::OddInversePower($model) => $expression,
            IsothermalModel::Morse3($model) => $expression,
            IsothermalModel::NaturalStrain2($model) => $expression,
            IsothermalModel::NaturalStrain3($model) => $expression,
            IsothermalModel::NaturalStrain4($model) => $expression,
            IsothermalModel::RydbergStacey($model) => $expression,
            IsothermalModel::SunMorse3($model) => $expression,
            IsothermalModel::SunMorse4($model) => $expression,
            IsothermalModel::Vinet($model) => $expression,
            IsothermalModel::Vinet3($model) => $expression,
        }
    };
}

impl IsothermalEos for IsothermalModel {
    fn volume(&self, pressure: f64) -> EosResult<f64> {
        dispatch_isothermal!(self, model => model.volume(pressure))
    }

    fn reference_volume(&self) -> f64 {
        dispatch_isothermal!(self, model => model.reference_volume())
    }

    fn pressure(&self, volume: f64) -> EosResult<f64> {
        dispatch_isothermal!(self, model => model.pressure(volume))
    }

    fn bulk_modulus(&self, volume: f64) -> EosResult<f64> {
        dispatch_isothermal!(self, model => model.bulk_modulus(volume))
    }

    fn bulk_modulus_derivative(&self, volume: f64, relative_step: f64) -> EosResult<f64> {
        dispatch_isothermal!(self, model => model.bulk_modulus_derivative(volume, relative_step))
    }

    fn bulk_modulus_volume_derivative(&self, volume: f64) -> EosResult<f64> {
        dispatch_isothermal!(self, model => model.bulk_modulus_volume_derivative(volume))
    }
}

impl ReferenceEnergyEos for IsothermalModel {
    fn reference_energy(&self, volume: f64) -> EosResult<f64> {
        match self {
            Self::Vinet(model) => model.reference_energy(volume),
            Self::BM2(model) => model.reference_energy(volume),
            Self::BM2Reference(model) => model.reference_energy(volume),
            Self::BM3(model) => model.reference_energy(volume),
            Self::BM4(model) => model.reference_energy(volume),
            _ => Err(EosError::InvalidParameter {
                name: "rt_eos",
                reason:
                    "double-Debye requires a Vinet, BM2, BM2Reference, BM3, or BM4 reference EOS",
            }),
        }
    }
}

impl ReferenceStateEos for IsothermalModel {
    fn with_pressure_derivative_shift(&self, shift: f64) -> EosResult<Self> {
        if shift == 0.0 {
            return Ok(*self);
        }
        match self {
            Self::BM3(model) => model.with_pressure_derivative_shift(shift).map(Self::BM3),
            Self::Baonza(model) => model
                .with_pressure_derivative_shift(shift)
                .map(Self::Baonza),
            Self::Murnaghan(model) => model
                .with_pressure_derivative_shift(shift)
                .map(Self::Murnaghan),
            Self::Morse3(model) => model
                .with_pressure_derivative_shift(shift)
                .map(Self::Morse3),
            Self::NaturalStrain3(model) => model
                .with_pressure_derivative_shift(shift)
                .map(Self::NaturalStrain3),
            Self::SunMorse3(model) => model
                .with_pressure_derivative_shift(shift)
                .map(Self::SunMorse3),
            Self::SunMorse4(model) => model
                .with_pressure_derivative_shift(shift)
                .map(Self::SunMorse4),
            Self::Vinet(model) => model.with_pressure_derivative_shift(shift).map(Self::Vinet),
            _ => Err(EosError::InvalidParameter {
                name: "kprime_log_coefficient",
                reason: "reference EOS does not support a pressure-derivative shift",
            }),
        }
    }

    fn reference_bulk_modulus(&self) -> f64 {
        dispatch_isothermal!(self, model => model.reference_bulk_modulus())
    }

    fn with_reference_state(&self, volume: f64, bulk_modulus: f64) -> EosResult<Self> {
        match self {
            Self::DensityPolynomial3(model) => model
                .with_reference_state(volume, bulk_modulus)
                .map(Self::DensityPolynomial3),
            Self::Baonza(model) => model
                .with_reference_state(volume, bulk_modulus)
                .map(Self::Baonza),
            Self::BM2(model) => model
                .with_reference_state(volume, bulk_modulus)
                .map(Self::BM2),
            Self::BM2Reference(model) => model
                .with_reference_state(volume, bulk_modulus)
                .map(Self::BM2Reference),
            Self::BM3(model) => model
                .with_reference_state(volume, bulk_modulus)
                .map(Self::BM3),
            Self::BM4(model) => model
                .with_reference_state(volume, bulk_modulus)
                .map(Self::BM4),
            Self::Holzapfel(model) => model
                .with_reference_state(volume, bulk_modulus)
                .map(Self::Holzapfel),
            Self::ModifiedTait(model) => model
                .with_reference_state(volume, bulk_modulus)
                .map(Self::ModifiedTait),
            Self::Murnaghan(model) => model
                .with_reference_state(volume, bulk_modulus)
                .map(Self::Murnaghan),
            Self::SecondOrderMurnaghan(model) => model
                .with_reference_state(volume, bulk_modulus)
                .map(Self::SecondOrderMurnaghan),
            Self::OddInversePower(model) => model
                .with_reference_state(volume, bulk_modulus)
                .map(Self::OddInversePower),
            Self::Morse3(model) => model
                .with_reference_state(volume, bulk_modulus)
                .map(Self::Morse3),
            Self::NaturalStrain2(model) => model
                .with_reference_state(volume, bulk_modulus)
                .map(Self::NaturalStrain2),
            Self::NaturalStrain3(model) => model
                .with_reference_state(volume, bulk_modulus)
                .map(Self::NaturalStrain3),
            Self::NaturalStrain4(model) => model
                .with_reference_state(volume, bulk_modulus)
                .map(Self::NaturalStrain4),
            Self::RydbergStacey(model) => model
                .with_reference_state(volume, bulk_modulus)
                .map(Self::RydbergStacey),
            Self::SunMorse3(model) => model
                .with_reference_state(volume, bulk_modulus)
                .map(Self::SunMorse3),
            Self::SunMorse4(model) => model
                .with_reference_state(volume, bulk_modulus)
                .map(Self::SunMorse4),
            Self::Vinet(model) => model
                .with_reference_state(volume, bulk_modulus)
                .map(Self::Vinet),
            Self::Vinet3(model) => model
                .with_reference_state(volume, bulk_modulus)
                .map(Self::Vinet3),
        }
    }
}

/// Runtime-dispatched built-in shock Hugoniot model.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub enum HugoniotModel {
    /// Linear shock-velocity--particle-velocity relation.
    LinearUsUp(LinearUsUpHugoniot),
}

/// Coupled mechanical state on a shock Hugoniot.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HugoniotState {
    /// Volume in the record's public conventional-cell unit.
    pub volume: f64,
    /// Density in g cm^-3.
    pub density: f64,
    /// Pressure in `GPa`.
    pub pressure: f64,
    /// Particle velocity in km s^-1.
    pub particle_velocity: f64,
    /// Shock velocity in km s^-1.
    pub shock_velocity: f64,
    /// Specific internal-energy increase in MJ kg^-1.
    pub specific_internal_energy_change: f64,
}

/// Initial loading history for a Hugoniot record.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum HugoniotLoadingPath {
    /// Single shock from the ordinary initial state.
    Principal,
    /// Single shock from a statically precompressed state.
    Precompressed,
}

/// Whether the represented states retain or transform the precursor phase.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum HugoniotBranchKind {
    /// The represented and precursor phases are the same.
    Untransformed,
    /// The represented phase differs from the precursor phase.
    Transformed,
}

/// Scientific meaning attached to a declared branch domain.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum HugoniotDomainKind {
    /// A phase-stability interval.
    PhaseStability,
    /// The interval covered by observations or a fit.
    ExperimentalCoverage,
    /// A source-recommended usage interval.
    Recommended,
}

/// Provenance strength of a branch-domain boundary.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum HugoniotBoundaryStatus {
    /// Numerical endpoints were reported by the source.
    ReportedExactly,
    /// The source described the interval qualitatively.
    ReportedQualitatively,
    /// The endpoints were inferred during curation.
    Inferred,
}

/// Typed precursor state retained from an `.eosmat` Hugoniot record.
#[derive(Clone, Debug, PartialEq)]
pub struct HugoniotInitialState {
    /// Precursor phase label.
    pub phase: String,
    /// Stable identifier of the precursor material document.
    pub material_identifier: String,
    /// Optional precursor equilibrium-EOS record identifier.
    pub eos_record_identifier: Option<String>,
    /// Initial temperature in kelvin.
    pub temperature_k: f64,
    /// Initial pressure in `GPa`.
    pub pressure_gpa: f64,
    /// Initial density in g cm^-3.
    pub density_g_cm3: f64,
}

/// Operational mass basis shared by `V0` and every evaluated volume.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HugoniotVolumeBasis {
    /// Number of chemical formula units represented by one public volume.
    pub formula_units: f64,
    /// Molar mass of one chemical formula in g mol^-1.
    pub molar_mass_g_mol: f64,
}

/// Declared particle-velocity interval for one phase-specific branch.
#[derive(Clone, Debug, PartialEq)]
pub struct HugoniotBranchDomain {
    /// Inclusive particle-velocity interval in km s^-1.
    pub particle_velocity_km_s: [f64; 2],
    /// Scientific meaning of the interval.
    pub kind: HugoniotDomainKind,
    /// Provenance strength of its endpoints.
    pub boundary_status: HugoniotBoundaryStatus,
    /// Qualifications retained from the record.
    pub notes: Vec<String>,
}

/// Typed metadata required by a phase-specific Hugoniot record.
#[derive(Clone, Debug, PartialEq)]
pub struct HugoniotRecordMetadata {
    /// Initial loading history.
    pub loading_path: HugoniotLoadingPath,
    /// Whether this branch transforms the precursor phase.
    pub branch_kind: HugoniotBranchKind,
    /// Resolvable precursor state.
    pub initial_state: HugoniotInitialState,
    /// Enforced mass basis.
    pub volume_basis: HugoniotVolumeBasis,
    /// Declared branch domain.
    pub branch_domain: HugoniotBranchDomain,
}

impl HugoniotModel {
    /// Stable mechanism-oriented `.eosmat` model identifier.
    #[must_use]
    pub const fn model_identifier(&self) -> &'static str {
        match self {
            Self::LinearUsUp(_) => "linear_us_up_hugoniot",
        }
    }

    /// Application-facing model name used by `.eosmat`.
    #[must_use]
    pub const fn model_name(&self) -> &'static str {
        match self {
            Self::LinearUsUp(_) => "LinearUsUpHugoniot",
        }
    }

    fn shock_velocity_from_particle_velocity(&self, particle_velocity: f64) -> EosResult<f64> {
        match self {
            Self::LinearUsUp(model) => {
                model.shock_velocity_from_particle_velocity(particle_velocity)
            }
        }
    }

    fn pressure_from_particle_velocity(&self, particle_velocity: f64) -> EosResult<f64> {
        match self {
            Self::LinearUsUp(model) => model.pressure_from_particle_velocity(particle_velocity),
        }
    }

    fn volume_from_particle_velocity(&self, particle_velocity: f64) -> EosResult<f64> {
        match self {
            Self::LinearUsUp(model) => model.volume_from_particle_velocity(particle_velocity),
        }
    }
}

impl Hugoniot for HugoniotModel {
    fn reference_volume(&self) -> f64 {
        match self {
            Self::LinearUsUp(model) => model.reference_volume(),
        }
    }

    fn initial_density(&self) -> f64 {
        match self {
            Self::LinearUsUp(model) => model.initial_density(),
        }
    }

    fn initial_pressure(&self) -> f64 {
        match self {
            Self::LinearUsUp(model) => model.initial_pressure(),
        }
    }

    fn pressure(&self, volume: f64) -> EosResult<f64> {
        match self {
            Self::LinearUsUp(model) => model.pressure(volume),
        }
    }

    fn volume(&self, pressure: f64) -> EosResult<f64> {
        match self {
            Self::LinearUsUp(model) => model.volume(pressure),
        }
    }

    fn particle_velocity(&self, volume: f64) -> EosResult<f64> {
        match self {
            Self::LinearUsUp(model) => model.particle_velocity(volume),
        }
    }

    fn shock_velocity(&self, volume: f64) -> EosResult<f64> {
        match self {
            Self::LinearUsUp(model) => model.shock_velocity(volume),
        }
    }

    fn density(&self, volume: f64) -> EosResult<f64> {
        match self {
            Self::LinearUsUp(model) => model.density(volume),
        }
    }

    fn specific_internal_energy_change(&self, volume: f64) -> EosResult<f64> {
        match self {
            Self::LinearUsUp(model) => model.specific_internal_energy_change(volume),
        }
    }

    fn tangent_modulus(&self, volume: f64) -> EosResult<f64> {
        match self {
            Self::LinearUsUp(model) => model.tangent_modulus(volume),
        }
    }
}

/// Runtime-dispatched built-in thermal model.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum ThermalModel {
    /// Integrated Debye pressure plus a bounded electronic table.
    DebyeTabulatedThermalPressure(DebyeTabulatedThermalPressure<IsothermalModel>),
    /// Absolute bounded phonon/electronic reconstruction with a separate cold volume.
    AsymptoticDebyeTabulatedPressure(AsymptoticDebyeTabulatedPressure<IsothermalModel>),
    /// Tange-type asymptotic-power-law Mie--Gruneisen--Debye EOS.
    AsymptoticPowerLawMieGruneisenDebye(AsymptoticPowerLawMieGruneisenDebye<IsothermalModel>),
    /// Debye EOS with a quadratic-temperature excess term.
    AsymptoticPowerLawMieGruneisenDebyeExcess(
        AsymptoticPowerLawMieGruneisenDebyeExcess<IsothermalModel>,
    ),
    /// Reference curve plus double-Debye Helmholtz contribution.
    DoubleDebyeHelmholtz(DoubleDebyeHelmholtz<IsothermalModel>),
    /// Reference-curve double-Debye Helmholtz model constrained by the logarithmic moment.
    DoubleDebyeLogMomentHelmholtz(DoubleDebyeLogMomentHelmholtz<IsothermalModel>),
    /// Dewaele et al. (2006) single-Debye hcp-Fe pressure scale.
    Dewaele2006(Dewaele2006<IsothermalModel>),
    /// Dorogokupets--Oganov (2007) four-oscillator Helmholtz model.
    DorogokupetsOganov2007(DorogokupetsOganov2007<IsothermalModel>),
    /// Constant-slope thermal pressure.
    LinearThermalPressure(LinearThermalPressure<IsothermalModel>),
    /// Constant-theta, constant-gamma/V Debye thermal pressure.
    QCompromiseDebye(QCompromiseDebye<IsothermalModel>),
    /// Debye plus empirical quadratic-temperature pressure.
    DebyeQuadraticThermalPressure(DebyeQuadraticThermalPressure<IsothermalModel>),
    /// Debye Helmholtz energy with the Xiao et al. (2025) anharmonic term.
    DebyeAnharmonicHelmholtz(DebyeAnharmonicHelmholtz<IsothermalModel>),
    /// Thermal pressure with a logarithmic volume dependence.
    LogVolumeThermalPressure(LogVolumeThermalPressure<IsothermalModel>),
    /// Absolute bivariate second-order Taylor thermal pressure.
    SecondOrderTaylorThermalPressure(SecondOrderTaylorThermalPressure<IsothermalModel>),
    /// Mie--Gruneisen--Debye EOS.
    MieGruneisenDebye(MieGruneisenDebye<IsothermalModel>),
    /// Thermodynamically integrated variable-q Debye EOS.
    VariableQMieGruneisenDebye(VariableQMieGruneisenDebye<IsothermalModel>),
    /// Mie--Gruneisen--Einstein EOS.
    MieGruneisenEinstein(MieGruneisenEinstein<IsothermalModel>),
    /// Volume-independent Holland--Powell Einstein thermal pressure.
    HollandPowellThermalPressure(HollandPowellThermalPressure<IsothermalModel>),
    /// Generic multi-oscillator Gruneisen thermal EOS.
    MultiOscillatorGruneisen(MultiOscillatorGruneisen<IsothermalModel>),
    /// Holland--Powell thermal modified Tait EOS.
    ThermalModifiedTait(ThermalModifiedTait),
    /// Temperature-dependent reference-state EOS.
    ThermalReferenceState(ThermalReferenceState<IsothermalModel>),
}

macro_rules! dispatch_thermal {
    ($self:expr, $model:ident => $expression:expr) => {
        match $self {
            ThermalModel::DebyeTabulatedThermalPressure($model) => $expression,
            ThermalModel::AsymptoticDebyeTabulatedPressure($model) => $expression,
            ThermalModel::AsymptoticPowerLawMieGruneisenDebye($model) => $expression,
            ThermalModel::AsymptoticPowerLawMieGruneisenDebyeExcess($model) => $expression,
            ThermalModel::DoubleDebyeHelmholtz($model) => $expression,
            ThermalModel::DoubleDebyeLogMomentHelmholtz($model) => $expression,
            ThermalModel::Dewaele2006($model) => $expression,
            ThermalModel::DorogokupetsOganov2007($model) => $expression,
            ThermalModel::LinearThermalPressure($model) => $expression,
            ThermalModel::QCompromiseDebye($model) => $expression,
            ThermalModel::DebyeQuadraticThermalPressure($model) => $expression,
            ThermalModel::DebyeAnharmonicHelmholtz($model) => $expression,
            ThermalModel::LogVolumeThermalPressure($model) => $expression,
            ThermalModel::SecondOrderTaylorThermalPressure($model) => $expression,
            ThermalModel::MieGruneisenDebye($model) => $expression,
            ThermalModel::VariableQMieGruneisenDebye($model) => $expression,
            ThermalModel::MieGruneisenEinstein($model) => $expression,
            ThermalModel::HollandPowellThermalPressure($model) => $expression,
            ThermalModel::MultiOscillatorGruneisen($model) => $expression,
            ThermalModel::ThermalModifiedTait($model) => $expression,
            ThermalModel::ThermalReferenceState($model) => $expression,
        }
    };
}

impl ThermalModel {
    /// Stable mechanism-oriented `.eosmat` model identifier.
    #[must_use]
    pub const fn model_identifier(&self) -> &'static str {
        match self {
            Self::AsymptoticPowerLawMieGruneisenDebye(_) => {
                "asymptotic_power_law_mie_gruneisen_debye"
            }
            Self::AsymptoticPowerLawMieGruneisenDebyeExcess(_) => {
                "asymptotic_power_law_mie_gruneisen_debye_excess"
            }
            Self::DebyeTabulatedThermalPressure(_) => "debye_tabulated_thermal_pressure",
            Self::AsymptoticDebyeTabulatedPressure(_) => "asymptotic_debye_tabulated_pressure",
            Self::DoubleDebyeHelmholtz(_) => "double_debye_helmholtz",
            Self::DoubleDebyeLogMomentHelmholtz(_) => "double_debye_log_moment_helmholtz",
            Self::Dewaele2006(_) => "dewaele_2006",
            Self::DorogokupetsOganov2007(_) => "dorogokupets_oganov_2007",
            Self::LinearThermalPressure(_) => "linear_thermal_pressure",
            Self::QCompromiseDebye(_) => "q_compromise_debye",
            Self::DebyeQuadraticThermalPressure(_) => "debye_quadratic_thermal_pressure",
            Self::DebyeAnharmonicHelmholtz(_) => "debye_anharmonic_helmholtz",
            Self::LogVolumeThermalPressure(_) => "log_volume_thermal_pressure",
            Self::SecondOrderTaylorThermalPressure(_) => "second_order_taylor_thermal_pressure",
            Self::MieGruneisenDebye(_) => "mie_gruneisen_debye",
            Self::VariableQMieGruneisenDebye(_) => "variable_q_mie_gruneisen_debye",
            Self::MieGruneisenEinstein(_) => "mie_gruneisen_einstein",
            Self::HollandPowellThermalPressure(_) => "holland_powell_thermal_pressure",
            Self::MultiOscillatorGruneisen(_) => "multi_oscillator_gruneisen_thermal_pressure",
            Self::ThermalModifiedTait(_) => "thermal_modified_tait",
            Self::ThermalReferenceState(_) => "thermal_reference_state",
        }
    }

    /// Reference temperature in kelvin.
    #[must_use]
    pub fn reference_temperature(&self) -> f64 {
        dispatch_thermal!(self, model => model.reference_temperature())
    }

    fn reference_volume(&self) -> f64 {
        dispatch_thermal!(self, model => model.reference_eos().reference_volume())
    }

    fn pressure(&self, volume: f64, temperature: f64) -> EosResult<f64> {
        dispatch_thermal!(self, model => model.pressure(volume, temperature))
    }

    fn thermal_pressure_increment(&self, volume: f64, temperature: f64) -> EosResult<f64> {
        dispatch_thermal!(self, model => model.thermal_pressure_increment(volume, temperature))
    }

    fn dac_thermal_pressure(&self, volume: f64, temperature: f64, f_dac: f64) -> EosResult<f64> {
        dispatch_thermal!(self, model => model.dac_thermal_pressure(volume, temperature, f_dac))
    }

    fn bulk_modulus(&self, volume: f64, temperature: f64) -> EosResult<f64> {
        dispatch_thermal!(self, model => model.bulk_modulus(volume, temperature, 1.0e-6))
    }

    fn volume(&self, pressure: f64, temperature: f64) -> EosResult<f64> {
        dispatch_thermal!(self, model => model.volume(pressure, temperature))
    }

    fn volume_with_dac_confinement(
        &self,
        cold_pressure: f64,
        temperature: f64,
        f_dac: f64,
    ) -> EosResult<f64> {
        dispatch_thermal!(self, model => model.volume_with_dac_confinement(cold_pressure, temperature, f_dac))
    }
}

/// An executable equation selected from an `.eosmat` record.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum LoadedEos {
    /// Isothermal equation with no thermal correction.
    Isothermal(IsothermalModel),
    /// Composed reference isotherm and thermal correction.
    Thermal(ThermalModel),
    /// Complete published Helmholtz model, with unresolved reproduction.
    Maltby2024(Maltby2024Published),
    /// One-dimensional pressure-volume shock path.
    Hugoniot(HugoniotModel),
}

impl LoadedEos {
    /// Whether the record has a thermal correction.
    #[must_use]
    pub const fn is_thermal(&self) -> bool {
        matches!(self, Self::Thermal(_) | Self::Maltby2024(_))
    }

    /// Whether the record describes a shock Hugoniot path.
    #[must_use]
    pub const fn is_hugoniot(&self) -> bool {
        matches!(self, Self::Hugoniot(_))
    }

    /// Stable model identifier for the record's primary equation.
    #[must_use]
    pub const fn model_identifier(&self) -> &'static str {
        match self {
            Self::Isothermal(model) => model.model_identifier(),
            Self::Thermal(model) => model.model_identifier(),
            Self::Maltby2024(_) => "maltby_2024_published",
            Self::Hugoniot(model) => model.model_identifier(),
        }
    }

    /// Reference-isotherm model identifier.
    ///
    /// For a Hugoniot this returns its path-model identifier for backward
    /// compatibility. Prefer [`Self::model_identifier`] when the equation kind
    /// is not already known.
    #[must_use]
    pub const fn isothermal_model_identifier(&self) -> &'static str {
        match self {
            Self::Isothermal(model) => model.model_identifier(),
            Self::Thermal(model) => match model {
                ThermalModel::DebyeTabulatedThermalPressure(value) => {
                    value.debye.rt_eos.model_identifier()
                }
                ThermalModel::AsymptoticDebyeTabulatedPressure(value) => {
                    value.rt_eos.model_identifier()
                }
                ThermalModel::AsymptoticPowerLawMieGruneisenDebyeExcess(value) => {
                    value.debye.rt_eos.model_identifier()
                }
                ThermalModel::VariableQMieGruneisenDebye(value) => value.rt_eos.model_identifier(),
                ThermalModel::AsymptoticPowerLawMieGruneisenDebye(value) => {
                    value.rt_eos.model_identifier()
                }
                ThermalModel::DoubleDebyeHelmholtz(value) => value.rt_eos.model_identifier(),
                ThermalModel::DoubleDebyeLogMomentHelmholtz(value) => {
                    value.rt_eos.model_identifier()
                }
                ThermalModel::Dewaele2006(value) => value.rt_eos.model_identifier(),
                ThermalModel::DorogokupetsOganov2007(value) => value.rt_eos.model_identifier(),
                ThermalModel::LinearThermalPressure(value) => value.rt_eos.model_identifier(),
                ThermalModel::QCompromiseDebye(value) => value.rt_eos.model_identifier(),
                ThermalModel::DebyeAnharmonicHelmholtz(value) => value.rt_eos.model_identifier(),
                ThermalModel::DebyeQuadraticThermalPressure(value) => {
                    value.rt_eos.model_identifier()
                }
                ThermalModel::LogVolumeThermalPressure(value) => value.rt_eos.model_identifier(),
                ThermalModel::SecondOrderTaylorThermalPressure(value) => {
                    value.rt_eos.model_identifier()
                }
                ThermalModel::MieGruneisenDebye(value) => value.rt_eos.model_identifier(),
                ThermalModel::MieGruneisenEinstein(value) => value.rt_eos.model_identifier(),
                ThermalModel::HollandPowellThermalPressure(value) => {
                    value.rt_eos.model_identifier()
                }
                ThermalModel::MultiOscillatorGruneisen(value) => value.rt_eos.model_identifier(),
                ThermalModel::ThermalModifiedTait(_) => "modified_tait",
                ThermalModel::ThermalReferenceState(value) => value.rt_eos.model_identifier(),
            },
            Self::Maltby2024(_) => "maltby_2024_published",
            Self::Hugoniot(model) => model.model_identifier(),
        }
    }

    /// Thermal model identifier, if present.
    #[must_use]
    pub const fn thermal_model_identifier(&self) -> Option<&'static str> {
        match self {
            Self::Thermal(model) => Some(model.model_identifier()),
            Self::Maltby2024(_) => Some("maltby_2024_published"),
            Self::Isothermal(_) | Self::Hugoniot(_) => None,
        }
    }
}

/// One executable EOS record from a material document.
///
/// The evaluation methods take and return the volume of the conventional
/// unit cell in `angstrom^3`, pressure in `GPa` and temperature in kelvin.
/// A thermal model that works in molar volume is converted internally with
/// the record's formula units per cell, so the same cell volume applies to
/// every record of a material.
///
/// [`Self::reference_volume`] is the `V0` of the record's reference curve and
/// [`Self::reference_temperature`] its `temperature_ref`. Isothermal records,
/// and thermal records whose thermal pressure vanishes at `temperature_ref`,
/// are built on the `temperature_ref` isotherm, so `V0` is its zero-pressure
/// volume. The exceptions are reference curves with an explicit reference
/// pressure (`BM2Reference`, `SecondOrderMurnaghan`) and those whose `V0` only
/// normalises the volume (`DensityPolynomial3`, `OddInversePower`). Thermal
/// models built on a 0 K cold curve or with an absolute thermal pressure use
/// the cold-curve volume as `V0`, and the pressure at `V0` and
/// `temperature_ref` is their thermal pressure there, for example 0.77 `GPa` for
/// the Dewaele et al. (2021) argon record; `temperature_ref` then only sets the
/// zero of [`Self::thermal_pressure_increment`]. For the Maltby (2024) model
/// `V0` is a characteristic volume. For a Hugoniot `V0` is the initial-state
/// volume, which can lie outside the record's declared branch domain. To tell
/// the cases apart, evaluate
/// `record.pressure(record.reference_volume(), record.reference_temperature)`.
///
/// The record's source, parameters, stated `validity` range and every
/// extension field are available from [`Self::document`]. The `validity`
/// object (`pressure_gpa`, `temperature_k`, `volume_ratio`, `notes`) is the
/// record's stated range; evaluation does not enforce it.
///
/// An isothermal record has no thermal correction: its evaluation methods
/// accept only `temperature_ref`, within [`REFERENCE_TEMPERATURE_TOLERANCE_K`],
/// and return [`EosError::InvalidState`] for any other temperature, as the
/// Python `EOSRecord` does.
///
/// ```
/// let material = peritheos::load_eosmat_str(
///     r#"{"format_version": 5, "identifier": "example", "formula": "X",
///         "eos_records": [{
///           "identifier": "example_bm3", "model": "BM3", "temperature_ref": 300,
///           "parameters": {"V0": 74.7, "K0": 160.0, "K0_prime": 4.0},
///           "validity": {"pressure_gpa": [0.0, 50.0]},
///           "reference": "Synthetic documentation example"}]}"#,
/// )?;
/// let record = &material.eos_records[0];
/// let pressure = record.pressure(70.0, 300.0)?;
/// let range = &record.document["validity"]["pressure_gpa"];
/// let inside = (range[0].as_f64()..=range[1].as_f64()).contains(&Some(pressure));
/// assert!(inside);
/// assert!(!record.eos.is_thermal());
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Clone, Debug, PartialEq)]
pub struct EosRecord {
    /// Stable record identifier.
    pub identifier: String,
    /// Human-readable record label.
    pub label: String,
    /// Whether this is the document's preferred record.
    pub is_default: bool,
    /// Executable built-in EOS.
    pub eos: LoadedEos,
    /// Typed shock-path metadata, present exactly for Hugoniot records.
    pub hugoniot: Option<HugoniotRecordMetadata>,
    /// Reference temperature in kelvin.
    pub reference_temperature: f64,
    /// Original record including all extension fields, such as `validity`,
    /// `reference`, `parameter_errors` and `check`.
    pub document: Value,
    volume_scale: f64,
    headline: audit::Headline,
}

/// Typed view of one phase-specific Hugoniot record.
#[derive(Clone, Copy, Debug)]
pub struct HugoniotRecord<'a> {
    /// Common EOS-record fields and executable model.
    pub record: &'a EosRecord,
    /// Required path, precursor, mass-basis, and domain metadata.
    pub metadata: &'a HugoniotRecordMetadata,
}

impl HugoniotRecord<'_> {
    fn model(&self) -> HugoniotModel {
        match self.record.eos {
            LoadedEos::Hugoniot(model) => model,
            LoadedEos::Isothermal(_) | LoadedEos::Thermal(_) | LoadedEos::Maltby2024(_) => {
                unreachable!("typed Hugoniot record must contain a Hugoniot model")
            }
        }
    }

    fn validate_domain(&self, particle_velocity: f64) -> EosResult<()> {
        let [lower, upper] = self.metadata.branch_domain.particle_velocity_km_s;
        let tolerance = 16.0 * f64::EPSILON * lower.abs().max(upper.abs()).max(1.0);
        if particle_velocity.is_finite()
            && particle_velocity >= lower - tolerance
            && particle_velocity <= upper + tolerance
        {
            Ok(())
        } else {
            Err(EosError::InvalidState {
                name: "particle_velocity",
                reason: "is outside the declared Hugoniot branch domain",
            })
        }
    }

    fn model_volume_and_particle_velocity(&self, volume: f64) -> EosResult<(f64, f64)> {
        let model_volume = volume * self.record.volume_scale;
        let particle_velocity = self.model().particle_velocity(model_volume)?;
        self.validate_domain(particle_velocity)?;
        Ok((model_volume, particle_velocity))
    }

    /// Return particle velocity in km s^-1, enforcing the branch domain.
    ///
    /// # Errors
    ///
    /// Returns an error for invalid volume or a state outside the branch domain.
    pub fn particle_velocity(&self, volume: f64) -> EosResult<f64> {
        self.model_volume_and_particle_velocity(volume)
            .map(|(_, particle_velocity)| particle_velocity)
    }

    /// Return shock velocity in km s^-1, enforcing the branch domain.
    ///
    /// # Errors
    ///
    /// Returns an error for invalid volume or a state outside the branch domain.
    pub fn shock_velocity(&self, volume: f64) -> EosResult<f64> {
        let (model_volume, _) = self.model_volume_and_particle_velocity(volume)?;
        self.model().shock_velocity(model_volume)
    }

    /// Return density in g cm^-3, enforcing the branch domain.
    ///
    /// # Errors
    ///
    /// Returns an error for invalid volume or a state outside the branch domain.
    pub fn density(&self, volume: f64) -> EosResult<f64> {
        let (model_volume, _) = self.model_volume_and_particle_velocity(volume)?;
        self.model().density(model_volume)
    }

    /// Return specific internal-energy increase in MJ kg^-1.
    ///
    /// # Errors
    ///
    /// Returns an error for invalid volume or a state outside the branch domain.
    pub fn specific_internal_energy_change(&self, volume: f64) -> EosResult<f64> {
        let (model_volume, _) = self.model_volume_and_particle_velocity(volume)?;
        self.model().specific_internal_energy_change(model_volume)
    }

    /// Return tangent stiffness in `GPa`, enforcing the branch domain.
    ///
    /// # Errors
    ///
    /// Returns an error for invalid volume or a state outside the branch domain.
    pub fn tangent_modulus(&self, volume: f64) -> EosResult<f64> {
        let (model_volume, _) = self.model_volume_and_particle_velocity(volume)?;
        self.model().tangent_modulus(model_volume)
    }

    /// Return a coupled shock state, enforcing the declared branch domain.
    ///
    /// # Errors
    ///
    /// Returns an error for invalid particle velocity or a state outside the domain.
    pub fn state_from_particle_velocity(&self, particle_velocity: f64) -> EosResult<HugoniotState> {
        self.validate_domain(particle_velocity)?;
        let model = self.model();
        let model_volume = model.volume_from_particle_velocity(particle_velocity)?;
        Ok(HugoniotState {
            volume: model_volume / self.record.volume_scale,
            density: model.density(model_volume)?,
            pressure: model.pressure_from_particle_velocity(particle_velocity)?,
            particle_velocity,
            shock_velocity: model.shock_velocity_from_particle_velocity(particle_velocity)?,
            specific_internal_energy_change: model.specific_internal_energy_change(model_volume)?,
        })
    }
}

impl EosRecord {
    /// Outcome of the record's reconstruction check (`check.reproduction`).
    ///
    /// What it refers to is [`Self::compared`]. This is the stored
    /// `check.reproduction` of an EOSMAT v5 record, or, without one, the
    /// fixed mapping of the inline assessment status. A record with no
    /// assessment is [`Reproduction::Untested`].
    #[must_use]
    pub const fn reproduction(&self) -> Reproduction {
        self.headline.reproduction
    }

    /// What [`Self::reproduction`] refers to (`check.compared`).
    ///
    /// Stored, or derived from the inline assessment status and scope; no
    /// assessment is [`Compared::Nothing`].
    #[must_use]
    pub const fn compared(&self) -> Compared {
        self.headline.compared
    }

    /// Reason for a `close` or `disagrees` headline (`check.why`), or `None`.
    ///
    /// Names the coefficients whose stored comparison failed. Without a
    /// stored `check`, the line is generated from the inline comparison table
    /// exactly as the Python library and [`derive_eosmat_check`] generate it.
    #[must_use]
    pub fn why(&self) -> Option<&str> {
        self.headline.why.as_deref()
    }

    /// Short stored usage restriction (`check.warning`), or `None`.
    ///
    /// Without a stored `check`, the warning is built from coded inline
    /// restrictions only; free-text recommendations never become warnings.
    #[must_use]
    pub fn warning(&self) -> Option<&str> {
        self.headline.warning.as_deref()
    }

    /// Why [`Self::warning`] applies (`check.warning_reason`), or `None`.
    ///
    /// One curated clause copied from the audit's
    /// `scientific_validation.warning_reason`; only given with a warning.
    #[must_use]
    pub fn warning_reason(&self) -> Option<&str> {
        self.headline.warning_reason.as_deref()
    }

    /// Primary-source review (`check.source_check`), or `None` when not recorded.
    ///
    /// A fixed renaming of the stored `scientific_validation.status`.
    #[must_use]
    pub const fn source_check(&self) -> Option<SourceCheck> {
        self.headline.source_check
    }

    /// What the primary-source check found for this record, or `None`.
    ///
    /// `check.source_note`: the curated per-record note
    /// (`primary_source_check.record_note`) when one is written, otherwise the
    /// check's verbatim `finding`.
    #[must_use]
    pub fn source_note(&self) -> Option<&str> {
        self.headline.source_note.as_deref()
    }

    /// Stored EOSMAT v5 `check` block, if the record carries one.
    #[must_use]
    pub fn check(&self) -> Option<&Value> {
        self.document.get("check").filter(|check| check.is_object())
    }

    /// Relative reference to this record's audit-sidecar entry (`check.audit`).
    #[must_use]
    pub fn audit_reference(&self) -> Option<&str> {
        self.check()
            .and_then(|check| check.get("audit"))
            .and_then(Value::as_str)
    }

    /// Whether this record's evidence is in an audit sidecar that was not merged.
    ///
    /// True for a record file loaded without its sidecar, for example through
    /// [`load_eosmat_str`] or [`load_eosmat_without_audit`]. Use
    /// [`load_eosmat`] or [`merge_eosmat_audit`] for the complete record.
    #[must_use]
    pub fn audit_is_external(&self) -> bool {
        audit::is_external(&self.document)
    }

    /// The record's audit trail: `evidence`, `pressure_calibration` and the
    /// other [`AUDIT_RECORD_KEYS`] blocks present on the record.
    ///
    /// Returns `None` when the record's evidence is in an audit sidecar that
    /// was not merged (see [`Self::audit_is_external`]). For v3 or legacy
    /// records, whose evidence fields are not grouped, the returned map holds
    /// only the audit keys that are present.
    #[must_use]
    pub fn audit(&self) -> Option<serde_json::Map<String, Value>> {
        if self.audit_is_external() {
            return None;
        }
        Some(
            AUDIT_RECORD_KEYS
                .iter()
                .filter_map(|key| {
                    self.document
                        .get(*key)
                        .map(|value| ((*key).to_owned(), value.clone()))
                })
                .collect(),
        )
    }

    /// Source EOS whose published pressure-scale alternative this preserves.
    #[must_use]
    pub fn pressure_scale_variant_of(&self) -> Option<&str> {
        self.document
            .get("pressure_scale_variant_of")
            .and_then(Value::as_str)
    }

    /// Whether this is a reference variant rather than a normal source choice.
    #[must_use]
    pub fn is_reference_variant(&self) -> bool {
        self.pressure_scale_variant_of().is_some()
    }

    /// How the parameters were determined; absent legacy metadata is `unknown`.
    #[must_use]
    pub fn determination_method(&self) -> &str {
        self.document
            .get("determination_method")
            .and_then(Value::as_str)
            .unwrap_or("unknown")
    }

    /// Return a typed Hugoniot view when this record represents a shock path.
    #[must_use]
    pub fn as_hugoniot(&self) -> Option<HugoniotRecord<'_>> {
        self.hugoniot.as_ref().map(|metadata| HugoniotRecord {
            record: self,
            metadata,
        })
    }
    /// Reference volume `V0` of the conventional unit cell in `angstrom^3`.
    ///
    /// For the Maltby (2024) model this is its characteristic volume, not a
    /// zero-pressure volume.
    #[must_use]
    pub fn reference_volume(&self) -> f64 {
        let model_volume = match &self.eos {
            LoadedEos::Isothermal(model) => model.reference_volume(),
            LoadedEos::Thermal(model) => model.reference_volume(),
            LoadedEos::Maltby2024(_) => 2.256, // characteristic volume, not P=0
            LoadedEos::Hugoniot(model) => model.reference_volume(),
        };
        model_volume / self.volume_scale
    }

    /// Pressure in `GPa` at the conventional-cell `volume` in `angstrom^3` and
    /// `temperature` in kelvin.
    ///
    /// Isothermal records require `temperature` to equal `temperature_ref`
    /// and Hugoniot records require it to equal their precursor-state
    /// temperature, both within [`REFERENCE_TEMPERATURE_TOLERANCE_K`].
    ///
    /// # Errors
    ///
    /// Returns an error when the state is invalid or model evaluation fails.
    pub fn pressure(&self, volume: f64, temperature: f64) -> EosResult<f64> {
        let volume = volume * self.volume_scale;
        match &self.eos {
            LoadedEos::Isothermal(model) => {
                self.validate_isothermal_temperature(temperature)?;
                model.pressure(volume)
            }
            LoadedEos::Thermal(model) => {
                validate_thermal_temperature(model, temperature)?;
                model.pressure(volume, temperature)
            }
            LoadedEos::Maltby2024(model) => {
                validate_maltby_temperature(temperature)?;
                model.pressure(volume, temperature)
            }
            LoadedEos::Hugoniot(model) => {
                self.validate_hugoniot_temperature(temperature)?;
                self.as_hugoniot()
                    .ok_or(EosError::InvalidState {
                        name: "eos",
                        reason: "Hugoniot model is missing typed metadata",
                    })?
                    .validate_domain(model.particle_velocity(volume)?)?;
                model.pressure(volume)
            }
        }
    }

    /// Isothermal bulk modulus in `GPa` at the conventional-cell `volume` in
    /// `angstrom^3` and `temperature` in kelvin.
    ///
    /// Isothermal records require `temperature` to equal `temperature_ref`
    /// (within [`REFERENCE_TEMPERATURE_TOLERANCE_K`]).
    ///
    /// # Errors
    ///
    /// Returns an error when the state is invalid, model evaluation fails, or
    /// the record is a Hugoniot.
    pub fn bulk_modulus(&self, volume: f64, temperature: f64) -> EosResult<f64> {
        let volume = volume * self.volume_scale;
        match &self.eos {
            LoadedEos::Isothermal(model) => {
                self.validate_isothermal_temperature(temperature)?;
                model.bulk_modulus(volume)
            }
            LoadedEos::Thermal(model) => {
                validate_thermal_temperature(model, temperature)?;
                model.bulk_modulus(volume, temperature)
            }
            LoadedEos::Maltby2024(model) => {
                validate_maltby_temperature(temperature)?;
                model.bulk_modulus(volume, temperature, 1e-5)
            }
            LoadedEos::Hugoniot(_) => Err(EosError::InvalidState {
                name: "eos",
                reason: "must be an equilibrium isothermal or thermal EOS",
            }),
        }
    }

    /// Conventional-cell volume in `angstrom^3` at a pressure in `GPa` and a
    /// temperature in kelvin.
    ///
    /// Isothermal records require `temperature` to equal `temperature_ref`
    /// (within [`REFERENCE_TEMPERATURE_TOLERANCE_K`]). The root is the one on
    /// the invertible branch nearest the reference volume.
    ///
    /// # Errors
    ///
    /// Returns an error for an invalid temperature or when inversion fails on
    /// the supported branch.
    pub fn volume(&self, pressure: f64, temperature: f64) -> EosResult<f64> {
        let model_volume = match &self.eos {
            LoadedEos::Isothermal(model) => {
                self.validate_isothermal_temperature(temperature)?;
                model.volume(pressure)?
            }
            LoadedEos::Thermal(model) => {
                validate_thermal_temperature(model, temperature)?;
                model.volume(pressure, temperature)?
            }
            LoadedEos::Maltby2024(model) => {
                validate_maltby_temperature(temperature)?;
                model.volume(pressure, temperature)?
            }
            LoadedEos::Hugoniot(model) => {
                self.validate_hugoniot_temperature(temperature)?;
                let volume = model.volume(pressure)?;
                self.as_hugoniot()
                    .ok_or(EosError::InvalidState {
                        name: "eos",
                        reason: "Hugoniot model is missing typed metadata",
                    })?
                    .validate_domain(model.particle_velocity(volume)?)?;
                volume
            }
        };
        Ok(model_volume / self.volume_scale)
    }

    /// An isothermal record has no thermal correction, so its only valid
    /// temperature is its `temperature_ref`, within
    /// [`REFERENCE_TEMPERATURE_TOLERANCE_K`]. This matches the Python
    /// `EOSRecord`.
    fn validate_isothermal_temperature(&self, temperature: f64) -> EosResult<()> {
        if !temperature.is_finite() || temperature < 0.0 {
            return Err(EosError::InvalidState {
                name: "temperature",
                reason: "must be finite and nonnegative",
            });
        }
        if (temperature - self.reference_temperature).abs() > REFERENCE_TEMPERATURE_TOLERANCE_K {
            return Err(EosError::InvalidState {
                name: "temperature",
                reason: "must equal temperature_ref: an isothermal record has no thermal \
                         correction; choose a thermal record for another temperature",
            });
        }
        Ok(())
    }

    fn validate_hugoniot_temperature(&self, temperature: f64) -> EosResult<()> {
        // The absolute tolerance of Python's `EOSRecord`; `nearly_equal`
        // remains the load-time comparison of the initial state.
        if temperature.is_finite()
            && (temperature - self.reference_temperature).abs() <= REFERENCE_TEMPERATURE_TOLERANCE_K
        {
            Ok(())
        } else {
            Err(EosError::InvalidState {
                name: "temperature",
                reason: "must equal the Hugoniot initial-state temperature",
            })
        }
    }

    /// Thermal-pressure increase in `GPa` above the isotherm at
    /// [`Self::reference_temperature`], at the conventional-cell `volume` in
    /// `angstrom^3`. It is zero at the reference temperature.
    ///
    /// # Errors
    ///
    /// Returns an error for an isothermal record or invalid state.
    pub fn thermal_pressure_increment(&self, volume: f64, temperature: f64) -> EosResult<f64> {
        let volume = volume * self.volume_scale;
        match &self.eos {
            LoadedEos::Thermal(model) => {
                validate_thermal_temperature(model, temperature)?;
                model.thermal_pressure_increment(volume, temperature)
            }
            LoadedEos::Maltby2024(model) => {
                validate_maltby_temperature(temperature)?;
                model.thermal_pressure_increment(volume, temperature)
            }
            LoadedEos::Isothermal(_) | LoadedEos::Hugoniot(_) => Err(EosError::InvalidState {
                name: "eos",
                reason: "must be thermal",
            }),
        }
    }

    /// Retained DAC pressure increment in `GPa` at a heated state:
    /// `f_dac` in `[0, 1)` times [`Self::thermal_pressure_increment`].
    ///
    /// # Errors
    ///
    /// Returns an error for an isothermal record, invalid state, or invalid
    /// confinement fraction.
    pub fn dac_thermal_pressure(
        &self,
        volume: f64,
        temperature: f64,
        f_dac: f64,
    ) -> EosResult<f64> {
        let volume = volume * self.volume_scale;
        match &self.eos {
            LoadedEos::Maltby2024(_) => Err(EosError::InvalidState {
                name: "eos",
                reason: "DAC confinement is not supported for Maltby2024",
            }),
            LoadedEos::Thermal(model) => {
                validate_thermal_temperature(model, temperature)?;
                model.dac_thermal_pressure(volume, temperature, f_dac)
            }
            LoadedEos::Isothermal(_) | LoadedEos::Hugoniot(_) => Err(EosError::InvalidState {
                name: "eos",
                reason: "must be thermal",
            }),
        }
    }

    /// Heated conventional-cell volume in `angstrom^3` from the cold pressure
    /// in `GPa` and the DAC confinement fraction `f_dac` in `[0, 1)`.
    ///
    /// # Errors
    ///
    /// Returns an error for an isothermal record, invalid state, invalid
    /// confinement fraction, or failed volume inversion.
    pub fn volume_with_dac_confinement(
        &self,
        cold_pressure: f64,
        temperature: f64,
        f_dac: f64,
    ) -> EosResult<f64> {
        let model_volume = match &self.eos {
            LoadedEos::Maltby2024(_) => {
                return Err(EosError::InvalidState {
                    name: "eos",
                    reason: "DAC confinement is not supported for Maltby2024",
                })
            }
            LoadedEos::Thermal(model) => {
                validate_thermal_temperature(model, temperature)?;
                model.volume_with_dac_confinement(cold_pressure, temperature, f_dac)?
            }
            LoadedEos::Isothermal(_) | LoadedEos::Hugoniot(_) => {
                return Err(EosError::InvalidState {
                    name: "eos",
                    reason: "must be thermal",
                });
            }
        };
        Ok(model_volume / self.volume_scale)
    }
}

/// A thermal record's temperature must be finite and greater than zero; 0 K
/// is accepted only by a model defined there (the asymptotic Debye model with
/// tabulated pressures). The Python `EOSRecord` applies the same rule before
/// evaluating any thermal model.
fn validate_thermal_temperature(model: &ThermalModel, temperature: f64) -> EosResult<()> {
    let allows_zero = matches!(model, ThermalModel::AsymptoticDebyeTabulatedPressure(_));
    if temperature.is_finite() && (temperature > 0.0 || (allows_zero && temperature == 0.0)) {
        Ok(())
    } else if allows_zero {
        Err(EosError::InvalidState {
            name: "temperature",
            reason: "must be finite and nonnegative",
        })
    } else {
        Err(EosError::InvalidState {
            name: "temperature",
            reason: "must be finite and greater than zero for a thermal record",
        })
    }
}

/// The Maltby (2024) record accepts any finite, nonnegative temperature at
/// the record level, as in Python; the model applies its own limits.
fn validate_maltby_temperature(temperature: f64) -> EosResult<()> {
    if temperature.is_finite() && temperature >= 0.0 {
        Ok(())
    } else {
        Err(EosError::InvalidState {
            name: "temperature",
            reason: "must be finite and nonnegative",
        })
    }
}

/// A decoded `.eosmat` material and its executable records.
#[derive(Clone, Debug, PartialEq)]
pub struct Material {
    /// Stable material identifier.
    pub identifier: String,
    /// Human-readable material name.
    pub name: String,
    /// Chemical formula.
    pub formula: String,
    /// Represented material phase.
    pub phase: String,
    /// EOS records in source order.
    pub eos_records: Vec<EosRecord>,
    /// Original material document including all extension fields.
    pub document: Value,
}

impl Material {
    /// Optional browsing family ID, without selecting a composition or EOS.
    ///
    /// Unknown external families are retained without requiring a registry.
    #[must_use]
    pub fn family_id(&self) -> Option<&str> {
        self.document.get("family_id").and_then(Value::as_str)
    }

    /// Find a record by its stable identifier.
    #[must_use]
    pub fn record(&self, identifier: &str) -> Option<&EosRecord> {
        self.eos_records
            .iter()
            .find(|record| record.identifier == identifier)
    }

    /// Return the preferred equilibrium record, unless default selection is on hold.
    #[must_use]
    pub fn default_equilibrium_record(&self) -> Option<&EosRecord> {
        let hold = &self.document["recommendation_hold"];
        if hold["status"].as_str() == Some("on_hold")
            && hold["scope"].as_str() == Some("equilibrium_default")
        {
            return None;
        }
        self.eos_records
            .iter()
            .filter(|record| !record.eos.is_hugoniot() && !record.is_reference_variant())
            .find(|record| record.is_default)
            .or_else(|| self.equilibrium_records().next())
    }

    /// Return the preferred Hugoniot record, or its first record as fallback.
    #[must_use]
    pub fn default_hugoniot_record(&self) -> Option<HugoniotRecord<'_>> {
        self.hugoniot_records()
            .find(|record| record.record.is_default)
            .or_else(|| self.hugoniot_records().next())
    }

    /// Return an equilibrium default first, preserving safe legacy behavior.
    #[must_use]
    pub fn default_record(&self) -> Option<&EosRecord> {
        self.default_equilibrium_record()
            .or_else(|| self.default_hugoniot_record().map(|record| record.record))
    }

    /// Iterate over equilibrium isothermal and thermal EOS records.
    pub fn equilibrium_records(&self) -> impl Iterator<Item = &EosRecord> {
        self.source_records()
            .filter(|record| !record.eos.is_hugoniot())
    }

    /// Normal source EOS choices, excluding published pressure-scale variants.
    pub fn source_records(&self) -> impl Iterator<Item = &EosRecord> {
        self.eos_records
            .iter()
            .filter(|record| !record.is_reference_variant())
    }

    /// Published pressure-scale reference variants, with original coefficients.
    pub fn reference_variants(&self) -> impl Iterator<Item = &EosRecord> {
        self.eos_records
            .iter()
            .filter(|record| record.is_reference_variant())
    }

    /// Iterate over phase-specific shock Hugoniot records.
    pub fn hugoniot_records(&self) -> impl Iterator<Item = HugoniotRecord<'_>> {
        self.eos_records.iter().filter_map(EosRecord::as_hugoniot)
    }

    /// Validate the retained document, including every executable EOS record.
    ///
    /// This is useful after editing [`Self::document`] directly.
    ///
    /// # Errors
    ///
    /// Returns an error for invalid structure, metadata, or model parameters.
    pub fn validate(&self) -> Result<(), EosmatError> {
        validate_eosmat_document(&self.document)
    }

    /// Serialize the retained document as validated, pretty UTF-8 JSON.
    ///
    /// The output ends with a newline and preserves unknown extension fields.
    ///
    /// # Errors
    ///
    /// Returns an error when the retained document is no longer valid.
    pub fn to_json(&self) -> Result<String, EosmatError> {
        serialize_eosmat(&self.document)
    }

    /// Validate and save the retained document to an `.eosmat` file.
    ///
    /// # Errors
    ///
    /// Returns an error for invalid content or file-writing failures.
    pub fn save(&self, path: impl AsRef<Path>) -> Result<(), EosmatError> {
        save_eosmat(path, &self.document)
    }
}

#[derive(Debug, Deserialize)]
struct RawMaterial {
    format: Option<String>,
    format_version: Option<u64>,
    identifier: Option<String>,
    name: Option<String>,
    formula: Option<String>,
    phase: Option<String>,
    units: Option<RawUnits>,
    formula_units_per_cell: Option<f64>,
    #[serde(default)]
    eos_records: Vec<Value>,
}

#[derive(Debug, Deserialize)]
struct RawUnits {
    pressure: Option<String>,
    temperature: Option<String>,
    volume: Option<String>,
}

#[derive(Debug, Deserialize)]
struct RawRecord {
    identifier: Option<String>,
    label: Option<String>,
    #[serde(default)]
    default: bool,
    default_for: Option<String>,
    eos: Option<RawComponent>,
    thermal: Option<RawComponent>,
    equation_kind: Option<String>,
    loading_path: Option<String>,
    branch_kind: Option<String>,
    temperature_ref: Option<f64>,
    initial_state: Option<RawInitialState>,
    volume_basis: Option<RawVolumeBasis>,
    branch_domain: Option<RawBranchDomain>,
    volume: Option<RawVolume>,
}

#[derive(Debug, Deserialize)]
struct RawInitialState {
    phase: Option<String>,
    material_identifier: Option<String>,
    eos_record_identifier: Option<String>,
    temperature_k: Option<f64>,
    pressure_gpa: Option<f64>,
    density_g_cm3: Option<f64>,
}

#[derive(Debug, Deserialize)]
struct RawVolumeBasis {
    kind: Option<String>,
    formula_units: Option<f64>,
    molar_mass_g_mol: Option<f64>,
}

#[derive(Debug, Deserialize)]
struct RawBranchDomain {
    particle_velocity_km_s: Option<[f64; 2]>,
    kind: Option<String>,
    boundary_status: Option<String>,
    #[serde(default)]
    notes: Vec<String>,
}

#[derive(Debug, Deserialize)]
struct RawVolume {
    public_to_model_scale: Option<f64>,
}

#[derive(Debug, Deserialize)]
struct RawComponent {
    #[serde(rename = "type")]
    model_type: Option<String>,
    model: Option<String>,
    #[serde(default)]
    parameters: HashMap<String, Option<f64>>,
    debye_temperature_law: Option<String>,
    thermal_pressure_reference: Option<String>,
    zero_point_pressure: Option<String>,
    thermal_expansion_law: Option<String>,
    reference_volume_law: Option<String>,
    bulk_modulus_law: Option<String>,
    #[serde(default)]
    configuration: HashMap<String, Value>,
    /// Parameter names the model builder read, to reject unused ones.
    #[serde(skip)]
    read_parameters: RefCell<BTreeSet<String>>,
    /// The required parameter the model builder found missing, if any.
    #[serde(skip)]
    missing_parameter: RefCell<Option<String>>,
}

/// Load an `.eosmat` file and construct every EOS record through the built-in registry.
///
/// An EOSMAT v5 record file may keep its evidence in audit sidecars named by
/// each record's `check.audit` reference (bundled materials do, for example
/// `../audits/mgo.audit.json#<record>`). Those sidecars are resolved relative
/// to the file and merged, so [`Material::document`] is the complete inline
/// document. Files with inline evidence, or none, need no sidecar.
///
/// # Errors
///
/// Returns an error for I/O failures, malformed JSON, unsupported formats or
/// models, missing parameters, and invalid model parameters. A referenced
/// sidecar that does not exist is [`EosmatError::MissingAudit`].
pub fn load_eosmat(path: impl AsRef<Path>) -> Result<Material, EosmatError> {
    let path = path.as_ref();
    let file = File::open(path).map_err(|error| io_error_at(path, &error))?;
    let document: Value = serde_json::from_reader(BufReader::new(file))?;
    let base = path.parent().unwrap_or_else(|| Path::new(""));
    material_from_value(merge_referenced_eosmat_audits(&document, base)?)
}

/// Load an `.eosmat` file exactly as authored, without merging audit sidecars.
///
/// Records whose evidence is in a sidecar keep their `check` headline
/// ([`EosRecord::reproduction`], [`EosRecord::warning`]) and remain
/// executable, but [`EosRecord::audit`] is `None` for them. Checks that need
/// the audit (refit `fit_provenance`, the EOS `pressure_calibration` used by
/// dataset pressure reductions) are deferred until the complete document is
/// validated.
///
/// # Errors
///
/// Returns the same errors as [`load_eosmat`], except missing sidecars.
pub fn load_eosmat_without_audit(path: impl AsRef<Path>) -> Result<Material, EosmatError> {
    let path = path.as_ref();
    let file = File::open(path).map_err(|error| io_error_at(path, &error))?;
    load_eosmat_reader(BufReader::new(file))
}

/// Keep the kind of an I/O error and name the file it concerns.
fn io_error_at(path: &Path, error: &std::io::Error) -> EosmatError {
    EosmatError::Io(std::io::Error::new(
        error.kind(),
        format!("{}: {error}", path.display()),
    ))
}

/// Describe the `format` and `format_version` a rejected document states.
fn stated_format(format: Option<&Value>, version: Option<&Value>) -> String {
    let show = |value: Option<&Value>| value.map_or_else(|| "absent".to_owned(), Value::to_string);
    format!(
        "found format {} and format_version {}",
        show(format),
        show(version)
    )
}

/// Decode an `.eosmat` document from a UTF-8 reader.
///
/// A reader has no location from which to resolve `check.audit` references,
/// so the document is loaded as authored, like [`load_eosmat_without_audit`].
/// Use [`load_eosmat_str_with_audit`] or [`merge_eosmat_audit`] to supply a
/// sidecar.
///
/// # Errors
///
/// Returns the same errors as [`load_eosmat`], except file-opening errors.
pub fn load_eosmat_reader(reader: impl Read) -> Result<Material, EosmatError> {
    let document = serde_json::from_reader(reader)?;
    material_from_value(document)
}

/// Decode an `.eosmat` document from a JSON string.
///
/// ```
/// use peritheos::{load_eosmat_str, EosmatErrorKind};
///
/// let material = load_eosmat_str(
///     r#"{"format_version": 5, "identifier": "example", "formula": "X",
///         "eos_records": [{
///           "identifier": "example_vinet", "model": "Vinet", "temperature_ref": 300,
///           "parameters": {"V0": 74.7, "K0": 160.0, "K0_prime": 4.0},
///           "reference": "Synthetic documentation example"}]}"#,
/// )?;
/// assert_eq!(material.identifier, "example");
/// assert_eq!(material.eos_records[0].eos.model_identifier(), "vinet");
///
/// let error = load_eosmat_str("{").unwrap_err();
/// assert_eq!(error.kind(), EosmatErrorKind::Json);
/// # Ok::<(), peritheos::EosmatError>(())
/// ```
///
/// A string has no location from which to resolve `check.audit` references,
/// so the document is loaded as authored, like [`load_eosmat_without_audit`].
///
/// # Errors
///
/// Returns an error for malformed JSON or an invalid material document.
pub fn load_eosmat_str(source: &str) -> Result<Material, EosmatError> {
    let document = serde_json::from_str(source)?;
    material_from_value(document)
}

/// Decode an EOSMAT v5 record file together with its audit sidecar.
///
/// This is [`merge_eosmat_audit`] followed by [`material_from_value`].
///
/// # Errors
///
/// Returns an error for malformed JSON, an invalid sidecar, a sidecar that
/// names another material or unknown records, an audit block held both inline
/// and in the sidecar, or an invalid merged document.
pub fn load_eosmat_str_with_audit(
    record_file: &str,
    audit_sidecar: &str,
) -> Result<Material, EosmatError> {
    let document: Value = serde_json::from_str(record_file)?;
    let sidecar: Value = serde_json::from_str(audit_sidecar)?;
    material_from_value(merge_eosmat_audit(&document, &sidecar)?)
}

/// Merge an EOSMAT v5 audit sidecar into a record-file document.
///
/// Each sidecar entry is added to the record with the same identifier. The
/// assessment `report_url`, `report_path` and `report` links, omitted from
/// bundled sidecars when implied by the identifiers, are regenerated. The
/// result is the complete inline v5 document; it is not validated here.
///
/// # Errors
///
/// Returns an error when the sidecar envelope is invalid, names another
/// material or unknown records, or repeats a block the record holds inline.
pub fn merge_eosmat_audit(document: &Value, sidecar: &Value) -> Result<Value, EosmatError> {
    audit::merge(document, sidecar)
}

/// Merge the audit sidecars named by `check.audit`, resolved against `base_directory`.
///
/// Only records that carry `check.audit` and no inline audit blocks cause a
/// sidecar to be read; a document without such records is returned unchanged.
/// [`load_eosmat`] uses this with the file's directory.
///
/// # Errors
///
/// Returns [`EosmatError::MissingAudit`] when a referenced sidecar does not
/// exist, and the errors of [`merge_eosmat_audit`] otherwise.
pub fn merge_referenced_eosmat_audits(
    document: &Value,
    base_directory: impl AsRef<Path>,
) -> Result<Value, EosmatError> {
    audit::merge_referenced(document, base_directory.as_ref())
}

/// Derive a record's `check` headline from its inline evidence.
///
/// `record` is a native v4/v5 record with an `evidence` object, or a flattened
/// v3 record. `material` supplies a material-level `recommendation_hold`. The
/// result contains `reproduction`, `compared` and `warning`, plus `why` (for
/// `close` or `disagrees`, generated from the stored comparison table),
/// `warning_reason` (copied from `scientific_validation.warning_reason`),
/// `source_check`, `source_checked_on` and `source_note` (the per-record
/// `primary_source_check.record_note`, else the verbatim finding) when the
/// evidence records them; it has no `audit` link. This reproduces the derivation that
/// wrote the bundled `check` blocks.
#[must_use]
pub fn derive_eosmat_check(record: &Value, material: Option<&Value>) -> Value {
    audit::check_block(record, material, None)
}

/// Validate a decoded `.eosmat` document without retaining an executable model.
///
/// Validation covers the canonical or legacy envelope, metadata used by the
/// Python API, unique record identifiers, covariance dimensions, ranges, and
/// construction of every referenced built-in EOS. Unknown extension fields
/// are accepted and preserved by subsequent serialization.
///
/// # Errors
///
/// Returns an error for invalid structure, unsupported models, or invalid
/// model parameters.
pub fn validate_eosmat_document(document: &Value) -> Result<(), EosmatError> {
    if matches!(document["format_version"].as_u64(), Some(4 | 5)) {
        return validate_eosmat_document(&native_v4::expand(document)?);
    }
    validate_document_structure(document)?;
    construct_material(document.clone()).map(|_| ())
}

/// Serialize a decoded `.eosmat` document as validated, pretty UTF-8 JSON.
///
/// The output ends with a newline. Unknown JSON extension fields are retained.
///
/// # Errors
///
/// Returns an error when the document is invalid or cannot be serialized.
pub fn serialize_eosmat(document: &Value) -> Result<String, EosmatError> {
    validate_eosmat_document(document)?;
    let mut serialized = serde_json::to_string_pretty(document)?;
    serialized.push('\n');
    Ok(serialized)
}

/// Put back what the single-range migration changed in a record's `validity`
/// (its `range_evidence.legacy_validity` export bookkeeping): a created object
/// loses the bounds that still equal the data span, and is removed when
/// nothing else is left; a dropped temperature bound returns.
fn restore_legacy_validity(
    record: &mut serde_json::Map<String, Value>,
    evidence: &serde_json::Map<String, Value>,
) {
    let Some(Value::Object(bookkeeping)) = evidence.get("legacy_validity") else {
        return;
    };
    let Some(Value::Object(validity)) = record.get_mut("validity") else {
        return;
    };
    if bookkeeping.get("created") == Some(&Value::Bool(true)) {
        for (bound, span) in [
            ("pressure_gpa", "data_pressure_gpa"),
            ("temperature_k", "data_temperature_k"),
        ] {
            if validity.contains_key(bound) && validity.get(bound) == evidence.get(span) {
                validity.remove(bound);
            }
        }
        if validity.is_empty() {
            record.remove("validity");
            return;
        }
    }
    if let Some(bound) = bookkeeping.get("temperature_k") {
        validity.remove("temperature_k");
        let mut ordered = serde_json::Map::new();
        for key in [
            "pressure_gpa",
            "temperature_k",
            "volume_ratio",
            "pressure_basis",
            "notes",
        ] {
            let value = if key == "temperature_k" {
                Some(bound.clone())
            } else {
                validity.remove(key)
            };
            if let Some(value) = value {
                ordered.insert(key.to_string(), value);
            }
        }
        ordered.append(validity);
        *validity = ordered;
    }
}

/// Export a complete native v4 document for historical v3 consumers.
///
/// # Errors
/// Returns an error for invalid content or unsupported source versions.
pub fn export_eosmat_v3(document: &Value) -> Result<Value, EosmatError> {
    validate_eosmat_document(document)?;
    let version = document["format_version"].as_u64();
    let mut result = match version {
        Some(4 | 5) => native_v4::expand(document)?,
        Some(3) => document.clone(),
        _ => Err(invalid_document(
            "v3 export requires a v3, v4 or v5 source document",
        ))?,
    };
    uncertainty_units::to_model_units(&mut result, version == Some(5))?;
    if version == Some(5) {
        // Historical readers get an explicit default flag on every record.
        native_v4::write_explicit_default_flags(&mut result);
    }
    // The v5 check headline is derived from evidence that v3 records carry
    // inline. A record whose evidence is still in an unmerged sidecar keeps
    // its check block, so the export never silently loses the audit link.
    let external: Vec<bool> = document["eos_records"]
        .as_array()
        .map(|records| records.iter().map(audit::is_external).collect())
        .unwrap_or_default();
    if let Some(records) = result["eos_records"].as_array_mut() {
        for (index, record) in records.iter_mut().enumerate() {
            let Some(record) = record.as_object_mut() else {
                continue;
            };
            if !external.get(index).copied().unwrap_or(false) {
                record.remove("check");
            }
            // Older readers know the pressure basis as the top-level
            // pressure_range_status, with the same codes and meaning.
            let basis = record
                .get_mut("validity")
                .and_then(Value::as_object_mut)
                .and_then(|validity| validity.remove("pressure_basis"));
            if let Some(basis) = basis {
                record.insert("pressure_range_status".into(), basis);
            }
            // The data span of a record in the single-range form goes back
            // to the legacy fields it was moved from, verbatim.
            if let Some(Value::Object(evidence)) = record.remove("range_evidence") {
                for (field, legacy) in [
                    ("data_pressure_gpa", "experimental_pressure_range_gpa"),
                    ("data_temperature_k", "experimental_temperature_range_k"),
                    ("pressure_basis", "pressure_range_status"),
                ] {
                    if let Some(value) = evidence.get(field) {
                        record
                            .entry(legacy.to_string())
                            .or_insert_with(|| value.clone());
                    }
                }
                restore_legacy_validity(record, &evidence);
            }
        }
    }
    Ok(result)
}

/// Validate and save a decoded `.eosmat` document.
///
/// Serialization completes before the destination is created, so an invalid
/// document cannot truncate an existing file.
///
/// # Errors
///
/// Returns an error for invalid content or file-writing failures.
pub fn save_eosmat(path: impl AsRef<Path>, document: &Value) -> Result<(), EosmatError> {
    let path = path.as_ref();
    let serialized = serialize_eosmat(document)?;
    let mut file = File::create(path).map_err(|error| io_error_at(path, &error))?;
    file.write_all(serialized.as_bytes())
        .map_err(|error| io_error_at(path, &error))?;
    Ok(())
}

/// Construct an executable material from a decoded JSON value.
///
/// # Errors
///
/// Returns an error for an unsupported format or an invalid EOS record.
pub fn material_from_value(document: Value) -> Result<Material, EosmatError> {
    if matches!(document["format_version"].as_u64(), Some(4 | 5)) {
        let normalized = native_v4::expand(&document)?;
        validate_document_structure(&normalized)?;
        let mut material = construct_material(normalized)?;
        for (record, source) in material.eos_records.iter_mut().zip(
            document["eos_records"]
                .as_array()
                .ok_or_else(|| invalid_document("eos_records must be an array"))?,
        ) {
            record.document = source.clone();
        }
        material.document = document;
        assign_headlines(&mut material);
        return Ok(material);
    }
    validate_document_structure(&document)?;
    let mut material = construct_material(document)?;
    assign_headlines(&mut material);
    Ok(material)
}

fn assign_headlines(material: &mut Material) {
    for record in &mut material.eos_records {
        record.headline = audit::headline(&record.document, Some(&material.document));
    }
}

fn construct_material(document: Value) -> Result<Material, EosmatError> {
    let raw: RawMaterial = serde_json::from_value(document.clone())?;
    let version = raw
        .format_version
        .ok_or_else(|| EosmatError::InvalidDocument("missing format_version".to_owned()))?;
    let canonical =
        raw.format.as_deref() == Some(EOSMAT_FORMAT) && version == PREVIOUS_FORMAT_VERSION;
    let legacy = raw.format.is_none() && version == LEGACY_FORMAT_VERSION;
    if !canonical && !legacy {
        return Err(EosmatError::InvalidDocument(format!(
            "supported formats are native EOSMAT v{EOSMAT_FORMAT_VERSION} and v4, {EOSMAT_FORMAT} v{PREVIOUS_FORMAT_VERSION}, and legacy Dioptas v{LEGACY_FORMAT_VERSION}; {}",
            stated_format(document.get("format"), document.get("format_version"))
        )));
    }

    let name = required_string(raw.name, "name")?;
    let formula = required_string(raw.formula, "formula")?;
    let phase = raw.phase.unwrap_or_else(|| "unspecified".to_owned());
    let identifier = match raw.identifier {
        Some(value) if !value.is_empty() => value,
        Some(_) if canonical => {
            return Err(EosmatError::InvalidDocument(
                "identifier must not be empty".to_owned(),
            ));
        }
        None if canonical => {
            return Err(EosmatError::InvalidDocument(
                "canonical format 3 requires identifier".to_owned(),
            ));
        }
        Some(_) | None => slug(&name),
    };
    if canonical {
        validate_units(raw.units.as_ref())?;
    }

    let mut eos_records = Vec::with_capacity(raw.eos_records.len());
    for (index, record_document) in raw.eos_records.into_iter().enumerate() {
        eos_records.push(record_from_value(
            record_document,
            index,
            raw.formula_units_per_cell,
            &identifier,
            &phase,
            legacy,
        )?);
    }
    if legacy {
        // Generated identifiers may coincide although stated ones cannot.
        for (index, record) in eos_records.iter().enumerate() {
            if let Some(earlier) = eos_records[..index]
                .iter()
                .find(|earlier| earlier.identifier == record.identifier)
            {
                return Err(invalid_document(format!(
                    "EOS records {:?} and {:?} both have identifier {:?}; give one a \
                     distinct label or identifier",
                    earlier.label, record.label, record.identifier
                )));
            }
        }
    }

    Ok(Material {
        identifier,
        name,
        formula,
        phase,
        eos_records,
        document,
    })
}

fn invalid_document(reason: impl Into<String>) -> EosmatError {
    EosmatError::InvalidDocument(reason.into())
}

fn object_at<'a>(
    value: &'a Value,
    location: &str,
) -> Result<&'a serde_json::Map<String, Value>, EosmatError> {
    value
        .as_object()
        .ok_or_else(|| invalid_document(format!("{location} must be a JSON object")))
}

fn array_at<'a>(value: &'a Value, location: &str) -> Result<&'a [Value], EosmatError> {
    value
        .as_array()
        .map(Vec::as_slice)
        .ok_or_else(|| invalid_document(format!("{location} must be a JSON array")))
}

fn finite_at(value: &Value, location: &str, positive: bool) -> Result<f64, EosmatError> {
    let number = value
        .as_f64()
        .filter(|number| number.is_finite())
        .ok_or_else(|| invalid_document(format!("{location} must be a finite number")))?;
    if positive && number <= 0.0 {
        return Err(invalid_document(format!(
            "{location} must be greater than zero"
        )));
    }
    Ok(number)
}

fn validate_optional_string(
    document: &serde_json::Map<String, Value>,
    key: &str,
) -> Result<(), EosmatError> {
    if document.get(key).is_some_and(|value| !value.is_string()) {
        return Err(invalid_document(format!("{key} must be a string")));
    }
    Ok(())
}

fn validate_range(value: &Value, location: &str) -> Result<(), EosmatError> {
    let range = array_at(value, location)?;
    if range.len() != 2 {
        return Err(invalid_document(format!(
            "{location} must contain two values"
        )));
    }
    let low = finite_at(&range[0], &format!("{location}[0]"), false)?;
    let high = finite_at(&range[1], &format!("{location}[1]"), false)?;
    if low > high {
        return Err(invalid_document(format!("{location} must be ordered")));
    }
    Ok(())
}

fn validate_parameter_metadata(
    record: &serde_json::Map<String, Value>,
    location: &str,
    canonical: bool,
) -> Result<(), EosmatError> {
    if let Some(basis) = record.get("parameter_error_volume_basis") {
        if !matches!(basis.as_str(), Some("public" | "model")) {
            return Err(invalid_document(format!(
                "{location}.parameter_error_volume_basis must be 'public' or 'model'"
            )));
        }
    }
    match record.get("parameter_errors") {
        Some(value) => {
            for (name, error) in object_at(value, &format!("{location}.parameter_errors"))? {
                if !error.is_null()
                    && finite_at(error, &format!("{location}.parameter_errors.{name}"), false)?
                        < 0.0
                {
                    return Err(invalid_document(format!(
                        "{location}.parameter_errors.{name} must be nonnegative"
                    )));
                }
            }
        }
        None if canonical => {
            return Err(invalid_document(format!(
                "{location}.parameter_errors is required"
            )));
        }
        None => {}
    }
    match record.get("fixed_parameters") {
        Some(value) => {
            if array_at(value, &format!("{location}.fixed_parameters"))?
                .iter()
                .any(|name| !name.is_string())
            {
                return Err(invalid_document(format!(
                    "{location}.fixed_parameters must contain strings"
                )));
            }
        }
        None if canonical => {
            return Err(invalid_document(format!(
                "{location}.fixed_parameters is required"
            )));
        }
        None => {}
    }
    if let Some(value) = record
        .get("parameter_error_confidence")
        .filter(|value| !value.is_null())
    {
        let confidence = finite_at(
            value,
            &format!("{location}.parameter_error_confidence"),
            false,
        )?;
        if !(0.0..1.0).contains(&confidence) || confidence == 0.0 {
            return Err(invalid_document(format!(
                "{location}.parameter_error_confidence must lie between zero and one"
            )));
        }
    }
    Ok(())
}

fn validate_covariance(value: &Value, location: &str) -> Result<(), EosmatError> {
    let covariance = object_at(value, location)?;
    if let Some(basis) = covariance.get("volume_basis") {
        if !matches!(basis.as_str(), Some("public" | "model")) {
            return Err(invalid_document(format!(
                "{location}.volume_basis must be 'public' or 'model'"
            )));
        }
    }
    let matrix = array_at(
        covariance
            .get("matrix")
            .ok_or_else(|| invalid_document(format!("{location}.matrix is required")))?,
        &format!("{location}.matrix"),
    )?;
    let order = array_at(
        covariance
            .get("parameter_order")
            .ok_or_else(|| invalid_document(format!("{location}.parameter_order is required")))?,
        &format!("{location}.parameter_order"),
    )?;
    if order.is_empty()
        || order
            .iter()
            .any(|name| name.as_str().is_none_or(str::is_empty))
        || matrix.len() != order.len()
    {
        return Err(invalid_document(format!(
            "{location} must contain a non-empty square matrix matching parameter_order"
        )));
    }
    for (row_index, row) in matrix.iter().enumerate() {
        let row = array_at(row, &format!("{location}.matrix[{row_index}]"))?;
        if row.len() != order.len() {
            return Err(invalid_document(format!(
                "{location}.matrix must be square and match parameter_order"
            )));
        }
        for (column_index, value) in row.iter().enumerate() {
            finite_at(
                value,
                &format!("{location}.matrix[{row_index}][{column_index}]"),
                false,
            )?;
        }
    }
    Ok(())
}

fn validate_pressure_reference_links(
    method: &serde_json::Map<String, Value>,
    kind: Option<&str>,
    location: &str,
) -> Result<(), EosmatError> {
    if let Some(identifier) = method.get("reference_eos_record") {
        if identifier.as_str().is_none_or(str::is_empty) {
            return Err(invalid_document(format!(
                "{location}.reference_eos_record must be a non-empty string"
            )));
        }
        if kind != Some("equation_of_state") {
            return Err(invalid_document(format!(
                "{location}.reference_eos_record requires an equation_of_state method"
            )));
        }
    }
    if let Some(identifier) = method.get("reference_calibration_record") {
        if identifier.as_str().is_none_or(str::is_empty) {
            return Err(invalid_document(format!(
                "{location}.reference_calibration_record must be a non-empty string"
            )));
        }
        if kind != Some("ruby_fluorescence") {
            return Err(invalid_document(format!(
                "{location}.reference_calibration_record requires a ruby_fluorescence method"
            )));
        }
    }
    Ok(())
}

fn validate_pressure_calibration(value: &Value, location: &str) -> Result<(), EosmatError> {
    let calibration = object_at(value, location)?;
    let status = calibration.get("status").and_then(Value::as_str);
    if !matches!(
        status,
        Some("resolved" | "partially_resolved" | "not_applicable" | "unresolved")
    ) {
        return Err(invalid_document(format!("{location}.status is invalid")));
    }
    let methods = array_at(
        calibration
            .get("methods")
            .ok_or_else(|| invalid_document(format!("{location}.methods is required")))?,
        &format!("{location}.methods"),
    )?;
    if matches!(
        status,
        Some("resolved" | "partially_resolved" | "not_applicable")
    ) && methods.is_empty()
    {
        return Err(invalid_document(format!(
            "{location}.methods must not be empty for status {status:?}"
        )));
    }
    for (index, value) in methods.iter().enumerate() {
        let method_location = format!("{location}.methods[{index}]");
        let method = object_at(value, &method_location)?;
        let kind = method.get("kind").and_then(Value::as_str);
        if !matches!(
            kind,
            Some(
                "equation_of_state"
                    | "ruby_fluorescence"
                    | "other_optical_gauge"
                    | "shock_wave"
                    | "ultrasonic"
                    | "ab_initio"
                    | "self_consistent"
                    | "ambient_pressure"
                    | "other"
            )
        ) {
            return Err(invalid_document(format!(
                "{method_location}.kind is invalid"
            )));
        }
        if method
            .get("source_location")
            .and_then(Value::as_str)
            .is_none_or(str::is_empty)
        {
            return Err(invalid_document(format!(
                "{method_location}.source_location must be a non-empty string"
            )));
        }
        if let Some(reference) = method.get("reference") {
            if !reference.is_string() && !reference.is_object() {
                return Err(invalid_document(format!(
                    "{method_location}.reference must be a string or object"
                )));
            }
        } else if kind == Some("equation_of_state") {
            return Err(invalid_document(format!(
                "{method_location}.reference is required for an EOS method"
            )));
        }
        validate_pressure_reference_links(method, kind, &method_location)?;
    }
    let recalculation = object_at(
        calibration
            .get("recalculation")
            .ok_or_else(|| invalid_document(format!("{location}.recalculation is required")))?,
        &format!("{location}.recalculation"),
    )?;
    if !matches!(
        recalculation.get("status").and_then(Value::as_str),
        Some(
            "ready"
                | "missing_calibrant_observations"
                | "reference_eos_not_bundled"
                | "reference_model_not_supported"
                | "not_applicable"
                | "not_possible"
        )
    ) {
        return Err(invalid_document(format!(
            "{location}.recalculation.status is invalid"
        )));
    }
    Ok(())
}

#[allow(clippy::too_many_lines)]
fn validate_dataset_pressure_metadata(
    document: &serde_json::Map<String, Value>,
) -> Result<(), EosmatError> {
    use crate::pressure_calibration::{diamond_raman_calibration, ruby_calibration};

    fn nonempty(value: &Value) -> bool {
        value.as_str().is_some_and(|s| !s.trim().is_empty())
    }
    fn provenance(value: &Value) -> Result<(), EosmatError> {
        if !(nonempty(&value["reference"])
            || value["reference"]
                .as_object()
                .is_some_and(|o| !o.is_empty()))
            || !nonempty(&value["source_location"])
        {
            return Err(invalid_document(
                "pressure provenance requires reference and source_location",
            ));
        }
        Ok(())
    }
    fn calibration(value: &Value) -> Result<&str, EosmatError> {
        value
            .as_str()
            .filter(|id| ruby_calibration(id).is_some() || diamond_raman_calibration(id).is_some())
            .ok_or_else(|| invalid_document("unknown pressure calibration"))
    }

    let Some(datasets) = document.get("datasets").and_then(Value::as_array) else {
        return Ok(());
    };
    for dataset in datasets {
        // Base document validation has already checked these containers.
        let columns = dataset["columns"].as_array().unwrap();
        for column in columns {
            if let Some(scale) = column.get("pressure_scale") {
                let object = object_at(scale, "pressure_scale")?;
                if object.len() != 3
                    || object.keys().any(|k| {
                        !["calibration_record", "reference", "source_location"]
                            .contains(&k.as_str())
                    })
                {
                    return Err(invalid_document(
                        "pressure_scale requires calibration and provenance",
                    ));
                }
                if column["role"] != "value"
                    || ![
                        "pressure",
                        "hugoniot_pressure",
                        "shock_pressure",
                        "reported_pressure",
                        "calculated_pressure",
                        "source_pressure",
                        "static_pressure",
                    ]
                    .contains(&column["quantity"].as_str().unwrap_or(""))
                    || !["Pa", "kPa", "MPa", "GPa", "bar", "kbar", "Mbar"]
                        .contains(&column["unit"].as_str().unwrap_or(""))
                {
                    return Err(invalid_document(
                        "pressure_scale requires a pressure value column",
                    ));
                }
                calibration(&scale["calibration_record"])?;
                provenance(scale)?;
            }
        }
        let Some(reductions) = dataset.get("pressure_reductions") else {
            continue;
        };
        let reductions = array_at(reductions, "pressure_reductions")?;
        let mut seen = std::collections::HashSet::new();
        for reduction in reductions {
            let object = object_at(reduction, "pressure reduction")?;
            let id = reduction["eos_record"]
                .as_str()
                .ok_or_else(|| invalid_document("pressure reduction requires eos_record"))?;
            let record = document["eos_records"]
                .as_array()
                .unwrap()
                .iter()
                .find(|r| r["identifier"] == id)
                .ok_or_else(|| invalid_document("unknown pressure reduction EOS record"))?;
            if !dataset["used_by_eos_records"]
                .as_array()
                .unwrap()
                .iter()
                .any(|v| v == id)
            {
                return Err(invalid_document(
                    "pressure reduction EOS must be linked to dataset",
                ));
            }
            if !seen.insert(id) {
                return Err(invalid_document(
                    "duplicate/ambiguous pressure reduction for EOS record",
                ));
            }
            if reduction.get("notes").is_some_and(|v| !nonempty(v)) {
                return Err(invalid_document(
                    "pressure reduction notes must be a non-empty string",
                ));
            }
            let status = reduction["status"].as_str().unwrap_or("");
            let mut keys = vec![
                "eos_record",
                "status",
                "reference",
                "source_location",
                "notes",
            ];
            if ["as_reported", "transformed"].contains(&status) {
                keys.extend(["pressure_column", "target_calibration_record", "row_scope"]);
                if reduction["row_scope"] != "all_rows" {
                    return Err(invalid_document(
                        "pressure reduction row_scope must be all_rows",
                    ));
                }
            }
            if status == "transformed" {
                keys.push("convention");
            }
            if object.keys().any(|k| !keys.contains(&k.as_str())) {
                return Err(invalid_document(
                    "unexpected or conflicting pressure reduction fields",
                ));
            }
            provenance(reduction)?;
            if status == "unresolved" {
                if !nonempty(&reduction["notes"]) {
                    return Err(invalid_document(
                        "unresolved pressure reduction requires notes",
                    ));
                }
                continue;
            }
            if !["as_reported", "transformed"].contains(&status) {
                return Err(invalid_document("invalid pressure reduction status"));
            }
            let column = columns
                .iter()
                .find(|c| c["name"] == reduction["pressure_column"])
                .ok_or_else(|| invalid_document("unknown pressure column"))?;
            let source = calibration(&column["pressure_scale"]["calibration_record"])?;
            let target = calibration(&reduction["target_calibration_record"])?;
            let methods = record["pressure_calibration"]["methods"].as_array();
            // A record file whose pressure_calibration is in an unmerged audit
            // sidecar is checked when the complete document is validated.
            if !audit::is_external(record)
                && (record["pressure_calibration"]["status"] != "resolved"
                    || !methods.is_some_and(|m| {
                        m.len() == 1
                            && m[0]["reference_calibration_record"] == target
                            && m[0]["kind"]
                                == if ruby_calibration(target).is_some() {
                                    "ruby_fluorescence"
                                } else {
                                    "diamond_raman"
                                }
                    }))
            {
                return Err(invalid_document(
                    "reduction conflicts with EOS pressure_calibration",
                ));
            }
            if status == "as_reported" && source != target {
                return Err(invalid_document(
                    "as_reported requires identical source and target scales",
                ));
            }
            if status == "transformed"
                && (source == target
                    || reduction["convention"] != "same_corrected_ruby_r1_ratio"
                    || ruby_calibration(source).is_none()
                    || ruby_calibration(target).is_none())
            {
                return Err(invalid_document(
                    "invalid ruby pressure transformation convention or scales",
                ));
            }
        }
    }
    Ok(())
}

#[allow(clippy::too_many_lines)]
fn validate_document_structure(document: &Value) -> Result<(), EosmatError> {
    let document = object_at(document, "document")?;
    let format = document.get("format").and_then(Value::as_str);
    let version = document.get("format_version").and_then(Value::as_u64);
    let canonical = format == Some(EOSMAT_FORMAT) && version == Some(PREVIOUS_FORMAT_VERSION);
    let legacy = document.get("format").is_none() && version == Some(LEGACY_FORMAT_VERSION);
    if !canonical && !legacy {
        return Err(invalid_document(format!(
            "supported formats are native EOSMAT v{EOSMAT_FORMAT_VERSION} and v4, {EOSMAT_FORMAT} v{PREVIOUS_FORMAT_VERSION}, and legacy Dioptas v{LEGACY_FORMAT_VERSION}; {}",
            stated_format(document.get("format"), document.get("format_version"))
        )));
    }
    if legacy {
        if let Some(units) = document.get("units") {
            if *units != legacy_units() {
                return Err(invalid_document(format!(
                    "legacy Dioptas format 2 has no units field; it may only state \
                     the legacy convention {}, found {units}",
                    legacy_units()
                )));
            }
        }
    }

    for key in ["name", "formula"] {
        if document.get(key).and_then(Value::as_str).is_none() {
            return Err(invalid_document(format!("{key} must be a string")));
        }
    }
    for key in ["identifier", "phase", "symmetry", "notes"] {
        validate_optional_string(document, key)?;
    }
    if let Some(value) = document.get("family_id") {
        let valid = value.as_str().is_some_and(|identifier| {
            identifier.split('_').all(|part| {
                !part.is_empty()
                    && part
                        .bytes()
                        .all(|byte| byte.is_ascii_lowercase() || byte.is_ascii_digit())
            })
        });
        if !valid {
            return Err(invalid_document(
                "family_id must be a lower-snake-case identifier",
            ));
        }
    }
    if document
        .get("cell_contents")
        .is_some_and(|value| !value.is_null() && !value.is_string())
    {
        return Err(invalid_document("cell_contents must be a string"));
    }
    if canonical
        && document
            .get("identifier")
            .and_then(Value::as_str)
            .is_none_or(str::is_empty)
    {
        return Err(invalid_document(
            "canonical format 3 requires a non-empty identifier",
        ));
    }
    if let Some(value) = document
        .get("formula_units_per_cell")
        .filter(|value| !value.is_null())
    {
        finite_at(value, "formula_units_per_cell", true)?;
    }
    for key in ["aliases", "atom_sites", "peaks"] {
        if let Some(value) = document.get(key) {
            array_at(value, key)?;
        }
    }
    let mut dataset_identifiers = std::collections::HashSet::new();
    let mut dataset_record_links = Vec::new();
    if let Some(value) = document.get("datasets") {
        for (index, value) in array_at(value, "datasets")?.iter().enumerate() {
            let location = format!("datasets[{index}]");
            let dataset = object_at(value, &location)?;
            let identifier = dataset
                .get("identifier")
                .and_then(Value::as_str)
                .filter(|value| !value.is_empty())
                .ok_or_else(|| {
                    invalid_document(format!("{location}.identifier must be a non-empty string"))
                })?;
            if !dataset_identifiers.insert(identifier) {
                return Err(invalid_document(format!(
                    "duplicate dataset identifier {identifier:?}"
                )));
            }
            for key in ["kind", "source_location"] {
                if dataset
                    .get(key)
                    .and_then(Value::as_str)
                    .is_none_or(str::is_empty)
                {
                    return Err(invalid_document(format!(
                        "{location}.{key} must be a non-empty string"
                    )));
                }
            }
            if !dataset
                .get("reference")
                .is_some_and(|value| value.is_string() || value.is_object())
            {
                return Err(invalid_document(format!(
                    "{location}.reference must be a string or object"
                )));
            }
            let columns = array_at(
                dataset
                    .get("columns")
                    .ok_or_else(|| invalid_document(format!("{location}.columns is required")))?,
                &format!("{location}.columns"),
            )?;
            if columns.is_empty() {
                return Err(invalid_document(format!(
                    "{location}.columns must be non-empty"
                )));
            }
            let mut column_names = std::collections::HashSet::new();
            for (column_index, value) in columns.iter().enumerate() {
                let column_location = format!("{location}.columns[{column_index}]");
                let column = object_at(value, &column_location)?;
                let name = column
                    .get("name")
                    .and_then(Value::as_str)
                    .filter(|value| !value.is_empty())
                    .ok_or_else(|| {
                        invalid_document(format!(
                            "{column_location}.name must be a non-empty string"
                        ))
                    })?;
                if !column_names.insert(name) {
                    return Err(invalid_document(format!(
                        "duplicate column name {name:?} in {location}"
                    )));
                }
                for key in ["quantity", "unit", "role"] {
                    if column
                        .get(key)
                        .and_then(Value::as_str)
                        .is_none_or(str::is_empty)
                    {
                        return Err(invalid_document(format!(
                            "{column_location}.{key} must be a non-empty string"
                        )));
                    }
                }
                if !matches!(
                    column.get("role").and_then(Value::as_str),
                    Some(
                        "value"
                            | "uncertainty"
                            | "standard_deviation"
                            | "standard_error"
                            | "bound"
                            | "flag"
                    )
                ) {
                    return Err(invalid_document(format!(
                        "{column_location}.role is invalid"
                    )));
                }
                if column
                    .get("of")
                    .and_then(Value::as_str)
                    .is_some_and(|name| !column_names.contains(name))
                {
                    return Err(invalid_document(format!(
                        "{column_location}.of must reference an earlier column"
                    )));
                }
            }
            match (dataset.get("rows"), dataset.get("resource")) {
                (Some(rows), None) => {
                    for (row_index, row) in array_at(rows, &format!("{location}.rows"))?
                        .iter()
                        .enumerate()
                    {
                        let row = array_at(row, &format!("{location}.rows[{row_index}]"))?;
                        if row.len() != columns.len() {
                            return Err(invalid_document(format!(
                                "{location}.rows[{row_index}] must match the column count"
                            )));
                        }
                        for (column_index, value) in row.iter().enumerate() {
                            if !value.is_null() {
                                finite_at(
                                    value,
                                    &format!("{location}.rows[{row_index}][{column_index}]"),
                                    false,
                                )?;
                            }
                        }
                    }
                }
                (None, Some(resource)) => {
                    let resource = object_at(resource, &format!("{location}.resource"))?;
                    for key in ["path", "sha256", "media_type"] {
                        if resource
                            .get(key)
                            .and_then(Value::as_str)
                            .is_none_or(str::is_empty)
                        {
                            return Err(invalid_document(format!(
                                "{location}.resource.{key} must be a non-empty string"
                            )));
                        }
                    }
                    let path = resource["path"].as_str().unwrap();
                    if Path::new(path).is_absolute()
                        || Path::new(path)
                            .components()
                            .any(|component| matches!(component, std::path::Component::ParentDir))
                    {
                        return Err(invalid_document(format!(
                            "{location}.resource.path must be relative and local"
                        )));
                    }
                    let sha256 = resource["sha256"].as_str().unwrap();
                    if sha256.len() != 64
                        || !sha256
                            .bytes()
                            .all(|byte| byte.is_ascii_digit() || (b'a'..=b'f').contains(&byte))
                    {
                        return Err(invalid_document(format!(
                            "{location}.resource.sha256 must be 64 lowercase hex characters"
                        )));
                    }
                }
                _ => {
                    return Err(invalid_document(format!(
                        "{location} must contain exactly one of rows or resource"
                    )));
                }
            }
            let used_by = array_at(
                dataset.get("used_by_eos_records").ok_or_else(|| {
                    invalid_document(format!("{location}.used_by_eos_records is required"))
                })?,
                &format!("{location}.used_by_eos_records"),
            )?;
            for value in used_by {
                let record_identifier = value
                    .as_str()
                    .filter(|value| !value.is_empty())
                    .ok_or_else(|| {
                        invalid_document(format!(
                            "{location}.used_by_eos_records must contain non-empty strings"
                        ))
                    })?;
                dataset_record_links.push((identifier, record_identifier));
            }
        }
    }
    if let Some(value) = document.get("lattice") {
        let lattice = object_at(value, "lattice")?;
        for key in ["a", "alpha", "beta", "gamma"] {
            finite_at(
                lattice
                    .get(key)
                    .ok_or_else(|| invalid_document(format!("lattice.{key} is required")))?,
                &format!("lattice.{key}"),
                false,
            )?;
        }
        for key in ["b", "c"] {
            if let Some(value) = lattice.get(key).filter(|value| !value.is_null()) {
                finite_at(value, &format!("lattice.{key}"), false)?;
            }
        }
    }

    let empty_records = Vec::new();
    let records = match document.get("eos_records") {
        Some(value) => array_at(value, "eos_records")?,
        None => empty_records.as_slice(),
    };
    let mut identifiers = std::collections::HashSet::new();
    let mut derived_record_links = Vec::new();
    let mut fit_dataset_links = Vec::new();
    let mut default_counts = [0_u32; 2];
    for (index, value) in records.iter().enumerate() {
        let location = format!("eos_records[{index}]");
        let record = object_at(value, &location)?;
        if record.get("label").and_then(Value::as_str).is_none() {
            return Err(invalid_document(format!(
                "{location}.label must be a string"
            )));
        }
        if legacy && record.contains_key("scientific_validation") {
            return Err(invalid_document(format!(
                "{location}.scientific_validation is not part of legacy Dioptas format 2; \
                 its records have no primary-source check and load as \
                 pending_primary_source_check"
            )));
        }
        if let Some(identifier) = record.get("identifier") {
            let identifier = identifier
                .as_str()
                .filter(|value| !value.is_empty())
                .ok_or_else(|| {
                    invalid_document(format!("{location}.identifier must be a non-empty string"))
                })?;
            if !identifiers.insert(identifier) {
                return Err(invalid_document(format!(
                    "duplicate EOS record identifier {identifier:?}"
                )));
            }
        } else if canonical {
            return Err(invalid_document(format!(
                "{location}.identifier is required"
            )));
        }
        let is_hugoniot = record
            .get("eos")
            .and_then(Value::as_object)
            .and_then(|eos| eos.get("type"))
            .and_then(Value::as_str)
            == Some("LinearUsUpHugoniot");
        let default_category = if is_hugoniot {
            "hugoniot"
        } else {
            "equilibrium"
        };
        if let Some(default_for) = record.get("default_for") {
            if default_for.as_str() != Some(default_category) {
                return Err(invalid_document(format!(
                    "{location}.default_for does not match equation_kind"
                )));
            }
        }
        if record.get("default") == Some(&Value::Bool(true))
            || record.get("default_for").and_then(Value::as_str) == Some(default_category)
        {
            default_counts[usize::from(is_hugoniot)] += 1;
        }

        let record_identifier = record.get("identifier").and_then(Value::as_str);
        if let Some(method) = record.get("determination_method") {
            if !matches!(
                method.as_str(),
                Some("experimental" | "theoretical" | "hybrid" | "unknown")
            ) {
                return Err(invalid_document(format!(
                    "{location}.determination_method is invalid"
                )));
            }
        }
        let record_kind = record
            .get("record_kind")
            .and_then(Value::as_str)
            .unwrap_or("published");
        if !matches!(
            record_kind,
            "published" | "refit" | "derived" | "diagnostic"
        ) {
            return Err(invalid_document(format!(
                "{location}.record_kind is invalid"
            )));
        }
        let derived_from = record.get("derived_from_record");
        if let Some(value) = derived_from {
            let parent_identifier = value
                .as_str()
                .filter(|value| !value.is_empty())
                .ok_or_else(|| {
                    invalid_document(format!(
                        "{location}.derived_from_record must be a non-empty string"
                    ))
                })?;
            if let Some(record_identifier) = record_identifier {
                derived_record_links.push((record_identifier, parent_identifier));
            }
        }
        let fit_provenance = record.get("fit_provenance");
        if record_kind == "refit"
            && !fit_provenance.is_some_and(Value::is_object)
            && !audit::is_external(value)
        {
            return Err(invalid_document(format!(
                "{location} refit records require fit_provenance"
            )));
        }
        if record_kind == "derived" {
            let derivation = object_at(
                record.get("derivation").ok_or_else(|| {
                    invalid_document(format!("{location}.derivation is required"))
                })?,
                &format!("{location}.derivation"),
            )?;
            if !matches!(
                derivation.get("source_kind").and_then(Value::as_str),
                Some("sesame_table" | "published_table" | "calculation")
            ) {
                return Err(invalid_document(format!(
                    "{location}.derivation.source_kind is invalid"
                )));
            }
            for key in ["source_identifier", "method"] {
                if derivation
                    .get(key)
                    .and_then(Value::as_str)
                    .is_none_or(str::is_empty)
                {
                    return Err(invalid_document(format!(
                        "{location}.derivation.{key} must be a non-empty string"
                    )));
                }
            }
        }
        if let Some(value) = fit_provenance {
            let provenance = object_at(value, &format!("{location}.fit_provenance"))?;
            let dataset_identifier = provenance
                .get("dataset")
                .and_then(Value::as_str)
                .filter(|value| !value.is_empty())
                .ok_or_else(|| {
                    invalid_document(format!(
                        "{location}.fit_provenance.dataset must be a non-empty string"
                    ))
                })?;
            if let Some(record_identifier) = record_identifier {
                fit_dataset_links.push((record_identifier, dataset_identifier));
            }
        }

        if let Some(reference) = record.get("reference") {
            if let Some(reference) = reference.as_object() {
                if !reference.get("authors").is_some_and(Value::is_array)
                    || !reference.get("year").is_some_and(Value::is_i64)
                {
                    return Err(invalid_document(format!(
                        "{location}.reference requires authors and an integer year"
                    )));
                }
            } else if !reference.is_string() {
                return Err(invalid_document(format!(
                    "{location}.reference must be a string or object"
                )));
            }
        } else if canonical {
            return Err(invalid_document(format!(
                "{location}.reference is required"
            )));
        }

        validate_parameter_metadata(record, &location, canonical)?;
        if let Some(value) = record.get("volume").filter(|value| !value.is_null()) {
            let volume = object_at(value, &format!("{location}.volume"))?;
            for key in ["reference_value", "public_to_model_scale"] {
                if let Some(value) = volume.get(key).filter(|value| !value.is_null()) {
                    finite_at(value, &format!("{location}.volume.{key}"), true)?;
                }
            }
            if volume
                .get("model_unit")
                .is_some_and(|value| !value.is_null() && !value.is_string())
            {
                return Err(invalid_document(format!(
                    "{location}.volume.model_unit must be a string"
                )));
            }
        }
        if let Some(value) = record
            .get("parameter_covariance")
            .filter(|value| !value.is_null())
        {
            validate_covariance(value, &format!("{location}.parameter_covariance"))?;
        }
        if let Some(thermal) = record.get("thermal").filter(|value| !value.is_null()) {
            validate_parameter_metadata(
                object_at(thermal, &format!("{location}.thermal"))?,
                &format!("{location}.thermal"),
                false,
            )?;
        }
        for key in [
            "experimental_pressure_range_gpa",
            "experimental_temperature_range_k",
        ] {
            if let Some(value) = record.get(key).filter(|value| !value.is_null()) {
                validate_range(value, &format!("{location}.{key}"))?;
            }
        }
        if let Some(value) = record.get("validity").filter(|value| !value.is_null()) {
            let validity = object_at(value, &format!("{location}.validity"))?;
            for key in ["pressure_gpa", "temperature_k", "volume_ratio"] {
                if let Some(value) = validity.get(key) {
                    validate_range(value, &format!("{location}.validity.{key}"))?;
                }
            }
            if validity.get("notes").is_some_and(|value| !value.is_array()) {
                return Err(invalid_document(format!(
                    "{location}.validity.notes must be an array"
                )));
            }
            if let Some(basis) = validity.get("pressure_basis") {
                audit::validate_pressure_basis(
                    basis,
                    &format!("{location}.validity.pressure_basis"),
                )?;
                if record
                    .get("pressure_range_status")
                    .is_some_and(|value| !value.is_null())
                {
                    return Err(invalid_document(format!(
                        "{location} states validity.pressure_basis and the legacy pressure_range_status; keep one"
                    )));
                }
                if validity.get("pressure_gpa").is_none_or(Value::is_null) {
                    return Err(invalid_document(format!(
                        "{location}.validity.pressure_basis describes validity.pressure_gpa, which is absent"
                    )));
                }
            }
        }
        if let Some(block) = record.get("range_evidence") {
            audit::validate_range_evidence(block, &location)?;
        }
        if let Some(value) = record
            .get("pressure_calibration")
            .filter(|value| !value.is_null())
        {
            validate_pressure_calibration(value, &format!("{location}.pressure_calibration"))?;
        }
        if canonical {
            let validation = object_at(
                record.get("scientific_validation").ok_or_else(|| {
                    invalid_document(format!("{location}.scientific_validation is required"))
                })?,
                &format!("{location}.scientific_validation"),
            )?;
            if !matches!(
                validation.get("status").and_then(Value::as_str),
                Some(
                    "primary_source_validated"
                        | "pending_primary_source_check"
                        | "deferred"
                        | "not_reproduced"
                )
            ) {
                return Err(invalid_document(format!(
                    "{location}.scientific_validation.status is invalid"
                )));
            }
        }
    }
    for (category, count) in ["equilibrium", "hugoniot"].into_iter().zip(default_counts) {
        if count > 1 {
            return Err(invalid_document(format!(
                "a material may have at most one default {category} EOS record"
            )));
        }
    }
    for record in records {
        let Some(parent_value) = record.get("pressure_scale_variant_of") else {
            continue;
        };
        let parent_id = parent_value
            .as_str()
            .filter(|id| !id.is_empty())
            .ok_or_else(|| {
                invalid_document("pressure_scale_variant_of must be a non-empty string")
            })?;
        let parent = records
            .iter()
            .find(|candidate| candidate["identifier"].as_str() == Some(parent_id))
            .filter(|_| record["identifier"].as_str() != Some(parent_id))
            .ok_or_else(|| {
                invalid_document(
                    "pressure_scale_variant_of must identify another EOS in the material",
                )
            })?;
        if parent.get("pressure_scale_variant_of").is_some() {
            return Err(invalid_document(
                "pressure-scale reference variants cannot form chains",
            ));
        }
        if record["default"].as_bool() == Some(true) || record.get("default_for").is_some() {
            return Err(invalid_document(
                "a pressure-scale reference variant cannot be a default",
            ));
        }
        if [record, parent].iter().any(|r| {
            r.get("record_kind")
                .and_then(Value::as_str)
                .unwrap_or("published")
                != "published"
        }) {
            return Err(invalid_document(
                "pressure-scale reference variants must be published fits",
            ));
        }
        if record["eos"]["type"] != parent["eos"]["type"]
            || record["thermal"]["type"] != parent["thermal"]["type"]
            || record["temperature_ref"] != parent["temperature_ref"]
        {
            return Err(invalid_document(
                "pressure-scale reference variants must share the source model and temperature",
            ));
        }
        let fixed_parameters = |value: &Value| {
            let mut parameters: Vec<String> = value
                .as_array()
                .into_iter()
                .flatten()
                .filter_map(Value::as_str)
                .map(str::to_owned)
                .collect();
            parameters.sort_unstable();
            parameters
        };
        if fixed_parameters(&record["fixed_parameters"])
            != fixed_parameters(&parent["fixed_parameters"])
            || fixed_parameters(&record["thermal"]["fixed_parameters"])
                != fixed_parameters(&parent["thermal"]["fixed_parameters"])
        {
            return Err(invalid_document(
                "pressure-scale reference variants must share the source fit constraints",
            ));
        }
    }
    for (dataset_identifier, record_identifier) in dataset_record_links {
        if !identifiers.contains(record_identifier) {
            return Err(invalid_document(format!(
                "dataset {dataset_identifier:?} references unknown EOS record {record_identifier:?}"
            )));
        }
    }
    for (record_identifier, parent_identifier) in derived_record_links {
        if parent_identifier == record_identifier {
            return Err(invalid_document(format!(
                "EOS record {record_identifier:?} cannot derive from itself"
            )));
        }
        if !identifiers.contains(parent_identifier) {
            return Err(invalid_document(format!(
                "EOS record {record_identifier:?} derives from unknown EOS record {parent_identifier:?}"
            )));
        }
    }
    for (record_identifier, dataset_identifier) in fit_dataset_links {
        if !dataset_identifiers.contains(dataset_identifier) {
            return Err(invalid_document(format!(
                "EOS record {record_identifier:?} fit provenance references unknown dataset {dataset_identifier:?}"
            )));
        }
    }
    validate_dataset_pressure_metadata(document)
}

fn required_string(value: Option<String>, field: &str) -> Result<String, EosmatError> {
    match value {
        Some(value) => Ok(value),
        None => Err(EosmatError::InvalidDocument(format!("missing {field}"))),
    }
}

/// The units every legacy Dioptas format-2 file uses without stating them.
fn legacy_units() -> Value {
    serde_json::json!({
        "pressure": "GPa",
        "temperature": "K",
        "volume": "angstrom^3/conventional_unit_cell"
    })
}

fn validate_units(units: Option<&RawUnits>) -> Result<(), EosmatError> {
    let valid = units.is_some_and(|units| {
        units.pressure.as_deref() == Some("GPa")
            && units.temperature.as_deref() == Some("K")
            && units.volume.as_deref() == Some("angstrom^3/conventional_unit_cell")
    });
    if valid {
        Ok(())
    } else {
        Err(EosmatError::InvalidDocument(
            "canonical units must be GPa, K, and angstrom^3/conventional_unit_cell".to_owned(),
        ))
    }
}

fn slug(value: &str) -> String {
    let mut result = String::new();
    let mut separator = false;
    for character in value.chars().flat_map(char::to_lowercase) {
        if character.is_ascii_alphanumeric() {
            if separator && !result.is_empty() {
                result.push('_');
            }
            result.push(character);
            separator = false;
        } else {
            separator = true;
        }
    }
    if result.is_empty() {
        "unnamed".to_owned()
    } else {
        result
    }
}

fn record_from_value(
    document: Value,
    index: usize,
    formula_units_per_cell: Option<f64>,
    material_identifier: &str,
    represented_phase: &str,
    legacy: bool,
) -> Result<EosRecord, EosmatError> {
    let raw: RawRecord =
        serde_json::from_value(document.clone()).map_err(|error| EosmatError::InvalidRecord {
            identifier: format!("record_{}", index + 1),
            reason: error.to_string(),
        })?;
    let label = raw
        .label
        .clone()
        .unwrap_or_else(|| format!("EOS record {}", index + 1));
    let identifier = raw.identifier.clone().unwrap_or_else(|| slug(&label));
    if legacy
        && raw
            .thermal
            .as_ref()
            .is_some_and(|thermal| thermal.model_type.as_deref() == Some("AlphaKT"))
    {
        return Err(EosmatError::InvalidRecord {
            identifier,
            reason: LEGACY_ALPHA_KT_UNSUPPORTED.to_owned(),
        });
    }
    let result = build_record(
        &raw,
        identifier.clone(),
        label,
        document,
        formula_units_per_cell,
        material_identifier,
        represented_phase,
    );
    result.map_err(|reason| {
        let reason = if legacy {
            with_legacy_missing_parameter_note(&raw, reason)
        } else {
            reason
        };
        EosmatError::InvalidRecord { identifier, reason }
    })
}

/// Why a legacy Dioptas `AlphaKT` thermal component is refused.
const LEGACY_ALPHA_KT_UNSUPPORTED: &str = "legacy Dioptas thermal type \"AlphaKT\" is not \
     supported: Dioptas 0.10.0 evaluates it as an effective-pressure correction about a \
     fixed 298 K reference, P = P_eos(V; V0, K0 + dK_dT*dT, K0' + dK_prime_dT*dT) + \
     (alpha0 + d_alpha_dT*dT)*(K0 + dK_dT*dT)*dT with dT = T - 298 K, which Peritheos \
     does not implement; thermal_reference_state in current-format files is a different model";

/// Explain a parameter that a legacy Dioptas record omits.
///
/// Dioptas 0.10.0 fills some omitted model inputs from the material formula,
/// the lattice or a default value when it builds a phase (`jcpds_builder.py`
/// and `eos_phase.py` at the pinned commit). Peritheos does not apply those
/// application fallbacks, so the message names the value to state instead.
fn with_legacy_missing_parameter_note(raw: &RawRecord, reason: String) -> String {
    let missing = [("eos", raw.eos.as_ref()), ("thermal", raw.thermal.as_ref())]
        .into_iter()
        .find_map(|(role, component)| {
            let component = component?;
            let name = component.missing_parameter.borrow().clone()?;
            Some((role, name))
        });
    let Some((role, name)) = missing else {
        return reason;
    };
    let eos_type = raw.eos.as_ref().and_then(|c| c.model_type.as_deref());
    let thermal_type = raw.thermal.as_ref().and_then(|c| c.model_type.as_deref());
    let thermal_states_n = raw
        .thermal
        .as_ref()
        .is_some_and(|thermal| thermal.parameters.get("n").copied().flatten().is_some());
    let debye_or_einstein = matches!(
        thermal_type,
        Some("MieGruneisenDebye" | "MieGruneisenEinstein")
    );
    let dioptas = match (role, name.as_str()) {
        ("eos", "V0") => "derives V0 from the lattice parameters",
        ("eos", "n") if thermal_states_n => "uses the thermal component's n",
        ("eos", "n") => "counts the atoms of the material formula",
        ("eos", "Z") => "sums the atomic numbers of the material formula",
        ("thermal", "n")
            if matches!(
                thermal_type,
                Some("Sokolova2016" | "MultiOscillatorGruneisen")
            ) && eos_type != Some("Holzapfel") =>
        {
            "refuses Sokolova2016 without a Holzapfel reference and computes without \
             the thermal model"
        }
        ("thermal", "n") if debye_or_einstein => "counts the atoms of the material formula",
        ("thermal", "q") if debye_or_einstein => "uses q = 1.0",
        ("thermal", "Tr") if debye_or_einstein => "uses 298.15 K",
        _ => "may substitute its own value",
    };
    format!(
        "{reason}. For this legacy Dioptas record, Dioptas 0.10.0 {dioptas}; \
         Peritheos applies no Dioptas fallback, so state {role}.parameters.{name}"
    )
}

#[allow(clippy::too_many_lines)]
fn build_record(
    raw: &RawRecord,
    identifier: String,
    label: String,
    document: Value,
    formula_units_per_cell: Option<f64>,
    material_identifier: &str,
    represented_phase: &str,
) -> Result<EosRecord, String> {
    let reference_component = raw.eos.as_ref().ok_or("missing eos component")?;
    let reference_identifier = component_model_identifier(reference_component, false)?;
    let is_hugoniot = reference_identifier == "linear_us_up_hugoniot";
    let thermal_identifier = raw
        .thermal
        .as_ref()
        .map(|component| component_model_identifier(component, true))
        .transpose()?;
    let volume_scale = if let Some(scale) = raw
        .volume
        .as_ref()
        .and_then(|volume| volume.public_to_model_scale)
    {
        if !scale.is_finite() || scale <= 0.0 {
            return Err("volume.public_to_model_scale must be positive and finite".to_owned());
        }
        scale
    } else if thermal_identifier.is_some_and(is_molar_volume_model)
        || reference_identifier == "maltby_2024_published"
    {
        let formula_units = formula_units_per_cell.ok_or_else(|| {
            "formula_units_per_cell or volume.public_to_model_scale is required for molar-volume thermal EOS".to_owned()
        })?;
        if !formula_units.is_finite() || formula_units <= 0.0 {
            return Err("formula_units_per_cell must be positive and finite".to_owned());
        }
        CELL_ANGSTROM3_TO_FORMULA_MOLAR_J_PER_BAR / formula_units
    } else {
        1.0
    };

    let mut hugoniot_metadata = None;
    let eos = if is_hugoniot {
        if raw.equation_kind.as_deref() != Some("hugoniot") {
            return Err("a Hugoniot model requires equation_kind \"hugoniot\"".to_owned());
        }
        if raw.thermal.is_some() {
            return Err("a Hugoniot record cannot contain a thermal component".to_owned());
        }
        let loading_path = match raw.loading_path.as_deref() {
            Some("principal") => HugoniotLoadingPath::Principal,
            Some("precompressed") => HugoniotLoadingPath::Precompressed,
            _ => return Err("a Hugoniot record requires a supported loading_path".to_owned()),
        };
        let branch_kind = match raw.branch_kind.as_deref() {
            Some("untransformed") => HugoniotBranchKind::Untransformed,
            Some("transformed") => HugoniotBranchKind::Transformed,
            _ => return Err("a Hugoniot record requires a supported branch_kind".to_owned()),
        };
        let initial_state = raw
            .initial_state
            .as_ref()
            .ok_or("a Hugoniot record requires initial_state")?;
        let initial_phase = initial_state
            .phase
            .as_deref()
            .filter(|phase| !phase.trim().is_empty())
            .ok_or("initial_state.phase must be a non-empty string")?;
        let initial_material = initial_state
            .material_identifier
            .as_deref()
            .filter(|identifier| !identifier.is_empty())
            .ok_or("initial_state.material_identifier must be a non-empty string")?;
        if initial_state
            .eos_record_identifier
            .as_deref()
            .is_some_and(str::is_empty)
        {
            return Err("initial_state.eos_record_identifier must not be empty".to_owned());
        }
        if branch_kind == HugoniotBranchKind::Untransformed
            && (initial_phase != represented_phase || initial_material != material_identifier)
        {
            return Err(
                "an untransformed branch must reference the represented material and phase"
                    .to_owned(),
            );
        }
        if branch_kind == HugoniotBranchKind::Transformed
            && (initial_phase == represented_phase || initial_material == material_identifier)
        {
            return Err("a transformed branch requires a distinct precursor".to_owned());
        }
        let temperature = initial_state
            .temperature_k
            .ok_or("initial_state.temperature_k is required")?;
        if !temperature.is_finite() || temperature <= 0.0 {
            return Err("initial_state.temperature_k must be positive and finite".to_owned());
        }
        let initial_pressure = initial_state
            .pressure_gpa
            .ok_or("initial_state.pressure_gpa is required")?;
        if !initial_pressure.is_finite() {
            return Err("initial_state.pressure_gpa must be finite".to_owned());
        }
        let initial_density = initial_state
            .density_g_cm3
            .ok_or("initial_state.density_g_cm3 is required")?;
        if !initial_density.is_finite() || initial_density <= 0.0 {
            return Err("initial_state.density_g_cm3 must be positive and finite".to_owned());
        }
        let volume_basis = raw
            .volume_basis
            .as_ref()
            .ok_or("a Hugoniot record requires volume_basis")?;
        if volume_basis.kind.as_deref() != Some("formula_units") {
            return Err("volume_basis.kind must be \"formula_units\"".to_owned());
        }
        let basis_formula_units = volume_basis
            .formula_units
            .ok_or("volume_basis.formula_units is required")?;
        if !basis_formula_units.is_finite() || basis_formula_units <= 0.0 {
            return Err("volume_basis.formula_units must be positive and finite".to_owned());
        }
        let material_formula_units = formula_units_per_cell
            .ok_or("formula_units_per_cell is required when a material has a Hugoniot record")?;
        if !nearly_equal(basis_formula_units, material_formula_units) {
            return Err("volume_basis.formula_units must match formula_units_per_cell".to_owned());
        }
        let molar_mass = volume_basis
            .molar_mass_g_mol
            .ok_or("volume_basis.molar_mass_g_mol is required")?;
        if !molar_mass.is_finite() || molar_mass <= 0.0 {
            return Err("volume_basis.molar_mass_g_mol must be positive and finite".to_owned());
        }
        if raw
            .temperature_ref
            .is_some_and(|reference| !nearly_equal(reference, temperature))
        {
            return Err(
                "temperature_ref must match initial_state.temperature_k for a Hugoniot record"
                    .to_owned(),
            );
        }
        let model = build_hugoniot(reference_component, volume_scale)?;
        reject_unused_parameters(reference_component)?;
        if !nearly_equal(initial_pressure, model.initial_pressure()) {
            return Err("initial_state.pressure_gpa must match eos.parameters.P0".to_owned());
        }
        if !nearly_equal(initial_density, model.initial_density()) {
            return Err("initial_state.density_g_cm3 must match eos.parameters.rho0".to_owned());
        }
        let public_v0 = model.reference_volume() / volume_scale;
        let expected_density =
            basis_formula_units * molar_mass / (6.022_140_76e23 * public_v0 * 1.0e-24);
        if (initial_density - expected_density).abs()
            > HUGONIOT_MASS_BASIS_RELATIVE_TOLERANCE
                * initial_density.abs().max(expected_density.abs())
        {
            return Err(
                "V0, rho0, formula_units, and molar_mass_g_mol must share a mass basis".to_owned(),
            );
        }
        if loading_path == HugoniotLoadingPath::Precompressed && initial_pressure <= 0.0 {
            return Err("a precompressed Hugoniot requires positive P0".to_owned());
        }
        let domain = raw
            .branch_domain
            .as_ref()
            .ok_or("a Hugoniot record requires branch_domain")?;
        let velocity_range = domain
            .particle_velocity_km_s
            .ok_or("branch_domain.particle_velocity_km_s is required")?;
        if velocity_range[0] < 0.0
            || !velocity_range[0].is_finite()
            || !velocity_range[1].is_finite()
            || velocity_range[0] > velocity_range[1]
        {
            return Err(
                "branch-domain particle velocities must be finite, non-negative, and ordered"
                    .to_owned(),
            );
        }
        let domain_kind = match domain.kind.as_deref() {
            Some("phase_stability") => HugoniotDomainKind::PhaseStability,
            Some("experimental_coverage") => HugoniotDomainKind::ExperimentalCoverage,
            Some("recommended") => HugoniotDomainKind::Recommended,
            _ => return Err("branch_domain.kind is invalid".to_owned()),
        };
        let boundary_status = match domain.boundary_status.as_deref() {
            Some("reported_exactly") => HugoniotBoundaryStatus::ReportedExactly,
            Some("reported_qualitatively") => HugoniotBoundaryStatus::ReportedQualitatively,
            Some("inferred") => HugoniotBoundaryStatus::Inferred,
            _ => return Err("branch_domain.boundary_status is invalid".to_owned()),
        };
        hugoniot_metadata = Some(HugoniotRecordMetadata {
            loading_path,
            branch_kind,
            initial_state: HugoniotInitialState {
                phase: initial_phase.to_owned(),
                material_identifier: initial_material.to_owned(),
                eos_record_identifier: initial_state.eos_record_identifier.clone(),
                temperature_k: temperature,
                pressure_gpa: initial_pressure,
                density_g_cm3: initial_density,
            },
            volume_basis: HugoniotVolumeBasis {
                formula_units: basis_formula_units,
                molar_mass_g_mol: molar_mass,
            },
            branch_domain: HugoniotBranchDomain {
                particle_velocity_km_s: velocity_range,
                kind: domain_kind,
                boundary_status,
                notes: domain.notes.clone(),
            },
        });
        LoadedEos::Hugoniot(model)
    } else if reference_identifier == "maltby_2024_published" {
        if raw.equation_kind.as_deref() != Some("thermal")
            || raw.thermal.is_some()
            || raw.temperature_ref != Some(300.0)
        {
            return Err("Maltby2024 requires equation_kind thermal, temperature_ref 300, and no separate thermal component".to_owned());
        }
        if reference_component.parameters.len() != 1 {
            return Err(
                "Maltby2024 accepts only shell_cutoff_squared; published coefficients are fixed"
                    .to_owned(),
            );
        }
        let cutoff = reference_component
            .parameters
            .get("shell_cutoff_squared")
            .copied()
            .flatten()
            .ok_or("Maltby2024 requires shell_cutoff_squared")?;
        let cutoff = (1_u32..=256)
            .find(|n| f64::from(*n).to_bits() == cutoff.to_bits())
            .ok_or("shell_cutoff_squared must be an integer in [1, 256]")?;
        LoadedEos::Maltby2024(Maltby2024Published::new(cutoff).map_err(|e| e.to_string())?)
    } else {
        let expected_kind = if raw.thermal.is_some() {
            "thermal"
        } else {
            "isothermal"
        };
        if raw
            .equation_kind
            .as_deref()
            .is_some_and(|kind| kind != expected_kind)
        {
            return Err(format!(
                "equation_kind must be {expected_kind:?} for this record"
            ));
        }
        let reference = build_isothermal(reference_component, volume_scale)?;
        reject_unused_parameters(reference_component)?;
        match raw.thermal.as_ref() {
            None => LoadedEos::Isothermal(reference),
            Some(thermal) => {
                let model = build_thermal(thermal, reference)?;
                reject_unused_parameters(thermal)?;
                LoadedEos::Thermal(model)
            }
        }
    };
    if document.get("temperature_ref").is_some_and(Value::is_null) {
        return Err("temperature_ref must be a number; omit it to use the default".to_owned());
    }
    let reference_temperature = raw.temperature_ref.unwrap_or_else(|| match &eos {
        LoadedEos::Isothermal(_) | LoadedEos::Maltby2024(_) => 300.0,
        LoadedEos::Thermal(model) => model.reference_temperature(),
        LoadedEos::Hugoniot(_) => raw
            .initial_state
            .as_ref()
            .and_then(|state| state.temperature_k)
            .unwrap_or(300.0),
    });
    if !reference_temperature.is_finite()
        || reference_temperature < 0.0
        || (reference_temperature == 0.0 && !matches!(eos, LoadedEos::Isothermal(_)))
    {
        return Err(
            "temperature_ref must be positive and finite, except for a static 0 K isothermal record"
                .to_owned(),
        );
    }
    let default_category = if is_hugoniot {
        "hugoniot"
    } else {
        "equilibrium"
    };
    if raw
        .default_for
        .as_deref()
        .is_some_and(|category| category != default_category)
    {
        return Err("default_for does not match equation_kind".to_owned());
    }

    Ok(EosRecord {
        identifier,
        label,
        is_default: raw.default || raw.default_for.as_deref() == Some(default_category),
        eos,
        hugoniot: hugoniot_metadata,
        reference_temperature,
        document,
        volume_scale,
        headline: audit::Headline::default(),
    })
}

fn nearly_equal(left: f64, right: f64) -> bool {
    (left - right).abs() <= 1.0e-12 * left.abs().max(right.abs()).max(1.0)
}

fn is_molar_volume_model(model: &str) -> bool {
    matches!(
        model,
        "debye_tabulated_thermal_pressure"
            | "asymptotic_debye_tabulated_pressure"
            | "debye_quadratic_thermal_pressure"
            | "debye_anharmonic_helmholtz"
            | "mie_gruneisen_debye"
            | "q_compromise_debye"
            | "variable_q_mie_gruneisen_debye"
            | "mie_gruneisen_einstein"
            | "asymptotic_power_law_mie_gruneisen_debye"
            | "asymptotic_power_law_mie_gruneisen_debye_excess"
            | "double_debye_helmholtz"
            | "double_debye_log_moment_helmholtz"
            | "dewaele_2006"
            | "dorogokupets_oganov_2007"
            | "multi_oscillator_gruneisen_thermal_pressure"
            | "thermal_modified_tait"
            | "holland_powell_thermal_pressure"
    )
}

/// Name a component in an error message by what its file states: the model
/// identifier, or else the type, as legacy Dioptas files give only a type.
fn component_name(component: &RawComponent) -> String {
    match (component.model.as_deref(), component.model_type.as_deref()) {
        (Some(model), _) => format!("model {model:?}"),
        (None, Some(model_type)) => format!("type {model_type:?}"),
        (None, None) => "component without type or model".to_owned(),
    }
}

/// Read a required parameter of the `role` (`eos` or `thermal`) component.
fn parameter(component: &RawComponent, role: &str, name: &str) -> Result<f64, String> {
    if component.parameters.get(name).is_some_and(Option::is_none) {
        return Err(format!(
            "{role} {} parameter {name} must be a number, not null",
            component_name(component)
        ));
    }
    optional_parameter(component, name).ok_or_else(|| {
        *component.missing_parameter.borrow_mut() = Some(name.to_owned());
        format!(
            "{role} {} requires parameter {name}, which the record does not state",
            component_name(component)
        )
    })
}

/// Read an optional parameter and record that the model takes it.
fn optional_parameter(component: &RawComponent, name: &str) -> Option<f64> {
    component
        .read_parameters
        .borrow_mut()
        .insert(name.to_owned());
    component.parameters.get(name).copied().flatten()
}

/// Reject parameters that the model builder did not read.
///
/// A parameter the selected model does not take would otherwise be silently
/// ignored, for example a `K0_double_prime` given to `BM3`. The Python reader
/// rejects such a record, and so does this one.
fn reject_unused_parameters(component: &RawComponent) -> Result<(), String> {
    let read = component.read_parameters.borrow();
    let mut unused: Vec<&str> = component
        .parameters
        .keys()
        .map(String::as_str)
        .filter(|name| !read.contains(*name))
        .collect();
    if unused.is_empty() {
        return Ok(());
    }
    unused.sort_unstable();
    let taken: Vec<&str> = read.iter().map(String::as_str).collect();
    Err(format!(
        "{} does not take parameter(s) {}; it takes {}",
        component_name(component),
        unused.join(", "),
        taken.join(", ")
    ))
}

fn component_model_identifier(component: &RawComponent, thermal: bool) -> Result<&str, String> {
    if let Some(model) = component.model.as_deref() {
        return Ok(model);
    }
    let model_type = component
        .model_type
        .as_deref()
        .ok_or("equation component is missing type and model")?;
    let identifier = if thermal {
        match model_type {
            "Baonza" => "baonza",
            "DensityPolynomial3" => "density_polynomial_3",
            "AlphaKT" => "thermal_reference_state",
            "AsymptoticPowerLawMieGruneisenDebye" => "asymptotic_power_law_mie_gruneisen_debye",
            "VariableQMieGruneisenDebye" => "variable_q_mie_gruneisen_debye",
            "AsymptoticPowerLawMieGruneisenDebyeExcess" => {
                "asymptotic_power_law_mie_gruneisen_debye_excess"
            }
            "DebyeTabulatedThermalPressure" => "debye_tabulated_thermal_pressure",
            "AsymptoticDebyeTabulatedPressure" => "asymptotic_debye_tabulated_pressure",
            "DoubleDebyeHelmholtz" => "double_debye_helmholtz",
            "DoubleDebyeLogMomentHelmholtz" => "double_debye_log_moment_helmholtz",
            "Dewaele2006" => "dewaele_2006",
            "DorogokupetsOganov2007" => "dorogokupets_oganov_2007",
            "LinearThermalPressure" => "linear_thermal_pressure",
            "QCompromiseDebye" => "q_compromise_debye",
            "DebyeQuadraticThermalPressure" => "debye_quadratic_thermal_pressure",
            "DebyeAnharmonicHelmholtz" => "debye_anharmonic_helmholtz",
            "LogVolumeThermalPressure" => "log_volume_thermal_pressure",
            "SecondOrderTaylorThermalPressure" => "second_order_taylor_thermal_pressure",
            "SoundVelocityDebyeHelmholtz" => "sound_velocity_debye_helmholtz",
            "MieGruneisenDebye" => "mie_gruneisen_debye",
            "MieGruneisenEinstein" => "mie_gruneisen_einstein",
            "MultiOscillatorGruneisen" | "Sokolova2016" => {
                "multi_oscillator_gruneisen_thermal_pressure"
            }
            "ThermalModifiedTait" => "thermal_modified_tait",
            "HollandPowellThermalPressure" => "holland_powell_thermal_pressure",
            _ => return Err(format!("unknown thermal type {model_type:?}")),
        }
    } else {
        match model_type {
            "Maltby2024" => "maltby_2024_published",
            "Baonza" => "baonza",
            "DensityPolynomial3" => "density_polynomial_3",
            "BM2" => "birch_murnaghan_2",
            "BM2Reference" => "birch_murnaghan_2_reference",
            "BM3" => "birch_murnaghan_3",
            "BM4" => "birch_murnaghan_4",
            "Holzapfel" => "holzapfel",
            "ModifiedTait" => "modified_tait",
            "Murnaghan" => "murnaghan",
            "SecondOrderMurnaghan" => "second_order_murnaghan",
            "OddInversePower" => "odd_inverse_power",
            "Morse3" => "morse_3",
            "NaturalStrain2" => "natural_strain_2",
            "NaturalStrain3" => "natural_strain_3",
            "NaturalStrain4" => "natural_strain_4",
            "RydbergStacey" => "rydberg_stacey",
            "SunMorse3" => "sun_morse_3",
            "SunMorse4" => "sun_morse_4",
            "Vinet" => "vinet",
            "Vinet3" => "vinet_3",
            "LinearUsUpHugoniot" => "linear_us_up_hugoniot",
            _ => return Err(format!("unknown isothermal type {model_type:?}")),
        }
    };
    Ok(identifier)
}

fn build_hugoniot(component: &RawComponent, volume_scale: f64) -> Result<HugoniotModel, String> {
    let model = component_model_identifier(component, false)?;
    let p = |name| parameter(component, "eos", name);
    match model {
        "linear_us_up_hugoniot" => {
            check_type(component, "LinearUsUpHugoniot")?;
            LinearUsUpHugoniot::new(
                p("V0")? * volume_scale,
                p("rho0")?,
                p("c0")?,
                p("s")?,
                p("P0")?,
            )
            .map(HugoniotModel::LinearUsUp)
            .map_err(|error| error.to_string())
        }
        _ => Err(format!("unknown Hugoniot model {model:?}")),
    }
}

fn build_isothermal(
    component: &RawComponent,
    volume_scale: f64,
) -> Result<IsothermalModel, String> {
    let model = component_model_identifier(component, false)?;
    let p = |name| parameter(component, "eos", name);
    let v0 = p("V0")? * volume_scale;
    let built = match model {
        "density_polynomial_3" => {
            check_type(component, "DensityPolynomial3")?;
            DensityPolynomial3::new(v0, p("rho0")?, p("c0")?, p("c1")?, p("c2")?, p("c3")?)
                .map(IsothermalModel::DensityPolynomial3)
        }

        "baonza" => {
            check_type(component, "Baonza")?;
            Baonza::new(v0, p("K0")?, p("K0_prime")?).map(IsothermalModel::Baonza)
        }
        "birch_murnaghan_2" => {
            check_type(component, "BM2")?;
            BM2::new(v0, p("K0")?).map(IsothermalModel::BM2)
        }
        "birch_murnaghan_2_reference" => {
            check_type(component, "BM2Reference")?;
            BM2Reference::new(v0, p("K0")?, p("P0")?).map(IsothermalModel::BM2Reference)
        }
        "birch_murnaghan_3" => {
            check_type(component, "BM3")?;
            BM3::new(v0, p("K0")?, p("K0_prime")?).map(IsothermalModel::BM3)
        }
        "birch_murnaghan_4" => {
            check_type(component, "BM4")?;
            BM4::new(v0, p("K0")?, p("K0_prime")?, p("K0_double_prime")?).map(IsothermalModel::BM4)
        }
        "holzapfel" => {
            check_type(component, "Holzapfel")?;
            Holzapfel::new(v0, p("K0")?, p("K0_prime")?, p("n")?, p("Z")?)
                .map(IsothermalModel::Holzapfel)
        }
        "modified_tait" => {
            check_type(component, "ModifiedTait")?;
            ModifiedTait::new(v0, p("K0")?, p("K0_prime")?, p("K0_double_prime")?)
                .map(IsothermalModel::ModifiedTait)
        }
        "odd_inverse_power" => {
            check_type(component, "OddInversePower")?;
            OddInversePower::new(v0, p("C3")?, p("C5")?, p("C7")?, p("C9")?)
                .map(IsothermalModel::OddInversePower)
        }
        "murnaghan" => {
            check_type(component, "Murnaghan")?;
            Murnaghan::new(v0, p("K0")?, p("K0_prime")?).map(IsothermalModel::Murnaghan)
        }
        "second_order_murnaghan" => {
            check_type(component, "SecondOrderMurnaghan")?;
            SecondOrderMurnaghan::new(
                v0,
                p("K0")?,
                p("K0_prime")?,
                p("K0_double_prime")?,
                p("P0")?,
            )
            .map(IsothermalModel::SecondOrderMurnaghan)
        }
        "morse_3" => {
            check_type(component, "Morse3")?;
            Morse3::new(v0, p("K0")?, p("K0_prime")?).map(IsothermalModel::Morse3)
        }
        "natural_strain_2" => {
            check_type(component, "NaturalStrain2")?;
            NaturalStrain2::new(v0, p("K0")?).map(IsothermalModel::NaturalStrain2)
        }
        "natural_strain_3" => {
            check_type(component, "NaturalStrain3")?;
            NaturalStrain3::new(v0, p("K0")?, p("K0_prime")?).map(IsothermalModel::NaturalStrain3)
        }
        "natural_strain_4" => {
            check_type(component, "NaturalStrain4")?;
            NaturalStrain4::new(v0, p("K0")?, p("K0_prime")?, p("K0_double_prime")?)
                .map(IsothermalModel::NaturalStrain4)
        }
        "rydberg_stacey" => {
            check_type(component, "RydbergStacey")?;
            RydbergStacey::new(v0, p("K0")?, p("K0_prime")?, p("K_infinity_prime")?)
                .map(IsothermalModel::RydbergStacey)
        }
        "sun_morse_3" => {
            check_type(component, "SunMorse3")?;
            SunMorse3::new(v0, p("K0")?, p("K0_prime")?).map(IsothermalModel::SunMorse3)
        }
        "sun_morse_4" => {
            check_type(component, "SunMorse4")?;
            SunMorse4::new(v0, p("K0")?, p("K0_prime")?).map(IsothermalModel::SunMorse4)
        }
        "vinet" => {
            check_type(component, "Vinet")?;
            Vinet::new(v0, p("K0")?, p("K0_prime")?).map(IsothermalModel::Vinet)
        }
        "vinet_3" => {
            check_type(component, "Vinet3")?;
            Vinet3::new(v0, p("K0")?, p("eta")?, p("beta")?, p("psi")?).map(IsothermalModel::Vinet3)
        }
        _ => return Err(format!("unknown isothermal model {model:?}")),
    };
    built.map_err(|error| error.to_string())
}

fn check_type(component: &RawComponent, expected: &str) -> Result<(), String> {
    match component.model_type.as_deref() {
        Some(actual) if actual == expected => Ok(()),
        Some(actual) => Err(format!(
            "{} requires type {expected:?}, found {actual:?}",
            component_name(component)
        )),
        None => Err(format!("{} is missing type", component_name(component))),
    }
}

fn configuration<'a>(component: &'a RawComponent, name: &str) -> Option<&'a str> {
    match name {
        "debye_temperature_law" => component.debye_temperature_law.as_deref(),
        "thermal_pressure_reference" => component.thermal_pressure_reference.as_deref(),
        "zero_point_pressure" => component.zero_point_pressure.as_deref(),
        "thermal_expansion_law" => component.thermal_expansion_law.as_deref(),
        "reference_volume_law" => component.reference_volume_law.as_deref(),
        "bulk_modulus_law" => component.bulk_modulus_law.as_deref(),
        _ => None,
    }
    .or_else(|| component.configuration.get(name).and_then(Value::as_str))
}

#[allow(clippy::too_many_lines)]
fn build_thermal(
    component: &RawComponent,
    reference: IsothermalModel,
) -> Result<ThermalModel, String> {
    if let Some((name, _)) = component
        .parameters
        .iter()
        .find(|(name, value)| value.is_none() && name.as_str() != "Tr")
    {
        return Err(format!(
            "thermal {} parameter {name} must be a finite number",
            component_name(component)
        ));
    }
    let model = component_model_identifier(component, true)?;
    if component.parameters.contains_key("dKprime_dT") && model != "thermal_reference_state" {
        return Err("dKprime_dT requires AlphaKT / thermal_reference_state".to_owned());
    }
    if let Some(zero_point) = configuration(component, "zero_point_pressure") {
        if !matches!(zero_point, "included" | "omitted")
            || (zero_point == "included"
                && (model != "dewaele_2006"
                    || configuration(component, "thermal_pressure_reference")
                        != Some("absolute_zero")))
        {
            return Err(
                "zero_point_pressure inclusion requires Dewaele2006 absolute_zero".to_owned(),
            );
        }
    }
    let p = |name| parameter(component, "thermal", name);
    let built = match model {
        "double_debye_helmholtz" => {
            check_type(component, "DoubleDebyeHelmholtz")?;
            let mut model = DoubleDebyeHelmholtz::new(
                reference,
                p("Vp")?,
                p("theta_a0")?,
                p("a_a")?,
                p("b_a")?,
                p("theta_b0")?,
                p("a_b")?,
                p("b_b")?,
                p("theta_1_0")?,
                p("a_1")?,
                p("b_1")?,
                p("n")?,
                p("alpha0")?,
                p("Ve")?,
                p("kappa")?,
                p("phi0")?,
            )
            .map_err(|error| error.to_string())?;
            if let Some(tr) = optional_parameter(component, "Tr") {
                model = model
                    .with_reference_temperature(tr)
                    .map_err(|error| error.to_string())?;
            }
            Ok(ThermalModel::DoubleDebyeHelmholtz(model))
        }
        "double_debye_log_moment_helmholtz" => {
            check_type(component, "DoubleDebyeLogMomentHelmholtz")?;
            let mut model = DoubleDebyeLogMomentHelmholtz::new(
                reference,
                p("Vp")?,
                p("theta_a0")?,
                p("a_a")?,
                p("b_a")?,
                p("theta_b0")?,
                p("a_b")?,
                p("b_b")?,
                p("theta_0_0")?,
                p("a_0")?,
                p("b_0")?,
                p("n")?,
                p("anharmonic_a")?,
                p("phi0")?,
            )
            .map_err(|error| error.to_string())?;
            if let Some(tr) = optional_parameter(component, "Tr") {
                model = model
                    .with_reference_temperature(tr)
                    .map_err(|error| error.to_string())?;
            }
            Ok(ThermalModel::DoubleDebyeLogMomentHelmholtz(model))
        }
        "dewaele_2006" => {
            check_type(component, "Dewaele2006")?;
            let baseline = match configuration(component, "thermal_pressure_reference")
                .unwrap_or("reference_temperature")
            {
                "reference_temperature" => ThermalPressureReference::ReferenceTemperature,
                "absolute_zero" => ThermalPressureReference::AbsoluteZero,
                value => {
                    return Err(format!(
                        "unknown Dewaele2006 thermal_pressure_reference {value:?}"
                    ))
                }
            };
            let include_zero_point =
                match configuration(component, "zero_point_pressure").unwrap_or("omitted") {
                    "included" => true,
                    "omitted" => false,
                    value => return Err(format!("unknown zero_point_pressure {value:?}")),
                };
            Dewaele2006::new(
                reference,
                p("Tr")?,
                p("theta0")?,
                p("gamma0")?,
                p("gamma_inf")?,
                p("beta")?,
                p("anharmonic_a")?,
                p("anharmonic_m")?,
                p("electronic_e")?,
                p("electronic_g")?,
                p("n")?,
            )
            .and_then(|model| model.with_thermal_pressure_reference(baseline))
            .and_then(|model| model.with_zero_point_pressure(include_zero_point))
            .map(ThermalModel::Dewaele2006)
        }
        "dorogokupets_oganov_2007" => {
            check_type(component, "DorogokupetsOganov2007")?;
            let parameters = DorogokupetsOganov2007Parameters {
                tr: p("Tr")?,
                theta_b1: p("theta_B1")?,
                d_b1: p("d_B1")?,
                m_b1: p("m_B1")?,
                theta_b2: p("theta_B2")?,
                d_b2: p("d_B2")?,
                m_b2: p("m_B2")?,
                theta_e1: p("theta_E1")?,
                m_e1: p("m_E1")?,
                theta_e2: p("theta_E2")?,
                m_e2: p("m_E2")?,
                gamma0: p("gamma0")?,
                gamma_inf: p("gamma_inf")?,
                beta: p("beta")?,
                anharmonic_a: p("anharmonic_a")?,
                anharmonic_m: p("anharmonic_m")?,
                electronic_e: p("electronic_e")?,
                electronic_g: p("electronic_g")?,
                defect_h: p("defect_H")?,
                defect_s: p("defect_S")?,
            };
            DorogokupetsOganov2007::new(reference, parameters, p("n")?)
                .map(ThermalModel::DorogokupetsOganov2007)
        }
        "q_compromise_debye" => {
            check_type(component, "QCompromiseDebye")?;
            QCompromiseDebye::new(reference, p("Tr")?, p("theta0")?, p("gamma0")?, p("n")?)
                .map(ThermalModel::QCompromiseDebye)
        }
        "linear_thermal_pressure" => {
            check_type(component, "LinearThermalPressure")?;
            LinearThermalPressure::new(reference, p("Tr")?, p("alpha_KT")?)
                .map(ThermalModel::LinearThermalPressure)
        }
        "debye_anharmonic_helmholtz" => {
            check_type(component, "DebyeAnharmonicHelmholtz")?;
            DebyeAnharmonicHelmholtz::new(
                reference,
                p("Tr")?,
                p("theta0")?,
                p("gamma0")?,
                p("q")?,
                p("b1")?,
                p("b2")?,
                p("b3")?,
            )
            .map(ThermalModel::DebyeAnharmonicHelmholtz)
        }
        "debye_quadratic_thermal_pressure" => {
            check_type(component, "DebyeQuadraticThermalPressure")?;
            DebyeQuadraticThermalPressure::new(
                reference,
                p("Tr")?,
                p("theta0")?,
                p("gamma0")?,
                p("q")?,
                p("n")?,
                p("A")?,
                p("m")?,
            )
            .map(ThermalModel::DebyeQuadraticThermalPressure)
        }
        "log_volume_thermal_pressure" => {
            check_type(component, "LogVolumeThermalPressure")?;
            LogVolumeThermalPressure::new(reference, p("Tr")?, p("alpha_KT_ref")?, p("dK_dT_V")?)
                .map(ThermalModel::LogVolumeThermalPressure)
        }
        "second_order_taylor_thermal_pressure" => {
            check_type(component, "SecondOrderTaylorThermalPressure")?;
            SecondOrderTaylorThermalPressure::new(
                reference,
                p("Tr")?,
                p("eta0")?,
                p("c0")?,
                p("c1")?,
                p("c2")?,
                p("c3")?,
                p("c4")?,
                p("c5")?,
            )
            .map(ThermalModel::SecondOrderTaylorThermalPressure)
        }
        "thermal_reference_state" => {
            check_type(component, "AlphaKT")?;
            let expansion_law = match configuration(component, "thermal_expansion_law")
                .unwrap_or("constant")
            {
                "constant" => ThermalExpansionLaw::Constant,
                "linear_temperature" => ThermalExpansionLaw::LinearTemperature,
                "linear_reference_temperature" => ThermalExpansionLaw::LinearReferenceTemperature,
                value => return Err(format!("unknown thermal_expansion_law {value:?}")),
            };
            let volume_law = match configuration(component, "reference_volume_law")
                .unwrap_or("integrated_expansivity")
            {
                "integrated_expansivity" => ReferenceVolumeLaw::IntegratedExpansivity,
                "linear_temperature" => ReferenceVolumeLaw::LinearTemperature,
                "berman" => ReferenceVolumeLaw::Berman,
                value => return Err(format!("unknown reference_volume_law {value:?}")),
            };
            ThermalReferenceState::new(
                reference,
                p("Tr")?,
                p("alpha0")?,
                p("dK_dT")?,
                optional_parameter(component, "alpha1").unwrap_or(0.0),
                expansion_law,
                volume_law,
            )
            .and_then(|model| {
                let beta = |name| optional_parameter(component, name).unwrap_or(0.0);
                let coefficients = match configuration(component, "bulk_modulus_law")
                    .unwrap_or("linear_temperature")
                {
                    "reciprocal_cubic" => Some([beta("beta1"), beta("beta2"), beta("beta3")]),
                    "linear_temperature"
                        if beta("beta1") == 0.0 && beta("beta2") == 0.0 && beta("beta3") == 0.0 =>
                    {
                        None
                    }
                    _ => {
                        return Err(EosError::InvalidParameter {
                            name: "bulk_modulus_law",
                            reason: "invalid law or unused beta coefficients",
                        })
                    }
                };
                model
                    .with_temperature_laws(coefficients, beta("kprime_log_coefficient"))?
                    .with_linear_pressure_derivative(beta("dKprime_dT"))
            })
            .map(ThermalModel::ThermalReferenceState)
        }
        "debye_tabulated_thermal_pressure" | "asymptotic_debye_tabulated_pressure" => {
            if configuration(component, "interpolation") != Some("linear") {
                return Err("tabulated pressure requires explicit linear interpolation".to_owned());
            }
            let array = |name: &str| -> Result<Vec<f64>, String> {
                component
                    .configuration
                    .get(name)
                    .and_then(Value::as_array)
                    .ok_or_else(|| format!("missing table array {name}"))?
                    .iter()
                    .map(|v| {
                        v.as_f64()
                            .ok_or_else(|| format!("non-numeric table entry {name}"))
                    })
                    .collect()
            };
            let electronic = PressureTable::new(
                array("electronic_temperature_k")?,
                array("electronic_pressure_gpa")?,
                true,
            )
            .map_err(|e| e.to_string())?;
            if model == "debye_tabulated_thermal_pressure" {
                check_type(component, "DebyeTabulatedThermalPressure")?;
                let debye = MieGruneisenDebye::new(
                    reference,
                    p("Tr")?,
                    p("theta0")?,
                    p("gamma0")?,
                    p("q")?,
                    p("n")?,
                )
                .map_err(|e| e.to_string())?;
                DebyeTabulatedThermalPressure::new(debye, electronic)
                    .map(ThermalModel::DebyeTabulatedThermalPressure)
            } else {
                check_type(component, "AsymptoticDebyeTabulatedPressure")?;
                let range = |name: &str| -> Result<[f64; 2], String> {
                    array(name)?
                        .try_into()
                        .map_err(|_| format!("{name} requires two bounds"))
                };
                let residual = PressureTable::new(
                    array("residual_temperature_k")?,
                    array("residual_pressure_gpa")?,
                    false,
                )
                .map_err(|e| e.to_string())?;
                AsymptoticDebyeTabulatedPressure::new(
                    reference,
                    p("Tr")?,
                    p("theta0")?,
                    p("gamma0")?,
                    p("a")?,
                    p("b")?,
                    p("n")?,
                    p("cold_volume_ratio")?,
                    electronic,
                    residual,
                    range("volume_ratio_range")?,
                    range("temperature_range_k")?,
                )
                .map(ThermalModel::AsymptoticDebyeTabulatedPressure)
            }
        }
        "mie_gruneisen_debye" => {
            check_type(component, "MieGruneisenDebye")?;
            let law = match configuration(component, "debye_temperature_law")
                .unwrap_or("integrated_gruneisen")
            {
                "integrated_gruneisen" => DebyeTemperatureLaw::IntegratedGruneisen,
                "variable_exponent" => DebyeTemperatureLaw::VariableExponent,
                value => return Err(format!("unknown debye_temperature_law {value:?}")),
            };
            let pressure_reference = match configuration(component, "thermal_pressure_reference")
                .unwrap_or("reference_temperature")
            {
                "reference_temperature" => ThermalPressureReference::ReferenceTemperature,
                "reference_isentrope" => ThermalPressureReference::ReferenceIsentrope,
                "absolute_zero" => ThermalPressureReference::AbsoluteZero,
                value => return Err(format!("unknown thermal_pressure_reference {value:?}")),
            };
            MieGruneisenDebye::new_with_heat_capacity(
                reference,
                p("Tr")?,
                p("theta0")?,
                p("gamma0")?,
                p("q")?,
                p("n")?,
                optional_parameter(component, "Cvmax"),
                law,
                pressure_reference,
            )
            .map(ThermalModel::MieGruneisenDebye)
        }
        "mie_gruneisen_einstein" => {
            check_type(component, "MieGruneisenEinstein")?;
            MieGruneisenEinstein::new(
                reference,
                p("Tr")?,
                p("theta0")?,
                p("gamma0")?,
                p("q")?,
                p("n")?,
            )
            .map(ThermalModel::MieGruneisenEinstein)
        }
        "asymptotic_power_law_mie_gruneisen_debye" => {
            check_type(component, "AsymptoticPowerLawMieGruneisenDebye")?;
            AsymptoticPowerLawMieGruneisenDebye::new(
                reference,
                p("Tr")?,
                p("theta0")?,
                p("gamma0")?,
                p("a")?,
                p("b")?,
                p("n")?,
            )
            .map(ThermalModel::AsymptoticPowerLawMieGruneisenDebye)
        }
        "variable_q_mie_gruneisen_debye" => {
            check_type(component, "VariableQMieGruneisenDebye")?;
            VariableQMieGruneisenDebye::new(
                reference,
                p("Tr")?,
                p("theta0")?,
                p("gamma0")?,
                p("q0")?,
                p("q1")?,
                p("n")?,
            )
            .map(ThermalModel::VariableQMieGruneisenDebye)
        }
        "asymptotic_power_law_mie_gruneisen_debye_excess" => {
            check_type(component, "AsymptoticPowerLawMieGruneisenDebyeExcess")?;
            let beta0 = p("beta0")?;
            let m = p("m")?;
            AsymptoticPowerLawMieGruneisenDebye::new(
                reference,
                p("Tr")?,
                p("theta0")?,
                p("gamma0")?,
                p("a")?,
                p("b")?,
                p("n")?,
            )
            .and_then(|debye| AsymptoticPowerLawMieGruneisenDebyeExcess::new(debye, beta0, m))
            .map(ThermalModel::AsymptoticPowerLawMieGruneisenDebyeExcess)
        }
        "multi_oscillator_gruneisen_thermal_pressure" => {
            let model_type = component
                .model_type
                .as_deref()
                .ok_or("thermal model is missing type")?;
            if !matches!(model_type, "MultiOscillatorGruneisen" | "Sokolova2016") {
                return Err(format!(
                    "model {model:?} requires type \"MultiOscillatorGruneisen\" or \"Sokolova2016\", found {model_type:?}"
                ));
            }
            let parameters = SokolovaParameters {
                tr: p("Tr")?,
                qe1o: p("QE1o")?,
                me1: p("mE1")?,
                qe2o: p("QE2o")?,
                me2: p("mE2")?,
                delta: p("delta")?,
                t: p("t")?,
                a_0: p("a_0")?,
                m: p("m")?,
                g: p("g")?,
                e_0: p("e_0")?,
                beta: optional_parameter(component, "beta").unwrap_or(0.0),
                qbo: optional_parameter(component, "QBo").unwrap_or(1.0),
                d: optional_parameter(component, "d").unwrap_or(1.0),
                mb: optional_parameter(component, "mb").unwrap_or(0.0),
                qb1o: optional_parameter(component, "QB1o").unwrap_or(1.0),
                d1: optional_parameter(component, "d1").unwrap_or(1.0),
                mb1: optional_parameter(component, "mb1").unwrap_or(0.0),
            };
            // Without a thermal n, the atom count is the Holzapfel reference's
            // n, as in the Python model and `MultiOscillatorGruneisen::new`.
            let n = match (optional_parameter(component, "n"), &reference) {
                (Some(n), _) => n,
                (None, IsothermalModel::Holzapfel(holzapfel)) => holzapfel.n,
                (None, _) => p("n")?,
            };
            MultiOscillatorGruneisen::new_with_atom_count(reference, parameters, n)
                .map(ThermalModel::MultiOscillatorGruneisen)
        }
        "thermal_modified_tait" => {
            check_type(component, "ThermalModifiedTait")?;
            let IsothermalModel::ModifiedTait(reference) = reference else {
                return Err(
                    "thermal_modified_tait requires a modified_tait reference EOS".to_owned(),
                );
            };
            ThermalModifiedTait::new(reference, p("Tr")?, p("theta")?, p("alpha0")?, p("n")?)
                .map(ThermalModel::ThermalModifiedTait)
        }
        "holland_powell_thermal_pressure" => {
            check_type(component, "HollandPowellThermalPressure")?;
            HollandPowellThermalPressure::new(
                reference,
                p("Tr")?,
                p("theta")?,
                p("alpha0")?,
                p("n")?,
            )
            .map(ThermalModel::HollandPowellThermalPressure)
        }
        _ => return Err(format!("unknown thermal model {model:?}")),
    };
    built.map_err(|error: EosError| error.to_string())
}
