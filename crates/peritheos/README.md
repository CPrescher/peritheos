# peritheos

`peritheos` is the complete Rust API for equations of state, thermodynamic
properties, inversion, fitting, uncertainty propagation, batch evaluation,
and `.eosmat` loading. It has no Python, NumPy, or array-framework dependency.

Add the crate from crates.io, pinning the minor release (the Rust API is not
yet covered by the stability contract of the Python package):

```toml
[dependencies]
peritheos = "0.18"
```

The minimum supported Rust version is 1.83. There are no feature flags.

Repository development can instead use
`peritheos = { path = "../peritheos/crates/peritheos" }`.

## Choose an entry point

| Need | Start with |
|---|---|
| Known model and parameters | `isothermal` or `thermal` model constructor |
| Pressure, volume, or temperature inversion | `IsothermalEos` or `ThermalEos` |
| Heat capacity and adiabatic properties | `CaloricEos` |
| Several states in input order | extension traits in `batch` |
| Fit P-V or P-V-T observations | high-level routines in `fit` |
| Covariance or prediction uncertainty | propagation routines in `fit` |
| A curated or external material record | `load_eosmat`, `Material`, and `EosRecord` |

## Construct and evaluate a model

```rust
use peritheos::{isothermal::BM3, IsothermalEos};

let eos = BM3::new(10.0, 160.0, 4.0)?;
let pressure = eos.pressure(9.0)?;
let recovered_volume = eos.volume(pressure)?;
assert!((recovered_volume - 9.0).abs() < 1.0e-10);
# Ok::<(), peritheos::EosError>(())
```

Every constructor and calculation returns a checked `Result`. Import the
relevant trait so that its methods participate in Rust method lookup.

## Fit observations

Fitting is a normal module of the same crate. A model factory maps each
ordered parameter slice to a validated EOS:

```rust
use peritheos::fit::{
    fit_isothermal_eos, FitError, IsothermalObservations, SolverOptions,
};
use peritheos::isothermal::BM3;

let pressure = [39.1, 25.3, 15.2, 7.7, 2.2];
let volume = [8.2, 8.6, 9.0, 9.4, 9.8];
let pressure_sigma = [0.2; 5];
let result = fit_isothermal_eos(
    IsothermalObservations {
        pressure: &pressure,
        volume: &volume,
        pressure_sigma: &pressure_sigma,
        volume_sigma: None,
        observation_cholesky: None,
    },
    &[140.0, 4.0],
    &[50.0, 1.0],
    &[300.0, 10.0],
    SolverOptions::default(),
    |parameters| {
        BM3::new(10.0, parameters[0], parameters[1])
            .map_err(FitError::from)
    },
)?;
assert_eq!(result.parameters.len(), 2);
assert_eq!(result.covariance.len(), 4);
assert_eq!(result.standard_errors.len(), 2);
# Ok::<(), FitError>(())
```

`fit` also provides joint thermal fitting, robust losses, covariance
estimation, delta-method propagation, and deterministic Monte Carlo sampling.
`EosFitResult` separates model parameters from latent states and directly
contains profiled covariance, standard errors, correlation, and fit
statistics. Its module documentation explains the expected matrix layouts.

## Round-trip `.eosmat` documents

`load_eosmat` validates and constructs every built-in EOS while retaining the
original JSON document, including unknown extension fields. After editing
`material.document`, call `material.validate()`, `material.to_json()`, or
`material.save(path)`. The free functions `validate_eosmat_document`,
`serialize_eosmat`, and `save_eosmat` provide the same workflow for a decoded
`serde_json::Value`.

An EOSMAT v5 record may end with a short `check` block; bundled materials keep
the evidence in an audit sidecar named by `check.audit`. `load_eosmat(path)`
merges those sidecars relative to the file (a missing one is
`EosmatError::MissingAudit`); string and reader loads keep the document as
given, and `load_eosmat_str_with_audit` or `merge_eosmat_audit` supply a
sidecar explicitly. Every record reports `reproduction()`, what it
`compared()`, `why()` for a `close` or `disagrees` result, `warning()` with
its `warning_reason()`, `source_check()` and `source_note()`, and `audit()` returns its evidence once
merged. A v5 material may name its defaults once in `default_records`;
`is_default` and the default-record methods read that map or per-record flags.

The crate contains the reader and every built-in model, not the curated
material database. Its `.eosmat` files and audit sidecars are in the
repository and the Python package (`peritheos/data/materials`,
`peritheos/data/audits`); point `load_eosmat` at such a file. A record takes
and returns the conventional-cell volume in `angstrom^3`. Its stated
`validity` range is read from `record.document` and is not enforced by
evaluation; the `eosmat_file` example shows the check.

## Run complete examples

```console
cargo run -p peritheos --example isothermal_workflow
cargo run -p peritheos --example thermal_workflow
cargo run -p peritheos --example material_record
cargo run -p peritheos --example eosmat_file
cargo run -p peritheos --example fit_isothermal
cargo run -p peritheos --example fit_thermal
cargo run -p peritheos --example fit_q_compromise
cargo run -p peritheos --example propagate_uncertainty
```

## Units and behavior

- Pressure and bulk modulus: GPa.
- Temperature: K, finite and positive.
- Isothermal volume: any positive unit used consistently with `V0`, except
  molar volume in `J bar^-1 mol^-1` for `Holzapfel` (its Fermi-gas pressure
  term converts `V0` to `cm^3 mol^-1`) and `ReferenceEnergyEos` (energies in
  `J mol^-1`).
- Thermal energy models: molar volume of one formula unit in
  `J bar^-1 mol^-1` (`10 cm^3 mol^-1`); a cell volume in `angstrom^3` with `Z`
  formula units converts as `V_cell * 0.0602214076 / Z`.
- `EosRecord`: conventional-cell volume in `angstrom^3`, converted internally.
  An isothermal record accepts only its `temperature_ref` and a Hugoniot
  record only its initial-state temperature, both
  `record.reference_temperature` within `REFERENCE_TEMPERATURE_TOLERANCE_K`
  (1e-8 K); any other temperature returns `EosError::InvalidState`.
- Molar energy and heat capacity: `J mol^-1` and `J mol^-1 K^-1`.
- Reference state: `V0` and `temperature_ref`. The pressure there is zero
  for most records, but not for a model with a reference pressure or one
  built on a 0 K cold curve (0.77 GPa for the Dewaele et al. (2021) argon
  record); `record.pressure(record.reference_volume(),
  record.reference_temperature)` tells.
- Batch operations preserve order and stop at the first scalar error.
- Inversion returns the supported branch nearest the reference state.
- Invalid input is returned as an `Err`; a panic is a bug. Messages name
  the argument.

See the crate-level rustdoc for the guided API tour and the repository's
`docs/rust-api.md` for complete workflows. This API is tested and packaged in
CI but is not yet part of the Python package's public compatibility contract.
