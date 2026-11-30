# EOSMAT v3 compatibility reference

This page describes the historical v3 format, kept so that v3 files and v3
compatibility exports can be read. Its field names and required fields are
those of v3. Every field of a current file is defined in the
[EOSMAT v5 record reference](eosmat-reference.md). Both Python and Rust
continue to read v3 directly.

`.eosmat` is Peritheos's material exchange format. A single flat JSON document
can carry material identity, optional diffraction structure, and any number of
literature EOS records. Peritheos defines the scientific field semantics;
applications such as Dioptas may add or use the optional crystallographic
fields.

The canonical format is `peritheos.material` version 3. Its
[normative machine-readable definition](https://github.com/CPrescher/peritheos/blob/main/peritheos/data/eosmat-v3.schema.json)
is distributed as `peritheos/data/eosmat-v3.schema.json` and uses JSON Schema
draft 2020-12. This page explains the fields and consumer behavior that cannot
be conveyed by shape validation alone.

For a small starting example and formatting instructions, see
[Writing your own EOSMAT file](eosmat-authoring.md). The generated
[material summaries](material-summaries/index.md) provide parameter comparisons
and scientific qualifications without requiring readers to navigate the JSON.

## Top-level document

| Field | Required | Meaning |
|---|---:|---|
| `format` | yes | Must be `peritheos.material`. |
| `format_version` | yes | Must be `3`. |
| `identifier` | yes | Stable lower-snake-case material identifier. |
| `name` | yes | Human-readable material or phase name. |
| `formula` | yes | Chemical formula as text. |
| `family_id` | no | Lower-snake-case browsing family ID; omit when unassigned. No default composition or EOS is implied. |
| `units` | yes | Fixed public exchange units described below. |
| `eos_records` | yes | Array of zero or more EOS records. |
| `phase`, `aliases`, `notes` | no | Additional material identity and description. |
| `symmetry`, `lattice` | no | Unit-cell symmetry and reference lattice. |
| `formula_units_per_cell` | no | Crystallographic $Z$ for cell-to-molar conversion. |
| `space_group`, `space_group_number` | no | Optional space-group metadata. |
| `atom_sites`, `peaks`, `source` | no | Optional diffraction structure, fallback peaks, and source metadata. |
| `datasets` | no | Primary experimental tables used by one or more EOS records. |
| `recommendation_hold` | no | An audit hold with `status: on_hold` and `scope: equilibrium_default` suppresses automatic equilibrium default selection, including the first-record fallback. Records remain available by explicit selection. Include the audit, date, and reason. |

`eos_records` may be empty in a structure-only exchange file. Peritheos's
bundled catalog intentionally contains only materials with at least one EOS
record.

Unknown optional fields must be preserved by a round-trip-capable reader. They
must never be treated as Python import paths or executable code.

The optional `family_id` uses the same identifier syntax as material IDs.
It must be a string when present (`null` is not accepted). Readers validate its
shape without requiring the family registry: external definitions may be absent.
The bundled catalog additionally requires every family reference to resolve.
Python exposes `Material.family_id` (`None` when absent); Rust exposes
`Material::family_id()`. Both preserve external IDs when exporting. Family
definitions and grouped discovery are described in [Material catalog](catalog.md).

## Fixed exchange units

Every canonical document contains:

```json
"units": {
  "pressure": "GPa",
  "temperature": "K",
  "volume": "angstrom^3/conventional_unit_cell"
}
```

`eos.parameters.V0` therefore uses conventional-cell Å³ in the exchange file.
For a molar-energy thermal model, the consumer converts it using

\[
V_{\mathrm{model}}
=V_{\mathrm{cell}}\frac{N_A10^{-25}}{Z}
\quad\mathrm{J\,bar^{-1}\,mol^{-1}},
\]

where `formula_units_per_cell` is $Z$. A consumer must reject a thermal record
that requires molar volume when $Z$ is unavailable; guessing $Z$ from the
formula is not valid.

## Primary experimental datasets

`datasets` makes the observations behind a fitted EOS part of the material's
scientific provenance. Small tables should be embedded in `rows`, making a
standalone `.eosmat` self-contained. A large table may instead use a relative,
checksummed `resource`. Exactly one storage form is allowed.

Use `Material.get_dataset(identifier)` to load these observations as typed,
read-only columns. See [Loading observation datasets](datasets.md) for resource
verification, unit conversion, and uncertainty handling, and the
[dataset API reference](api.md#observation-datasets) for public interfaces.

Each dataset declares a stable `identifier`, `kind`, primary `reference`, exact
`source_location`, typed `columns`, and the `used_by_eos_records` identifiers.
An explicit empty `used_by_eos_records` array represents a standalone supporting
dataset with no executable EOS. Such datasets survive material loading and
record selection; they must not be presented as fitted observations.
Uncertainty columns explicitly identify the value column to which they apply.
The record should state whether the source reports standard deviations,
standard errors, bounds, and covariance information; absence of covariance
must not be interpreted as statistical independence.

```json
"datasets": [
  {
    "identifier": "example_2026_table2_pvt",
    "kind": "pressure_volume_temperature",
    "reference": {
      "authors": ["Example"],
      "year": 2026,
      "source": "Journal supplement",
      "doi": "10.example/data"
    },
    "source_location": "official supplement, Table 2",
    "columns": [
      {"name": "pressure_gpa", "quantity": "pressure", "unit": "GPa", "role": "value"},
      {"name": "pressure_sigma_gpa", "quantity": "pressure", "unit": "GPa", "role": "standard_deviation", "of": "pressure_gpa"},
      {"name": "volume_a3", "quantity": "conventional_unit_cell_volume", "unit": "angstrom^3", "role": "value"},
      {"name": "temperature_k", "quantity": "temperature", "unit": "K", "role": "value"}
    ],
    "rows": [[10.0, 0.2, 101.4, 300.0]],
    "used_by_eos_records": ["example_2026_bm3_1"],
    "uncertainty": {
      "reported_as": "standard_deviation",
      "covariance": "not_reported"
    }
  }
]
```

Dataset identifiers and column names use lower snake case. Every row must have
the declared number of columns, every value must be finite or JSON `null`, and
every `used_by_eos_records` entry must resolve within the same material.

## EOS record

Each item in `eos_records` describes one source parameterization.

| Field | Required | Meaning |
|---|---:|---|
| `identifier` | yes | Stable lower-snake-case record identifier. |
| `label` | yes | Human-readable source/model label. |
| `aliases` | no | Unique, non-empty historical or alternate record names accepted by executable lookup. An alias cannot collide with another record identifier or alias in the material. |
| `reference` | yes | Citation string or structured citation with authors, year, source, and optional DOI. |
| `default_for` | no | `equilibrium` or `hugoniot`; at most one default is allowed in each category. Legacy `default: true` is interpreted within the record's category. |
| `equation_kind` | required for Hugoniots | `isothermal`, `thermal`, or `hugoniot`; older equilibrium records may omit it and are inferred. |
| `loading_path` | for Hugoniots | `principal` or `precompressed`; reshocks require a future frame-aware model. |
| `branch_kind` | for Hugoniots | `untransformed` or `transformed`, independently of loading history. |
| `initial_state` | for Hugoniots | Required precursor material identifier, phase, temperature, pressure, and density; pressure and density must equal executable `P0` and `rho0`. |
| `volume_basis` | for Hugoniots | Required operational mass basis containing `formula_units` and `molar_mass_g_mol`; these values must be consistent with `V0` and `rho0`. |
| `branch_domain` | for Hugoniots | Required particle-velocity interval, scientific meaning, and boundary status; record-level evaluation enforces it. |
| `record_kind` | no | `published`, `refit`, `derived`, or `diagnostic`; omission means `published` for backward compatibility. |
| `determination_method` | bundled records | `experimental`, `theoretical`, `hybrid`, or `unknown`; omission in external/older files means `unknown`. Describes how the represented EOS parameters were determined. |
| `derived_from_record` | for dependent refits | Identifier of the published or prior record supplying model choices or fixed parameters. Direct dataset refits may omit it. |
| `pressure_scale_variant_of` | for published scale alternatives | Source EOS identifier in this material. Preserves a published alternative pressure-scale fit as an explicit reference variant; excludes it from normal discovery. The source and variant share the equation family, reference temperature and fixed-parameter choices. This link never creates a pressure-conversion route or claims exact curve equivalence. |
| `fit_provenance` | for refits | Software/version, dataset, row selection, objective, weights, varied/fixed parameters, and fit statistics. A staged fit lists the final-stage varied coefficients as `refined_parameters` and those an earlier stage varied before the final regression held them fixed as `first_stage_refined_parameters`. |
| `derivation` | for derived records | Structured source kind and identifier, transformation method, sampling domain, software, and access/licensing information. |
| `eos` | yes | Primary equation and parameters: an equilibrium reference isotherm or a Hugoniot path model. |
| `thermal` | no | Thermal-pressure equation, parameters, and fixed equation choices. |
| `parameter_errors` | yes | Reported primary-equation parameter errors; JSON `null` means unavailable, not zero. |
| `parameter_error_confidence` | no | Two-sided confidence of the printed error half-widths (`0.95`: 1.96 sigma). Absent or `null`: the source did not state a confidence level, and the errors are used as standard errors (1 sigma). |
| `parameter_error_volume_basis` | no | `public` makes reference V0 errors use the document's public coefficient-volume unit; `model` uses runtime volume units. Historical default: `model`. Thermal coefficient errors keep their own model units. |
| `fixed_parameters` | yes | Primary-equation parameters fixed during the reported fit. |
| `experimental_pressure_range_gpa` | no | Two-element marginal pressure envelope. Enforced only when the record has no `validity` object. Native v5 records state one range, `validity` ([The stated range](eosmat-reference.md#the-stated-range)). |
| `pressure_range_status` | no | Provenance of the pressure envelope: `reported_exactly`, `reported_qualitatively`, `theoretical`, or `reference_parameterization`. A v3 or v4 export writes a v5 `validity.pressure_basis` here. |
| `experimental_temperature_range_k` | no | Two-element marginal temperature envelope. Enforced only when the record has no `validity` object. |
| `temperature_ref` | no | Record reference/default temperature in K. It is normally the reference isotherm; an explicitly absolute-cold-curve thermal model documents its separate pressure baseline. Zero is allowed only for a static 0 K isothermal record; thermal and Hugoniot records require a positive temperature. |
| `temperature_ref_provenance` | no | For a source reporting only room temperature, `{kind: "assumed_room_temperature", reported_condition: "room temperature", note: "…"}` explicitly qualifies `temperature_ref: 298` as a nominal convention. Allowed only for an isothermal record. The number is not a measured source temperature and does not enable thermal extrapolation. Missing metadata never implies this convention. |
| `parameter_provenance` | no | Field-level table, equation, page, or supplement provenance. |
| `source_lineage` | no | Ordered sources and their roles when a record combines an earlier fit, final parameter table, implementation, correction, or experimental context. |
| `pressure_calibration` | no | Audited pressure basis of the observations used for the fit, including resolvable links to reference EOS and optical-calibration records. |
| `parameter_covariance` | no | Published or reproducibly derived covariance metadata when available; its origin must be documented. Optional `volume_basis` is `public` or `model` (historical default) for V0/rt_eos.V0 rows and columns. |
| `scientific_validation` | yes | Validation boundary described below. |
| `notes` | no | Scientific qualifications that do not fit another field. |

Classify `determination_method` per EOS record, including its fixed parameters
and any thermal component. `experimental` covers fits, reductions, and
thermodynamic syntheses constrained by measurements. `theoretical` covers
analytical theory and calculated states, including DFT, QHA, and molecular
dynamics. `hybrid` combines both, for example an experimental reference
isotherm plus a calculated thermal term, or a calculated EOS explicitly
anchored to experimental coefficients. Use `unknown` when the available
provenance does not establish the origin; do not guess from the paper title.

An analytical EOS form, fixed model-order convention, or routine measurement
reduction does not by itself make an experimental fit hybrid. Independent
experimental comparisons do not make a calculated fit experimental or hybrid.
The ancestry of a pressure calibrant is recorded separately under
`pressure_calibration` and is not propagated into the sample's classification.
This field is independent of `record_kind`, `pressure_range_status`, and
`scientific_validation`. Record the classification rationale and source
location under `parameter_provenance.determination_method` for bundled records.
Python exposes the value as `EOSRecord.determination_method`; preserved record
metadata carries it through `.eosmat` round trips.

Hugoniots are EOS records, not a parallel material collection. Their `eos`
component has type `LinearUsUpHugoniot` and parameters `V0`, `rho0`, `c0`, `s`,
and `P0`. They cannot contain a thermal component because temperature is not an
independent coordinate on the constrained shock path. See
[Shock Hugoniot equations of state](hugoniots.md).

An experimental range records data or fit coverage, not an assertion of phase
stability and not permission to extrapolate over every combination of its
marginal bounds. `reported_exactly` means the numerical endpoints occur in the
primary source; it does not imply a recommended extrapolation limit or exact
phase-stability boundary.

### Published records and refits

A refit is stored as a separate, opt-in EOS record. It never silently replaces
source-reported parameters. Its identifier should use a `_refit` suffix and
`record_kind` must be `refit`. When the refit inherits model choices or fixed
parameters from another catalog record, `derived_from_record` must resolve
within the same material; a direct dataset refit may omit it.
`fit_provenance.dataset` must always resolve to an embedded or checksummed
primary dataset in that material. The fit metadata records enough
of the numerical experiment to distinguish software, objective, weighting,
row selection, varied parameters, and fixed assumptions.

For example, B4C retains the source-reported
`b4c_somayazulu_2023_berman_2` record and offers the independently reproduced
`b4c_somayazulu_2023_berman_refit` record explicitly:

```python
from peritheos import get_material

b4c = get_material("b4c")
refit = b4c.get_eos_record("b4c_somayazulu_2023_berman_refit")
pressure = refit.pressure(volume=289.1, temperature=2023.0)
```

### Pressure calibration and reference EOS records

`pressure_calibration` records how the pressures underlying a published fit
were obtained. This is separate from `reference`, which cites the publication
that reports the fitted material EOS, and from `eos`, which is the material EOS
itself. See [Pressure-scale normalization](pressure-scale-normalization.md) for
how these links may be composed into valid same-standard, ruby, and
cross-material conversion paths.

The object has a `status`, a list of `methods`, and a `recalculation` status.
Each method identifies its `kind`, the exact location where the material source
describes it, and the primary citation for the calibration. When the method is
an X-ray pressure standard and the exact calibration is bundled, it also has a
`reference_eos_record` containing a globally unique EOS-record identifier.
Ruby methods instead use `reference_calibration_record` to identify an
executable R1 wavelength calibration in the bundled calibration library.
Diamond-anvil Raman-edge calibrations and literature cross-calibration edges
are stored in the same registry and can participate in recursive conversion
paths:

```json
"pressure_calibration": {
  "status": "resolved",
  "methods": [
    {
      "kind": "equation_of_state",
      "reference_eos_record": "gold_fei_2007_vinet_2",
      "reference": {
        "authors": ["Fei", "Ricolleau", "Frank", "Mibe", "Shen", "Prakapenka"],
        "year": 2007,
        "source": "Proc. Natl. Acad. Sci. USA",
        "doi": "10.1073/pnas.0609013104"
      },
      "source_location": "Experimental methods, pressure determination"
    }
  ],
  "recalculation": {
    "status": "missing_calibrant_observations",
    "notes": "The reference EOS is executable, but the source does not tabulate the simultaneously measured calibrant volumes."
  },
  "audit_date": "2026-09-03"
}
```

Allowed method kinds distinguish `equation_of_state` from optical ruby or
other fluorescence gauges, shock-wave and ultrasonic measurements, ab initio
calculations, simultaneous self-consistent reductions, and ambient-pressure
anchors. A ruby scale is not mislabeled as a material EOS. For example,
`ruby_dorogokupets_oganov_2007` executes the quadratic normalized-shift form
published in that paper, whereas `ruby_holzapfel_2005` executes the modified
Freund--Ingalls form and its distinct three coefficients.

The recalculation status is deliberately independent of reference resolution.
It describes exact observation-level re-reduction and reproduction of the
published fit. That operation requires row-wise sample data and, for a measured
XRD marker, its paired volume and temperature. `ready` means those observables
are present in the material's `datasets`;
`missing_calibrant_observations` means the scale is known but the required
row-wise readings are unavailable. Other statuses identify an
unbundled reference, an unsupported reference model, a non-applicable primary
measurement, or a source from which recalculation is impossible.

A derived pressure-scale transformation has different requirements. The
published sample EOS can be evaluated on a volume grid, and its pressure axis
can be mapped through documented standard EOSs. XRD-to-XRD transformations use
the same virtual standard volume on source and target EOSs; ruby-to-XRD paths
use an XRD-standard EOS calibrated on the ruby scale as a bridge. This supports
comparable normalized EOS curves without pretending to reproduce the original
observation-level fit or its uncertainty.

### Material identity versus EOS reference state

The top level describes the material and may contain crystallography used by a
diffraction application. Each EOS record independently defines a published
parameterization and its reference-volume convention. Consequently:

- `lattice` is structural metadata and need not numerically reproduce an EOS
  record's `V0`; the record-level `parameter_provenance` states which value is
  used by the equation;
- one material may have several literature records, and may also have several
  records that differ only in a scientifically meaningful reference state;
- a record spanning more than one phase is permitted only when the primary
  source itself publishes such a fit and the scope is explicit in its label,
  phase description, notes, and validity information;
- cell contents and volume convention belong to the material/record contract,
  not to the equation family name.

For example, the phase-D file has one crystallographic interchange card but
two BM2 records because Shieh et al. report distinct AntA and AntB ambient
volumes. The lithium record preserves Hanfland et al.'s single empirical Vinet
fit across bcc and fcc observations while recording `V0` in the conventional
two-atom bcc-cell convention. Neither case is flattened into a fictitious
universal reference volume.

## Reference-isotherm equations

Both `type` and `model` are required. `type` preserves the concise
application-facing name used by the original Dioptas format; `model` is the
stable mechanism-oriented Peritheos identifier. They must be paired exactly:

| `type` | `model` | Principal parameters |
|---|---|---|
| `BM2` | `birch_murnaghan_2` | `V0`, `K0` |
| `BM3` | `birch_murnaghan_3` | `V0`, `K0`, `K0_prime` |
| `BM4` | `birch_murnaghan_4` | `V0`, `K0`, `K0_prime`, `K0_prime_prime` |
| `Vinet` | `vinet` | `V0`, `K0`, `K0_prime` |
| `Murnaghan` | `murnaghan` | `V0`, `K0`, `K0_prime` |
| `OddInversePower` | `odd_inverse_power` | `V0`, `C3`, `C5`, `C7`, `C9` |
| `Holzapfel` | `holzapfel` | `V0`, `K0`, `K0_prime`, `n`, `Z` |
| `ModifiedTait` | `modified_tait` | `V0`, `K0`, `K0_prime`, `K0_double_prime` |
| `NaturalStrain2` | `natural_strain_2` | `V0`, `K0` |
| `NaturalStrain3` | `natural_strain_3` | `V0`, `K0`, `K0_prime` |
| `NaturalStrain4` | `natural_strain_4` | `V0`, `K0`, `K0_prime`, `K0_double_prime` |

The complete definitions and domains are in the
[equation reference](equation-reference.md#isothermal-equations).

`OddInversePower` evaluates `P = sum(Cn * (V0/V)^n)` for n = 3, 5, 7, 9.
The coefficients have pressure units and `V0` is a volume normalization.
The Anderson–Swenson argon records normalize at the numerical zero-pressure
root of the published rounded polynomial, preserving its curve exactly.
They represent five discrete isotherms, valid only in their recorded pressure
ranges. See the [source audit](literature-reproductions/argon-anderson-swenson-1975.md)
for the original molar coefficients and unresolved raw-data fit corrections.

## Thermal equations

Thermal `type` and `model` must likewise match:

| `type` | `model` | Main parameters |
|---|---|---|
| `AlphaKT` | `thermal_reference_state` | `Tr`, `alpha0`, `dK_dT`; optional `alpha1`, `dKprime_dT` |
| `LinearThermalPressure` | `linear_thermal_pressure` | `Tr`, `alpha_KT` |
| `SecondOrderTaylorThermalPressure` | `second_order_taylor_thermal_pressure` | `Tr`, `eta0`, `c0`, `c1`, `c2`, `c3`, `c4`, `c5` |
| `SoundVelocityDebyeHelmholtz` | `sound_velocity_debye_helmholtz` | `Tr`, `molar_mass_g_mol`, `n`, longitudinal/shear velocity intercepts and slopes |
| `LogVolumeThermalPressure` | `log_volume_thermal_pressure` | `Tr`, `alpha_KT_ref`, `dK_dT_V` |
| `MieGruneisenDebye` | `mie_gruneisen_debye` | `Tr`, `theta0`, `gamma0`, `q`, `n` |
| `DebyeQuadraticThermalPressure` | `debye_quadratic_thermal_pressure` | `Tr`, `theta0`, `gamma0`, `q`, `n`, `A` (GPa/K²), `m` |
| `DebyeAnharmonicHelmholtz` | `debye_anharmonic_helmholtz` | `Tr`, `theta0`, `gamma0`, `q`, `b1`, `b2`, `b3`; intrinsic absolute-zero thermal baseline; monatomic |
| `VariableQMieGruneisenDebye` | `variable_q_mie_gruneisen_debye` | `Tr`, `theta0`, `gamma0`, `q0`, `q1`, `n` |
| `MieGruneisenEinstein` | `mie_gruneisen_einstein` | `Tr`, `theta0`, `gamma0`, `q`, `n` |
| `AsymptoticPowerLawMieGruneisenDebye` | `asymptotic_power_law_mie_gruneisen_debye` | `Tr`, `theta0`, `gamma0`, `a`, `b`, `n` |
| `Dewaele2006` | `dewaele_2006` | `Tr`, `theta0`, `gamma0`, `gamma_inf`, `beta`, anharmonic and electronic terms, `n` |
| `AsymptoticPowerLawMieGruneisenDebyeExcess` | `asymptotic_power_law_mie_gruneisen_debye_excess` | `Tr`, `theta0`, `gamma0`, `a`, `b`, `n`, `beta0`, `m` |
| `DorogokupetsOganov2007` | `dorogokupets_oganov_2007` | Four oscillator modes, `gamma0`, `gamma_inf`, `beta`, anharmonic, electronic, and defect terms |
| `MultiOscillatorGruneisen` | `multi_oscillator_gruneisen_thermal_pressure` | Oscillator, Grüneisen, anharmonic, and electronic parameters |
| `HollandPowellThermalPressure` | `holland_powell_thermal_pressure` | `Tr`, `theta`, `alpha0`, `n` |
| `ThermalModifiedTait` | `thermal_modified_tait` | `Tr`, `theta`, `alpha0`, `n` |
| `DoubleDebyeHelmholtz` | `double_debye_helmholtz` | Double-Debye coefficients; optional `Tr` |
| `DoubleDebyeLogMomentHelmholtz` | `double_debye_log_moment_helmholtz` | Logarithmic-moment double-Debye coefficients; optional `Tr` |

`VariableQMieGruneisenDebye` represents Speziale (2001) Equations (10)--(11):
`q(V)=q0*(V/V0)^q1` and
`gamma(V)=gamma0*exp[q0/q1*((V/V0)^q1-1)]`. Its Debye temperature integrates
`d ln(theta)=-gamma(V)d ln(V)` from `theta(V0)=theta0`; energy is subtracted
at `Tr`. The `q1=0` limit is constant-q MGD, and `q0=0` is constant gamma.
Volumes and energies use the formula-unit molar basis, with `n` atoms per
formula unit. This type fixes the integrated law and reference-temperature
subtraction; it does not accept the constant-q model's alternative configuration.

`Sokolova2016` remains accepted as a legacy type alias for
`multi_oscillator_gruneisen_thermal_pressure`; new writers use the general
`MultiOscillatorGruneisen` type.

`AlphaKT` is retained as the Dioptas-facing interchange type. Its canonical
model identifier is the mechanism-oriented `thermal_reference_state`, and the
corresponding Peritheos class is `ThermalReferenceStateEOS`. It evaluates a
temperature-dependent reference volume and bulk modulus; it is not the
constant-`alpha_KT` pressure increment represented by `LinearThermalPressure`.

`SecondOrderTaylorThermalPressure` represents an absolute polynomial thermal
pressure added to a cold curve. Its numeric `Tr` is the polynomial's
temperature coordinate, not a claim that the reference EOS is an isotherm at
that temperature.

For the two double-Debye Helmholtz types, `Tr` is always written explicitly.
The reference may be `Vinet`, `BM2`, `BM3`, or `BM4`.
`"Tr": null` means that the stored reference curve is the motionless-ion 0 K cold
curve and no non-cold contribution is subtracted. A positive numeric `Tr`
means that the reference curve is the complete isotherm at that temperature; the
ionic and anharmonic free energy and pressure at `Tr` are subtracted before the
thermal contribution is added. `null` is not accepted for any other thermal
parameter or model.

### Thermal-expansion law

An `AlphaKT` component may select the integrated volumetric expansion law:

```json
"thermal_expansion_law": "linear_temperature"
```

Allowed values are `constant`, `linear_temperature`, and
`linear_reference_temperature`. Omission means `constant` for backward
compatibility. Both linear laws require `alpha1`. `linear_temperature`
represents $\alpha(T)=\alpha_0+\alpha_1T$;
`linear_reference_temperature` represents
$\alpha(T)=\alpha_0+\alpha_1(T-T_r)$ and therefore defines `alpha0` at `Tr`.
The implementation analytically integrates the selected expression when
constructing $V_0(T)$. Writers should store the field explicitly for new or
edited linear-temperature records. The field is valid only for `AlphaKT` /
`thermal_reference_state` components.

The independent `reference_volume_law` configuration controls how expansion
information constructs the reference volume. Omission means
`integrated_expansivity`, which uses the exponential integral above. The
alternative

```json
"reference_volume_law": "linear_temperature"
```

applies the direct relation
$V_0(T)=V_0(T_r)[1+\alpha_0(T-T_r)]$. Here `alpha0` is a mean expansion
coefficient over the represented interval, not a constant instantaneous
expansivity. This option requires `thermal_expansion_law="constant"` (or its
omission) and `alpha1=0`. It represents Martinez et al. (1996), Equation 3,
without replacing the paper's linear relation by an exponential approximation.

The third option,

```json
"thermal_expansion_law": "linear_temperature",
"reference_volume_law": "berman"
```

applies EosFit7's Berman (1988) truncated polynomial
$V_0(T)=V_0(T_r)[1+\alpha_0(T-T_r)+\tfrac12\alpha_1(T-T_r)^2]$.
Here `alpha0` is the expansion coefficient at `Tr`; this is distinct from
EosFit's exact exponential-integral Fei form.

Thermal records may contain their own `parameter_errors` and
`fixed_parameters`. A missing error and an explicitly fixed parameter are
different facts and must remain distinguishable.

### Debye-temperature law

`MieGruneisenDebye` accepts an additional fixed field:

```json
"debye_temperature_law": "integrated_gruneisen"
```

Allowed values are:

| Value | Characteristic-temperature relation |
|---|---|
| `integrated_gruneisen` | $\Theta=\Theta_0\exp[-\gamma_0(x^q-1)/q]$, with the continuous $q=0$ limit |
| `variable_exponent` | $\Theta=\Theta_0x^{-\gamma(V)}$, where $\gamma(V)=\gamma_0x^q$ |

Here $x=V/V_0$. If `debye_temperature_law` is absent, it means
`integrated_gruneisen`. The JSON Schema `default` keyword documents this
semantic default but does not insert the field into a loaded JSON object.
Writers should store the field explicitly for new or edited MGD records.

The law is fixed equation configuration rather than a fitted numeric
parameter. Consumers must honor an explicit value or reject the record. They
must not silently replace `variable_exponent` with the integrated default.

The complete equations and the distinction between the two laws are in the
[thermal equation reference](equations/thermal/mie-gruneisen.md).

### MGD thermal-pressure baseline

`MieGruneisenDebye` also accepts the fixed field
`thermal_pressure_reference`. Its default, `reference_temperature`, adds the
Debye energy difference $E(V,T)-E(V,T_r)$ to a measured reference isotherm.
The alternative `reference_isentrope` subtracts
$E[V,T_r\Theta(V)/\Theta_0]$ from a reference isentrope; `absolute_zero` adds
$E(V,T)$ to an explicitly 0 K cold curve. `Cvmax` may be supplied in
`thermal.parameters` to replace the default Debye limit $3nR$.
These conventions are not interchangeable: a record using `absolute_zero`
must trace its cold coefficients and baseline directly to the source. `Tr`
remains positive and records the API's reference/default temperature even
when it is not subtracted from total thermal pressure.

## Scientific validation status

Structural validity does not establish scientific validity. Every canonical
record declares one of:

| Status | Meaning |
|---|---|
| `primary_source_validated` | Equation, parameters, units, and reference state were checked against the primary publication or official supplement. |
| `pending_primary_source_check` | Structurally usable catalog data that has not completed that audit. |
| `deferred` | The record is intentionally unavailable or incomplete because its primary evidence is inaccessible, ambiguous, or inconsistent. |
| `not_reproduced` | A documented reproduction problem remains unresolved; qualified implementations may be available through explicit selection and acceptance. |

Agreement with another software library is not sufficient for
`primary_source_validated`.

Bundled records additionally carry `audit_date`, a `primary_source_check`
object with DOI/URL and equation-table-page locations, and either
`verified_fields` or `unresolved`. These are additive extension fields.
`peritheos/data/primary-source-audit.json` is the dated primary-source audit
report, record by record; its entries are kept as written, and later
corrections of an audit statement live in the sidecars'
`statement_corrections` ([audit sidecar](eosmat-reference.md#audit-sidecar)).
Validation status is separate from `record_kind` and fit reproduction.
See [EOS record categories](catalog.md#eos-record-categories) for their meanings
and the author-confirmed Speziale thermal EOS example.

## Complete EOS-only example

Optional diffraction fields are omitted here; adding them does not change the
EOS record semantics.

```json
{
  "format": "peritheos.material",
  "format_version": 3,
  "identifier": "gold",
  "name": "Gold",
  "formula": "Au",
  "phase": "fcc",
  "units": {
    "pressure": "GPa",
    "temperature": "K",
    "volume": "angstrom^3/conventional_unit_cell"
  },
  "formula_units_per_cell": 4,
  "eos_records": [
    {
      "identifier": "gold_fei_2007_vinet",
      "label": "Fei et al. (2007), Vinet",
      "reference": {
        "authors": ["Fei", "Ricolleau", "Frank", "Mibe", "Shen", "Prakapenka"],
        "year": 2007,
        "source": "Proc. Natl. Acad. Sci. USA",
        "doi": "10.1073/pnas.0609013104"
      },
      "default": true,
      "eos": {
        "type": "Vinet",
        "model": "vinet",
        "parameters": {
          "V0": 67.85,
          "K0": 167.0,
          "K0_prime": 6.0
        }
      },
      "parameter_errors": {
        "V0": 0.004,
        "K0": null,
        "K0_prime": 0.02
      },
      "fixed_parameters": ["K0"],
      "thermal": {
        "type": "MieGruneisenDebye",
        "model": "mie_gruneisen_debye",
        "debye_temperature_law": "variable_exponent",
        "parameters": {
          "Tr": 300.0,
          "theta0": 170.0,
          "gamma0": 2.97,
          "q": 0.6,
          "n": 1
        }
      },
      "experimental_pressure_range_gpa": [0.0, 89.0],
      "scientific_validation": {
        "status": "primary_source_validated",
        "note": "Equation 3 and Table 1 checked against the primary publication."
      }
    }
  ]
}
```

## Validation and I/O

The Python API exposes the bundled schema and a stricter structural validator:

```python
from peritheos import Material, eosmat_schema, load_eosmat, validate_eosmat_document

schema = eosmat_schema()
document = load_eosmat("gold.eosmat")
validate_eosmat_document(document)
material = Material.from_eosmat(document)
```

`load_eosmat()` preserves an omitted default field rather than mutating the
document. Consumers constructing an EOS apply `integrated_gruneisen` when the
Debye-temperature field is absent.

Rust validates the same document-level invariants and additionally constructs
every built-in model before accepting or writing a document:

```rust
use peritheos::{load_eosmat, load_eosmat_str};

let mut material = load_eosmat("gold.eosmat")?;
material.document["application_note"] = "calibration copy".into();
material.validate()?;

let json = material.to_json()?;
let round_tripped = load_eosmat_str(&json)?;
round_tripped.save("gold-copy.eosmat")?;
Ok::<(), Box<dyn std::error::Error>>(())
```

For a decoded `serde_json::Value`, the equivalent free functions are
`validate_eosmat_document`, `serialize_eosmat`, and `save_eosmat`. Both Rust
and Python check ordered ranges, unique record identifiers, at most one
default record, exact `type`/`model` pairing, and equation-specific choices.

## Compatibility rules

- [EOSMAT v5](eosmat-v5.md) is the format for bundled and new material files.
  Format 3 remains a supported input and explicit compatibility export.
- Native Dioptas 0.10 format-2 documents remain accepted as legacy input.
- Unknown optional fields are preserved, but unknown equation types, models,
  or law values must be rejected before calculation.
- Dioptas 0.10 does not interpret `debye_temperature_law`; the current Dioptas
  development implementation preserves format-3 fields and passes the law to
  Peritheos 0.5+.
- Changing field meaning, required units, or a stable identifier requires a
  documented migration; see [API stability](api-stability.md#eosmat-compatibility).

See [Dioptas integration](dioptas-integration.md) for application ownership,
the bundled-library migration, and current round-trip limitations.

### Cubic reference compressibility

The optional `AlphaKT` numeric parameter `dKprime_dT` (K^-1, default zero)
sets the linear temperature derivative of `K0_prime`:
`K0_prime(T)=K0_prime(Tr)+dKprime_dT*(T-Tr)`. It may be fitted or assigned
uncertainty like other numeric parameters. The existing logarithmic term below
is additive with this linear term. Both leave the reference isotherm unchanged.
For example:

```json
"thermal": {
  "type": "AlphaKT",
  "model": "thermal_reference_state",
  "parameters": {
    "Tr": 300.0,
    "alpha0": 6.69e-5,
    "dK_dT": -0.0319,
    "dKprime_dT": 0.00571
  }
}
```

This is an additive format-3 extension; omission preserves constant Kprime
unless a logarithmic term is separately specified. Explicit null, nonfinite
coefficients, and use on a different thermal model are rejected. Nonzero linear
and logarithmic terms share the supported reference-family list below; in
particular BM2 and BM4 reject a nonzero slope. An unknown `K0_double_prime(T)`
law is not inferred for BM4.

Records with a nonzero `dKprime_dT` require a reader implementing this extension.
Preserving an unknown numeric parameter without applying it is insufficient:
consumers must evaluate its stated law or reject the record. The staged
brucite diagnostic requires this development implementation.

`AlphaKT` / `thermal_reference_state` supports `bulk_modulus_law` with default
`linear_temperature` or `reciprocal_cubic`. The latter requires `dK_dT=0`
and uses `1/K0(T)=1/K0(Tr)+beta1*(T-Tr)+beta2*(T²-Tr²)+beta3*(T³-Tr³)`.
The optional `kprime_log_coefficient` adds `a*(T-Tr)*ln(T/Tr)` to K0′ for
supported three-parameter reference families (BM3, Baonza, Murnaghan, Morse3,
NaturalStrain3, SunMorse3, SunMorse4, Vinet). Other families reject a nonzero
coefficient. Nonpositive state compressibility is rejected. These choices
are preserved across Python/Rust loading, serialization, and native fitting.
See the [Hirose gold audit](literature-reproductions/hirose-2008-gold.md).

`Dewaele2006` also accepts `thermal_pressure_reference` as
`reference_temperature` (default) or `absolute_zero`. In the latter mode
its reference curve is at 0 K and `Tr` anchors pressure increments only;
see the [argon audit](literature-reproductions/argon-fcc.md).

## Dataset pressure coordinates

Format 3 optionally supports `columns[].pressure_scale` with a calibration ID
and scientific provenance, and `datasets[].pressure_reductions` with explicit
per-EOS `as_reported`, `transformed`, or `unresolved` coordinates. These fields
are additive; absence is unresolved. See [Dataset pressure provenance and EOS
reductions](dataset-pressure-reductions.md) for the normative field semantics,
validation rules, supported transformation convention, and migration scope.
