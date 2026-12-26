# Changelog

All notable changes to Peritheos are documented here. The project follows
[Semantic Versioning](https://semver.org/).

## [Unreleased]

### Rust crate

- **Behaviour change:** `load_eosmat` refuses an `AlphaKT` thermal component
  in a legacy Dioptas format-2 file. It previously loaded such a record
  whenever it stated `Tr` and evaluated it as Peritheos's
  `thermal_reference_state` model, which is not what Dioptas computes:
  Dioptas 0.10.0 evaluates the record's isotherm about a fixed 298 K
  reference with temperature-shifted `K0` and `K0'` and adds
  `alpha(T)*K0(T)*(T - 298 K)`, which Peritheos does not implement. For the
  Martinez et al. (1996) aragonite coefficients with `Tr` = 298 K the two
  differ by 0.7 GPa at 800 K and `V/V0` = 0.9, and by 3 GPa at 1500 K and
  0.8. The error names the Dioptas correction. `AlphaKT` /
  `thermal_reference_state` in format 3, 4 and 5 files is unchanged. Python
  refuses the same records.
- A legacy Dioptas format-2 file is refused when it states `units` other
  than the legacy convention (`GPa`, `K`, `angstrom^3/conventional_unit_cell`,
  which format 2 implies; the reader previously ignored the field), when a
  record has no `label`, and when two
  records' labels give the same generated identifier (previously both loaded
  under one identifier); the message names both labels. As in Python.
- **Behaviour change:** `EosRecord` and the `.eosmat` reader now reject these
  inputs, which the Python package rejects for the same record and call; each
  of these calls previously returned a value. Code that relied on them must
  pass a valid temperature or correct the file. No accepted value changes.
  - An isothermal record's `pressure`, `volume` and `bulk_modulus` return
    `EosError::InvalidState` (field `temperature`) for a temperature other
    than `temperature_ref`, within the new
    `REFERENCE_TEMPERATURE_TOLERANCE_K` (1e-8 K, the tolerance Python's
    `EOSRecord` applies to the temperature of its record methods; Python
    has no record `bulk_modulus`), and for a NaN, infinite or negative
    temperature. They previously ignored the temperature and returned the
    isotherm's value. Pass
    `record.reference_temperature`, or choose a record whose
    `eos.is_thermal()`.
  - A thermal record rejects a temperature that is not finite and greater
    than zero in every evaluation method. As in Python, 0 K remains valid
    for `AsymptoticDebyeTabulatedPressure` records, and a `Maltby2024` record
    accepts any finite, nonnegative temperature (its model applies its own
    limits). The
    `double_debye_helmholtz` and `double_debye_log_moment_helmholtz` records
    previously returned a value at 0 K.
  - A Hugoniot record compares its temperature with the initial-state
    temperature within the same absolute 1e-8 K, as Python and the Rust
    guide state, instead of a 1e-12 relative tolerance: a temperature up to
    1e-8 K away is now accepted, and an infinite one, which previously
    passed the relative comparison, is rejected. The load-time comparison
    of the initial state with the EOS parameters is unchanged.
  - The reader rejects a parameter that the record's model does not take
    (for example `K0_double_prime` on `BM3`, or an unknown thermal
    parameter), which it previously ignored, also in legacy Dioptas
    format-2 files, and a `temperature_ref` of `null`, which it previously
    replaced by the default.

  The Rust API is outside the Python stability contract; this pre-1.0 minor
  release makes the change without a deprecation period.
  `scripts/compare_rust_python_acceptance.py` (repository only) lists the
  remaining accept/reject differences over every bundled record.

- Document every public item of the `peritheos` crate and enable
  `missing_docs`. The crate, `isothermal`, `thermal` and
  `pressure_calibration` overviews and the main entry points
  (`EosRecord`, `load_eosmat_str`, `fit_isothermal_eos`,
  `propagate_model_uncertainty`, `monte_carlo_model_uncertainty`) have
  runnable examples, and the trait and record methods state units, volume
  normalization and reference state. The new `eosmat_file` example reads a
  file from disk, evaluates a record, checks the stated range and writes a
  format-3 copy.
- Input errors say what was wrong. Fitting and uncertainty functions name the
  argument, its length or the index and value at fault; a file that cannot be
  opened or written is named in the `EosmatError::Io` message (its
  `std::io::ErrorKind` is unchanged); an unsupported document reports the
  `format` and `format_version` it states; and a v5 document with a `format`
  key is no longer reported as v4. Error kinds and codes are unchanged.
- The published crate carries the MIT `LICENSE` and lists its contents
  explicitly; the Rust guide states which Python features have no Rust
  counterpart.
- `IsothermalEos` has a new provided method, `bulk_modulus_volume_derivative`
  (`dK/dV`): exact for `Holzapfel`, `BM2`, `BM2Reference`, `BM3`, `BM4`,
  `Murnaghan` and `Vinet`, otherwise a fourth-order central difference of
  `bulk_modulus` with step 2e-4 V (about 1e-12 relative). `IsothermalModel`
  (EOSMAT) forwards it and `bulk_modulus_derivative` to the model it holds;
  it used the trait defaults. `MultiOscillatorGruneisen` uses
  `bulk_modulus_volume_derivative` for `K K'` and no longer calls the
  reference's `bulk_modulus_derivative`, so an implementor's override of the
  latter no longer affects it. Its `bulk_modulus` refuses a difference near a
  pole (see Fixed) and it has a public `check_difference_distance`.
- The `.eosmat` reader accepts a `MultiOscillatorGruneisen` (`Sokolova2016`)
  thermal component without `n` when its reference is `Holzapfel`, and uses
  the reference's `n`, as the Python model and
  `MultiOscillatorGruneisen::new` do. It previously required `n` and rejected
  a record the Python package loads. Every record it loaded before gives the
  same values.
- A missing model parameter is reported with the component and the type or
  model the file states (`thermal type "MieGruneisenDebye" requires parameter
  n, ...`) instead of `model None is missing parameter n`, a `null`
  parameter as one that must be a number, and the other component errors no
  longer print `None` or `Some(..)`. In a legacy Dioptas format-2 file the
  message adds what Dioptas 0.10.0 substitutes for the omitted value (the
  lattice volume, the formula's atom count or atomic numbers, the thermal
  component's `n`, `q` = 1 or 298.15 K) and that Peritheos does not. Such
  records still do not load, as in Python; the Rust guide documents which
  legacy records load and why. Error kinds and codes are unchanged.
- The `peritheos` crate requires `serde_json` 1.0.157 or later, the first
  release patched for RUSTSEC-2026-0649, RUSTSEC-2026-0650 and
  RUSTSEC-2026-0659. A dependent crate could previously resolve an affected
  version. The repository lockfile already used 1.0.157.
- `AsymptoticDebyeTabulatedPressure` evaluates `bulk_modulus` (and so
  `isothermal_compressibility`) and `thermal_expansivity` on its closed
  reconstruction domain, and `DebyeTabulatedThermalPressure` its
  `thermal_expansivity` up to the electronic table's end points, as in
  Python. The centred difference stepped outside the domain, so the stated
  bounds were refused; `EosRecord::bulk_modulus` now also accepts 0 K for
  the asymptotic model, whose pressure it already accepted. Interior values
  are unchanged bit for bit.

### EOSMAT v5

- `scripts/apply_catalog_revision.py` can correct the particle-velocity interval
  of a Hugoniot record's `branch_domain`; it undoes byte for byte. A
  `pressure_basis` it moves to the sidecar's `range_evidence` takes its usual
  place there. It can also correct the data span kept there
  (`data_pressure_gpa`, `data_temperature_k`).
- Stated limits that contradicted their own record are corrected in six records
  by catalog revision, so `check_validity=True` accepts different states; no
  coefficient changes. The Duffy and Ahrens (1995) MgO, Noguchi et al. (1999)
  NiO and Brown et al. (2000) iron Hugoniots now accept both ends of their
  stated ranges. The Zhu et al. (2025) gold and platinum records accept
  zero-pressure states up to their highest temperature. The Gleason et al.
  (2008) epsilon-FeOOH V/V0 range is that of its 300 K curve instead of the
  measured hot volumes.
- The stated V/V0 limits of five more records now agree with their stated
  pressure limits, so both ends are accepted with `check_validity=True`; no
  coefficient changes. They are the published fit at the stated pressures:
  Cohen and Lin (2014) FeSiO3 bridgmanite, Finkelstein et al. (2017) Mw78
  (neon), Xu et al. (2020) Al-bearing phase D and both Criniti et al. (2023)
  Fe-bearing Al-phase D records. The highest fitted row of Criniti et al.
  (37.92 GPa) is still refused at its measured volume, where the fits give
  slightly more than the stated 38 GPa.
- The stated limits of the Mookherjee et al. (2015) GGA record of the 3.65 Å
  phase are now the published fit at the volume limits of the calculated
  states in the paper's Table 3 (120 and 220 Å³): -5.893017 to 93.825207 GPa
  instead of -8 to 115 GPa. Its data range is the pressures printed there, -5.9
  to 97.0 GPa. States beyond the limits, among them the one that
  Figure 3 plots at 230 Å³ without tabulating it, are refused with
  `check_validity=True`; no coefficient changes.
- The stated limits of the two experimental Mookherjee et al. (2015) records of
  the 3.65 Å phase now follow their published fits instead of the largest and
  smallest measured volumes, so both ends are accepted with
  `check_validity=True`; no coefficient changes. The third-order record keeps
  0-41 GPa, with V/V0 0.771012 to 1. The fourth-order record ends at the
  smallest measured volume, V/V0 0.767993, where its fit gives 39.122713 GPa.
  Low-pressure observations with volumes slightly above V0 are now refused at
  their measured volumes. The 41 GPa observation is refused by the third-order
  record at its measured volume and by the fourth-order record at its pressure.
- The notes of the Finkelstein et al. (2017) Mw78 helium record say that its
  highest fitted row (55.542 GPa) is refused with `check_validity=True` at its
  measured volume, where the fit gives a higher pressure. Its limits and
  coefficients are unchanged.
- State one range per record: `validity`. It takes the pressure basis
  (`pressure_basis`, the codes of the former top-level
  `pressure_range_status`). Readers still accept the legacy
  `experimental_pressure_range_gpa`, `experimental_temperature_range_k` and
  `pressure_range_status` in every version with their old meaning, so
  existing files load and enforce exactly as before. A `validity` object
  without a bound still loads, saves and passes the schema (it enforces
  nothing); every bundled record states at least one bound, and the catalog
  revision tool requires one. New v5 exports of programmatic records no
  longer repeat `validity` as experimental ranges. The audit block
  `range_evidence` keeps the span of the data behind a fit
  (`data_pressure_gpa`, `data_temperature_k`); `summary()` and `overview()`
  show it as the experimental data range, reading only this block from a
  bundled record's sidecar. A v3 or v4 export from another version (the
  default `get_material_document(id)`, `convert_eosmat`,
  `Material.to_eosmat(3/4)`, the Rust v3 export) writes the range back in the
  legacy fields, from `validity.pressure_basis` and `range_evidence`
  (including its export bookkeeping `legacy_validity`), so the historical
  exports of every bundled record, with the sidecar merged or the record file
  alone (`include_audit=False`, which reads only the `range_evidence`
  blocks), are byte-identical before and after the single-range migration. A
  conversion to a file's own version leaves its range fields as they are (a
  v3-to-v3 conversion still rewrites errors in historical units, as before).
- `EOSRecord.summary()` of a record in the single-range form shows its
  stated `validity` range on the validity line and the data span on a
  separate "Experimental data range" line; where the migration made
  `validity` from the experimental ranges, that range is now the validity
  line, no longer an enforced data range. The validity line of an
  isothermal or Hugoniot record no longer prints its temperature, which is
  always `temperature_ref`. In `Material.summary()` the T column of an
  isothermal or Hugoniot record shows its reference temperature, the only
  one it accepts (`overview()` gives it as
  `ranges.effective.accepted_temperature_k`): records that stated no
  temperature bound now show it instead of "-", and the isothermal records
  listed in the next entry show it instead of their wider stated interval.
- Catalog search uses the range `check_validity=True` enforces
  (`EOSRecord.validity`) instead of a per-quantity fallback to experimental
  ranges, so search and checked evaluation never disagree; an isothermal or
  Hugoniot record is found at its reference temperature only. This changes
  the search results of bundled records whose stated temperature interval
  differed from what is enforced: `argon_fcc_ross_1986_errandonea_2006_bm3_refit`,
  `ca_perovskite_wang_1996_preferred_bm3`, `cementite_li_2002_bm3`,
  `fe_bearing_al_phase_d_criniti_2023_bm3_1`,
  `fe_bearing_al_phase_d_criniti_2023_vinet_2`, `iron_miozzi_2020_bm3`,
  `iron_miozzi_2020_vinet`, `lead_fcc_fortes_2019_bm4_1` and
  `sro_liu_1973_bm3_1` were found across a temperature interval and are now
  found at their reference temperature only; the thermal
  `kcl_b2_ma_2024_bm3_mgd`, whose `validity` states no temperature bound, was
  found at 300 K and no longer matches a temperature query.
- Add the repository tools `scripts/migrate_single_range.py`, which moves
  bundled records to the single range without changing enforcement (bound in
  the audit-split receipt as `single_range`), and
  `scripts/check_single_range.py`, which compares every record's enforced
  range, the v3/v4 exports and the summary of every record in two catalogs
  (`--bundled --before-rev REV` reads the before catalog with that commit's
  library). `scripts/apply_catalog_revision.py` adds records in the
  single-range form (or, before a material is migrated, the legacy form; never
  mixed), refuses a `validity.temperature_k` on a record without a thermal
  model, and revises the bounds of a `validity` the migration created, exactly
  undoably.

- Standardize file errors to their parameter units and covariance entries to
  the product of their parameter units. V5 uses the existing readable native
  layout without uncertainty unit-switch fields. New authoring defaults to v5;
  loaded v2/v3/v4 files retain their interpretation and version.
- Keep every bundled material document in v5, with exact predecessor
  receipts for the migration and subsequent garnet additions.
  Preserve physical uncertainties, coefficients, observations, confidence and
  scientific classifications. Python and Rust read v5; legacy exports convert
  uncertainty back to model-volume units for older readers.
- Store each bundled material as a readable record file plus an audit sidecar,
  `peritheos/data/audits/<id>.audit.json`, holding `evidence`, the detailed
  pressure calibration and other audit blocks. Loading merges the sidecar by
  default (`include_audit=False` returns the record file alone); a missing
  sidecar raises `EosmatError` (`eosmat.audit_missing`). Standalone files keep
  inline evidence and need no sidecar. v3/v4 and `convert` exports remain
  complete. Coefficients, observations and classifications are unchanged
  (receipt `docs/data/eosmat-v5-audit-split.json`). Materials later written as
  complete inline files are split the same way with the repository command
  `scripts/split_eosmat_audits.py --add`.
- Add an optional record `check` block, placed after the record's label:
  `reproduction` (`reproduced`, `close`, `disagrees`, `untested`, a fixed
  mapping of the stored assessment), `compared` (`published_fit`,
  `peritheos_refit`, `source_equation`, `none`: what the headline refers to),
  `why` (for `close` and `disagrees`, a line generated from the stored
  coefficient table), `warning`, `warning_reason` (only with a warning),
  `source_check` (`verified`, `pending`, `unresolved`, `deferred`, renaming
  `scientific_validation.status`), `source_checked_on`, `source_note` and
  `audit`. It must agree with any evidence present.
- Word the generated `check.why` line in plain language, identically in Python
  and Rust: each failing coefficient with refit and published value, its unit
  (V0 in Å³, others from the overview unit table) and signed relative
  difference, then what the difference exceeds ("twice the combined error",
  "the agreement limit", "the published error"). A difference of 100% or more
  is given by the two values only; every failing coefficient is named (no
  "and N more"). A `close` record without a failed criterion says which
  coefficients could not be tested against the combined error and whether the
  paper, the refit or neither gives no error. Every bundled `why` line is
  refreshed with the new repository mode `scripts/apply_check_text.py
  --refresh-why`, which rederives every check block from unchanged evidence,
  refuses any change other than `why` and rebinds the audit-split receipt.
  Reproduction headlines, `compared`, warnings and sidecars are unchanged. The
  labels page now names the square root of the summed squared errors the
  combined error (the parity test is twice it); the test is unchanged.
- Add two optional curated audit texts copied into `check`:
  `scientific_validation.primary_source_check.record_note` (at most 300
  characters; shown as `check.source_note` in place of the verbatim
  `finding`, which is kept unchanged) and `scientific_validation.warning_reason`
  (at most 140 characters, one clause; shown as `check.warning_reason`, an
  error on a record without a warning). Python and Rust validate and derive
  both; the overview `check` and `record.summary()` (`Warning: <warning>
  <reason>`) include the reason. Add the repository tool
  `scripts/apply_check_text.py`; its post-split changes are bound as
  `check_text` entries in the audit-split receipt, so every pre-split file is
  still recovered byte for byte.
- Give bundled records a short per-record source note and every bundled
  warning a one-clause reason.
- Add the repository tool `scripts/apply_catalog_revision.py` and the ledger
  `docs/data/catalog-revisions.json` for changing the scientific content of a
  bundled material after the audit split: adding an EOS record, or setting a
  parameter's error or fixed flag, the error confidence, covariance,
  reference temperature, experimental ranges or validity bounds. Each revision
  records who decided it, why, its source, a rights statement, explicit
  forward and reverse operations and a content digest pinned by the
  audit-split binding. The tool derives an added record's refit-ledger row,
  assessment and `check`, keeps the manifest, primary-source audit, rights
  review and generated reports current, and loads the staged catalog before
  writing; `--check` shows the result, `--undo` reverses a material's latest
  revision and `--verify` checks the ledger. The audit-split binding, the
  v5-migration predecessor, the rights review and the scientific-snapshot
  lineage keep verifying through the revisions.
  Published coefficient values are not settable; values are validated before
  staging; a changed `check` headline must be acknowledged in the request;
  records pinned by other receipts or with a stale refit row are refused with
  the reason. `scripts/split_eosmat_audits.py --add` now refuses a material
  that already has a binding. The README and tests take catalog totals from the manifest
  instead of hard-coding them. Removing records and material-level fields are
  not supported yet. No bundled data changes.
- Catalog revisions state `parameter_error_confidence` as one standard
  deviation on bundled records whose source, or for Peritheos refits whose
  audit, states the stored errors as one standard deviation, where the
  revision tool can change the record; some records with such a statement are
  not yet changed. Error values are unchanged, propagated uncertainties are
  identical to floating-point rounding, and material summaries now print
  "1 sigma" for these records.
- Add `siderite_fe095mn005_litasov_2013_bm3_thermal`, the published
  high-temperature Birch-Murnaghan fit of Litasov et al. (2013), Table 1, by
  catalog revision. It was withheld because the abstract prints a different
  a0; the Table 1 value is stored by maintainer decision and the record's
  note states the conflict. It is not a default; the 300 K record remains the
  default.
- `scripts/inventory_distribution_licenses.py` runs on the split catalog
  again: it accepts a record file that differs from its rights-review pin
  when the audit-split receipt recovers exactly the pinned pre-split file (as
  `scripts/review_eos_structure_rights.py` does), and a structure row's
  `source` is taken from that recovered file, the text the review assessed.
  The licence inventory under `docs/data/license-inventory/` is regenerated
  for the current catalog; its release rows are unchanged.
- `scripts/apply_catalog_revision.py` can flag or give an error to a
  parameter stored as a bare number (it takes the object form with the same
  value), add a bound to an existing `validity` object, create a `validity`
  object that bounds and contains every stated experimental range, and correct
  `volume_basis.molar_mass_g_mol`; each undoes byte for byte.
- `scripts/apply_catalog_revision.py` names a material's default record with a
  `set_default` request (`default_records` entry with its expected current
  value). In the pre-split reference the new default takes the old default's
  per-record flags and the old default the new one's; without a previous
  default the record gets `default_for: <category>`. The audit-split binding
  keeps its split-time default flags and holds the revised ones as
  `revised_default_flags`, so the hash chain and the rights pin record the
  change, the original pre-split file is still recovered through the ledger,
  the undo is exact and `pre_split_view` (frozen historical fingerprints)
  still applies the original flags. Unknown records, a record of the other
  category, a pressure-scale variant, an explicit-selection record, a held
  equilibrium default and no-ops are refused; a record with a `check.warning`
  needs that warning as `acknowledge_warning`. `scripts/split_eosmat_audits.py
  --verify` now checks each record file's `default_records` against its
  pre-split reference. No bundled default changes.
- Fifteen materials now name their default record explicitly in
  `default_records`, each the record already used as the default, so no
  default calculation changes: alpha quartz, alumina, hcp beryllium, boron
  nitride, bridgmanite, tetragonal CaSiO3 perovskite, delta-AlOOH, FeO,
  forsterite, KCl-B1, (Mg,Fe)O (`mgfe60o`), Mo2C, niobium, seifertite and
  cubic SrSiO3 perovskite.
- `scripts/apply_catalog_revision.py` can set `parameter_uncertainty_convention`
  on a record that already carries it. The three Nisr et al. (2017) records
  now say that their 0.683 confidence level assumes a normal distribution,
  where the text said the confidence fraction is not specified. Values and
  errors are unchanged.
- `scripts/apply_catalog_revision.py` can make a `published` record a
  `refit` only when the files prove its stored coefficients are a Peritheos
  fit: the sidecar's `parameter_provenance` names a Peritheos fit for every
  free coefficient, the provenance dataset is bundled by the record's primary
  data check and fitted by its refit row, and the refit reproduces every
  stored free coefficient within 1e-5 relative (`not_a_refit` otherwise). A
  `derived` record stays derived. An added `evidence.fit_provenance` may hold
  only what the files back (dataset, the refit row's objective and selection,
  the record's free and fixed coefficients); every revision is now checked
  against the normative EOSMAT v5 schema, which requires more of a
  provenance. The assessment is re-derived in the same revision, so
  `check.compared` becomes `peritheos_refit` and must be acknowledged. No
  record changes in this release.
- A derived record whose `evidence.fit_provenance` documents the Peritheos
  fit behind its coefficients is compared as that stored fit (scope
  `independent_refit`, `compared: peritheos_refit`), not as a published fit.
  Of the bundled records this is the NiO principal Hugoniot of Noguchi et
  al. (1999); its assessment changes with a reassessment.
- `fixed` means held fixed in the final regression, also for a coefficient an
  earlier stage of a staged fit determined. When a record marks such a
  coefficient fixed and its refit row shows the stage,
  `scripts/validate_primary_eos_refits.py` keeps the coefficient's comparison
  unchanged under the row's `first_stage_parameters` (and the assessment's
  `fit.first_stage_parameters`) instead of comparing it as a free coefficient
  of the final fit, lists it as fixed and names the order of a row
  covariance that still covers it (`parameter_covariance_parameters`). A
  first-stage coefficient that failed a criterion is not moved, and one fixed
  at a literature value stays compared. A `fit_provenance` records such
  coefficients as `first_stage_refined_parameters` (new in the EOSMAT v5
  schema), with `refined_parameters` the final-stage ones; a revision can
  set both and checks them against the record's fixed flags. Statuses,
  published values and errors are not recomputed. The reconstruction
  reports draw a staged refit curve with its first-stage coefficients. No
  row changes until a record marks the coefficient fixed.
- A refit whose coefficients the data do not determine is judged by the
  objective-minimum rule, which generalizes the joint-fit rule: the published
  fit is reproduced only if the refit minimum of the objective is not lower
  than the objective at the published coefficients (within 0.1%);
  coefficients are not compared (`similar_criterion: objective_minimum`), and
  `check.why` gives both pressure RMSE values, identically in Python and
  Rust. The refit rows of the Benedict (2014) and Correa (2008) diamond
  double-Debye fits can say `refit_coefficients: not_determined` with the
  evidence computed at the refit minimum (numerical rank of the scaled
  Jacobian, bound-active coefficients); `--check` compares their refit RMSE
  and reduced chi-square to 1e-3 relative. Their reports keep the curve
  figure (source curve, refit minimum by its RMS) and drop the coefficient
  figures; the reports index counts them among the records with a stored
  coefficient or objective comparison.
  `scripts.generate_reconstruction_reports --check` now fails on any figure
  no record produces. The saved rows and the records' assessments
  change with a reassessment of the two records.
- A catalog revision can change a record that
  `docs/data/uncertainty-reconstruction-inputs.json` pins by digest: the pin
  is checked on the record as it was before any revision. The RbCl record of
  Farla et al. (2025) and the argon record of Ono (2020) now state their
  errors as 1 sigma.
- `scripts/validate_primary_eos_refits.py --check` compares every calculated
  number with its 1e-5 relative tolerance, not only those under listed keys.
  The source facts named in its `SOURCE_FACT_KEYS` (published, printed,
  fixed and observed values, their errors and ranges), text, counts and
  classifications still must match exactly.
- A freshly computed refit-ledger row takes its label, notes and coded
  recommendation from the current record. Rows of the reviewed
  parameter-scope cohort took them from an older snapshot, so
  `scripts/validate_primary_eos_refits.py --check` reported record text that
  the text tools had already replaced.
- Correct record text after a complete read of the catalog by independent
  reviewers: 113 records get corrected notes, validity or thermal notes, 55
  labels spell out an internal code (the Sakai et al. pressure scales, the
  Litasov et al. gold scales) and eight source notes are reworded. Each new
  text was drafted from a confirmed finding, checked against the record and
  its audit sidecar by a second reviewer and applied with the text tools;
  originals stay in the sidecars. No coefficient, range or classification
  changes.
- Rewrite 77 short material notes that held import paths, card-import
  history or curation remarks; five become empty. Originals stay in the
  sidecars. Longer material notes, whose shortening would drop caveats, are
  unchanged.
- Raise the material-notes limit of the record text standard from 300 to 600
  characters, since material notes carry structure and composition caveats
  that apply to every record. In 11 longer material notes, remove only a
  repository path, card-import and curation history, catalog identifiers and
  statements that name or justify the default record; every scientific
  caveat stays in its original wording. Originals stay in the sidecars.
  Notes that still exceed 600 characters, or whose import sentence is the only
  record of where the lattice or cell comes from, are unchanged.
- Catalog revisions of 2026-11-28, each recorded in the revision ledger:
  the 300 K isotherms of epsilon-FeOOH (Gleason et al. 2008) and
  pseudowollastonite (Sagatova et al. 2021) had a validity temperature range
  that excluded 300 K and failed every validity check; it is now 300 K. The
  validity range of the CaSiO3 perovskite refit of Wang et al. (1996) starts
  at its 300 K reference temperature. Osmium (Takemura 2004) marks V0
  as fixed. Five Peritheos refits and derived records state their errors as
  1 sigma (B4C, iron, Mo2C, the two Dewaele-anchored diamond records) and so
  does the Finkelstein et al. (2017) helium record. No coefficient changes.
- Further catalog revisions of 2026-11-28: K0 is marked fixed on the two
  Dewaele-anchored diamond records. A validity range from the reference
  temperature to the highest measured temperature lets the thermal records of
  B4C, forsterite (Katsura et al. 2022), ice VII, KCl-B1, nickel and NiO be
  evaluated at their reference temperature; their experimental ranges still
  state the span of the data. The stated 3.158-85 GPa range of the KCl-B2
  record of Ma et al. (2024) is enforced. The molar mass is corrected to the
  formula mass on six Mg0.9375Fe0.0625SiO3 bridgmanite records (103.8586 to
  102.35825 g/mol) and two MgGeO3 post-perovskite records (145.916 to
  144.932 g/mol). No coefficient changes.
- The default calculation of two MgAl2O4 high-pressure phases changes:
  CaTi2O4-type `mgal2o4_cati2o4` now defaults to the BM2 of Ono et al. (2006)
  and CaFe2O4-type `mgal2o4_cafe2o4` to the thermal HTBM record of Sueda et
  al. (2009), both in place of Funamori et al. (1998). The Funamori records
  remain selectable.
- The five Sakai et al. (2014) hcp Fe0.9Ni0.1 thermal records mark K0 and K0'
  as fixed, since they take both from the 300 K isotherm. No coefficient
  changes.
- Correct record and material text checked against the sources: the Sagatova
  et al. (2021) stability fields, eight material notes, the Pt scale of the
  Sakai et al. (2011) NaCl-B2 stress estimate, the CaIrO3 extrapolation
  caution and the isentropic coefficients of the Gong et al. (2004)
  bridgmanite record. Originals stay in the sidecars.
- The default calculation of three materials changes. Coesite now defaults
  to the coesite-I/II/III 300 K BM3 of Bykova et al. (2018) in place of
  Levien and Prewitt (1981), so its default range grows from 0-5.2 to
  0-36.9 GPa. The Fe10-Al14 bridgmanite
  `mg088fe010al014si090o3_bridgmanite` defaults to the BM3 of Fu et al.
  (2024) in place of their BM2. Pyrope defaults to the q-compromise Debye
  BM3 of Angel et al. (2022) in place of the 298 K isotherm of Milani et
  al. (2015), so its default is now a thermal model (reference 298 K,
  100-1700 K, 0-33.4 GPa) that also evaluates at 300 K, where the 298 K
  isotherm raised an error. Volumes at ambient conditions shift by up
  to about 0.5 %. The replaced records remain selectable. The pyrope
  material note now says that its cell parameter is the cube root of the
  Milani et al. (2015) V0, not of the default's.
- Five materials name the record they already use as their default, so no
  default calculation changes: magnesite
  (`mg0991fe0008mn0001co3_magnesite`, Redfern et al. 1993 with K0' fixed),
  MgSiO3 post-perovskite (Mosenfelder et al. 2009), NiO (Noguchi et al.
  1999), phase D (Shieh et al. 2000, run AntA) and hcp zinc (Dewaele 2019,
  Mao ruby scale).
- The Peritheos refit of the Ross et al. (1986) and Errandonea et al. (2006)
  argon data stores its residual-scaled errors and covariance (V0-K0
  correlation -0.99), and the siderite joint thermal refit states its errors
  as 1 sigma.
- The refit-ledger rows of the staged Hirose/Fei gold refit, the staged Fei
  (2007) NaCl-B2 refit and the Bykova (2018) coesite-IV refit take the
  parameter errors their records store, so catalog revisions that set those
  errors are no longer refused (`row_disagrees`). Rows of the unchanged
  records, and every verdict, are unchanged.
- The snapshot history check tests catalog revisions once, on the current
  catalog; it failed for a revised material that also has an older recorded
  change.
- Reword the description and notes of 39 bundled datasets in 30 materials
  and remove from three brucite datasets the sentences that the bundled data
  show belong to another dataset; several of the 39 rewordings also drop such
  sentences. Correct the notes of two argon Chen et al.
  (2010) datasets, which said there is no executable Chen EOS record; the
  material holds two, and the notes now say the datasets are diagnostic data
  of the record rebuilt from the rounded constants. Originals stay in the
  sidecars. No rows, coefficients or classifications change.
- `scripts/apply_check_text.py` also sets a bundled record's coded
  `usage_recommendation` (the source of `check.warning`), keeping replaced
  free text as `recommendation_reason` and binding the originals so every
  historical receipt still verifies.
- Name a material's default records once in a `default_records` map
  (`equilibrium`, `hugoniot`); bundled files use it. Per-record `default` and
  `default_for` flags remain valid and must agree with the map; v3/v4 exports
  write an explicit `default` flag on every record.
- Remove three generic statements repeated in every record; they are stated
  once in the EOS label guide.
- Add the audit block `superseded_record_text`: the verbatim original of each
  replaced `label`, `notes`, `validity.notes` and `thermal.notes`, with
  `superseded_on`. Python and Rust validate it, expose it through the record
  audit and carry it in v3/v4 exports. Add the
  [record text standard](docs/record-text-standard.md) and the repository
  tools `scripts/apply_record_text.py` and `scripts/check_record_text.py`.
- Add the material-level audit block `superseded_material_text`: the verbatim
  original of a replaced material `notes`, with `superseded_on`, stored at the
  top level of the sidecar and bound in the audit-split receipt.
  `scripts/apply_record_text.py` rewrites material notes with the input key
  `"(material)"`. Python validates the block and carries it in the complete
  document and v3/v4 exports; the Rust reader ignores it.
- `superseded_material_text` may also hold, under `datasets`, the verbatim
  originals of a dataset's replaced `description` and `notes`, keyed by
  dataset identifier, each with its own `superseded_on` (the top-level date
  belongs to the material notes). Python and Rust validate it and the schema
  describes it. `scripts/apply_record_text.py` rewrites dataset text with the
  input key `"(datasets)"` (guards `numbers` against the dataset's own
  fields, `dataset_length`, `forbidden_text`; a present field is never
  removed), and `--verify` and pre-split recovery restore it.
- Record the maintainer decision (2026-11-29) in the numerical redistribution
  review (`text_revision_decision`): rewording a dataset's `description` and
  `notes` does not need a new rights review. The text tool rebinds the
  declaration hashes in the review, its Shen and independent-lineage
  follow-up proofs, the optional-dataset policy and the observation-view
  registry, and the pins that chain them (`scripts/dataset_bindings.py`). It
  stores the hash of the reviewed declaration (`declaration_sha256`) with the
  originals; `--verify` shows that restoring the original text reproduces it
  and that every bound hash agrees with the current declaration. A binding in
  a file the tool does not know is refused (`unknown_binding`). Entry
  decisions and rationales are unchanged.
- `superseded_material_text` may also hold, under `source`, the verbatim
  original of a rewritten `source.pattern_qualification` with its own
  `superseded_on` (Python, Rust, schema). `scripts/apply_record_text.py`
  rewrites it with the `"(material)"` key; the text must equal the material's
  `qualification` in `calculated-pattern-inputs.json`, which the new
  repository tool `scripts/revise_pattern_inputs.py` corrects: it re-issues
  the replacement receipt's `inputs_sha256` with a dated `inputs_revisions`
  entry keeping the previous hash and text, moves the rights-policy pin,
  regenerates the rights review and corrects the CIF review with a dated
  `text_corrections` entry. `scripts/calculate_reference_patterns.py --check`
  requires every record to equal its input text.
- Correct the ice VIII pattern qualification (9.9 GPa row of Besson Table II).
- Bind the current wording of reworded catalog text, not only its stored
  original. Every recovery check puts the original back, so a hand edit of a
  reworded `label`, `notes`, `validity.notes`, `thermal.notes`, material
  `notes`, `source.pattern_qualification`, dataset `description`/`notes` or
  curated check text passed every verify mode once the receipt hashes were
  recomputed. The repository ledger `docs/data/text-revisions.json` now holds
  the digest of each field's current wording, appended per run by
  `scripts/apply_record_text.py` and `scripts/apply_check_text.py` (which
  refuse to build on a hand edit, in the dry run too) and, for a re-derived
  bound check field, `scripts/apply_catalog_revision.py` on apply and undo. `scripts/split_eosmat_audits.py --verify`,
  `scripts/apply_record_text.py --verify`, `scripts/apply_check_text.py
  --verify` and the new `scripts/text_revisions.py --verify [--base REV]`
  name the material, record or dataset and the field of any other wording,
  including a hand revert to the stored original and an empty value where
  the bound field is absent.
  The ledger holds no secret; it is append-only, and `--base` checks that the
  ledger at a base revision is unchanged, so every text change shows up as a
  reviewable entry. Its first entries were bound by a one-time tool run
  (`--backfill`); no record, sidecar, export or summary changed.
- Add the record audit block `statement_corrections` (Python, Rust, schema):
  a dated entry quoting an audit statement a later catalog revision made
  false, the fields it appears in, the correction, the revision and the
  record fields that revision set (`contradicted_by`), without editing the
  statement. The repository tool `scripts/apply_statement_corrections.py`
  adds and removes entries and binds them in the audit-split receipt;
  pre-split recovery removes them. `scripts/apply_catalog_revision.py --undo`
  refuses a revision an entry cites. Material sheets, reconstruction reports
  and the refit ledger page show the correction and a marker naming the
  revision instead of the statement; the primary-source audit report keeps
  its dated entries.
- Correct three superseded error statements: the gold Hirose/Fei refit's
  "catalog parameter errors remain unset" and the NaCl-B2 Fei (2007) staged
  refit's "catalog parameter errors and covariance are unset" and "Not stored
  as catalog parameter errors or joint covariance", made false by the
  2026-11-28 revisions that stored their errors.
- Shorten bundled record labels and the notes of the reviewed palladium, MgO
  and (Mg0.9Fe0.1)O sample under that standard; every replaced original is
  kept in the sidecars. Coefficients, ranges and classifications are
  unchanged.
- Add `EOSRecord.reproduction`, `compared`, `why`, `warning`,
  `warning_reason`, `source_check`, `source_note` and `audit`.
- Add `Material.summary()` and more forgiving material and record lookup.
- Add `EOSRecord.overview()` and `Material.overview()`: plain JSON data with
  the material, citation, model display names, default selection
  (`is_default`, `selected_when_no_default`, `default_hold`), the check
  headline with fixed display phrases, coefficients with errors, fixed flags
  and documented units, stored and enforced ranges, notes and the report link.
  `include_audit=True` adds the pressure scale from the sidecar. Add
  `material_overviews()`, `write_material_overviews(path)` and the schema
  `peritheos/data/overview-v1.schema.json` (`overview_version` 1), and the
  commands `python -m peritheos show <material> [record] [--json]` and
  `python -m peritheos list [query]`.
- Render both `summary()` methods from the overview: one `Default` line, the
  check as `<headline> (<compared>). <why>`, each warning once, fixed
  coefficients as `fixed` with any published error marked as such, long
  computed numbers rounded for display only, labelled validity and
  experimental ranges, and a unit note only for coefficients whose unit is not
  documented.
- Out-of-range errors name the quantity, value and exceeded bound; looking up a
  deferred bundled record says it is deferred and how to read its document.
- Update the Rust EOSMAT reader for the record file and audit sidecar layout,
  the check fields (`EosRecord::compared()`, `why()`, `warning_reason()`,
  `source_check()`, `source_note()`, with `Compared` and `SourceCheck`) and
  `default_records`.
- Lead each reconstruction-report section with its headline and warning, show
  only recorded content and state shared conventions once per page; the report
  index counts records by headline. Material summaries show the headline,
  warning marker and source finding per record and link the reconstruction
  report instead of repeating its comparison table.
- Document the record/sidecar layout with an executable example in the EOSMAT
  v5 reference. Remove hard-coded catalog counts and record-by-record narrative
  from the validation and catalog guides in favor of the generated reports;
  retire `scripts/generate_validation_summary.py`.

### Fixed

- `peritheos.materials.__all__` lists `HUGONIOT_PATH_KINDS` and
  `HUGONIOT_BOUNDARY_STATUSES`, the accepted values of
  `HugoniotRecord.path_kind` and `HugoniotBranchDomain.boundary_status`, like
  the module's other Hugoniot vocabularies.
- `AsymptoticDebyeTabulatedPressure.bulk_modulus`,
  `isothermal_compressibility` and `thermal_expansivity` work at the bounds
  of the stated reconstruction domain (for example `V/V0` = 0.6 and 1.0 and
  3000 K for `gold_yokoo_2009_pvt_reconstruction` and
  `platinum_yokoo_2009_pvt_reconstruction`), where `pressure` already
  worked: their centred difference stepped outside the domain and raised
  "Volume lies outside the reconstruction domain". Where a centred step
  would leave the domain, a one-sided second-order difference with the same
  step is used; it agrees with the analytic volume derivative of the model
  to better than 1e-9 relative at the bounds, as the centred difference does
  just inside. Interior values are unchanged bit for bit. `bulk_modulus`
  also accepts 0 K, which `pressure` accepts for this model;
  `thermal_expansivity` still needs a positive temperature.
  `DebyeTabulatedThermalPressure.thermal_expansivity` uses the same rule at
  the electronic table's end points. Rust matches.
- `check_validity=True` and `within_calibration_range()` accept a state
  within `1e-6 * max(1, |bound|)` of a stated bound instead of
  `16 * machine epsilon`. Where a record's pressure and `V/V0` bounds are
  solved from each other through its model, the solved bound is stored to
  six decimal places or finer, and the state at the other, exact bound was
  refused by round-off, for example
  `get_eos_record("namg2al5sio12_cf_kawai_2012_bm3_1").volume(150.0,
  check_validity=True)` ("V/V0 0.708589 is below the lower bound
  0.708589"). At the bundled catalog's stated pressure and `V/V0`
  endpoints, the states this newly accepts miss a solved bound by at most
  7.1e-7 relative (Akber-Knutson et al. 2005 GGA, Kawai 2012 CF and NAL,
  Cohen and Lin 2014 FeSiO3 post-perovskite, Anderson et al. 1989 gold at
  3000 K and Finkelstein et al. 2017 in helium). Endpoints that miss by
  more than the bound's stated precision are still refused, for example
  `platinum_dorogokupets_oganov_2007_vinet_4` at 262.523 GPa and 3000 K.
  Catalog search uses the same closed intervals.
- `Maltby2024Published.volume` (and the `argon_fcc_maltby_2024_published`
  record's `volume`) names the documented 8--26 cm^3/mol volume window when
  no stable root lies inside it, for example at 0.51 GPa and 300 K, whose
  stable root lies just beyond 26 cm^3/mol. The window is unchanged: the
  record's validity note states it.
- The repository-only `scripts/inventory_distribution_licenses.py` runs
  again after the post-release serde and serde_json updates. It now checks
  that the `--cargo-metadata` input resolves the `Cargo.lock` of the
  inventoried 0.17.3 sdist, so the Rust component rows stay those of the
  released binaries, instead of requiring the checkout's `Cargo.lock` to
  equal it. Dependency versions that differ in the checkout are listed in
  `summary.json` as `local_dependency_changes_since_release`. The licence
  inventory is regenerated: only local-checkout columns change (the local
  hashes of files edited since the last generation, and the replaced serde
  notice files); release rows and the Rust component rows are unchanged.
- The repository-only importer `scripts/import_dioptas_eos_database.py`
  refuses a Dioptas `AlphaKT` thermal component with the readers' message,
  whether or not it states `Tr`. It previously mapped `AlphaKT` to
  `thermal_reference_state`, a different law from the fixed-298 K
  effective-pressure correction Dioptas evaluates; such a document only
  failed to load because the Dioptas entries state no `Tr`, and one that
  stated `Tr` would have been migrated to the wrong model. A run over the
  complete Dioptas 0.10.0 database therefore stops at its first `AlphaKT`
  entry. The Dioptas integration guide no longer says the type is
  normalized to `thermal_reference_state`; it states the Dioptas law and the
  cited papers from which the affected catalog records were re-derived.
- `Material.from_eosmat(load_eosmat(path), require_primary_validation=False)`
  builds an executable material from an unmodified Dioptas 0.10.0 format-2
  file, the route `convert_eosmat` names for such a file and the Rust reader
  already supports. It previously failed for every such file with
  `MaterialError: Invalid EOS record '<unknown>': 'scientific_validation'`.
  Identifiers are generated from the name and labels as in Rust, each
  component's `type` selects its model, and the records have status
  `pending_primary_source_check` unless the record states one, so the default
  `require_primary_validation=True` rejects them. Values equal the Rust
  reader's, bit for bit where SciPy's `scipy.constants.R` is the exact
  8.31446261815324 the crate uses (older SciPy releases round it to
  8.314462618, about 2e-11 relative in Debye and Einstein thermal
  pressures). As in Rust, an `AlphaKT` thermal component is refused because
  Dioptas evaluates it with its own fixed-298 K effective-pressure
  correction, and so are `units` other than the legacy convention (`null`
  previously raised `AttributeError`, and other volume units were used as a
  label without conversion), a `model`
  that contradicts the `type` (previously the `model` won), and two labels
  that give one identifier. An empty material identifier is treated as
  absent. A record that omits a parameter its model requires is rejected,
  and for these files the message adds what Dioptas substitutes and that
  Peritheos does not.
- `validate_eosmat_document` and `Material.from_eosmat` reject a record's
  `temperature_ref` that is not a number (`null`, a string such as `"300"`
  or a boolean), negative, or 0 K on a thermal or Hugoniot record, as the
  EOSMAT reference requires. The Python reader previously converted a
  numeric string and accepted a negative value. The Rust reader already
  rejected strings, booleans, negative values and 0 K on a thermal record;
  its new rejection of `null` is listed under Rust crate.
- `python -m peritheos` writes output redirected to a file or pipe as UTF-8
  when the stream's encoding is another one, keeping its error handler. On
  Windows `python -m peritheos list > materials.txt` failed with
  `UnicodeEncodeError`, because the ANSI code page cannot encode every
  catalog formula. A console and an encoding named in `PYTHONIOENCODING` are
  left as they are, and so are the streams of a program that calls
  `peritheos.__main__.main()` itself.
- `write_material_overviews()` and `to_json(path)` of `FitResult`,
  `HugoniotFitResult` and `AcousticFitResult` write `\n` line ends on every
  platform. On Windows they wrote `\r\n`, so
  the same result gave different file bytes there.
- Error messages for first-use mistakes name the offending value and the valid
  choices; exception classes and their built-in bases are unchanged. An
  unknown or missing EOSMAT model names the file's version, the record and
  the supported models (it said "v4" for a v5 file); an unsupported
  `format_version` names the value and lists v5; wrong units print the units
  found and the required spelling; invalid model parameters say which are
  missing or unknown and what the model takes; `Material.from_eosmat(path)`
  points to `load_eosmat(path)`; `create_eosmat()` lists the model names and
  prints a rejected identifier; an isothermal record given a temperature says
  to omit it or choose a thermal record; an EOS error raised through
  `EOSRecord.pressure()` or `volume()` adds the record, the volume with its
  V/V0 (or the pressure) and the temperature; `confidence` outside (0, 1) and an
  unknown `EOSUncertainty.evaluate()` quantity print the value and the
  available quantities.
- `fit_rt_eos()`, `fit_thermal_eos()` and `fit_joint_eos()` check the
  parameter names before fitting: a parameter missing from `initial` and
  `fixed`, a misspelled one, or an instance or name passed as the EOS class
  raises `ConfigurationError` (a `TypeError`, as before) listing the model's
  parameters instead of a bare `__init__()` message. An initial value outside
  its bounds names the parameter and the interval.
- `python -m peritheos show` and `list` suggest shell commands instead of
  Python calls after a failed lookup, `show FILE.eosmat` explains that it reads
  bundled materials only, and a file error is stated once instead of twice.
  `create` and `convert` onto an existing file say that it is kept and what
  to do, and a file name that is no valid material ID points to `--id`.
- `resolve_dataset_observations()` without the optional datasets says that
  the reviewed observation views come with `peritheos[datasets]` instead of
  only `Unresolved observation view: undeclared_evidence_kind`.
- Documentation examples that did not run as printed: the fitting, uncertainty,
  thermoelastic-property, DAC and Hugoniot pages now define their data, and the
  range-check example of the pressure-standards page catches the error it
  demonstrates. On the datasets page the FeS example no longer replaces the
  coesite `dataset` that the column-access examples use. The Dioptas page
  reads the example file it links instead of a missing `sample.eosmat` and
  lists v5 among the formats the reader accepts. The API reference, API
  stability and Dioptas pages no longer repeat stale catalog counts. The
  examples of the EOSMAT v5 overview and record reference (with the files
  they print), the Dioptas, dataset-pressure-reduction and contribution
  guides and the equation pages now run in the routine checks too, and the
  printed "Expected output" of the Mie-Gruneisen example is compared.
- Thermal-model fixes found by a consistency sweep of the catalog:
  `AsymptoticPowerLawMieGruneisenDebyeExcess.thermal_internal_energy`
  includes the `T^2` excess term, so it equals `F + TS` and its temperature
  derivative is `C_V` (for `platinum_zhu_2025_pvt` at 0.8 V0 and 2000 K it
  was 46222.24 and is now 49933.03 J/mol; `mgo_zhu_2025_pvt` 81995.75 to
  81443.35; `gold_zhu_2025_pvt` has no excess term and is unchanged).
  `QCompromiseDebye` evaluates scalar states on its Python path (a subclass
  or a reference EOS without a native kernel), which raised
  `AttributeError`. The Python Debye function no longer raises `OverflowError` for
  arguments above about 5.6e102, so the double-Debye models evaluate at
  temperatures near zero. Python and Rust both evaluate the limit
  `pi^4 / (5 x^3)` without forming `5 x^3` once that overflows (above about
  3.3e102), which made both return 0 there: the limit is a normal float up to
  about 9.6e102 and underflows to 0 only above about 2e108.
  `AsymptoticDebyeTabulatedPressure` volume and temperature inversion report
  a temperature or volume outside the reconstruction domain as such, not as
  a shape mismatch.
- Empty arrays returned by the Rust extension are allocated by NumPy. They
  kept a dangling data pointer and zero strides, which NumPy 1.22 (the
  declared minimum) reads through in binary ufuncs: with NumPy 1.22,
  `rt_eos.pressure(np.empty(0)) + np.empty(0)` or the pressure of an empty
  volume array for a model such as `gold_zhu_2025_pvt` ended the interpreter
  with a segmentation fault. NumPy 1.23 and later were not affected.
- `import peritheos` and record overviews work under
  `np.seterr(all="raise")`. The open lower temperature bound was made with
  `np.nextafter(0.0, 1.0)`, which raises an underflow there; it is now
  `math.ulp(0.0)`, the same value.
- The Monte Carlo summary averages deviations from the first sample, so an
  output whose samples are all equal (nothing sampled) has a standard error,
  covariance and interval width of exactly zero. The rounded mean of the
  values left a spread of a few ulp. Other results change only at roundoff.
- Volume inversion stays on the expansion branch connected to `V0`, in Python
  and Rust. That branch ends at the isotherm's pressure minimum or where the
  model can no longer be evaluated; the search stepped past both. Two classes
  of result change, all at high temperature near an isotherm's pressure
  minimum, and some inside a record's stated pressure-temperature range:
  - A target below the minimum returned a volume on a later branch and is now
    out of the invertible range. `iron_zhang_2025_fit1_birch_murnaghan_3_mgd`
    at 22.95 GPa and 6149 K (inside its stated range) returned 486.0 V0; the
    isotherm's minimum is 30.09 GPa. `kcl_b2_tateno_2019_vinet_4` at 4.2 GPa
    and 2560 K returned 23.56 V0. `diamond_correa_2008_double_debye_log_moment_5`
    at 0 GPa and 10000 K returned 3.822 V0 on a later branch and now returns
    the connected root, 1.597 V0.
  - A target just above the minimum, reached between two search steps, raised
    an error (often an invalid Debye argument) and now returns the connected
    root: `iron_dewaele_2006_vinet_thermal` at 13.6779 GPa and 3650 K gives
    1.2883 V0 and `mgo_speziale_2001_bm3_2` at 0 GPa and 1981.5 K gives
    1.1251 V0, both inside the stated range.

  `python scripts/sweep_numerical_consistency.py --unreachable` (repository
  only) lists, for every bundled record, the states of its stated validity
  grid that have no root on the `V0` branch. A target the branch does not
  reach is outside the invertible range, even if pressure falls to it again
  at a larger volume. When the next search step cannot be evaluated, the
  interval up to the boundary of the evaluable region is now bisected and
  searched, so a root just before it is found; the same applies to each
  direction of the temperature search, which therefore also returns the root
  nearer the reference temperature in more cases (`gold_hirose_2008_bm3_fit1`
  at 0.85 V0 and 40.878 GPa gave 7.24 K and now gives 5763.27 K; its bulk
  modulus `167 - 0.028 (T - 300)` GPa is non-positive above 6264.29 K). A non-finite result that ends a
  search with no root is still reported as `EosNumericalError`; a state the
  model rejects is reported as outside the invertible range. A target below
  the minimum is an `EosValidationError` (outside the invertible range) also
  where the old search ran on past the minimum until the model returned a
  non-finite result, reported as `EosNumericalError` (for example
  `platinum_dorogokupets_oganov_2007_vinet_4` at 300 K and -109 GPa; the
  isotherm's minimum is near -36.5 GPa). Temperature
  inversion no longer fails when one search direction reaches a temperature
  the model cannot evaluate before the other brackets the root (for example
  `aragonite_martinez_1996_bm2_2` at V0 and 14.9 K). For a target below the
  minimum, the search stops refining the minimum as soon as it is clearly
  above the target. The 5 % expansion
  steps can still step over a very shallow pressure minimum; the equation
  reference describes this limitation.
- `MultiOscillatorGruneisenThermalEOS` (the `*_sokolova_2013_holzapfel_*`
  records) rejects a volume at or beyond the reference isotherm's spinodal,
  where the bulk modulus or the Gruneisen denominator `3K - 2Pt` stops being
  positive, with an `EosValidationError` naming the volume ratio. It
  integrated the Gruneisen parameter across its pole there, for tens of
  seconds, and returned a meaningless pressure
  (`gold_sokolova_2013_holzapfel_4` at 1.4 V0 and 300 K gave -20.30 GPa).
  The check runs, in Python and Rust, on the state and on every quadrature
  node between V0 and V, so it costs no extra evaluation. A volume inversion
  whose root lies just before the pole now returns it (gold at 298.15 K:
  -20.195 GPa gives 1.36474 V0, where the old search stepped past the pole
  and failed). The next entry describes `bulk_modulus` near the pole.
- The Rust adaptive Simpson quadrature, which the multi-oscillator model no
  longer uses, reports a panel that has not converged after 24 halvings as
  `ConvergenceFailed` instead of returning the estimate. Its users are the
  Debye function, the integrated Gruneisen exponent of the q-compromise model
  and the cold energy of the Debye anharmonic model; none of their results
  changes inside a record's validity range.
- `MultiOscillatorGruneisenThermalEOS` (the `*_sokolova_2013_holzapfel_*`
  records) evaluates `K K'` in its Gruneisen parameter as `-V dK/dV` of the
  reference isotherm instead of `K` times a central finite-difference
  `dK/dP` (relative step 1e-6), and integrates the Gruneisen parameter with
  the same globally adaptive 21-point Gauss-Kronrod rule in Python and Rust
  (Rust used adaptive Simpson, Python QUADPACK). `dK/dV` is exact for
  Holzapfel, the Birch-Murnaghan orders, Murnaghan and Vinet, and otherwise
  a fourth-order difference accurate to about 1e-12. The old difference
  carried a rounding error of up to about 3e-10 relative at V0, which the
  Gruneisen denominator `3K - 2Pt` amplifies towards the pole at `x_p`.
  Changed results, compared with a 34-digit evaluation of the same model for
  every Sokolova record (thermal pressure relative at 1000 and 2000 K; at
  298.15 and 300 K, where it is near zero, absolute in GPa or relative where
  it exceeds 1 GPa; bulk modulus relative at 300 and 2000 K):

  | Volume ratio `x` | Thermal pressure, hot: before | now | near `T_ref`: before | now | `bulk_modulus`: before | now |
  |---|---|---|---|---|---|---|
  | 0.6 to 1 | 6.6e-10 | 1.9e-15 | 4.5e-12 | 1.5e-15 | 1.4e-5 | 4.5e-10 |
  | 1 to 1.25 | 7.4e-10 | 3.3e-15 | 1.4e-11 | 1.5e-15 | 1.1e-3 | 3.8e-9 |
  | `1e-2 <= 1 - x/x_p <= 1e-1` | 6.5e-9 | 2.6e-14 | 7.2e-10 | 7.1e-15 | 4.9e-3 | 3.0e-8 |
  | `1e-4 <= 1 - x/x_p < 1e-2` | 8.6e-7 | 2.7e-12 | 7.5e-8 | 2.8e-12 | 1.5e-2 | 1.0e-4 |
  | `1e-7 <= 1 - x/x_p < 1e-4` | 1.6e-3 | 3.6e-9 | 2.7e-4 | 3.6e-9 | | refused or 3e-8 |

  The bulk modulus changed most, because its finite difference of the total
  pressure differentiated the noise of the old integral: for example
  `gold_sokolova_2013_holzapfel_4` at 1.2 V0 and 2000 K was off by 4.7e-4
  relative and the MgO record by 1.4e-4; both are now within 3e-10. Close to
  a pole where `K` reaches zero (records with `t > 0`, such as gold at
  `x = 1.37589`) the noise of the finite-difference `K'` dominated: gold at
  1000 K and `1 - x/x_p = 1e-7` gave 111.953 GPa in both Python and Rust
  instead of 112.0558 GPa. Within about 1e-4 of a pole where `3K - 2Pt`
  reaches zero (records with `t < 0`) the remaining thermal-pressure error is
  the rounding of the integrand itself, whose denominator cancels. The bulk
  modulus, a central difference with relative step `h = 1e-6`, has a
  truncation error of about `(h / (1 - x/x_p))^2` there: it was 1 % off
  1e-5 below the pole and wrong by orders of magnitude 1e-6 below it. It
  now raises `EosValidationError` when the pole is within 100 difference
  steps (estimated from `3K - 2Pt` at the two difference points), so a
  returned value is within about 1e-4; this applies to the native, Python
  and Rust paths and to the quantities derived from it, such as
  `isothermal_compressibility` and `thermal_expansivity`. Values farther
  from the pole are unchanged, and a `K = 0` pole (gold) is never refused.
  The equation reference states these limits. Python and Rust (directly
  built or loaded from EOSMAT) now agree to the accuracy above. Before, the
  thermal pressure of the Python path without a native model differed from
  the native one by up to 3.9e-10 relative between 0.6 and 1.25 V0 and
  sporadically by up to 4.8e-4 nearer the pole (copper record at 1000 K,
  1e-7 below it; gold 5.9e-5 at 1e-6), and their bulk moduli by up to 13 %
  (silver record, 1e-4 below the pole). The model now evaluates `K K'` as
  `-V dK/dV` from the reference's closed form or from the difference of its
  `bulk_modulus`; a `bulk_modulus_derivative` override on a Python reference
  isotherm subclass (or Rust implementor) is no longer used. Evaluation is
  also faster: 10,000 gold states at 0.7-1.15 V0 take
  6 ms natively and 0.2 s on the Python path instead of 55 ms and 2.5 s,
  and 4-6 ms and 0.2 s instead of 36-49 ms and 5.6 s with a Vinet, BM3 or
  natural-strain reference. A state within 1e-5 of the pole took up to about
  10 s in Rust (`bulk_modulus` of the gold record) and a volume inversion
  with its root near it up to about 75 s; each now takes under a
  millisecond. A tensile target far below the reachable range, whose search
  bisects towards the pole, now fails at once as outside the invertible
  range: `volume(-1e4, 298.15)` took over a minute for
  `gold_sokolova_2013_holzapfel_4` and 26-34 s for the MgO and tantalum
  records. A user-defined Python reference isotherm whose methods accept
  only scalars, or return one-element arrays, works as before.
- Correct reproductions that were wrong as reproductions; no published
  coefficient, error or range changes. The four Sakai et al. (2014) records
  with V0 fixed at the Dewaele value are refitted as the paper fitted them (V0
  fixed, K0 and K0' free): all four still disagree, now for K0 and K0' outside
  the published error instead of a refit V0. Comparison rows record which
  criterion decided their `similar` flag in `similar_criterion`: the printed
  source error (Sakai 2014, Yamazaki 2012, Fei 2004 and Fei 2007 platinum),
  the Miozzi (2020) audit's 5% relative limit, or the new joint-fit rule; and
  `check.why` names that criterion, identically in Python and Rust, where it
  said "the agreement limit" before. The six Dorfman (2012) co-compression
  records replace a hard-coded failure by the joint-fit rule (the replay finds
  a lower Equation (3) minimum than the published coefficients, so the joint
  fit is not reproduced); all six still disagree, and the gold K0-fixed line
  now says its K0' is within the published error but the joint fit does not
  reproduce the published coefficients. No verdict changes. The registered
  Ross/Errandonea argon refit row carries the refit's residual-scaled errors.
  The staged Fei (2007) NaCl-B2 and neon diagnostics store the calculated
  cold-stage values under `cold_stage_parameters` instead of the source-fact
  key `fixed_parameters`. Five rows whose saved diagnostic numbers had
  drifted (up to 2.8e-4 relative in an ill-conditioned diagnostic) are
  refreshed. `validate_primary_eos_refits.py --check` now lists only the two
  rank-deficient diamond double-Debye fits.
- `scripts/apply_catalog_revision.py` takes a `reassess` request: it
  recomputes the refit-ledger rows of named existing records after their
  reproduction code changed and re-derives their assessments and `check`,
  with no record field changed, the same receipts, acknowledgement, `--verify`
  and exact `--undo` as other revisions. Values the `--check` comparison
  accepts keep their saved digits.
- Correct volume-uncertainty propagation at EOSMAT boundaries. Read historical
  public/model annotations without reinterpretation, use parameter units in
  native v5, and restore model units in legacy exports. Preserve physical
  uncertainties and scientific qualifications. Reject negative EOSMAT errors
  in Python, Rust and their schemas.
- Propagate published zero errors with a precision qualification and support
  state-only Monte Carlo uncertainty without a parameter covariance block.
- Reject bounds on unknown or fixed fit parameters instead of silently
  ignoring them, including acoustic and Hugoniot fitting.
- Summaries (`summary()`, `python -m peritheos show`) no longer call a
  Peritheos refit's errors published: a `refit` record's parameter heading
  reads "errors from the Peritheos refit", a `derived` or `diagnostic`
  record's "errors as stored", and the material table marks refits as
  `Peritheos refit: <reference>`; material summary pages label the error
  convention the same way. In a `refit`, `derived` or `diagnostic` record, an
  adjustable coefficient's error stored with more than three significant
  digits is rounded by the authoring-guide rule for display, and its value to
  that decimal place unless the value is stored more coarsely; an error with
  at most three digits and its value print as stored. Published records are
  not rounded this way, so a printed pair such as 115.5 +/- 27.91 reads as
  stored. Stored values and overview numbers are unchanged. A phase taken
  from the stored crystal system prints in lower case (`cubic`), also in `list` and ambiguous-lookup messages. The
  covariance line uses display names (`V0`, not `rt_eos.V0`), a coefficient
  without a value reads `not stated`, and a derived cell content reads
  `1 formula unit`.

### Changed

- The EOSMAT reference's stated-range section says that the pressure and
  temperature bounds are separate spans, not a joint domain (a thermal
  model can have no solid-branch volume at high temperature and low
  pressure inside them), and that `check_validity=True` can refuse a state
  near an extreme stated pressure where a `volume_ratio` bound and a
  pressure bound do not agree under the model.
- Build the catalog and look up records faster: building the catalog lists
  the bundled material directory once and validates each record file once
  instead of three times, documents are copied with a plain-data deep copy,
  and `get_eos_record_document` loads only the material that holds the
  record. On one machine the first `list_materials()` and
  `get_eos_record_document` take a fraction of their former time (see
  `benchmarks/user_paths.py`). Results and documents are identical, and
  `import peritheos` loads the same modules as before. Other differences:
  - `get_eos_record_document` no longer validates unrelated materials: a
    corrupted record file or audit sidecar of another material no longer
    makes the lookup fail.
  - Threads that ask for the catalog at the same time share one build
    instead of each building and keeping their own, and `os.fork` waits for
    a build in progress.
  - The catalog build no longer calls `convert_eosmat`, and
    `get_eos_record_document` and `list_eos_record_documents` no longer call
    `get_material_document`, so replacing those functions (for example with
    `unittest.mock.patch`) no longer affects these paths. Replacing
    `list_material_documents` or `get_material_document` in
    `peritheos.catalog` still affects the catalog build as before.
  - The first summary, overview or formula search after loading the catalog
    reads the v3 record fields it needs, which the catalog build used to
    prepare.
- State one rule for `parameter_error_confidence` (null or absent: no stated
  level, errors used as 1 sigma; 0.95 = 1.96 sigma) and print the sigma
  relation in `EOSRecord.summary()` instead of a bare confidence percentage.
- Use analytic pressure Jacobians for native BM3 and QCompromiseDebye/BM3
  P-V/P-V-T fits, including latent coordinates and correlated observations.
  Preserve weighting, robust losses and covariance/scaling conventions;
  retain finite differences for other models and Python compatibility paths.
  Expose derivative callbacks and canonical derivative helpers to Rust clients.
- Split the manual's equation reference into individual model-family pages with
  isothermal and thermal inventories, breadcrumb navigation, a persistent model
  label, and explicit model endings. Preserve scientific content and existing
  equation-section bookmarks.

### Deprecated

- The class alias `Sokolova2016` (`peritheos.eos.thermal` and
  `peritheos.eos.thermal.sokolova2016`) emits `DeprecationWarning`; use
  `MultiOscillatorGruneisenThermalEOS`, the same class. The alias still
  works and still appears in `__all__`, so `from peritheos.eos.thermal
  import *` also warns. In the Rust crate the type alias
  `thermal::Sokolova2016` is `#[deprecated]`; use
  `MultiOscillatorGruneisen<Holzapfel>`. Reading an `.eosmat` file whose
  thermal `type` is `Sokolova2016` is unchanged and does not warn.

### Added

- Added pyrite (FeS2) with the Thompson et al. (2016) Vinet and BM3 thermal
  equations of state to 79 GPa and 2446 K, the Merkel et al. (2002) neon-medium
  BM3 fit, and both primary data tables. All three fits are
  reproduced. The Vinet record is the default.
- Added static GGA equations of state of troilite, FeS-II, FeS-III, Pmmn FeS and
  CsCl-type FeS (Ono et al., 2008), of Pmmn FeS and C37-type Fe2S (Bazhanova et
  al., 2017) and of greigite (Huang et al., 2017). Refits to the plotted states
  of FeS-II and Pmmn FeS (Bazhanova) are close; the other records are
  `untested`, because their calculated states are not published. Troilite and
  FeS-II carry a warning, because their calculated volumes are below the measured
  ones. "FeS-VII" means the Pmmn phase in Ono et al. but the CsCl-type phase in
  Sata et al.; they are separate materials.
- Added liquid FeS at 1650 K (Morard et al., 2018) and the liquid-branch
  Hugoniot of Fe0.9S (Brown et al., 1984) with the primary shot table. Refits
  of both are close.
- Added to Fe3S the 300 K, Mie-Grüneisen-Debye and linear thermal-pressure
  equations of Thompson et al. (2020) and the static DFT equation of Valencia
  et al. (2022), with the digitized points they are refitted to; and to FeS the
  static GGA equation of FeS-VI (Ono et al., 2008). The Thompson equations are
  reproduced, the two static ones are close. Default records are unchanged.
- Repository tools: `scripts/apply_catalog_revision.py` takes `add_datasets`
  requests and accepts `temperature_ref: 0` for an added static isothermal
  record; `scripts/catalog_additions.py` records reviewed new materials.
- A "How do I ...?" documentation page with complete, runnable answers for the
  first tasks: find a material, list and read records, P(V), V(P), thermal
  pressure, bulk modulus, comparing records, range checks, export, a
  hand-written EOSMAT file, P-V and P-V-T fits, uncertainties and the command
  line. The Python examples of the README and the main user pages are now
  executed in the routine CI checks, without the optional datasets; they
  fail on a DeprecationWarning or RuntimeWarning raised by Peritheos or by
  the example itself. The datasets and observation-view pages run when
  `peritheos[datasets]` is installed.
- `python -m peritheos --version`.
- Docstrings for `EOSRecord` and its calculation methods state the units, the
  default temperature, what `check_validity` does and how `eos` and
  `volume_scale` give properties the record does not wrap; the fitting
  functions' docstrings explain `eos_class`, `initial`, `fixed`, the volume
  unit and `absolute_sigma`; `MultiOscillatorGruneisenThermalEOS` has a class
  docstring.
- A record's `summary()` and `python -m peritheos show` print the parameter
  correlation matrix of a stored covariance, and `overview()` returns it as
  `correlation` (a new key of the version 1 overview schema; a consumer
  validating against an older copy of that schema must update it).
- `summary()`, `show` and `overview()` print a unit for every coefficient in
  the bundled catalog, including the 10^-6 K^-1 scaling some thermal models
  apply. The unit pages no longer say that every thermal model uses molar
  volume, and state the double-Debye `Vp`/`Ve` units as stored.
- Expose the complete author-processed 194-observation pyrope parameter/error
  replay in catalog evidence and reconstruction plots, and the 194 fit rows
  and twelve grossular source/digitized tables through
  `Material.get_dataset()` and matching optional-data builds. Source tokens,
  unknown errors, specimen/selection labels, author scale groups and upstream
  preprocessing qualifications are preserved, diagnostic error estimates are
  kept separate and the exact garnet source-review bindings are reconciled.
  Published EOS coefficients, covariance, defaults and scientific findings are
  unchanged.

- Add audited Angel (2022) pyrope and grossular thermal pressure records,
  source covariance and diffraction-ready grossular. The existing pyrope
  record is kept; a later catalog revision makes the Angel (2022) record the
  pyrope default (see EOSMAT v5). Retain the original joint-fit input gap and
  printed-versus-covariance uncertainty qualification.
- Add `QCompromiseDebye` in Python, Rust and EOSMAT with native fitting,
  uncertainty and inversion. Verify its constant-theta, constant-gamma/V
  pressure law against independent quadrature and official EosFit calculations;
  caloric potentials remain explicitly unsupported.

## [0.18.0] - 2026-11-05

**Installation change:** `pip install peritheos` installs EOS calculations,
structures and parameters. Use `pip install "peritheos[datasets]"` to add the
matching optional observation package. Existing installations that use bundled
observation values should install the extra when upgrading.

### Added

- Add typed supporting-study dataset access through `list_studies()`,
  `get_study_document()` and `get_study_dataset()`. Admit the two unchanged
  Barker (1987) numerical resources after a source-specific redistribution
  assessment: seven liquid comparison rows and 32 selected figure readouts.
  Preserve theory/experiment roles, unspecified solid phase, graphical bounds,
  source copyright and `not_reproduced` status. No executable Barker EOS is added.
  Core installs retain public context; the version-matched optional package
  supplies values, scoped notices and exact review/resource bindings.

### Changed

- Replace all ten inherited peak lists (452 rows) with 1,154 independently
  calculated X-ray reference lines. Preserve originals privately, all EOS and
  observation evidence, and explicit proxy/occupancy limits. Add six CC0 COD
  CIF inputs and an independent ideal model; three published numerical-parameter
  models retain source-license caveats. Correct the SnO2 structure citation,
  update the Fe3S proxy from COD, and ship reproducible inputs and scoped notices.
  The seven Holland/THERMOCALC collection cases remain unresolved.

- Replace the two ICSD-linked post-perovskite structural inputs with freshly
  acquired CC0 COD 9009217. Preserve original records privately and all existing
  cell/site numbers, EOS parameters, observations and scientific dispositions.
  Clarify ab initio coordinates using the observed high-pressure cell and the
  Fe-bearing material's pure-MgSiO3 topology proxy. Ship the unchanged COD CIF,
  update source bindings and notices, and reduce unresolved runtime compilation
  cases from 19 to 17 without extending the data grant to publications or EOSs.

- Review all 685 EOS and 234 structural/diffraction components without changing
  scientific files. Add source/runtime bindings, component/source-group indexes
  and installed compilation notices; preserve the pinned Dioptas upstream MIT
  attribution in both packages. Keep source grants separate from numerical-content
  assessments and explicitly identify the remaining 17 collection/acquisition
  components still present in the runtime export. Observation selection and
  historical release rights statements remain unchanged.

- Split experimental observation values from the default Python distribution.
  `peritheos` retains structures, EOS parameters, uncertainties, calibration and
  source/validation summaries; `peritheos[datasets]` adds the version-matched
  `peritheos-datasets` package. Select 451 material dataset entries after the
  numerical redistribution review: preserve the 44 earlier source declarations,
  add 363 scoped factual-content assessments, one verified Zenodo CC BY 4.0
  extraction and three author datasets with separately assessed literature inputs.
  Add four independently calculated Campbell polynomial entries, preserving the
  original integration tables as held evidence and their approximation mismatch.
  Trace all 21 selected Morard cold rows to Ohfuji (2007) and Ono/Kikegawa (2006)
  without changing original values, errors or source declarations.
  Admit ten views of the shared Shen/Smith experimental numerical collection and
  the fixed AIP copper/Anderson gold excerpts after individual collection-rights
  assessments, retaining original source terms and scientific qualifications.
  Admit 21 Sakai/Ismailova/iridium numerical extractions after source-specific
  applicability assessments; retain all original NC/ND notices and the Sakai
  S8 literature-index hold. Add an independently generated 37-edge primary-source
  lineage graph and two views of a new 1717-row NNO relative pressure integral;
  preserve their partial scope, unresolved 0.0143-log-unit source difference,
  missing absolute Gibbs inputs and original scientific dispositions. These
  additions bring the catalog to 456 entries. Hold five entries in total, including the four
  original Campbell integration views. Record the existing Sakai S9 first-pressure
  normalization without changing source values. Retain general redistribution
  caveats and exact installed review/manifest bindings. Preserve complete
  repository evidence and original numerical values; build separate, standalone
  source archives without mutating the checkout.
  Missing optional data report installation/source guidance. No runtime network
  access or automatic download is introduced. This changes default observation
  availability; the two distributions are released together at the same version.

### Fixed

- Replace the He thesis brucite structural reference with the explicitly CC0
  Zigan/Rothbauer COD 1000054 CIF. Preserve original evidence privately and
  exclude the superseded CIF and copied coordinates/refinement from future
  distributions. Retain all EOS coefficients, observations and dispositions;
  update structural provenance, license notices and inventory.

- Remove the four Fei publisher/source raster figures from the source tree and
  future distributions. Replace three plots that embedded them with numerical
  readout/calculation plots. Preserve original hashes, calibrated pixel readouts,
  scientific findings and private evidence; numerical replay no longer requires
  the source rasters and does not claim a fresh source-image verification.
  Update the licensing inventory without rewriting published release evidence.

- Exclude the original Tateno KCl XLSX and redundant Chidester ThO2 supplement
  ZIP from the source tree and both distribution formats. Preserve originals
  privately and retain unchanged numerical CSVs, source hashes and manifests.
  Keep numerical KCl replay available; make fresh workbook inspection an
  explicit checksum-verified operation with a separately supplied original.

- Verify the current COD CC0 source declaration against the bundled vanadium
  and superhydrous-phase-B CIF payloads. Add an installed, scoped CIF notice
  and source/hash review receipt; retain all CIF bytes and legacy headers.
  Keep He (2023) thesis-derived brucite source terms explicitly unresolved,
  including the limitations of failed live repository requests.

- Ship full Rust dependency licenses, COPYRIGHT/NOTICE files, additional
  source-header attributions and the audited standard-library copyright
  document in both distribution formats and license metadata. Verify source
  archives against Cargo.lock, map all five target graphs, pin the official
  wheel compiler and reject stale notices or unexpected bundled native code.
  Document custom-toolchain rebuilding and provide an unsigned Morard
  author-data permission template without changing existing grants.

## [0.17.4] - 2026-11-04

### Fixed

- Inventory every file in the 36 published 0.17.3 archives, all dataset/EOS/
  structure components and the normal/build Rust dependency closure. Record
  exact archive hashes, source terms, limited grants and unresolved actions
  without changing scientific source values or claiming blanket clearance.
  Keep the inventory reproducible across workspace-only version bumps and
  checkout line endings while rejecting dependency version or checksum changes.
- Record maintainer-confirmed CC BY 4.0 permissions for the named Coesite,
  Fe7C3 and Morard FeS author files and their numerical extractions. Preserve
  third-party source terms, original bytes and scientific use restrictions.
  Refresh observation-view declaration bindings for these metadata-only
  updates, preserving observation arrays and model selections.
  Retain historical audit snapshots through exact license-only digest chains
  and refresh only the coverage report's material-file fingerprint.
- Exclude Ma (2024)'s publisher supporting DOCX from wheels and source
  distributions, correcting its inadvertent inclusion in 0.17.3. Preserve the
  original repository audit evidence and scientific findings. Continue to
  distribute the separately licensed CC BY 4.0 Mendeley workbook and numerical
  extractions, and document the repository-only source checks.

## [0.17.3] - 2026-11-04

### Added

- Add six published cementite EOS records: Li (2002) and Ono–Mibe (2010)
  experimental BM3, both Takahashi (2019) nonmagnetic BM3–MGD pressure-scale
  variants, Sata (2010) nonmagnetic BM3, and Hu (2019)'s six-shot principal
  Hugoniot through 245 GPa. Preserve original coefficients, errors, measured
  and adopted reference volumes, source observations and calibration lineage.
  Keep calculated shock temperatures, porous precursor normalization, possible
  high-pressure melting and unresolved author workflows explicit.
- Bundle the recovered Bykova (2018) Coesite fit export and Prescher (2015)
  Fe7C3 author inputs separately from earlier tabulated-data diagnostics.
  Coesite's 22 inputs contain 21 measured entries and a derived ambient
  anchor; its literal-DAT and workbook-precision reconstructions remain
  distinct. Fe7C3's 28-row numerical replay reproduces the six saved
  coefficient/error values at printed precision; Table S4 remains preserved
  under its provenance-only use restriction.
- Add a source-by-source domain review with checks against preserved article
  tables, official supplements and author artifacts. Keep unavailable original
  workbook/instrument-file access and unauthenticated correspondence explicit.
  Add an independent scientific-value/source-array fingerprint alongside the
  existing historical release and merge-metadata proofs.

### Fixed

- Retain Scott (2001)'s scoped similarity finding and correct current Prescher
  (2012) summaries: the primary comparison uses 19 numbered Table S1 states,
  agrees in central coefficients, and does not reproduce the K0 error. The
  earlier 22-marker comparison and split fits remain historical audit evidence;
  only the full-range published Prescher record is installed.
- Update source/refit ledgers, observation views, reconstruction reports and
  discovery inventories for 234 documents and 685 records: 231 executable
  materials, 630 source choices and 682 records including reference variants.
  Preserve all 679 pre-existing source coefficient sets and original datasets.
- Standardize material display names while retaining historical search aliases.
  Preserve conditional uncertainty findings, source-use restrictions and
  unresolved investigations, including the wadsleyite source-model gap.
- Reload the explicitly written Brown NaCl refit instead of a cached artifact;
  retain checksum-bound CSV bytes and the field order of unchanged assessments.

### Development and compatibility

- Write integrated research documents and reports as UTF-8 bytes with stable
  line endings. Restrict replay tolerances to named computed fields; keep
  source readings, fixed normalization and acceptance thresholds exact, with
  mutation tests and write/read checks under a simulated Windows ANSI locale.

- Compare recalculated cementite diagnostics within explicit numerical bounds
  across Python/BLAS builds while keeping source coefficients, fixed values,
  observation counts and scientific decisions exact. Preserve saved reports
  and add mutation checks proving source changes cannot pass as refit roundoff.
- Decode research JSON as UTF-8, serialize report paths with forward slashes,
  and preserve the author Coesite DAT bytes on Windows without changing source
  fingerprints, observations or stored reports.
- Match the minimum-dependency CI plotting parser to the declared development
  floor; retain the NumPy 1.22.0 and SciPy 1.9.3 library dependency checks.
- Use complex-step derivatives for the existing Sata rounding-box diagnostic
  so all three starts converge on the minimum SciPy stack, retaining its
  objective, bounds, convergence/feasibility checks and archived findings.

- Incorporate Roland Mas's explicit sampler `f64` annotation and allow `1e-9`
  absolute variation when replaying the saved brucite optimizer objective across
  numerical backends. Preserve the stricter residual-consistency check, source
  inputs and scientific findings. Keep Rust 1.83 support and existing dependencies.

- Ship an installed code/data licensing guide, dataset notice index and complete
  Creative Commons texts in both distribution formats. Replace the Python
  distribution's blanket MIT metadata with an explicit component-scope reference;
  library code remains MIT and unspecified third-party source terms stay explicit.

- Separate routine CI from the complete release compatibility matrix and share
  unchanged numerical audit results through isolated test copies. Preserve
  fresh calculations for mutation, solver-patching and repeatability tests.
- Keep model equations, public APIs and published EOS coefficients unchanged. Source
  checks and conditional numerical agreement do not establish physical
  validation or complete reproduction of an author's original workflow.
- The finite-reference EOS, pressure-scale views and native EOSMAT interfaces
  are unchanged from their earlier releases. Locally preserved research backups
  and publisher full texts remain separate from curated package evidence.

## [0.17.2] - 2026-10-30

### Added

- Add the published Prescher (2012) Fe3C full-range BM3 parameterization,
  preserving K0=161 +/-2 GPa and K0-prime=5.9 +/-0.2. Identify the adopted,
  fixed curve-derived V0=154.5678863704812 A^3 separately from a published
  coefficient or ambient measurement.
- Make the complete numbered p1-p19 Table S1 series with published ruby
  pressures the primary dataset. Retain the 22 digitized Figure 1 markers
  separately, with source coordinate widths, raw tokens and recovery evidence.
- Document conditional central-coefficient parity and the remaining K0 error
  mismatch: the 19-point fixed-V0 comparison gives 160.994011 +/-2.532193 GPa,
  displayed as 161 +/-3 at the paper precision rather than the published 161 +/-2.
  Original source confidence, weights and the author V0 constraint remain unknown.
  Split fits stay audit-only; no additional EOS choice or new default is introduced.

### Compatibility and scientific limits

- Preserve explicitly audited paper precision in repository report comparisons;
  the optional display setting leaves stored coefficients, errors and default
  rounding unchanged.
- Preserve all 678 other released EOS source records and scientific model code.
  The catalog contains 233 materials and 679 EOS records. Numerical agreement
  does not establish author-workflow reproduction or physical validation.

## [0.17.1] - 2026-10-25

### Fixed

- Review 160 reconstruction assessments and separate numerical coefficient
  agreement from calibration replay, source benchmarks, data agreement,
  author-workflow reproduction and recommendations. Update 88 scoped outcomes:
  conditional parameter comparisons, registered-refit replays and a calculated
  source-equation check, each with its explicit criterion and qualifications.
- Reconstruct or recover missing conditional fitting uncertainties and ordered
  covariance, including staged/shared-observation propagation and Farla RbBr/RbI.
  Recover the omitted Tange thermal parameter errors from primary Table 2.
- Keep verified printed precision separate from statistical uncertainty, retain
  missing covariance as unknown, and preserve the existing Frost Pd use hold.
- Preserve every published 0.17.0 material source field, coefficient, observation,
  calibration reduction, default and use decision. Add complete frozen review
  inputs, source-preservation checks and human-readable record-by-record reports.

## [0.17.0] - 2026-10-24

### Added

- Add `BM2Reference` in Python, Rust, native fitting and EOSMAT, with explicit
  nonzero reference pressure, reference volume and reference bulk modulus.
  Include a complete standalone example and reference-state, energy,
  inversion, fitting and compatibility checks.
- Add the joint coesite-IV/V experimental EOS of Bykova (2018), preserving
  its 32.7 GPa reference and all 16 published observations. Distinguish
  published-curve checks from observation scatter and the unresolved author
  regression; this empirical joint-phase curve is not a default pressure calibrant.
- Document additional Bykova (2018) EOS checks and the diagnostic reconstruction
  of the Dewaele (2008) multi-metal ruby calibration. Preserve published
  coefficients and explicitly retain unresolved source and workflow limitations.

### Fixed

- Make the new Bykova audit replays portable across supported numerical
  libraries: bound calculated digitization and diagnostic roundoff while keeping
  source coefficients, pixel readings, observations, hashes and findings exact.
- Identify the coesite-IV Bykova (2018) static entry as a conditional Peritheos
  refit. Separate refit repeatability, source-author reproduction and graphical
  checks; preserve all original EOS coefficients and source observations.
- Retain printed pressure and volume errors in the Fedotenko (2020) Pd audit
  with an explicit ambient-datum treatment. Record conditional coefficient parity
  separately from poor data agreement in the fixed-Kprime=4 fit, which remains
  available for diagnostic selection and is not recommended for quantitative use.

### Compatibility and scientific limits

- `BM2Reference` retains its nonzero reference state in native v4 and explicit
  v3 exports. Readers without this model must reject it; substituting `BM2`
  changes the pressure law. Existing BM2 calculations remain unchanged.
- This release includes the unreleased 0.16.2 Dewaele provenance and dataset
  corrections listed below. Software checks do not establish physical validation
  or reproduction of an original author's complete regression workflow.


## [0.16.2] - 2026-10-23

### Fixed

- Correct the source attribution and input pressure-scale provenance of the
  historical Dewaele (2008) Ag and Ni identifiers. Their original numerical
  coefficients remain unchanged; they identify the matching 2019 Mao-scale
  parameterizations. Preserve the published pressure-scale alternatives.

### Added

- Add all 13 experimental Table IV Dewaele (2008) Vinet EOS, complete source
  observations and independently replayed fits. Record conditional parameter
  parity within the reported 95% intervals, with source-fixed volumes and
  ultrasonic-modulus alternatives; author-workflow reproduction is not claimed.
- Preserve all 54 Table VI PAW parameterizations in a separate research EOSMAT
  collection with source provenance, graphical checkpoints and complete checks.
  Exclude them from the main database and catalog discovery. Retain the four
  unresolved Fe LDA qualifications and all published coefficients.
- Document the distinction between the 2004 ruby scale used by the experimental
  fits and the 2008 ten-metal calibration proposed as an output. The original
  ruby optimization remains unreproduced; no calibration coefficients change.

## [0.16.1] - 2026-10-19

### Added

- Integrate the Fe2SiO4 ringwoodite endmember as a derived Finger (1979) static ambient-cell reconstruction, with source structure, all three observations, explicit uncertainty scope and 296.15 K / 0–4 GPa limits. Keep the unresolved 2011 thermal candidate staged.
- Replay eight conditional Sakai (2025) calibration stages from measured paired volumes, expose six additional source tables through the dataset API, and provide source/refit curves, residuals and conditional errors in light and dark themes. Preserve the published coefficients and full-network limitations.
- Archive actual EosFit GUI fits on the confirmed Morard FeS inputs, including a cold-then-hot workflow, saved covariance and screenshots. The tested GUI and console agree closely; preserve the separate residual-envelope discrepancy.

### Changed

- Accept the unchanged Morard (2026) FeS source EOS in the executable catalog on staged parameter agreement within reported uncertainties. Retain the `similar` reconstruction label and the unreproduced ±3 GPa envelope as an informational qualification; exact author workflow and formal uncertainty parity remain unverified.

### Fixed

- Keep reconstruction freshness checks portable across equivalent fixed-parameter name ordering and allowed numerical replay roundoff, without changing source values, covariance-array order or retained report precision.

## [0.16.0] - 2026-10-19

### Added

- Show source and reconstructed curves, residuals and RMS errors for all 471
  stored coefficient comparisons. Replay joint co-compression, acoustic/modulus,
  coupled mixed-spin and energy-balanced shock objectives in their native units.
  Explicitly mark the three available-subset plots (Tange MgO and Zhu Au/Pt)
  as partial replays, with the omitted inputs and limitations beside the plots.
- Automatically switch reconstruction and coefficient plots between matching
  light and dark versions with the documentation theme.
- Display available parameter error widths and round uncertainties to two
  significant digits for leading 1/2, otherwise one; match parameter precision
  to the error's decimal place. Preserve full stored precision and all scientific
  findings, source coefficients and observations.

## [0.15.0] - 2026-10-18

### Added

- Make native EOSMAT v4 the human-readable library format: one model name,
  adjacent coefficient values/errors/fixed flags, explicit units, consistent
  thermal blocks and EOS-first ordering. Preserve v2/v3 readers, lossless
  conversion and explicit v3 compatibility exports in Python and Rust.
- Add standalone authoring with `create_eosmat()` and `python -m peritheos create`,
  installed validation/formatting commands, a small complete template and
  optional file-local shared metadata. New user files remain unaudited and do
  not require database registration.
- Migrate all 232 bundled material documents to native v4. Add material summaries,
  a scientific-label glossary, scoped reconstruction assessments, published/refit
  coefficient comparisons and direct links to readable reconstruction reports.
  Available coefficient plots are comparisons, not independent residual tests.
- Add direct pressure-scale EOS views with route-specific pressure evaluation,
  volume inversion, thermal limits and provenance. Group 51 published alternatives
  under 27 source/model entries across 19 materials. Preserve every source record
  and expose reference variants through explicit listing/search options.
- Include the staged Brown (1999) NaCl historical-data reconstruction and independent
  2026 refit, with source transcriptions, uncertainty/normalization qualifications,
  diagnostic variants, figures and reproducible scripts. It is not a correction
  endorsed by the original author or a replacement pressure standard.
- Include the staged ferrous-ringwoodite investigation, source observations,
  separate static and thermal records, Brown-calibration hypotheses, diagnostics
  and figures. The unreproduced thermal model remains outside the bundled catalog.
- Extend Sakai (2025) Au, Fei (2007), Yokoo (2009), Dorfman (2012) and palladium
  source investigations with their recovered inputs, conditional reproductions,
  unresolved limitations and documented follow-ups.

### Changed

- Retain only the three individually source-checked Brucite 300/473/673 K
  isotherms in executable catalog selection. Preserve the unresolved 873 K,
  continuous thermal models and all diagnostic refits in the audit archive.
  Published thermal-EOS parity has not been established.
- Keep recommendation/default holds explicit for unreproduced Fu CaSiO3, Baty
  and Frost experimental Pd, Sakai Fe-Ni, Shen–Smith MgO/NaCl-B2 and wadsleyite
  mappings. Preserve published coefficients and observations; missing experimental
  Pd defaults do not fall back to a separate 0 K DFT calculation.
- Make B1/B2 explicit in NaCl names and EOS labels, with phase and space-group
  metadata. Separate source verification, numerical parameter parity,
  author-workflow reproduction and recommendation for quantitative use.

### Fixed

- Correct scientific audit sample columns, phase/medium selections, thermodynamic
  paths, ruby re-reductions and coupled spin-fit mappings while retaining source
  data. Compare Frost Pd published/refit pressure residuals at the same measured
  volumes and keep adjusted-volume residuals separately labelled.
- Preserve upstream 0.14.1 observation validation and export fixes, archive-local
  test fixtures, UTF-8 portability and calculated-fit replay tolerances.
- Preserve the original Brown source CSV bytes in Git archives so their recorded
  checksums remain verifiable after a fresh checkout.

### Compatibility and scientific limits

- Require NumPy >=1.22.0 to avoid native OpenBLAS crashes with the old macOS
  ARM64 NumPy 1.21 wheels. Preserve SciPy >=1.9.3 and all scientific calculations.
  Exercise minimum dependencies on macOS as well as Linux, and include figure
  rendering dependencies in the development/test environment.
- Native v4 is an explicit format version; downstream v3 consumers can request
  compatibility exports. Standalone files need no database audit metadata.
- Research candidates retain their staged/diagnostic status. Passing software
  checks does not establish an original-author fit reproduction or physical
  validation. Published values are not replaced by independent refits.

## [0.14.1] - 2026-10-17

### Fixed

- Reject unknown observation-view properties and malformed optional coordinate,
  uncertainty and fit-selection objects before planning or resolving source rows.
- Trim shared embedded observation links when exporting selected EOS records;
  retain datasets linked only by an observation view and drop empty views.
- Read and write coverage/export JSON explicitly as UTF-8 on every platform.
- Preserve all v0.14.0 numerical sources, coefficients and observation reductions.

## [0.14.0] - 2026-10-17

### Added

- Add source-bound observation views with explicit evidence kind, phase/sample
  selections, pressure coordinates, volume conversions and uncertainty roles.
- Resolve paired calibrant pressures through the existing complete EOS evaluator;
  Shen–Smith NaCl-B1/B2 expose all 67/131 measured sample volumes with Cu pressures.
- Add a source-preserving catalog migration, coverage census and immutable-revision
  export for downstream applications. Missing temperatures remain unknown; model
  grids and source reductions remain distinct from independent measurements.

### Compatibility

- Keep all v0.13.0 EOS coefficients, defaults, source tables and scientific
  qualifications unchanged. The optional EOSMAT v3 metadata is backward compatible.

## [0.13.0] - 2026-10-17

This release expands thermal EOS coverage for forsterite, diopside, brucite and
rubidium halides, adds Fe-bearing phase E and an optional NaCl-B2 refit, and
improves uncertainty propagation and lossless interchange. It contains 672
stored EOS records in 232 material documents, with 669 executable records
across 229 materials. Published models and independent refits retain their
individual scientific qualifications.

### Added

- Add an opt-in NaCl-B2 thermal refit of Fei (2007)'s 24 unique digitized
  observations, with explicit cold-then-hot fitting and conditional statistics.
  Preserve published coefficients and the default; original-author thermal-fit
  parity remains unresolved.
- Add separate brucite curved-expansion refits: four isotherms retain the
  published moduli, while a continuous version uses the published slopes and
  explicit 300 K anchors. Preserve original records/defaults and shared
  expansion covariance. Correct finite-difference uncertainty steps for very
  small coefficients, including temperature-dependent expansivity curvature.
- Add brucite over Fukui (2003)'s measured lattice-average pressure range,
  with a directly inspected F-free neutron structure. Preserve all published
  coefficients and observations. Separate Peritheos unweighted 873 K and
  continuous thermal table-data refits include conditional covariance;
  the original 873 K normalization mismatch and source-slope reconstruction
  remain qualified explicit selections.
- Add the measured Fe-bearing phase E of Crichton and Ross (2000), with the
  published BM3 coefficients, all eleven primary rows and reported errors,
  and a documented phase-specific diffraction peak-position fallback. Record
  fit parity within reported uncertainty, coefficient and curve differences,
  and the reproducible residual plot; keep exact-workflow provenance separate.
- Support a linear temperature derivative of `K0_prime` in
  `ThermalReferenceStateEOS` / `AlphaKT` through optional `dKprime_dT` (K^-1),
  including native evaluation, fitting, uncertainty propagation and `.eosmat`
  interchange. Omission retains existing behavior; unsupported reference
  families reject nonzero shifts.
- Add two Katsura (2022) forsterite thermal records, retaining the full-precision
  author-script option and the printed-table alternative with scoped conditional
  numerical parity. Preserve the static default and original-2009 fit hold.
- Add diffraction-ready diopside with independent Thompson (2008) static and
  Zhao (1998) thermal records. Retain original numerical tables and a separate
  graph-corroborated corrected analysis dataset; exact author workflow is unverified.
- Add Farla (2025) B2 RbCl/RbBr/RbI thermal records and primary numerical datasets.
  Retain conditional fit similarity, benchmark precision and composite-CsCl
  calibration qualifications; preserve the existing RbCl static default.
- Integrate the optional combined Hirose/Fei Au refit and conditional Sakai
  (2025) Au central-value replay into the scientific ledgers without claiming
  original-author uncertainty or complete sequential-calibration parity.
- Add a generated per-material coverage overview and active material-gap queue.

### Fixed

- Retry stalled RbCl rounding diagnostics at an explicit numerical precision
  floor, requiring genuine solver convergence, feasibility and a consistent
  objective before accepting the result. Source observations are unchanged.
- Correct the siderite uncertainty regression and documentation using independent
  analytic derivatives; small-coefficient finite differences no longer inflate
  the conditional pressure error.
- Preserve archived brucite refit coefficients and run provenance when rebuilding
  catalog records. Bound numerical replay variation across Python/SciPy versions
  while retaining exact source facts and strict runtime equation checks.
- Make brucite regression checks independent of local staging files and include
  their fixtures in the standalone Rust crate. Keep unfinished Brown NaCl and
  Fe-ringwoodite investigations outside this release.
- Preserve UTF-8 source text, archived path syntax and canonical dataset bytes
  across platforms, including regeneration on Windows.
- Reconcile source/refit ledgers and the material manifest for all 672 stored
  records in 232 documents (669 executable records across 229 materials).
- Preserve small floating-point EOS coefficients through Rust JSON round trips
  using the exact-rounding reader; retain source numeric values and defaults.
- Reconcile catalog tests, source links and documentation counts after the first
  material-gap batch.

## [0.12.0] - 2026-10-09

This release expands the pressure-scale catalog and its primary-data audits,
adds explicit pressure-coordinate provenance and recalculation, and documents
thermal-pressure conventions in detail. The library contains 650 source EOS
records in 227 material documents; 647 records across 224 materials are
executable, including seven qualified implementations requiring explicit
selection. Scientific source validation, equation reconstruction, and
reproduction of an author's fit remain separate assessments.

### Added

- Add dataset pressure-column calibration provenance and per-EOS pressure
  reductions in Python and Rust, with the metadata-driven
  `resolve_dataset_pressure` API. Migrate the six Dewaele (2004) metal tables
  and their 22 direct 2004/2019 reductions while preserving source observations.
- Add Miozzi (2020) hcp-Fe BM3, Vinet and BM3–MGD source records and all 131
  supplementary observations. Preserve their `not_reproduced` status and
  explicit-selection access. Add separate nondefault Peritheos thermal refits
  on Tange (2009) Fit3-Vinet and Speziale (2001) variable-q MgO scales, with
  derived inputs, conditional parameter errors, covariance, and sensitivity
  diagnostics. Preserve the author-reported n=2 molar-volume convention in
  the published thermal record; the separate Speziale refit uses n=1.
- Preserve Morard (2026) FeS coefficients, the experimental FeS-VI Pnma
  structure, all 146 supplied thermal observations, and the selected 167-row
  input with 21 literature cold points. Exclude 11 unsuitable quenched rows.
  Add source hashes, EosFit comparisons, and reproducible fitting audits;
  retain the deferred source status and unresolved published ±3 GPa envelope.
- Add the optional Wang (1996) CaSiO3 BM3 plus linear thermal-pressure refit
  with 64 selected observations, equal weights, conditional errors and full
  covariance. Preserve the published records and source-weighting limits;
  recover the source table and Shim (2002) digitized observations with an
  explicit reported-pressure diagnostic.
- Add nondefault Walker (2002) B1, Tateno (2019) Holmes-Pt MGD/linear and
  Sokolova-Pt linear, Chidester (2021) Vinet, and Ma (2024) BM3–MGD KCl
  records. Keep Dewaele as the default. Bundle Walker and official Tateno
  data, Ma's final workbook, 11 acoustic and eight recalibrated Walker inputs,
  and separately identified model grids. Preserve weighting, covariance,
  thermal-convention and upstream-recalibration qualifications.
- Add executable KCl source-pressure reductions and independent diagnostics.
  Trace Campbell-Heinz (1991) to Mao (1978) ruby fluorescence and Walker
  (2002) to Birch (1986) NaCl. Recover the Birch calibration and a conditional
  Walker B1 NaCl replay with run-specific reference volumes; retain the
  unresolved original implementation and uncertainty conventions. Correct
  the Tateno Pt-volume pairing permutation and document source precision.
- Add the complete Matsui (2009) Pt Debye pressure model with a bounded
  electronic-pressure table, source benchmarks and independent quadrature.
  Linear interpolation is an explicit numerical choice; the model does not
  supply an electronic caloric potential or reproduce the original fit.
- Add bounded Yokoo (2009) Au/Pt PVT table-output reconstructions as
  nondefault, explicit-selection diagnostics marked `not_reproduced`.
  Preserve the separate 0 K cold and 300 K fitted branches, pressure residual
  tables and phase annotations. Document missing electronic inputs and
  fitting data; calculated output grids are not experimental observations.
- Add canonical Fei (2007) Pt and NaCl-B2 thermal pressure records with the
  printed variable-exponent Debye law and unchanged published coefficients.
  Pt retains its separate 300 K record and legacy thermal alias. Bundle
  36 digitized NaCl figure positions representing 24 distinct measured states;
  exclude comparison curves and duplicated cold observations from fits.
- Add independent Fei Au/Pt/NaCl/Ne equation, curve and fit checks, Pt
  weighting/reference-state diagnostics, and published Pt-scale comparisons.
  Fei Au and Ne have qualified numerical parameter agreement; the Pt joint
  and NaCl hot-data diagnostics do not reproduce the reported thermal fits.
  Further Fei Pt investigation remains pending an author response.
- Expose the published Maltby (2024) argon EOS only by explicit selection,
  preserving its `not_reproduced` status. Retain the Chen (2010)
  printed-constant reconstruction as an explicit-selection DO NOT USE
  diagnostic alongside the independent Peritheos refit. Add the provisional,
  nondefault 49-observation Ross (1986) plus Errandonea (2006) argon refit,
  complete selection provenance, and qualified Xiao (2025) refit findings.
- Audit Speziale (2001) MgO's printed variable-q equations against recoverable
  original thermal constraints and later Fei/Hirose pressure reductions. Bundle
  four Svendsen–Ahrens shock-temperature rows with separate measured and
  calculated columns and explicit volume-normalization diagnostics. Preserve
  published Au/Pt coefficients and reported pressure targets; the complete
  original thermal fit remains unreproduced.
- Verify the Speziale variable-q equations independently with an analytic Debye
  temperature integral and adaptive pressure evaluation. Archive published
  calculated-curve checkpoints, graphical discrepancies, and the distinction
  between verified equations and an unconfirmed historical implementation.
- Expand the Mie–Grüneisen–Debye equation reference with energy and pressure
  derivations, unit conversion, atom-count normalization, reference-isotherm,
  isentrope and absolute-zero conventions, caloric derivatives, the printed
  variable-exponent limitation, and a worked calculation. Refresh source
  audit indexes and record-by-record reproduction ledgers.

### Changed

- Rust material loading supports the Matsui and Yokoo tabulated pressure
  mechanisms with bounded tables and lossless interchange. `ThermalModel`
  and `LoadedEos` now implement `Clone` without `Copy` because the tables own
  their coordinates. Rust callers that copied these enums must borrow them
  or call `.clone()` explicitly. Python model signatures are unchanged.

### Fixed

- Reconcile catalog counts, source/refit audit coverage, Rust fixtures, and
  installed-wheel validation. Qualify reproduction of registered Peritheos
  refits separately from source-author fit parity.
- Fix Python 3.9 typing and documentation/example formatting, and keep
  descriptive-error assertions compatible with Rust 1.99 Clippy.
- Make the Fei source-figure comparison reproducible from bundled images
  and recorded PDF provenance without requiring local Zotero or temporary files.
- Declare the figure-audit image reader in test dependencies, repair source-data
  documentation links, and refresh provenance and catalog regression checks.
- Read and write audit resources explicitly as UTF-8 across platforms and
  preserve Python source line endings for reproducible audit fingerprints.
- Keep source-column checks exact while allowing documented numerical variation
  in calculated audit columns and optimizer-derived quantities across platforms.
  Correct the two NaCl figure-table fingerprints after CSV line normalization.
- Serialize audit artifact and fingerprint paths consistently with forward
  slashes on Windows, and read the remaining catalog-scan test fixtures as UTF-8.

## [0.11.0] - 2026-09-28

This release expands the argon catalog with source observations, new Python
and Rust EOS models, and reproducible scientific audits. Published models,
independent refits, and experimental candidates retain their distinct status
and documented limitations.

### Added

- Add Finger (1981) Murnaghan-Debye, Grimsditch (1986) density-polynomial,
  Anderson and Swenson (1975) isotherm, and Errandonea (2006) argon records,
  with source observations and qualified reproduction diagnostics.
- Preserve Barker (1987) and Ross (1986) supporting evidence, recovered tables,
  source provenance, and a combined argon investigation ledger.
- Support standalone observation datasets without an executable EOS link in
  Python and Rust material validation.

- Add Xiao et al. (2025) fcc argon Helmholtz EOS with exact Debye and
  anharmonic terms, native/Python caloric support, 22 neutron observations,
  and independent publisher-workbook reproduction.
- Add a separate Peritheos BM3 refit of Chen (2010) digitized argon density
  observations, with coordinate-error weighting and spacing/deletion sensitivity
  tests. Keep the source-author EOS unresolved and qualify use to the data range.

- Add Chen (2010) fcc argon as a supporting study with 80 digitized
  Brillouin density positions, a separate published-fit curve, reported elastic
  constants and a reproducible audit of the unresolved EOS inconsistency.
  No unverified Chen parameterization is added to the executable catalog.
- Audit Maltby argon coefficient rounding and the full neighbour table, and
  add reproducible constrained-refit diagnostics with entire runs held out.
  Preserve the published coefficients and keep refits experimental after
  low-pressure and external checks deteriorate.

- Add experimental Python/Rust transcription and reproduction diagnostics for
  the Maltby (2024) fcc argon Helmholtz model, with explicit lattice cutoff
  and verified source/PDF provenance. Keep the candidate out of EOSMAT pending
  resolution of its published sample-volume discrepancy.

- Add diffraction-ready fcc argon with Dewaele (2021) thermal and Ono (2020)
  isothermal EOS records, all 307 supplementary observations, and independent
  reproductions. Support an absolute-zero thermal baseline in `Dewaele2006`
  in Python, Rust and material interchange.
- Qualify the historical Wittlinger hcp argon fit and correct its refit audit
  to compare residuals at original observations rather than adjusted coordinates.
  Flag the published fit as not reproduced and exclude it from reproduced totals;
  its digitized-data refits are diagnostics only.

- Classify every bundled EOS with `determination_method` (experimental,
  theoretical, hybrid, or unknown), preserve the source rationale, validate
  the field in Python and Rust, and expose it through record accessors and
  catalog filters. Older files without the field remain supported as unknown.

- Bundle all 54 Noguchi (2013) CaSiO3 Table 1 measurements, uncertainties,
  pressure-marker data and fit exclusions; verify both historical transcription
  hashes and rerun the staged audit from bundled data. Clarify scoped CC0 for
  contributors’ factual transcriptions while retaining unspecified source terms.

- Bundle and link the 174 reconstructed Fu (2023) CaSiO3 candidate observations, preserving source measurements, uncertainties, row provenance, and scoped CC0 transcription rights; allow the audit to run from bundled inputs.

### Fixed

- Bound the observed Windows numerical drift in the Noguchi thermal-refit
  q audit while retaining the other parameter, residual, and source checks.

- Added residual-scaled standard errors and joint-fit covariance to the Fu
  (2023) candidate-data CaSiO3 refit, with explicit equal scalar residual
  weighting and reproducible export to the EOS record.

- Filled missing hexagonal symmetry and `P63/mmc` (No. 194) space-group
  metadata for hcp beryllium, lead, and zinc, with explicit prototype-based
  provenance. Reviewed all remaining missing assignments and documented their
  unresolved or non-crystalline status in the material-library README.

## [0.10.0] - 2026-09-21

This release expands the scientific catalog to 612 executable EOS records
across 223 materials, adding 39 records and 14 materials since 0.9.0. The
complete document library contains 614 source records in 225 material cards.
New source observations, independent refits, and pressure-scale comparisons
make the evidence and limitations of the published parameterizations explicit.
Source validation does not imply complete independent refit parity.

### Added

- Campbell et al. (2009) Fe–FeO and Ni–NiO source audit, with all 101 Ni–NiO
  observations, official buffer checkpoints and conditional refit diagnostics.
  The published fcc-Fe and FeO parameters are retained as deferred source
  records, excluded from the executable catalog because substantial combined
  refit discrepancies remain unresolved. The Ni and NiO records remain
  executable. No diagnostic refit is promoted to an executable EOS.
  Reconstructs 65 Seagle hcp and 14 conditional fcc pressures, checked against
  54 published pressure benchmarks, with two rows lacking iron volumes.
  Adds pressure/volume protocol comparisons, source and temperature influence
  checks, q profiles and five thermal-correction sensitivities. Removes the
  executable Campbell fcc-Fe calibration link from the Fischer FeO record.
  The catalog exposes 612 EOS records across 223 executable materials; the
  document library retains 614 source records in 225 material documents.
  Catalog loading excludes deferred records while retaining accepted records
  from the same material.

- Eight Sakai et al. (2011) experimental NaCl-B2 BM3/Vinet records on four
  distinct Pt scales, with all 27 new and 29 upstream Sata observations,
  marker readings, uncertainty provenance, staged refits and source benchmarks.
  Exact 300 K Matsui (2009) and Fei (2007) Pt reference-isotherm records enable
  public-API recalibration. A reproducible comparison quantifies conversion
  differences from the published NaCl fits and separates calibrant extrapolation.

- Litasov et al. (2013) natural Fe0.95Mn0.05CO3 siderite 300 K BM3,
  diffraction structure, all 111 paired sample/Au observations, and independent
  RT, joint thermal, staged, and axial diagnostics. An opt-in joint thermal
  refit includes the complete fitted coefficients and covariance; both conflicting
  published thermal versions remain non-executable source evidence.
- Seven Fischer et al. (2014) published experimental Fe–Si EOS records and two
  independently validated Peritheos B2 refits on five materials,
  with all 391 supplementary P–V–T rows, 185 earlier Fe–16Si observations,
  independent BM3/Vinet/MGD checks and explicit crystal occupancies. Both B2
  FeSi published thermal fits remain withheld because their reconstruction
  misses the data; the factor-of-two diagnosis remains a hypothesis. The B2
  refits preserve full covariance, sensitivity results and measured-range limits.

- Nisr et al. (2017) experimental hydrous stishovite and hydrous CaCl2-type
  silica as separate composition/phase cards, plus the source-owned dry
  reference fit. Includes the corrected article audit, all 43 official
  supplement rows, corrected ambient observations, documented diffraction
  peak-position fallbacks, and independent refits within published errors.

- Chidester et al. (2018) experimental thermal EOSs for thorianite and
  cotunnite-type ThO2, with all 100 official observation rows, source exclusions,
  diffraction structures, independent reproduction and weighting diagnostics.

- Lv et al. (2016) synthetic qandilite Mg2.00(1)Ti1.00(1)O4, with separate
  published BM2 and BM3 records, all 18 primary P–V rows and uncertainties,
  independently sourced diffraction structure, and reproducible refit checks.

- Litasov et al. (2007) nominally pure-Mg LT superhydrous phase B: seven
  experimental EOS alternatives, all 69 P–V–T rows with Au observations, 30
  diffraction peaks, corrected independent Pnn2 structure, and reproducible
  refits. Equation-printing issues and incomplete alternatives are documented.

- Incomplete-dataset and author-request tracker, linked to the investigation
  ledger, with a reviewed request for the original Crichton vanadium data.
- Crichton et al. (2016) experimental bcc vanadium thermal BM3, separately
  sourced diffraction structure, digitized observations and independent curve
  reproduction. The original 62-row refit is unavailable; a nominal-temperature
  proxy is documented, and two incomplete fixed-K′ alternatives are withheld.
- Zha et al. (2004) rhenium Equation (6) thermal EOS, all eight paired Au/Re
  observations, derived isotherm tables, and an independent staged refit. The
  continuous Table III branch is distinguished from the authors' preferred
  fixed-volume isotherms.
- Primary-source investigation of Xian et al. (2022), with literal thermal
  polynomial diagnostics. Its Re/Au models remain outside the executable
  catalog because source-specific inputs and printed-equation issues remain
  unresolved.

### Fixed

- CI and release wheel smoke checks now verify source-only and executable
  records separately, preserving deferred records in the packaged documents
  without attempting to execute them.
- Bounded platform-dependent numerical drift in the Redfern, Ricolleau,
  Crichton, and Litasov audit checks, with tight fitted-pressure and objective
  checks retained. Siderite equation mapping is checked at identical stored
  coefficients separately from the independent refit's numerical tolerance.
- Stable source ordering for tied pressures in the Fischer FeSi holdout
  diagnostics, preserving the original row selections across NumPy versions.
- Preserved crystallographic archive bytes during Windows checkouts and read
  the investigation ledger as UTF-8 in its regression test.

### Compatibility

- Public Python and Rust model APIs and `.eosmat` format 3 are unchanged.
- Executable catalog loading now excludes deferred records while retaining
  validated records from the same material. Deferred Campbell fcc-Fe and FeO
  parameters remain available through the document API; they are not exposed
  as executable catalog entries. Published coefficients and independent
  Peritheos refits retain distinct identifiers and provenance.

## [0.9.0] - 2026-09-12

This release adds Birch–Murnaghan references to the double-Debye Helmholtz
models and optional material families for catalog browsing. Existing material
and EOS identifiers, numerical records, and flat discovery remain unchanged.

### Added

- BM2, BM3, and BM4 references for both double-Debye Helmholtz models in
  Python, Rust, and `.eosmat` loading, with reference energies consistent
  with pressure in both absolute and reference-temperature modes.
- Optional material family metadata and curated bridgmanite, Mg–Fe monoxide,
  post-perovskite, phase D, NaAlSiO4 calcium-ferrite type, magnesite, olivine,
  and garnet families. Python provides family lookup, exact family
  filters, and grouping of catalog/search results with standalone fallback.
  Existing material identifiers, flat discovery, and EOS records are preserved.
  Python and Rust validate and round-trip the optional `.eosmat` `family_id`;
  Rust exposes `Material::family_id()`.

### Compatibility

- Python's existing Vinet double-Debye constructors remain supported, and
  `.eosmat` stays at format 3. Older readers cannot load the newly supported
  Birch–Murnaghan/double-Debye model combinations.
- Rust double-Debye types now accept a reference-EOS type parameter, defaulting
  to `Vinet`. The two corresponding `ThermalModel` variants hold models with
  `IsothermalModel` references; callers constructing or destructuring those
  variants directly must account for that type change.

## [0.8.0] - 2026-09-11

This release expands the model and dataset APIs and revises
the scientific catalog. It contains 210 material documents, 209 executable
materials, and 573 primary-source-validated EOS records. Source validation
checks the published parameterization; it does not imply independent refit
parity or a recommendation for every quantitative application.

### Added

- Typed observation loading through `Material.get_dataset()`, `Dataset`,
  `DatasetColumn`, `DatasetResource`, and `PressureVolumeData`. Embedded and
  packaged CSV data expose read-only arrays, verified resource checksums,
  column metadata, unit conversion, and pressure-volume views with reported
  uncertainties. `DatasetError` and `DatasetLookupError` provide typed failures;
  the existing raw `Material.datasets` mappings remain available.
- `EulerianFiniteStrainAcoustic`, `fit_acoustic_finite_strain()`, and
  `AcousticFitResult` for joint density/P-wave/S-wave velocity fitting,
  including optional density errors, bounds, robust losses, covariance,
  adjusted observations, and JSON-safe diagnostics.
- Python and Rust `Vinet3` and the Fratanduono et al. (2020) 298 K Cu reference
  record, completing the implementation described prematurely in the 0.7.0
  notes. Same-run Cu volumes now support Shen–Smith pressure reconstruction;
  reduced isentropic states are not treated as independent 298 K fit data.
- Thermal model APIs and `.eosmat` registrations for `Dewaele2006`,
  `DebyeQuadraticThermalPressure`, `HollandPowellThermalPressure`,
  `AsymptoticPowerLawMieGruneisenDebyeExcess`, and
  `SoundVelocityDebyeHelmholtz`. These cover single-Debye iron scales with
  anharmonic/electronic terms, Fei's quadratic Debye pressure, a composable
  Holland–Powell thermal term, a quadratic excess free energy, and a
  sound-velocity-derived Debye model. Native implementations support the first
  four; the sound-velocity model provides Python thermodynamic and shock-state
  calculations. `Dewaele2006` includes the exact `gamma_inf=0` limit.
- `MieGruneisenDebye` reference-isentrope subtraction and optional `Cvmax`,
  with native support for the BM3 shock-static construction. `Tange2009Debye`
  exposes `constrained_reference_parameters()` for the source's coupled ambient
  elastic and heat-capacity constraints.
- Cubic compressibility (`bulk_modulus_law="reciprocal_cubic"`) and a
  logarithmic temperature correction to `K0_prime` in `ThermalReferenceStateEOS`,
  including native evaluation and fitting. The existing linear modulus law
  remains the default; these laws define a mechanical P-V-T surface.
- Complete caloric Helmholtz observables for `DorogokupetsOganov2007`, and
  ionic, anharmonic, and total entropy/internal energy for both double-Debye
  Helmholtz models, consistent with their reference-isotherm subtractions.
- The executable `ruby_sokolova_2013` calibration in Python and Rust, with
  explicit provenance for the Sokolova pressure-scale reconstruction.
- Primary-source Fe, Fe0.9Ni0.1, and NaCl-B2 records from Brown (2000),
  Dubrovinsky (2000), Dewaele (2006), Yamazaki (2012), and Sakai (2014): 43
  published records and 348 observations, with qualified regression audits.
  Fei et al. (2016) adds two 300 K hcp-Fe BM3 alternatives, its thermal pressure
  surface, and all 96 supplementary observations; remaining source and partial
  refit discrepancies are documented.
- Hirose et al. (2008) Au: the 300 K isotherm, both thermal fits, and all 21
  paired Au/MgO observations. Sakai et al. (2018) adds the hcp-Re Vinet scale
  on Yokoo Pt, all 58 Figure 10 vector markers, and a 26-point RP01 refit with
  coefficient and uncertainty parity; alternate selections remain diagnostics.
- Source-owned MgSiO3 records from Wang (2004), Zhou (2014), and Komabayashi
  (2008), MgAl2O4 records from Irifune (2002), Ono (2006), and Sueda (2009),
  and high-/low-spin ferropericlase records from Fei (2007) and Marquardt
  (2009). Source-fit alternatives, published errors, staged protocols, and
  independently derived refits are distinguished in their provenance.
- Separate Ye et al. (2017) Au/Pt/MgO 300 K standards and Zhu et al. (2025)
  thermal P-V-T records. The corrected Ye supplements reproduce the printed
  fits and errors; Zhu's released v3 optimizer/property coefficients and
  bundled thermal inputs support the thermal reconstruction. Differences
  from the preprint and standalone calculators remain explicit.
- Fei et al. (2004) Au/Pt pressure standards, a separately identified Fu
  CaSiO3 literature-data refit, and Kuznetsov (2002) fcc/hcp Pb reference
  isotherms. The Pb isotherms do not establish a refit of the unpublished
  full thermal observation set.

### Corrected

- Chen et al. (2018) tetragonal CaSiO3 now uses the source-stated Vinet EOS,
  replacing `ca_perovskite_tetragonal_chen_2018_bm2` with
  `ca_perovskite_tetragonal_chen_2018_vinet`. All seven table rows, the Z=4
  volume normalization, two-sigma errors, and Pt calibration are preserved.
  Numerical agreement remains qualified because source weights and pressure
  errors are unavailable; no separate refit record is introduced.
- Zhao et al. (1997) jadeite now includes its complete 300–1280 K thermal
  relation and the fitted reference coefficient `V0=403 Å³`, replacing the
  measured `403.32(8) Å³` table value. The 31 hydrostatic states and Decker
  NaCl lineage support a qualified refit with unresolved source weighting.
- Restored the complete Fischer et al. (2011) B1/B8 FeO thermal relations,
  Anzellini et al. (2025) Ir BM3 plus Holland–Powell thermal EOS, and
  Mosenfelder et al. (2009) MgSiO3 post-perovskite shock-static EOS. Ir uses
  the mean pyrometry temperature for its 122 supplementary observations;
  Mosenfelder's reconstruction uses 48 static states and six PPv shock states.
- Holmes et al. (1989) Pt now maps the exact published universal-equation
  coefficients to Vinet parameters instead of using their rounded elastic
  interpretations. Its approximate thermal extension still uses the published
  rounded modulus; the seven shock observations qualify the curve rather than
  independently reproducing the unavailable theoretical fit.
- The Au/Pt/MgO `*_zhu_2025_vinet_300k` names now resolve as aliases of the
  source-correct `*_ye_2017_vinet_300k` identifiers. Zhu's thermal models have
  separate `*_zhu_2025_pvt` identifiers.
- Source-only cards are skipped by executable catalog enumeration. Coesite-V
  remains accessible through the document API, but cannot be constructed as
  a `Material` without an executable EOS.

### Scientific evidence and limitations

- Consolidated recovered source tables, digitizations, deterministic audits,
  and record-level refit results. These include Sun (2016/2022) and Noguchi
  (2013) CaSiO3, Li (2006) acoustic MgO, Noguchi (1999) shock-reduced NiO,
  Redfern magnesite, Datchi diamond, and MgSiO3 staged fits. Akins (2004)
  liquid MgSiO3 retains a qualified `similar` source-equation check from three
  reduced shock states; it does not establish strict fit parity. Published values
  remain distinct from diagnostic refits. Noguchi's subscription-only table
  is represented by a row-free reproducibility artifact and local-input script.
- Dewaele (2019) metal evidence is consolidated without claiming completion of
  all 30 records. The common ledger classifies 24 records as `similar` using
  two-ruby-scale refits within the printed 95% intervals, without inferred
  refit covariance. Recovered Fe EPAPS observations additionally support both
  scale reductions in the dedicated audit, although the common ledger still
  reports discrepancies for Fe under its different fitting path.
- All 41 Lazicki Be helium-run rows are bundled, including the version-of-record
  `a=2.162 Å` at 24.6 GPa and the superseded manuscript token `2.262 Å` in
  provenance. The two Be records nevertheless remain `not_refittable` in the
  current common ledger, and the dedicated audit has not integrated this
  recovery. The earlier claim that 26 records were linked to completed refits
  is therefore not the released validation state; neither is the old claim
  that the Be table is unavailable.
- hcp-Pb retains 17 tabulated Dewaele rows, 21 digitized Kuznetsov Figure 3
  markers (seven room-temperature and 14 thermally reduced), and a separate
  nine-marker selection recovered from Dewaele Figure 2. The 24-point
  room-temperature combination, 38-point all-marker combination, and 26-point
  Figure 2 combination are distinct diagnostics. The current common ledger
  evaluates the 21 Kuznetsov markers alone and reports `parity_not_achieved`;
  the dedicated metal audit fits the 17 Dewaele rows alone. No combined
  selection establishes the unpublished original rows, weights, pressure-scale
  handling, or full-fit parity. Published Pb coefficients are preserved.
- Anderson Au, Dorogokupets–Oganov Pt, Sokolova's global calibration, and
  Tange MgO retain qualified component/partial reconstructions rather than
  claims of complete global-refit parity. The Luo MgO full refit remains
  `not_refittable`; derived diamond composites use `source_reconstruction`.
  Funamori (1998) transformation-derived MgAl2O4 curves remain executable
  source constructions with no statistically independent regression to rerun.
- Sun (2019) liquid FeSiO3 audits distinguish the 40 liquid and six nonliquid
  table states and digitized thermal-fit inputs from an exact numerical source
  regression. Ismailova Fe0.88SiO3, Cohen–Lin FeSiO3, and Dorogokupets (2015)
  MgSiO3 retain explicit missing-input or fit-protocol limitations. Recovered
  checkpoints and curve agreement do not establish unavailable source data.

See the [record-level refit ledger](docs/primary-eos-refits.md) and
[paper investigation ledger](docs/paper-investigation-ledger.md) for the
qualified outcomes and links to individual reproductions.

### Removed and compatibility

- Removed 92 Delta-project benchmark records (50 code-specific PBE curves and
  42 experimental-reference comparison curves), their benchmark-only cards,
  datasets, and import/reproduction tooling from the production distribution.
- Removed 220 Sun et al. (2010) universal-EOS benchmark parameterizations and
  49 phase-unresolved cards. The numerical source table, Morse/Sun-Morse
  implementations, and equation tests remain benchmark fixtures; the
  independently refitted AIP Handbook Cu isotherm retains its own card.
- Removed 14 Caracas et al. (2005) exploratory CaSiO3 tilt-branch records
  without diffraction-ready structures. The full nine-structure coefficient
  table remains an audit fixture; production retains the Pm-3m and I4/mcm pairs.
- Removed the Chantel (2012) composite bridgmanite EOS and Schoelmerich (2020)
  shock-corrected stishovite EOS from production, and demoted the one-anchor
  coesite-V reconstruction to non-executable provenance. Their available source
  evidence remains; Schoelmerich's fitted-curve digitization is removed because
  it cannot independently reproduce the unpublished shock correction.
- Removed identifiers and benchmark resources are no longer available through
  catalog lookup or package-resource access. Callers must update the Chen
  identifier and account for the distinction between material documents and
  executable materials. Ye/Zhu's former isotherm identifiers remain aliases.
- `.eosmat` stays at format 3, with additional model discriminators and thermal
  options; older consumers may not construct those models. A `refit` record
  still requires `fit_provenance`, but may now represent a source-data refit
  without `derived_from_record`. Existing default thermal conventions and
  raw dataset mappings are preserved. Rust callers must account for added
  model/reference enum variants in exhaustive matches and new fields when
  constructing affected thermal structs directly. The ruby calibration array
  now has eight entries, which affects fixed seven-element array types.

## [0.7.0] - 2026-09-07

### Added

- Added the primary-source-validated Fratanduono (2020) 298 K Cu record and
  independent `Vinet3` equation, schema and exports. Shen–Smith
  same-run pressure reconstruction now reuses this record; the reduced
  isentrope is not treated as a 298 K refit dataset.

- Added a 200-record experimental-metal EOS tranche, the Baonza pseudospinodal
  EOS with native evaluation and fitting support, and the phase-specific hcp-Pb
  material card. The expanded catalog now contains 286 materials and 813
  primary-source-validated EOS records.
- Added a 200-record experimental-metal EOS tranche, the Baonza pseudospinodal
  EOS with native evaluation and fitting support, and the phase-specific hcp-Pb
  material card. The expanded catalog now contains 286 materials and 812
  primary-source-validated EOS records.
- Added a 200-record experimental-metal EOS tranche, the Baonza pseudospinodal
  EOS with native evaluation and fitting support, and the phase-specific hcp-Pb
  material card. The expanded catalog now contains 286 materials and 812
  primary-source-validated EOS records.
- Added a 200-record experimental-metal EOS tranche, the Baonza pseudospinodal
  EOS with native evaluation and fitting support, and the phase-specific hcp-Pb
  material card. The expanded catalog now contains 286 materials and 812
  primary-source-validated EOS records.
- Added a 200-record experimental-metal EOS tranche, the Baonza pseudospinodal
  EOS with native evaluation and fitting support, and the phase-specific hcp-Pb
  material card. The expanded catalog now contains 286 materials and 812
  primary-source-validated EOS records.
- Added seven primary-source-validated LitCurate EOS records from four papers:
  two Kubo et al. (2000) Mg0.9Al0.2Si0.9O3 bridgmanite BM3 fits, two Kubo et
  al. (2006) MgGeO3 post-perovskite sensitivity fits, two Matsui et al. (2012)
  high-spin ferropericlase BM3-MGD models, and the Koemets et al. (2023) FA50
  Pnma bridgmanite BM2. Complete source tables, phase-specific fit masks,
  deterministic reproductions, pressure-scale provenance, and explicit
  accept/hold/reject decisions for every same-paper LitCurate row are bundled.
- Added a generated paper-level investigation ledger covering every audited
  primary source, including coefficient discrepancies, unavailable direct
  refits, and papers withheld or deferred without a production EOS record.

- Added a primary-source-validated absolute-zero Vinet-MGD EOS for cubic boron
  nitride from Datchi et al. (2007). The explicit absolute thermal-pressure
  baseline reproduces all 66 Table IV states at 0.584 GPa RMSE and the paper's
  independent 300 K zero-pressure volume.
- Added Suzuki's (2016) epsilon-FeOOH BM3 thermal EOS with an explicit
  reference-temperature linear-expansivity convention, all 33 Table 1 P-V-T
  observations, and a refit recovering every free coefficient within 0.40
  published standard deviations.
- Added Noguchi et al.'s (2013) non-default 700 K BM2-MGD CaSiO3 perovskite
  EOS, preserving its cubic-phase domain, Fei et al. Pt calibration, and
  staged-refit parity without redistributing the subscription-only table. A
  row-free reproducibility artifact now records normalized source-table hashes,
  all four published fit branches, explicit broad-peak exclusions, and
  independent Fei/Holmes Pt-scale diagnostics; users with lawful local access
  can rerun the complete audit through the reproduction script.
- Audited Katsura et al.'s (2004) 127-row ringwoodite dataset and documented
  why its thermal EOS remains excluded: the published coefficients cannot be
  reproduced with the chemically required seven-atom normalization.
- Added Fu et al. (2024) BM2 and BM3 records for Fe-Al-bearing bridgmanite,
  with the complete 22-row primary compression dataset, Au pressure-scale
  provenance, independent reproduction, and record-specific tests.
- Added phase-restricted principal Hugoniots for B1 MgO and B1 NiO. The MgO
  relation preserves the published coefficients and uncertainties; the NiO
  relation is a documented OLS derivation from all eight published final-state
  observations with the elastic precursor excluded.
- Added primary-source-validated Sun et al. (2016, 2022) CaSiO3-perovskite
  records: a 300 K tetragonal I4/mcm BM3 isotherm with the published Z=1
  volume converted to the conventional Z=4 cell, and a high-temperature cubic
  Pm-3m BM3-Mie-Gruneisen-Debye EOS with explicit metastable-reference-state,
  phase-validity, and Fei et al. Pt pressure-scale metadata.
- Added the Luo et al. (2023) B1-MgO pressure scale as a 0 K Vinet curve plus
  the published absolute second-order thermal-pressure polynomial, with all
  five new shock states and the complete 576-value Tables II--III P-V-T grid.
- Added the primary-source-audited Dewaele et al. (2000) B1-MgO BM3-MGD EOS
  and all 61 P-V-T observations from its Table 2. The record preserves the
  Jamieson platinum pressure basis, distinguishes adopted, fitted, and fixed
  quantities, reproduces the paper's 145 GPa BM3 benchmark at `V/V0=0.667`,
  and recovers `q` within combined two-sigma uncertainty from the 41 new heated
  rows with `gamma0` fixed as in the source's staged procedure. The paper's
  Murnaghan, Vinet, logarithmic, and alternate
  BM3 rows are documented as comparison fits rather than duplicate EOS records.
- Added a primary-source-validated Vinet--Mie--Gruneisen--Debye EOS for cubic
  CaSiO3 perovskite from Kawai and Tsuchiya (2014), together with all 60
  published Table 1 isochor benchmarks, explicit computational provenance,
  source inconsistencies, and a documented raw-data/refit limitation.
- Added the Wang et al. (2012) stishovite Vinet-Mie--Gruneisen--Debye EOS and
  all 56 Table 1 P-V-T observations with simultaneous Au calibrant volumes and
  printed uncertainties. The source's equally successful BM3 alternative,
  300 K thermal reference correction, Tsuchiya (2003) Au calibration lineage,
  numerical Table 3 checks, and an errors-in-variables parity refit are fully
  documented.
- Added the two distinct Reynard et al. (1996) MgSiO3-akimotoite BM3 fits on
  the ruby-fluorescence and preferred ice-VII pressure assignments, together
  with all 16 Table 1 unit-cell observations, paired ice-VII calibrant volumes,
  pressure-scale provenance, independent high-pressure reproductions, and
  parity-checked refits with the published 212 GPa bulk modulus held fixed.
- Added the Schulze et al. (2018) Phase Egg single-crystal BM3 EOS and all 16
  printed compression rows, with the excluded ambient observation flagged and
  the 15-row fit independently reproduced. The record distinguishes the
  analyzed `Al0.98Si0.92H1.39O4` composition from the ideal `AlSiO3OH`
  structural model, traces the hydrogen coordinate to Schmidt et al. (1998),
  and explains why the paper's Vanpeteghem-data refit is not a second EOS for
  the 2018 specimen. The Dewaele et al. (2008) ruby calibration used by the
  experiment is now executable and linked explicitly.
- Added one primary-sourced static 0 K Phase Egg LP BM3 record from Mookherjee
  et al. (2019), including the official 11-row supplementary P-V grid,
  diffraction-ready Schmidt et al. (1998) structure, published-value
  reproduction, and diagnostic coefficient-parity refit. The canonical final
  DOI is `10.2138/am-2019-6694`; the 2018 accepted-manuscript DOI is retained
  only as source lineage to prevent a duplicate publication record.
- Added the selected Shi et al. (2022) Rh2O3(II)-type Al2O3 BM3-MGD thermal
  EOS as a distinct `Pbcn` phase, with all 75 official supplementary P-T-V
  observations, published uncertainties, Pt pressure-scale provenance,
  source-state reproduction, and an independent errors-in-variables refit.
  The audit documents all eight corundum/Rh2O3(II) sensitivity fits and avoids
  treating LitCurate's flattened BM3 rows as independent isothermal records.

- Added the Campbell and Heinz (1994) RbCl-B2 BM3 material, including all 24
  Table 1 observations and a parity-checked refit. Corrected the CsCl resource,
  which had mistakenly contained an incomplete subset of the RbCl table, and
  added all nine Yagi (1978) CsCl compression ratios needed for the complete
  22-point parity reproduction.

- Added Birch-Murnaghan Eulerian finite-strain/normalized-stress diagnostics,
  including first-order P-V error propagation and fitted-model curves. The
  numerical API is plotting-library independent; an executable notebook shows
  how to produce the conventional F-f plot with Matplotlib.

- Added phase-specific linear `Us`-`up` shock Hugoniot EOSs in Python and Rust,
  including Rankine--Hugoniot pressure-volume inversion, velocity, density,
  energy, tangent-modulus, uncertainty propagation, OLS/WLS/errors-in-variables
  fitting, JSON-serializable fit results, and typed precursor, mass-basis, and
  branch-domain APIs. Hugoniots remain in `Material.eos_records`, with filtered
  `hugoniot_records` and `equilibrium_records` views and category-scoped
  defaults. Loading history and transformed-branch identity are independent;
  record evaluation enforces the declared branch domain, while `V0`, `rho0`,
  formula units, and molar mass are cross-validated. Structured derivation
  metadata covers coefficients obtained from SESAME or published tables.
- Added a bundled executable pressure-calibration library for the Mao (1978),
  Mao--Xu--Bell (1986), Dewaele (2004, 2008), Holzapfel (2005), and
  Dorogokupets--Oganov (2007), and IPPS-Ruby2020 ruby R1 scales in Python and
  Rust, together with the Akahama--Kawamura (2006) and Eremets et al. (2023)
  diamond-anvil Raman-edge scales. All 34
  identified ruby-calibrated material records now link to an exact calibration
  identifier. Public APIs convert ruby scales through the R1 wavelength ratio,
  diamond scales through the Raman wavenumber ratio, transform XRD pressure
  scales through virtual same-standard volumes, and recursively normalize a
  material EOS through its recorded calibration graph. An explicit edge
  registry preserves the sources and transformations for simultaneous and
  jointly optimized cross-calibrations. New records add the Fratanduono (2021)
  Au anchor and the Tateno (2019) and Chidester (2021) B2-KCl thermal EOSs; the
  complete 155-row Chidester KCl/Pt-derived-pressure table is bundled. The
  complete Dorogokupets--Oganov (2007) Pt four-oscillator thermal EOS is now
  implemented in Python and Rust and makes the Chidester KCl-to-Pt edge
  executable, including the published KCl-effective-to-Pt-surface temperature
  transformation.
  Observation-level re-reduction from paired measured calibrant volumes remains
  available as a separate operation. A dedicated pressure-scale normalization
  guide documents valid same-standard, ruby, and cross-material paths, the
  qualifying literature, validity and uncertainty rules, and current library
  coverage. A set-level route helper now finds and ranks XRD-standard targets
  reachable from every supplied EOS, with an executable notebook covering
  direct, optical, recursive, and temperature-transforming routes.
- Added the complete 51-row Somayazulu et al. (2023) B4C P-V-T table as a
  provenance-bearing `.eosmat` dataset, linked it to new MGD and Berman thermal
  records, and added a reproducible comparison of published, effective-
  variance, and latent-coordinate fits. The open-source EosFit engine audit
  also adds an explicit truncated-quadratic `berman` reference-volume law in
  Python, Rust, and the interchange schema. An opt-in
  `b4c_somayazulu_2023_berman_refit` record carries the EosFit7c public-data
  refit alongside, without replacing, the published parameterization; generic
  refit lineage and fit-provenance fields make that distinction machine-readable.
- Added typed `search_materials()` and `search_eos_records()` discovery across
  identity and aliases, formula and phase, equation family, DOI and reference,
  thermal/caloric capability, uncertainty, scientific-validation status, and
  closed calibration ranges with explicit `contains` or `overlaps` semantics.
- Failed material, record, and raw-document identifier lookups now suggest
  close stable identifiers.
- Calibration discovery treats missing bounds as unknown rather than unbounded,
  and material searches require all record-level criteria to match one record.
- Added forward DAC-confinement prediction through
  `volume_with_dac_confinement(P_cold, T, f_dac=...)`, together with an explicit
  reference-relative `thermal_pressure_increment()` for displaying the full
  thermal increment, retained confinement pressure, and total hot pressure.
  Python material records and the Rust scalar, batch, and `.eosmat` APIs expose
  the same workflow in their public volume conventions.
- Added `DoubleDebyeLogMomentHelmholtz` in Python and Rust together with the
  primary-source-validated Correa et al. (2008) diamond record. The complete
  Helmholtz model implements the Vinet cold curve, logarithmic-moment
  double-Debye weights, zero-point motion, and the published $T^2$
  anharmonic contribution, with pressure, volume, energy, entropy, and heat
  capacity evaluation.
- Added optional reference-isotherm anchoring to both double-Debye Helmholtz
  models. A numeric `Tr` subtracts the simulated ionic and anharmonic
  contribution at that temperature before adding it to `rt_eos`; `Tr=null` in
  `.eosmat` preserves the literal 0 K cold-curve formulation. The catalog now
  includes Correa- and Benedict-thermal diamond variants anchored to the
  experimental Dewaele 298 K Vinet isotherm.
- Added a shared Python/Rust error contract with domain-specific Python
  exceptions, stable machine-readable codes and context, Rust error-kind
  accessors, preserved fitting source chains, and native-extension parity.
- Added interpreted Rust `EosFitResult` parameters, latent states, profiled
  covariance, standard errors, correlation, and fit statistics.
- Added public Rust `.eosmat` validation, serialization, and save APIs with
  extension-preserving canonical and legacy round trips.
- Added PEP 561 typing metadata and a repository-wide `mypy` CI gate.
- Added array-aware pressure and temperature conversions to `peritheos.units`,
  plus conventional-cell to formula-molar-volume conversion in both directions.
- Added separate complete-Python and native Rust coverage gates and
  property-oriented native-versus-compatibility tests.
- Added workflow-oriented Rust API documentation, six executable core and
  fitting examples, docs.rs metadata, and warning-free rustdoc/doctest CI.

### Changed

- Corrected the B2-KCl refit reproductions for Walker (2002), Tateno et al.
  (2019), and Chidester et al. (2021). Walker now follows the source's staged,
  unweighted preferred
  fit. Tateno now uses the final published `gamma0=2.3`, `q=0.8`, integrated-
  Gruneisen Debye law, and the correctly aligned official Supplemental Table S1
  workbook rather than the split accepted-manuscript table. Chidester now uses
  the source's full simultaneous fit scope—123 Dewaele room-temperature rows
  plus 155 new high-temperature rows—and the integrated-Gruneisen Debye law,
  eliminating the false `q=0` boundary and recovering all five coefficients.
- Unified the normal Python material API with the bundled `.eosmat` library.
  `list_materials()` and `list_eos_records()` now return all bundled materials
  and directly executable records in deterministic identifier order. Historical
  pressure-scale identifiers and constants remain numerically stable
  compatibility lookups after a record-by-record audit, while
  `get_material_document()` remains the advanced raw-document API.
- Canonical identifiers now take precedence over historical convenience names.
  In particular, `get_material("diamond")` returns the complete seven-record
  document-built material instead of the former five-record convenience
  grouping; all historical diamond records remain available by their record
  identifiers and compatibility constants.
- EOS records now evaluate extrapolated states by default. Published ranges are
  treated as calibration/data coverage, with opt-in enforcement through
  `check_validity=True`; `within_calibration_range()` is the preferred coverage
  query and `within_validity()` remains a compatibility alias.
- Documented the factor-of-two normalization conflict between the Correa (2008)
  and Benedict (2014) diamond anharmonic terms while preserving each published
  equation and coefficient literally. For the published diamond parameters the
  coefficient is volume independent, so this discrepancy affects caloric
  quantities but not direct $P(V,T)$ or $V(P,T)$ evaluation.
- Expanded Python fallback, Rust batch, error-category, thermal-domain, and
  `.eosmat` validation tests; raised the branch-aware Python coverage floor to
  90% and the Rust line-coverage floor to 85%.
- Consolidated the public `peritheos-core` and `peritheos-fit` Rust crates into
  one `peritheos` crate. Fitting and uncertainty APIs now live under
  `peritheos::fit`; the Python API is unchanged.
- Deprecated the old `peritheos.utils` pressure and temperature conversion
  imports in favor of the consolidated `peritheos.units` API.
- Reworked the getting-started documentation around validated material records,
  clarified source-build requirements, and grouped contributor-only design
  documents outside the main user navigation.

## [0.6.0] - 2026-09-01

### Added

- Added the generic `DoubleDebyeHelmholtz` full-free-energy EOS with a Vinet
  0 K cold curve, volume-dependent double-Debye modes and weights, zero-point
  motion, a volume-dependent $T^2$ correction, analytic pressure, normal
  pressure/volume/temperature inversion, fitting support, and documented
  Benedict et al. diamond parameters as an example rather than model defaults.
  The public Rust core implements the same Helmholtz, pressure, caloric, and
  inversion equations and loads the model through native `.eosmat` dispatch.
- Added the Benedict et al. (2014) diamond coefficients as an audited material
  record in both the curated catalog and bundled `.eosmat` library, with
  explicit per-atom/conventional-cell conversion and cold-curve caveats.
- Added DAC two-volume temperature inversion for absolute Helmholtz models by
  defining the confined thermal pressure relative to the 300 K isotherm; the
  material-record wrapper accepts conventional-cell volumes directly.
- Added native Rust loading for canonical Peritheos format-3 and legacy
  Dioptas format-2 `.eosmat` files, with executable runtime-dispatched EOS
  records, preserved JSON extensions, and automatic conventional-cell to
  molar-volume conversion for energy-based thermal models.
- Added eight executable notebook tutorials covering pressure calibration,
  material-library exploration, `.eosmat` round trips, room-temperature EOS
  and gold-scale comparisons, thermal state surfaces, DAC temperature
  sensitivity, and fit-to-prediction uncertainty propagation.

### Fixed

- Corrected the scientific provenance of all eleven Sokolova pressure scales:
  their reference inputs and final coefficients originate in Sokolova et al.
  (2013), Tables 1 and 4, while the 2016 paper is the spreadsheet
  implementation/correction source. Each material record now carries structured
  source lineage and fitting-data caveats. The misleading `_sokolova_2016`
  record identifiers and public constants were removed in favor of
  `_sokolova_2013`; `Sokolova2016` remains the corrected calculator formalism.
- Replaced the migrated InN BM3/experimental-volume hybrid with Muñoz and
  Kunc's published theoretical wurtzite Murnaghan fit, including a reference
  volume reconstructed from their Table 1 theoretical lattice constants.
- Made the Campbell--Heinz B2-KCl entry an explicit two-primary-source
  composite: its absolute `V0` and propagated error now follow from the
  published B2/B1 volume ratio and Dewaele et al.'s B1 reference volume.
- Consolidated duplicate `majorite`/`mgsio3-maj` materials, corrected the
  Hanfland lithium equation family from BM3 to its combined-phase Vinet form,
  and removed the unsupported Fei-FeO and Hixson-W standalone BM3 records.
- Resolved the remaining primary-source blockers for CsCl, magnetite, Li,
  majorite, MW60 magnesiowuestite, NiS, phase D, cubic SnO2, and SrO B1/B2.
  Corrected equation orders, cell conventions, phases, fitted-versus-fixed
  flags, ranges, and all printed parameter errors. Phase D now has distinct
  AntA and AntB reference-volume records, and the inherited unsupported
  majorite error and tenfold SnO2 volume-error transcription are removed.
- Marked the published parameter errors for 14 Al, Cu, W, Ni, Ag, diamond,
  alpha/omega-Ti, Si-V/Si-VII/Si-X, Re, corundum, and LiF records as 95%
  confidence half-widths. File-loaded uncertainty propagation now converts
  these intervals to normal-equivalent standard errors instead of treating
  them as one-standard-deviation errors.
- Corrected the imported Dioptas Fei et al. (2007) Au and Ne records to use
  `MieGruneisenDebye` with `debye_temperature_law="variable_exponent"` rather
  than the implicit `integrated_gruneisen` default. The `.eosmat` records
  preserve the original behavior and cite equation 3 in explicit
  migration-correction metadata.
- Corrected the Hazen--Finger (1979) zircon record from an inconsistent BM2
  representation to BM3 with the published assumed `K0' = 6.5`, including the
  reported `V0` uncertainty.
- Corrected the Holmes et al. (1989) platinum record from BM3 to its published
  universal (Vinet) isotherm, restored its model reference volume and
  0--550 GPa static range, and represented Equation (12) with the published
  constant thermal-pressure coefficient.
- Restored the Ross (1997) magnesite fitted `V0` and uncertainty and normalized
  the Haines et al. (2001) Mo2C reference volume from the primary specimen's
  measured ambient lattice parameters.
- Corrected primary-source values and error metadata for CaSiO3, CaO B1/B2,
  rutile GeO2/SnO2, PbS B1, wadsleyite, jadeite, and B2 KCl; corrected the
  migrated B2-KCl thermal component to Walker et al.'s additive BE1 form and
  retained the published uncertainty of its directly fitted `alpha0*K0`
  product. Published errors are retained even where the associated value was
  fixed during a fit, as for Shim et al.'s CaSiO3 `V0`.
- Replaced the migrated Anderson et al. Au `AlphaKT` approximation with the
  exact Equation (29) logarithmic-volume linear thermal pressure, restored its
  density-derived reference volume, Table V domain, and partial published
  `(dKT/dT)V` uncertainty, and promoted the record after primary-source review.
- Removed the Martinez et al. aragonite global HT-BM3 record: Table 7 omits
  its fitted `V0(298 K)`, and the remaining coefficients do not reproduce the
  printed 64-point table under documented pressure- or volume-residual least
  squares. The independently reproducible staged BM2 result is retained and
  extended with its published Equation (2) `K0(T)` slope and Equation (3)
  direct-linear reference-volume law.
- Promoted the Scott et al. (2001) cementite BM3 record after checking the
  complete primary article: the ambient `V0`, weighted-fit coefficients, all
  printed errors, 300 K reference state, and compression interval are now
  traced to pages 1875--1877. The measured `V0` is explicitly fixed in the
  fit metadata, and the unreported covariance/confidence convention remains
  documented rather than inferred.
- Corrected the Clendenen and Drickamer (1966) CoO record from an inherited
  BM3 representation to the published Murnaghan Equation 4, restored the
  Table II ambient cell and Table III 30.8 GPa range, and retained null errors
  because the primary paper reports no parameter uncertainty or covariance.
- Promoted the Noguchi et al. (1999) NiO shock-derived 300 K BM3 isotherm after
  checking the official 1998 primary conference paper for the sample reference
  lattice, its propagated uncertainty, and the Mie--Gruneisen reduction. The
  final journal article supplies the 147.6 GPa range and `K0`/`K0'`; their
  errors remain null because the authors do not report them.

### Added (catalog and native backend)

- An executable documentation notebook using the complete printed Martinez et
  al. (1996) aragonite Table 3 dataset to demonstrate 298 K and staged-isotherm
  BM2 fitting, thermal-trend recovery, scaled joint P-V-T fitting, residual
  visualization, and uncertainty/chi-square interpretation.
- A reproducible primary-source audit for the curated migrated `.eosmat` EOS
  records. All 147 bundled records are now directly validated against original
  publications, official supplements, or stable institutional reports, and no
  record remains pending or deferred. The
  bundled machine-readable ledger records source locations, the independently
  checked Shen--Smith (2026) Vinet fits and errors, the B4C order inconsistency,
  and the restored Hanfland graphite `V0` uncertainty.
- A mechanism-oriented `ThermalReferenceStateEOS` implementation for the
  temperature-dependent `V0(T)`/`K0(T)` formulation used by the validated ice
  VI/VII records. It now supports a generic `thermal_expansion_law`, including
  exact analytical integration of `alpha0+alpha1*T`; the constant law remains
  backward compatible. A separate `reference_volume_law="linear_temperature"`
  represents a directly linear mean-expansion relation without conflating it
  with integrated instantaneous expansivity. The Dioptas `AlphaKT` interchange
  type maps to the canonical `thermal_reference_state` model identifier.
- Primary-source-validated native material records for the Martinez et al.
  (1996) staged aragonite BM2 P-V-T parameterization and the Dewaele et al. (2012) B2-KCl
  P-V-T pressure calibration. KCl uses the paper's Vinet reference isotherm,
  additive thermal-pressure term, fixed fictive `V0`, and explicit
  experimental-versus-computational validity provenance. It is the preferred
  `kcl.eosmat` record. After primary-source corrections and duplicate removal,
  the catalog now contains 147 records, all validated.
- Primary-audit corrections restore Sokolova `n`/`Z`, silica Debye `n`, and
  ice `Tr` inputs omitted by migration; every validated migrated record is
  constructability-tested.
- A reproducible BurnMan/Pytheos public-API black-box comparison report,
  deliberately separated from primary-source validation and test baselines.
- Executable `Material` conversion through the same canonical `.eosmat`
  format 3 used for Dioptas exchange. Optional symmetry, lattice, space-group,
  atom-site, peak, and unknown extension fields survive a Peritheos round
  trip; cell-to-molar volume conversion is explicit per EOS record. Loading
  uses a fixed model registry, refuses unaudited records by default, and keeps
  snapshot-v2 reading only for compatibility.
- A configurable `debye_temperature_law` on `MieGruneisenDebye`, with
  `integrated_gruneisen` as the backward-compatible default and
  `variable_exponent` for sources that directly publish a volume-dependent
  exponent. Also added the mechanism-named
  `MultiOscillatorGruneisenThermalEOS` class, which accepts any
  isothermal `EosBase` and uses a generic numerical $dK/dP$ fallback where
  needed; the earlier paper-named imports remain compatibility aliases.

- A first-class `Material`/`EOSRecord` catalog API with GPa pressure, conventional-unit-cell
  volumes, scalar/array pressure and volume inversion, explicit material/phase
  and unit metadata, DOI-level parameter provenance, published validity
  envelopes, JSON-safe catalog records, and uncertainty propagation from
  measured volume/temperature and published parameter errors.
- A primary-source-validated catalog: Tange et al. (2009) Fit3-Vinet
  P-V-T MgO B1 and the Dorfman et al. (2012) 300 K Vinet co-compression scales
  for Au, Pt, Mo, NaCl B2, and Ne; Dewaele 2019 LiF and NaCl B1/B2; Dewaele
  2012 KCl and KBr B1/B2; Datchi 2007 c-BN; and Dewaele 2008 diamond, Ag,
  and Ni.
- All eleven Sokolova thermal pressure markers: MgO, diamond, Al, Cu, Ag, Au,
  Pt, Nb, Ta, Mo, and W, with the original 2013 fit provenance and the
  corrected 2016 workbook equations.
- The Fei et al. (2007) internally consistent Au, Pt, NaCl-B2, and Ne thermal
  scales and a dedicated Debye-temperature convention that preserves the
  paper's equation rather than substituting the generic integrated form.
- The quasi-hydrostatic 300 K hcp Re Vinet scale of Anzellini et al. (2014),
  with Table III lattice-data regressions and its published 95% fit intervals
  retained distinctly from one-standard-deviation errors.
- The Tange et al. volume-dependent Gruneisen Mie-Gruneisen-Debye thermal model,
  with printed Table 5 regression cases and analytic thermodynamic checks.
- A reusable linear thermal-pressure EOS for the Dewaele KCl/KBr equation and
  state-only uncertainty propagation where a source reports no parameter errors.
- A Peritheos-owned flat `.eosmat` format 3, normative JSON Schema, complete
  115-material/147-record EOS database migrated from Dioptas 0.10.0 with
  explicit validation status and provenance, legacy Dioptas format-2 input,
  and tested Dioptas 0.10.0 read compatibility. A dedicated schema reference
  documents every field, discriminator pairing, default, unit, validation
  status, and consumer compatibility rule.
- A Rust workspace containing native EOS, fitting, uncertainty, and private
  PyO3 binding crates, with Rust 1.83 as the library MSRV.
- Shared Python/Rust compatibility fixtures and migration baselines for all
  isothermal and thermal model families.
- Multi-platform native-wheel release jobs for supported CPython versions on
  Linux x86-64/ARM64, macOS Intel/Apple Silicon, and Windows x86-64.
- Pull-request wheel build and isolated-install smoke tests on Linux, macOS,
  and Windows, complementing the full tagged-release wheel matrix.
- Dependency-free public Rust batch traits, typed joint EOS fitting, and
  model-aware linear and Monte Carlo uncertainty entry points.
- Package-contained scientific fixtures and a two-crate archive verifier that
  tests the required core-before-fit crates.io publication sequence.
- A pinned Rust dependency-source and SPDX-license audit covering the supported
  Linux, macOS, and Windows target graphs.

### Changed

- Built-in Python EOS classes now preserve their public API while delegating
  evaluation, inversion, thermoelastic, and caloric calculations to Rust.
- The material catalog's linear, logarithmic-volume, configurable
  reference-state, variable-exponent Debye, asymptotic-power-law Debye, and
  generic multi-oscillator mechanisms now use the same native evaluation and
  fitting architecture. Thermal fits accept fixed categorical equation choices
  through `configuration`, and native linear uncertainty supports records with
  measurement errors but no published parameter covariance.
- Named bounded robust fitting losses and uncertainty propagation statistics
  now use native numerical kernels. Custom reference EOS classes, callable
  fitting losses, and NumPy-seeded Monte Carlo draws retain documented
  compatibility paths.
- Native fits now return their profiled global-parameter covariance directly;
  Python no longer recomputes it through a separate SciPy/NumPy path.
- Errors-in-variables fits now use colored latent-coordinate Jacobians and a
  block Schur-complement solve, with stress coverage for large and rank-deficient
  datasets.
- Birch-Murnaghan kernels now use an algebraically equivalent cube-root form,
  and large independent EOS arrays use deterministic thresholded parallel
  evaluation while the Python interpreter lock is released.
- Holzapfel bulk-modulus derivatives now execute directly in Rust, obsolete
  Python natural-strain coefficient formulas are removed, and the historical
  coefficient-level Holzapfel helper remains available through a Rust-backed
  compatibility wrapper.
- Native batch calls now have concurrent large-array stress coverage in
  addition to deterministic order, shape, stride, and round-trip checks.
- Native least squares now equilibrates differently scaled Jacobian columns,
  reports failed steps as failures instead of false `xtol` convergence, and
  uses a rank-aware Moore-Penrose covariance calculation.
- Latent-coordinate covariance profiling now preserves observation-local
  blocks, avoiding the previous dense cubic post-fit calculation.
- Native EOS dispatch is restricted to exact built-in Python classes so
  subclass overrides and Debye/Einstein model identity remain authoritative.
- Linear uncertainty kernels now reject non-positive-semidefinite parameter
  covariance and negative state variance instead of clamping invalid inputs.
- Tagged releases now include CPython 3.14 free-threaded wheels alongside the
  standard CPython wheel matrix.

## [0.5.0] - 2026-08-30

### Added

- A comprehensive equation reference for every public isothermal and thermal
  EOS, including parameter definitions, model domains, numerical inversion,
  thermoelastic identities, fitting diagnostics, uncertainty propagation, and
  explicit public-unit conversion factors.
- Documentation distinguishing the equations typeset in Sokolova et al. (2016)
  from the accompanying Excel workbook calculation implemented by
  `Sokolova2016`, including differences in the bulk-modulus derivative,
  characteristic-temperature multiplier, oscillator pressure contributions,
  reference-isotherm subtraction, and working pressure units.
- Temperature inversion from pressure and volume for all thermal EOS models,
  including NumPy broadcasting through `temperature()` and
  `calculate_temperature()`.
- Coupled temperature inference from ambient and heated volumes with a
  fractional DAC confinement contribution through `temperature_from_volumes()`.
  The empirical `f_dac * thermal_pressure` pressure increment is solved in its
  algebraically reduced form and requires `0 <= f_dac < 1`.
  Documentation distinguishes this fraction of EOS thermal pressure from a
  fraction of cold pressure and describes its physical limits, calibration,
  identifiability, baseline-drift, and uncertainty constraints.
- Fixed-volume preparation for temperature inversion, avoiding repeated
  Sokolova volume-integral evaluations during root finding.

### Changed

- Refreshed the locked runtime, development, documentation, and release
  dependencies to their latest versions compatible with the supported Python
  and declared package-version ranges.
- The minimum supported SciPy version is now 1.9.3, ensuring a stable binary
  installation and numerical fitting path on Python 3.9 across supported
  platforms.
- Documentation now uses Material for MkDocs with responsive navigation,
  improved search and code presentation, and automatic light and dark themes.
- The model overview now focuses on model selection and reference-EOS
  compatibility, while advanced two-volume DAC analysis has moved out of the
  introductory tutorial into a dedicated guide.

## [0.4.0] - 2026-08-09

### Added

- Branch-aware coverage enforcement, Ruff lint and formatting gates, and a
  minimum-supported-dependency CI job.
- Literature-tagged numerical cases for all public EOS families and an
  independently solvable weighted least-squares fitting benchmark.
- Automatic GitHub Releases with source and wheel artifacts.
- Citation metadata, API stability, contribution, security, support, conduct,
  issue, and pull-request policies.
- Versioned Read the Docs builds using the locked uv documentation environment.
- Joint reference-isotherm and thermal parameter fitting with complete
  cross-covariance through `fit_joint_eos`.
- Per-observation correlated P-V and P-V-T covariance matrices and robust
  least-squares losses for all fitting entry points.
- Human-readable fit summaries and versioned, JSON-safe result export including
  model parameters, covariance, adjusted observations, diagnostics, and solver
  metadata.

### Changed

- Uncertainty propagation tests now cover Monte Carlo state sampling, invalid
  covariance and option handling, one-sided numerical derivatives, wrapper
  behavior, and failed sampling; branch-aware project coverage exceeds 90%.
- Corrected the fourth-order Birch-Murnaghan documentation to match its
  implemented Eulerian-strain signs and exponents.
- Package maturity metadata now identifies the 0.4 development line as beta.
- The minimum supported NumPy version is now 1.21, matching the public typing
  APIs used by Peritheos.
- Distribution package discovery is restricted to `peritheos`, preventing
  generated documentation directories from entering or blocking builds.

## [0.3.0] - 2026-08-08

### Added

- Murnaghan, modified Tait, and second- through fourth-order natural-strain
  room-temperature equations of state.
- Holland-Powell thermal modified Tait equation of state.
- Bounded P-V and P-V-T errors-in-variables fitting with independently optional
  pressure, volume, and temperature standard errors.
- `FitResult` covariance, correlation, parameter-error, residual, chi-square,
  information-criterion, and adjusted-state diagnostics.
- `EOSUncertainty` for propagating complete covariance matrices, parameter
  errors with correlations, or partial independent parameter errors into EOS
  calculations.
- Linear covariance propagation and reproducible Monte Carlo propagation for
  pressure, volume, bulk modulus, and arbitrary public EOS quantities.
- Optional propagation of pressure, volume, and temperature errors in the
  requested state.
- Explicit combination of separately quantified thermal and reference-EOS
  uncertainty blocks.
- Isothermal compressibility, thermal expansivity, constant-volume and
  constant-pressure heat capacities, thermodynamic Gruneisen parameter, and
  adiabatic bulk modulus APIs.
- Vibrational entropy, internal energy, Helmholtz energy, enthalpy, and Gibbs
  energy for the Mie-Gruneisen-Debye and Mie-Gruneisen-Einstein models.
- Molar-volume and density conversion helpers with explicit unit validation.
- Literature-tagged reference cases and expanded numerical regression tests.
- A multi-page MkDocs documentation site covering models, fitting,
  uncertainty, properties, units, validation, references, and development.

### Changed

- EOS models now expose reconstructable parameter values and safe parameter
  replacement, including dotted reference-EOS parameters such as
  `rt_eos.K0`.
- Thermal EOS calculations consistently document and enforce their molar
  volume, pressure, and temperature units.
- CI now builds the documentation strictly, and source distributions include
  documentation and literature-validation data.
- The legacy fitting argument `sigma` remains supported as an alias for
  `pressure_sigma`.

### Statistical assumptions

- Parameters omitted from an uncertainty specification are treated as exact.
- Individual parameter errors without a correlation matrix are treated as
  mutually independent.
- Combining thermal and reference-EOS results from separate fits requires an
  explicit block-independence assumption.

## [0.2.0] - 2026-08-07

### Added

- Fourth-order Birch-Murnaghan support.
- Complete Sokolova et al. (2016) pressure terms and parameters.
- Automated test and trusted PyPI publication workflows.

### Changed

- EOS pressure and volume validation and inversion were hardened for invalid
  and out-of-domain states.
- Project naming and release metadata were standardized.

[Unreleased]: https://github.com/CPrescher/peritheos/compare/v0.18.0...HEAD
[0.18.0]: https://github.com/CPrescher/peritheos/compare/v0.17.4...v0.18.0
[0.17.3]: https://github.com/CPrescher/peritheos/compare/v0.17.2...v0.17.3
[0.17.2]: https://github.com/CPrescher/peritheos/compare/v0.17.1...v0.17.2
[0.17.1]: https://github.com/CPrescher/peritheos/compare/v0.17.0...v0.17.1
[0.17.0]: https://github.com/CPrescher/peritheos/compare/v0.16.1...v0.17.0
[0.16.2]: https://github.com/CPrescher/peritheos/compare/v0.16.1...v0.16.2
[0.16.1]: https://github.com/CPrescher/peritheos/compare/v0.16.0...v0.16.1
[0.16.0]: https://github.com/CPrescher/peritheos/compare/v0.15.0...v0.16.0
[0.13.0]: https://github.com/CPrescher/peritheos/compare/v0.12.0...v0.13.0
[0.12.0]: https://github.com/CPrescher/peritheos/compare/v0.11.0...v0.12.0
[0.11.0]: https://github.com/CPrescher/peritheos/compare/v0.10.0...v0.11.0
[0.10.0]: https://github.com/CPrescher/peritheos/compare/v0.9.0...v0.10.0
[0.9.0]: https://github.com/CPrescher/peritheos/compare/v0.8.0...v0.9.0
[0.8.0]: https://github.com/CPrescher/peritheos/compare/v0.7.0...v0.8.0
[0.7.0]: https://github.com/CPrescher/peritheos/compare/v0.6.0...v0.7.0
[0.6.0]: https://github.com/CPrescher/peritheos/compare/v0.5.0...v0.6.0
[0.5.0]: https://github.com/CPrescher/peritheos/compare/v0.4.0...v0.5.0
[0.4.0]: https://github.com/CPrescher/peritheos/compare/v0.3.0...v0.4.0
[0.3.0]: https://github.com/CPrescher/peritheos/compare/v0.2.0...v0.3.0
[0.2.0]: https://github.com/CPrescher/peritheos/releases/tag/v0.2.0
