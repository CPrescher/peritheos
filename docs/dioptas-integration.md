# Dioptas and `.eosmat`

The normal Peritheos distribution supplies structures and EOS parameters
without experimental observations. Consumers must treat observation access as
optional: `peritheos[datasets]` adds selected source-scoped datasets and other evidence
is linked from material metadata. Dataset descriptions can be present even when
their values are not installed. This does not change EOS evaluation or require
network access for phase calculations.


Peritheos owns the canonical `.eosmat` material schema and bundled EOS
material library. Dioptas consumes that library and uses the optional
crystallographic fields to calculate and display diffraction reflections.
Peritheos preserves those fields but does not need them for EOS calculations.

## One flat material document (v3 compatibility example)

There is no nested "Dioptas material containing a Peritheos material". A
single document stores the shared identity, optional structure, and zero or
more EOS records:

```json
{
  "format": "peritheos.material",
  "format_version": 3,
  "identifier": "gold",
  "name": "Gold",
  "formula": "Au",
  "phase": "fcc",
  "symmetry": "CUBIC",
  "lattice": {
    "a": 4.0862,
    "b": null,
    "c": null,
    "alpha": 90.0,
    "beta": 90.0,
    "gamma": 90.0
  },
  "formula_units_per_cell": 4,
  "space_group": "Fm-3m",
  "space_group_number": 225,
  "atom_sites": [],
  "source": {},
  "peaks": [],
  "eos_records": []
}
```

In the historical v3 layout shown here, only `format`, `format_version`, `identifier`, `name`, `formula`, `units`, and
`eos_records` are required by the canonical format. `symmetry`, lattice, space
group, formula units per cell, atom sites, lossless CIF source, and fallback
peaks are optional. This permits both an EOS-only Peritheos material and a
complete diffraction-ready Dioptas material without introducing two kinds of
material.

The normative machine-readable definition is distributed as
`peritheos/data/eosmat-v3.schema.json`. Structural validation never executes a
Python implementation path or treats a missing reported error as zero.
See the dedicated [`.eosmat` schema reference](eosmat-schema.md) for the
field-by-field contract, equation tables, defaults, and a complete document.

## Bundled library

The mechanical migration produces 116 `.eosmat` materials and 147 EOS records from
[Dioptas 0.10.0](https://github.com/Dioptas/Dioptas/releases/tag/0.10.0), commit
`5a8bfd81d10bfab3499039603380aae34576d60a`. The four Dioptas structure-only
entries are not bundled because Peritheos's catalog is EOS-focused. The format
still permits `eos_records` to be empty for Dioptas-created structure-only
materials. Primary review consolidates the duplicate `majorite`/`mgsio3-maj`
material and removes the unsupported Fei-FeO and Hixson-W reductions. It also
excludes the Martinez global HT-BM3 reduction because its fitted reference
volume is omitted and its remaining coefficients are not reproducible from the
printed data under the documented equations.
Peritheos-native records add aragonite, B2-KCl, RbCl-B2, diamond, MgO, CaSiO3,
stishovite, akimotoite, Phase Egg, and Rh2O3(II)-type alumina models. Together
with two explicitly derived Dewaele-anchored diamond compositions, these are
part of the distributed catalog, whose records the
[reconstruction report index](reconstruction-reports/index.md) counts. Native records
carry primary-publication provenance rather than fabricated Dioptas migration
sources.

```python
from peritheos import get_material_document, list_material_documents

print(len(list_material_documents()))  # material documents in this release
gold = get_material_document("gold")
print(len(gold["eos_records"]))
```

The migration preserves Dioptas's structures, references, parameters, errors,
fixed-fit flags, ranges, notes, and record order. It adds stable material and
record identifiers plus exact migration provenance.

One primary-source correction is recorded rather than preserved incorrectly:
the [Fei et al. (2007)](https://doi.org/10.1073/pnas.0609013104) Au and Ne thermal records use
`MieGruneisenDebye` with `debye_temperature_law: variable_exponent`.
Dioptas 0.10.0 implicitly used the default `integrated_gruneisen` relation, but
Fei equation 3 and the definition immediately following it specify
`theta_D = theta0 * (V/V0)**(-gamma(V))`. Each changed record contains a
`migration_corrections` entry with the source value, corrected value, DOI, and
equation location. The independent audit subsequently validates the complete
Fei records; the correction alone would not have been sufficient.

For `MieGruneisenDebye`, an absent `debye_temperature_law` means
`integrated_gruneisen`. Writers should nevertheless store an explicit law for
new or edited records so the scientific choice is visible without consulting
the schema default.

Migration is not scientific validation. The current audit covers every
bundled record: most are `primary_source_validated`, qualified
`not_reproduced` records require explicit selection, and a few are `deferred`.
Deferred records remain source evidence for interchange and are excluded from
normal executable loading. See the [coverage overview](catalog-coverage.md)
and [validation definitions](catalog.md#eos-record-categories).
A record was promoted only after its equation, every
parameter, units, reference state, phase, uncertainty convention, and data
range were traced to the cited primary publication or official supplement.
The complete ledger is bundled as
`peritheos/data/primary-source-audit.json`.

The audit restores model inputs omitted by the flat migration when primary
evidence supplies them (`n`/`Z` for Sokolova, formula-unit `n` for two silica
Debye records, and the ice reference temperature). Dioptas `AlphaKT` entries
are not migrated as `AlphaKT`: Dioptas evaluates them with a law Peritheos does
not implement (see [Reading and writing](#reading-and-writing)). The gold,
B2-KCl, platinum, aragonite, ice VI and ice VII records that originated from
Dioptas `AlphaKT` entries were each re-derived from their cited paper: gold
from Anderson et al. (1989) Eq. 29, KCl from Walker et al. (2002), platinum
from Holmes et al. (1989), aragonite from the staged BM2 fit of Martinez et al.
(1996), and ice VI and VII from Bezacier et al. (2014) Eqs. 1-3. Their
pressures can differ from those Dioptas computes at high temperature.
The corrected Anderson Au record uses the format-3 extension
`LogVolumeThermalPressure` / `log_volume_thermal_pressure`. A consumer that
does not implement this mechanism must preserve the component as unknown data
and must not evaluate it as legacy `AlphaKT`.

## Reading and writing

This round trip reads the [small example file](examples/simple-material.eosmat)
and writes a copy:

```python
from peritheos import load_eosmat, save_eosmat

material = load_eosmat("simple-material.eosmat")
save_eosmat("copy.eosmat", material)
```

The reader accepts:

- native Peritheos EOSMAT v5 and v4, including v4 local metadata sharing;
- historical Peritheos `.eosmat` format 3; and
- unmodified Dioptas 0.10.0 material format 2, which has the same flat shape
  but lacks the Peritheos format discriminator and stable identifiers.

`Material.from_eosmat(load_eosmat(path), require_primary_validation=False)`
builds an executable material from a format-2 file, as the Rust
`load_eosmat` does, with the same values. Identifiers are generated from the
material name and record labels, and each component's `type` selects its
model. Format 2 records no primary-source check, so the records have status
`pending_primary_source_check` unless the record states one, and the default
`require_primary_validation=True` rejects them.

An executable format-2 record must state every parameter its model requires.
Dioptas fills some omitted inputs (`V0`, `n`, `Z`, `q`, `Tr`) from the
lattice, the material formula or a default value when it builds a phase;
Peritheos does not, and rejects such a record with an error that names the
missing parameter.

A format-2 `AlphaKT` component is refused by both readers and by the
repository-only importer `scripts/import_dioptas_eos_database.py`, whether or
not it states `Tr`. Dioptas evaluates such a legacy component as
`P = P_eos(V; V0, K0 + dK_dT*dT, K0' + dK_prime_dT*dT) + (alpha0 + d_alpha_dT*dT)*(K0 + dK_dT*dT)*dT`
with `dT = T - 298 K` fixed and `V0` not scaled. Peritheos's
`thermal_reference_state` model, which current-format files name with type
`AlphaKT`, is a different law: it scales `V0` and `K0` with temperature inside
the isotherm. Peritheos does not implement the Dioptas law. Dioptas 0.14.0
and later evaluate equations of state through Peritheos and tell the two
apart by the `model` field: an `AlphaKT` component without `model` gets the
legacy law, and one that states `model: thermal_reference_state`, as every
Peritheos export does, is evaluated by Peritheos. The
[Rust API guide](rust-api.md#legacy-dioptas-format-2-files) lists these
rules and the other differences from the imported records.

The writer emits the document supplied to it after structural validation and
does not discard unknown optional fields. This preservation rule is important
for applications that use only one part of the document.

The Rust API provides the same round trip through `Material::validate`,
`Material::to_json`, and `Material::save`. Applications working directly with
`serde_json::Value` can instead call `validate_eosmat_document`,
`serialize_eosmat`, and `save_eosmat`.

## Dioptas compatibility

[Dioptas 0.10.0's material loader](https://github.com/Dioptas/Dioptas/blob/0.10.0/dioptas/model/eos/material.py)
accepts explicit format-3 compatibility exports because the material and record
shape is an additive extension of its format 2. Its
[`EosPhase`](https://github.com/Dioptas/Dioptas/blob/0.10.0/dioptas/model/util/eos_phase.py)
uses Peritheos as the numerical engine and performs the conventional-cell to
molar-volume conversion required by thermal and Holzapfel models.

The bundled Peritheos library uses v5. For Dioptas versions with a v3-only
reader, export the selected file with
`python -m peritheos convert native.eosmat compatible.eosmat --format-version 3`.
Reading v5 directly requires a consumer that implements the native v5 layout.

All 116 mechanically migrated documents and all 147 raw records were loaded with the
Dioptas 0.10.0 `Material` implementation as an interoperability regression.
Dioptas 0.10.0 preserves complete EOS record dictionaries but rewrites the
top-level version as 2 and does not dispatch `debye_temperature_law`. The
coordinated Dioptas development update now preserves the format discriminator,
identifier, units, phase, cell definition, crystallography, and unknown
format-3 extensions. It also passes `debye_temperature_law` to Peritheos,
rejects unknown values, and records `variable_exponent` on its Fei Au and Ne
entries. That numerical update requires Peritheos 0.5+; the Dioptas lockfile
must be refreshed after the Peritheos release is available. Other records that
omit the field intentionally retain the integrated default.

Format 3 also defines `thermal_expansion_law` for `AlphaKT` components.
`constant` is the backward-compatible default; `linear_temperature` adds the
integrated `alpha0 + alpha1*T` reference-volume law. Dioptas 0.14.0 and later
evaluate it through Peritheos. A consumer that does not evaluate this
extension must preserve it as unknown record data rather than replacing it
with constant expansivity.

The independent `reference_volume_law` configuration distinguishes that
integrated behavior from a direct linear relation. Its
`linear_temperature` value means
`V0(T)=V0(Tr)*[1+alpha0*(T-Tr)]`, as used by the validated Martinez staged BM2
record. Consumers that do not implement the option must preserve it and avoid
evaluating the record with the exponential default.

The `berman` value applies the EosFit7 truncated-quadratic volume relation and
is used by the B4C thermal-reference record. Consumers that do not implement it
must preserve the field and must not evaluate it as integrated expansivity.

Runtime ownership remains separate. Whether a record is bundled, loaded from
a file, read-only, duplicated, or locally edited is Dioptas application state
and is not stored as a scientific material role.

## Scientific and unit boundary

- Pressure is GPa and temperature is K.
- Dioptas-facing reference volumes are conventional-cell Å³.
- `formula_units_per_cell` links that cell to formula-molar thermal models.
- Structure lattice parameters and a record's EOS reference volume need not be
  numerically identical unless their stated reference conditions are also
  identical.
- Experimental fit ranges are source-data coverage, not phase-stability
  ranges.
- JSON `null` uncertainty means not reported or not verified, never zero.
- Unknown model types remain data; a reader must not coerce them to a different
  equation.

Peritheos remains responsible for the EOS model registry and scientific record
semantics. Dioptas remains responsible for interpreting structures,
calculating reflections, and storing GUI/project state.

## Native v5 and consumer compatibility

New standalone files use [native v5](eosmat-v5.md), with one model identifier and
errors/fixed flags beside parameter values. The basic example above describes
v3 compatibility, not the required layout of a new v5 file. The installed Python
and current Rust readers support both layouts. Do not assume a Dioptas release
or another application's pinned reader includes every new capability:

```bash
python -m peritheos convert native.eosmat dioptas-compatible.eosmat --format-version 3
```

For a v4 consumer that predates optional local metadata sharing, export with
`--inline` instead. Both routes retain complete scientific information and expand
references; structure, source observations and unknown extensions remain attached.
