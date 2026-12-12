# How do I ...?

Short, complete answers for the first things a researcher does with the
installed package. Every Python block on this page runs as printed, from top to
bottom, with `pip install peritheos` and nothing else.

Catalog records take and return **volume in Å³ per conventional unit cell,
pressure in GPa and temperature in K**. Equation classes used directly
(`BM3`, `MieGruneisenDebye`, ...) do no unit conversion; energy-based thermal
models need molar volume. See
[the last section](#convert-between-cell-and-molar-volume).

## Find a material

```python
from peritheos import get_material, search_materials

mgo = get_material("mgo")  # also "MgO", "periclase"
print(mgo)  # Material('mgo', formula='MgO', phase='B1 (periclase)', ... EOS records)

for material in search_materials("stishovite"):
    print(material.identifier, material.formula, material.phase)
```

`get_material` never guesses: an unknown name lists close identifiers, and a
formula shared by several phases (`get_material("Fe")`) lists the candidates.
`search_materials()` and `search_eos_records()` filter by formula, phase,
model, author, DOI and covered pressure or temperature; see
[Material catalog](catalog.md#search-executable-materials).

## List a material's EOS records and read one

```python
print(mgo.summary())  # one row per record: model, P/T range, check, reference

record = mgo.get_eos_record("mgo_speziale_2001_bm3_2")
print(record.summary())  # coefficients with errors and units, ranges, source
print(record.reference_temperature, record.reference_volume, record.volume_unit)
```

`mgo.default_record()` returns the record the catalog designates (marked `*`
in the summary). The `check` column and any `!` warning are defined in
[EOS labels](eos-labels.md).

## Calculate P(V) and V(P)

```python
pressure = record.pressure(volume=70.0, temperature=2000.0)  # GPa
volume = record.volume(pressure, temperature=2000.0)  # Å³ per cell: 70.0
cold = record.pressure(70.0)  # at the record's reference temperature (300 K)
```

Arrays broadcast: `record.pressure([[70.0], [65.0]], [300.0, 1000.0, 2000.0])`
is a 2-by-3 grid. An isothermal record accepts only its reference temperature
and says so when given another.

## Calculate the thermal pressure

```python
# GPa above the 300 K reference isotherm
thermal = record.thermal_pressure_increment(70.0, 2000.0)
assert abs(record.pressure(70.0, 2000.0) - record.pressure(70.0) - thermal) < 1e-9
```

## Calculate the bulk modulus and other properties

A record wraps pressure, volume and thermal pressure. Other properties come
from its equation object `record.eos`, which works in its own volume unit;
`record.volume_scale` converts a cell volume to it. Pressures and moduli need
no conversion.

```python
working_volume = 70.0 * record.volume_scale
bulk_modulus = record.eos.bulk_modulus(working_volume, 2000.0)  # K_T in GPa
expansivity = record.eos.thermal_expansivity(working_volume, 2000.0)  # 1/K

isothermal = mgo.get_eos_record("mgo_duffy_1995_bm3_1")
k_300 = isothermal.eos.bulk_modulus(70.0 * isothermal.volume_scale)  # no temperature
```

[Thermoelastic properties](thermoelastic-properties.md) lists what each model
provides and the units of each result.

## Compare two records of one material

```python
import numpy as np

volumes = np.linspace(60.0, 74.0, 8)
speziale = mgo.get_eos_record("mgo_speziale_2001_bm3_2")
dewaele = mgo.get_eos_record("mgo_dewaele_2000_bm3_mgd_5")

difference = dewaele.pressure(volumes, 2000.0) - speziale.pressure(volumes, 2000.0)
covered = speziale.within_calibration_range(
    volumes, 2000.0
) & dewaele.within_calibration_range(volumes, 2000.0)
for v, dp, ok in zip(volumes, difference, covered):
    print(f"{v:6.2f} Å³  {dp:+7.3f} GPa  {'both cover' if ok else 'extrapolated'}")
```

Records of one material may rest on different pressure scales; a difference is
not by itself an error of either.
[Pressure-scale normalization](pressure-scale-normalization.md) converts between
them where the catalog records a route.

## Check whether a state is inside a record's range

Evaluation outside the stated range is allowed by default. Ask first, or let
the calculation refuse:

```python
from peritheos import MaterialError

print(record.validity)  # the stated pressure and temperature range
print(record.within_calibration_range(70.0, 2000.0))  # True
print(record.within_calibration_range(40.0, 2000.0))  # False: above 203 GPa

try:
    record.pressure(40.0, 2000.0, check_validity=True)
except MaterialError as error:
    print(error)
```

A quantity a record states no bound for is not restricted; `-` in
`mgo.summary()` marks it.

## Export or convert a record

```python
from peritheos import convert_eosmat, get_eos_record_document, save_eosmat

document = mgo.to_eosmat()  # the whole material as a native v5 dictionary
save_eosmat("mgo.eosmat", document)  # overwrites an existing file

for_old_readers = convert_eosmat(document, version=3)  # e.g. a pinned v3 reader
one_record = get_eos_record_document("mgo_speziale_2001_bm3_2", format_version=5)
print(one_record["model"], one_record["parameters"]["V0"])
```

From a shell: `python -m peritheos convert mgo.eosmat mgo-v3.eosmat --format-version 3`.

## Write my own EOSMAT file and use it

A file needs an identifier, a formula, the fixed units and one record with its
model, reference temperature and coefficients. `"record_kind": "diagnostic"`
marks an inspection, teaching or exploratory record, not a recommendation
([EOS labels](eos-labels.md)). This is a complete file (fictional
coefficients); save it as `my_oxide.eosmat`:

```json
{
  "format_version": 5,
  "identifier": "my_oxide",
  "name": "My oxide",
  "formula": "XO",
  "units": {"pressure": "GPa", "temperature": "K", "volume": "angstrom^3/conventional_unit_cell"},
  "eos_records": [
    {
      "identifier": "my_oxide_bm3",
      "model": "BM3",
      "temperature_ref": 300,
      "parameters": {
        "V0": 74.7,
        "K0": {"value": 160, "error": 2},
        "K0_prime": {"value": 4, "fixed": true}
      },
      "record_kind": "diagnostic",
      "reference": "My measurement, 2026"
    }
  ]
}
```

`create_eosmat()` builds exactly this file from Python:

```python
from peritheos import Material, create_eosmat, load_eosmat, save_eosmat

save_eosmat(
    "my_oxide.eosmat",
    create_eosmat(
        "my_oxide",
        "XO",
        "BM3",
        {"V0": 74.7, "K0": 160, "K0_prime": 4},
        temperature_ref=300,
        name="My oxide",
        parameter_errors={"K0": 2},
        fixed_parameters=["K0_prime"],
        reference="My measurement, 2026",
    ),
)

document = load_eosmat("my_oxide.eosmat")  # a dict; structure is checked here
mine = Material.from_eosmat(document, require_primary_validation=False)
my_record = mine.eos_records[0]
print(my_record.summary())
print(my_record.pressure(70.0))
```

`require_primary_validation=False` is needed for every file of your own: it
states that nobody has checked these coefficients against their source.
[Writing your own EOSMAT file](eosmat-authoring.md) adds thermal models,
covariance and observations; `python -m peritheos validate my_oxide.eosmat`
checks a file from a shell.

## Fit a P-V dataset

Equation classes take the volume unit of your data; the fitted `V0` has the
same unit and `K0` the unit of the pressures. The eight points are synthetic.

```python
import numpy as np

from peritheos.eos.rt import BM3
from peritheos.fitting import fit_rt_eos

volume = np.array([74.7, 72.0, 70.0, 68.0, 66.0, 64.0, 62.0, 60.0])  # Å³ per cell
pressure = np.array([0.03, 6.32, 11.92, 18.55, 26.27, 35.54, 46.56, 59.63])  # GPa

fit = fit_rt_eos(
    BM3,  # the class, not an instance
    volume,
    pressure,
    initial={"V0": 75.0, "K0": 150.0, "K0_prime": 4.0},  # every parameter:
    # in `initial` (fitted) or in `fixed` (held), e.g. fixed={"K0_prime": 4.0}
    pressure_sigma=0.1,  # GPa, one value or one per point
    absolute_sigma=True,  # the sigmas are real errors, not relative weights
)
print(fit.summary())
print(fit.parameters["K0"], "+/-", fit.standard_errors["K0"])
```

`fit.model` is the fitted `BM3`. Without `pressure_sigma` the fit is unweighted
and the covariance is scaled by the reduced chi-square. Check that
`fit.degrees_of_freedom` is positive: a fit with as many free parameters as
points still returns numbers. [Fitting](fitting.md) covers volume errors,
bounds, robust losses and the diagnostics.

## Fit a P-V-T dataset

Energy-based thermal models such as `MieGruneisenDebye` need **molar volume in
J/bar/mol** (cm³/mol divided by ten), so convert cell volumes first. The data
are synthetic.

```python
from peritheos.eos.thermal import MieGruneisenDebye
from peritheos.fitting import fit_joint_eos
from peritheos.units import cell_volume_to_molar_volume, molar_volume_to_cell_volume

cell_volume = np.tile([74.0, 71.0, 68.0, 65.0, 62.0], 3)  # Å³ per cell, Z = 4
temperature = np.repeat([300.0, 1200.0, 2000.0], 5)  # K
molar_volume = cell_volume_to_molar_volume(cell_volume, formula_units_per_cell=4)

truth = MieGruneisenDebye(
    BM3(cell_volume_to_molar_volume(74.7, 4), 160.0, 4.1), 300.0, 760.0, 1.5, 1.0, 2
)
scatter = 0.1 * np.cos(np.arange(15))  # stands in for measurement noise
pressure_pvt = truth.pressure(molar_volume, temperature) + scatter

pvt_fit = fit_joint_eos(
    MieGruneisenDebye,
    BM3,
    molar_volume,
    temperature,
    pressure_pvt,
    initial={
        "rt_eos.V0": 1.12,
        "rt_eos.K0": 150.0,
        "rt_eos.K0_prime": 4.0,
        "gamma0": 1.2,
    },
    fixed={"Tr": 300.0, "theta0": 760.0, "q": 1.0, "n": 2},  # n: atoms per formula unit
    pressure_sigma=0.2,
    absolute_sigma=True,
)
print(pvt_fit.summary())
# The fitted V0 back in Å³ per cell
print(molar_volume_to_cell_volume(pvt_fit.parameters["rt_eos.V0"], 4))
```

`fit_thermal_eos()` fits only the thermal parameters on a reference isotherm
you supply. Passing cell volumes to a thermal model raises no error and gives a
wrong thermal pressure.

## Get parameter uncertainties and a confidence band

```python
print(fit.standard_errors)  # one sigma, in the parameter's unit
print(fit.free_parameters)  # row and column order of the next two
print(fit.covariance)
print(fit.correlation)

band = fit.eos_uncertainty().pressure(np.linspace(60.0, 75.0, 31), confidence=0.95)
print(band.value[0], band.lower[0], band.upper[0])  # GPa
print(band.assumptions)
```

`lower` and `upper` are pointwise limits from the fitted covariance, not a
simultaneous band for the whole curve. For a catalog record, the published
errors give the same kind of result:

```python
prediction = record.pressure_with_uncertainty(
    70.0, 2000.0, volume_sigma=0.02, temperature_sigma=50.0
)
print(prediction.value, prediction.standard_error, prediction.assumptions)
```

Published errors without a covariance matrix are treated as independent, and
the result says so. [Uncertainty](uncertainty.md) covers correlations and Monte
Carlo intervals.

## Use the command line

```bash
python -m peritheos --version
python -m peritheos list periclase            # search the bundled materials
python -m peritheos show mgo                  # the material summary
python -m peritheos show mgo mgo_speziale_2001_bm3_2
python -m peritheos show mgo mgo_speziale_2001_bm3_2 --json
python -m peritheos create my_material.eosmat --formula X --model BM3 \
  --temperature 300 --parameters V0=10 K0=160 K0_prime=4
python -m peritheos validate my_material.eosmat
python -m peritheos convert my_material.eosmat for-v3.eosmat --format-version 3
```

`show` and `list` read the bundled catalog; the other commands read and write
your files. The command line does not calculate pressures; use Python for that.

## Convert between cell and molar volume

```python
from peritheos.units import cell_volume_to_molar_volume, molar_volume_to_cell_volume

molar = cell_volume_to_molar_volume(74.7, formula_units_per_cell=4)  # J/bar/mol
cell = molar_volume_to_cell_volume(molar, formula_units_per_cell=4)  # 74.7 Å³
```

`formula_units_per_cell` is the crystallographic Z. A thermal model's `n` is
the number of atoms in the formula unit those moles count (2 for MgO). See
[Units and reference states](units.md).

Which thermal models need molar volume:

- **Molar volume in J/bar/mol:** the Mie-Grüneisen Debye and Einstein
  families (including the q-compromise, variable-q, tabulated,
  anharmonic, double-Debye and sound-velocity Debye forms), `Dewaele2006`,
  Dorogokupets-Oganov, Holland-Powell, the multi-oscillator model, the thermal
  Modified Tait and `Maltby2024`.
- **The reference isotherm's volume:** `LinearThermalPressure`,
  `LogVolumeThermalPressure`, `SecondOrderTaylorThermalPressure` and
  `ThermalReferenceStateEOS`, which are written in cell volume in the catalog.

A catalog record converts for you: `record.volume_scale` is the factor from its
public Å³ per cell to the volume its equation uses, `1.0` when the equation
works in cell volume.
