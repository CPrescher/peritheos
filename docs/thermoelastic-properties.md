# Thermoelastic properties

Every `ThermalEOS` provides pressure-volume inversion and numerical
thermoelastic derivatives. Models with a caloric description additionally
provide heat capacities and adiabatic properties.

## Mechanical derivatives

The isothermal bulk modulus and compressibility are

\[
K_T=-V\left(\frac{\partial P}{\partial V}\right)_T,
\qquad
\kappa_T=\frac{1}{K_T}.
\]

The examples on this page use this fictional thermal EOS. Volumes are molar,
in J bar^-1 mol^-1:

```python
from peritheos.eos.rt import BM3
from peritheos.eos.thermal import MieGruneisenDebye

eos = MieGruneisenDebye(
    BM3(V0=1.0, K0=160.0, K0_prime=4.0), Tr=300.0, theta0=800.0, gamma0=1.5, q=1.0, n=2
)
V, T = 0.9, 1800.0
```

For a catalog record, `record.eos` is such an object and
`record.volume_scale` converts a conventional-cell volume to its working unit:
`record.eos.bulk_modulus(volume * record.volume_scale, T)`.

```python
kt = eos.bulk_modulus(V, T)  # GPa
kappa = eos.isothermal_compressibility(V, T)  # GPa^-1
```

Thermal expansivity follows the exact identity

\[
\alpha=\frac{1}{K_T}\left(\frac{\partial P}{\partial T}\right)_V.
\]

```python
alpha = eos.thermal_expansivity(V, T)  # K^-1
```

These derivatives use centered finite differences with steps relative to the
state variables. They therefore include both reference-isotherm and thermal
pressure contributions.

## Heat capacities and adiabatic modulus

Caloric thermal models implement `molar_heat_capacity_v()`. Peritheos then uses

\[
C_P-C_V=10^4\alpha^2 K_TVT,
\qquad
K_S=K_T\frac{C_P}{C_V}.
\]

The factor $10^4$ applies to the public units: $K_T$ in GPa and $V$ in
`J bar^-1 mol^-1`. It converts their product to `J mol^-1`.
With a fully coherent SI unit system, the same identity is conventionally
written without an explicit conversion factor.

The thermodynamic Gruneisen parameter is

\[
\gamma=10^4\frac{\alpha K_TV}{C_V}.
\]

```python
cv = eos.molar_heat_capacity_v(V, T)  # J mol^-1 K^-1
cp = eos.molar_heat_capacity_p(V, T)  # J mol^-1 K^-1
ks = eos.adiabatic_bulk_modulus(V, T)  # GPa
gamma = eos.gruneisen_parameter(V, T)  # dimensionless
```

`MultiOscillatorGruneisenThermalEOS` does not yet expose a complete caloric potential and therefore
raises `NotImplementedError` for heat capacity and adiabatic modulus. Its
mechanical derivatives remain available.

## Vibrational thermodynamic contributions

The Debye and Einstein Mie-Gruneisen models expose:

```python
e = eos.thermal_internal_energy(V, T)
s = eos.thermal_entropy(V, T)
f = eos.thermal_helmholtz_free_energy(V, T)
h = eos.thermal_enthalpy(V, T)
g = eos.thermal_gibbs_free_energy(V, T)
```

Energy values are in J mol^-1 and entropy in J mol^-1 K^-1. Enthalpy and Gibbs
energy use the unreferenced `vibrational_pressure()`, whereas the public
`thermal_pressure()` uses the configured pressure baseline (the `Tr` isotherm
by default). `MieGruneisenDebye` also supports a reference isentrope or a 0 K
cold curve; see the [MGD reference states](equations/thermal/mie-gruneisen.md#thermal-pressure-and-its-reference-state).
These methods omit static formation
energies and zero-point offsets. They are vibrational
contributions suitable for differences within the same reference convention;
they are not absolute chemical potentials.

For the Debye and Einstein Mie-Gruneisen models, the returned quantities obey

\[
F_{\mathrm{vib}}=E_{\mathrm{vib}}-TS_{\mathrm{vib}},
\qquad
P_{\mathrm{vib}}=10^{-4}\frac{\gamma E_{\mathrm{vib}}}{V},
\]

\[
H_{\mathrm{vib}}=E_{\mathrm{vib}}+10^4P_{\mathrm{vib}}V,
\qquad
G_{\mathrm{vib}}=F_{\mathrm{vib}}+10^4P_{\mathrm{vib}}V.
\]

The pressure in these Legendre transforms is the unreferenced vibrational
pressure, not the reference-subtracted thermal pressure used by `pressure()`.
Oscillator definitions are given in the
[equation reference](equations/thermal/mie-gruneisen.md).
For the default integrated Gruneisen law, the vibrational pressure also equals
$-10^{-4}(\partial F_{\mathrm{vib}}/\partial V)_T$. The optional
[`variable_exponent` Debye law](equations/thermal/variable-exponent-debye.md)
generally does not satisfy this volume-derivative identity with the Gruneisen
parameter used in its pressure equation.
