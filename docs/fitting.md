# Fitting P-V and P-V-T data

Peritheos uses bounded nonlinear least squares and reports covariance,
correlation, residual, and information-criterion diagnostics. Measurement
uncertainties can be supplied for every observed state variable.

The executable [aragonite fitting notebook](notebooks/aragonite-eos-fitting.ipynb)
applies these concepts to all 64 P-V-T observations printed by Martinez et al.
(1996), including isotherm fits, staged thermal regression, parameter scaling,
and chi-square interpretation with an incomplete published error model.

Fits using a named loss and an exact built-in Peritheos EOS run end-to-end in
Rust after one transfer of the input arrays. Custom Python EOS classes and
subclasses retain callback evaluation, and callable loss functions retain the
SciPy compatibility path. These backend choices do not change the public
fitting functions or result schema.

Named-loss fits of exact `BM3` and `QCompromiseDebye` with a `BM3` reference
use analytic pressure derivatives with respect to the free parameters and
latent volume/temperature coordinates. The derivatives receive the same sigma
division or Cholesky whitening as the residuals. Robust-loss transformations,
latent-coordinate profiling, rank handling and `absolute_sigma` scaling are
unchanged. This improves the local Jacobian; it does not adopt EosFit's
one-error finite-increment propagation or change the fitting objective.
Other models and the custom-model/callable-loss compatibility paths retain
finite differences. No new Python fitting option is required.

## Objective and diagnostics

With pressure as the only uncertain observation, the normalized residual for
point $i$ is

\[
r_i=\frac{P_{\mathrm{model},i}-P_{\mathrm{observed},i}}{\sigma_{P,i}}.
\]

If no pressure uncertainties are supplied, Peritheos sets the divisor to one
and the residuals retain pressure units. For a supplied within-observation
covariance $\Sigma_i$, the pressure and adjusted-coordinate residual vector
$\boldsymbol d_i$ is whitened using its Cholesky factor
$\Sigma_i=L_iL_i^{\mathsf T}$:

\[
\boldsymbol r_i=L_i^{-1}\boldsymbol d_i.
\]

At the solution, the reported least-squares statistics are

\[
\chi^2=\sum_j r_j^2,
\qquad
\nu=N_r-N_p,
\qquad
\chi^2_\nu=\frac{\chi^2}{\nu}.
\]

Here $N_r$ is the total number of residual components and $N_p$ is the
number of optimized scalar values. In an errors-in-variables fit, $N_p$
includes the adjusted latent volume and temperature values as well as EOS
parameters. Reduced chi-square is reported only when $\nu>0$.

For a linear loss, the local free-parameter covariance is obtained from the
Jacobian information matrix after profiling out latent observation coordinates:

\[
\Sigma_\theta\simeq
\left(J_\theta^{\mathsf T}J_\theta-
J_\theta^{\mathsf T}J_x
(J_x^{\mathsf T}J_x)^{-1}
J_x^{\mathsf T}J_\theta\right)^{-1}.
\]

Without latent coordinates, this reduces to
$(J_\theta^{\mathsf T}J_\theta)^{-1}$. The implementation uses a pseudoinverse
with a numerical rank tolerance where necessary. Observation-local latent
blocks remain structured during covariance profiling rather than being
assembled into a dense matrix. Unless
`absolute_sigma=True`, this covariance is multiplied by $\chi^2_\nu$. The
reported information criteria use

\[
\mathrm{AIC}=N_r\ln\left(\frac{\chi^2}{N_r}\right)+2N_p,
\qquad
\mathrm{BIC}=N_r\ln\left(\frac{\chi^2}{N_r}\right)+N_p\ln N_r.
\]

These are comparative diagnostics for fits to the same observations and error
model. They are not absolute tests that an EOS is physically adequate.

## Isothermal fitting

The examples on this page run in order. They start from this synthetic P-V
table of a fictional material; replace the arrays with your measurements.
For an isothermal EOS any consistent volume unit works, and the fitted `V0`
has that unit.

```python
import numpy as np

volumes = np.array([10.0, 9.8, 9.6, 9.4, 9.2, 9.0, 8.8, 8.6])
pressures = np.array([0.02, 2.61, 5.60, 8.80, 12.51, 16.49, 21.09, 26.07])  # GPa
pressure_uncertainties = np.full(volumes.shape, 0.05)  # GPa
volume_uncertainties = np.full(volumes.shape, 0.002)
```

Every constructor parameter of the model is named once, in `initial` (fitted)
or in `fixed` (held constant); the first argument is the EOS class itself.

```python
from peritheos.eos.rt import BM3
from peritheos.fitting import fit_rt_eos

result = fit_rt_eos(
    BM3,
    volume=volumes,
    pressure=pressures,
    initial={"V0": 10.0, "K0": 120.0, "K0_prime": 4.0},
    bounds={
        "V0": (9.0, 11.0),
        "K0": (50.0, 250.0),
        "K0_prime": (1.0, 10.0),
    },
    pressure_sigma=pressure_uncertainties,
    volume_sigma=volume_uncertainties,
    absolute_sigma=True,
)

print(result.parameters)
print(result.standard_errors)
print(result.correlation)
fitted_pressures = result.model.pressure(volumes)
```

### Birch-Murnaghan finite-strain diagnostic

For a room-temperature compression fit, construct the conventional
normalized-stress diagnostic from the observations and fitted model:

```python
from peritheos.diagnostics import birch_murnaghan_finite_strain_diagnostic

diagnostic = birch_murnaghan_finite_strain_diagnostic(
    volumes,
    pressures,
    model=result.model,
    pressure_sigma=pressure_uncertainties,
    volume_sigma=volume_uncertainties,
)
```

The conventional plot places Eulerian strain
$f=[(V_0/V)^{2/3}-1]/2$ against normalized stress
$F=P/[3f(1+2f)^{5/2}]$. For BM3,

\[
F=K_0+\frac{3}{2}K_0(K_0'-4)f.
\]

The intercept is therefore $K_0$, and a horizontal trend supports the BM2
constraint $K_0'=4$. A positive or negative slope supports freeing $K_0'$ in
BM3; systematic curvature suggests that BM3 itself may be insufficient or that
the fitted range contains other structure. Observations at exactly $V_0$ are
listed in `diagnostic.omitted_indices`, since their normalized stress is the
indeterminate ratio $0/0$.

The transform can also be constructed from an explicit reference volume,
without attaching a model:

```python
from peritheos.diagnostics import birch_murnaghan_finite_strain_diagnostic

diagnostic = birch_murnaghan_finite_strain_diagnostic(
    volumes,
    pressures,
    reference_volume=result.parameters["V0"],
)
f = diagnostic.strain
F = diagnostic.normalized_stress
```

`pressure_sigma` and `volume_sigma` are propagated to f-F error bars to first
order, assuming independent measurement errors. Diagnostics remain NumPy-only;
the [executable F-f notebook](notebooks/birch-murnaghan-f-f-diagnostic.ipynb)
contains a complete Matplotlib example without making plotting part of the
Peritheos API.

The transformation treats $V_0$ as fixed, so these bars do not include fitted
$V_0$ uncertainty or its shared covariance between points. Because the
transformation also changes the error structure, use the plot as a diagnostic;
use the fitted $K_0'$ uncertainty and like-for-like BM2/BM3 fit statistics for
a quantitative model-order decision rather than an unweighted straight-line
fit to the transformed points.

## Acoustic finite-strain fitting

`fit_acoustic_finite_strain` fits simultaneous density, compressional-velocity,
and shear-velocity observations without treating pressure as an independent
observation. It implements the third-order Eulerian relations commonly used in
ultrasonic and Brillouin studies:

```python
from peritheos import EulerianFiniteStrainAcoustic
from peritheos.fitting import fit_acoustic_finite_strain

# Synthetic density-velocity observations of a fictional material.
reference_density_g_cm3 = 4.10
density_g_cm3 = np.linspace(4.10, 4.90, 9)
vp_km_s, vs_km_s = EulerianFiniteStrainAcoustic(
    reference_density_g_cm3, 250.0, 4.1, 175.0, 1.8
).velocities(density_g_cm3)
density_errors = np.full(density_g_cm3.shape, 0.005)
vp_errors = np.full(density_g_cm3.shape, 0.02)
vs_errors = np.full(density_g_cm3.shape, 0.02)

acoustic_fit = fit_acoustic_finite_strain(
    density=density_g_cm3,
    compressional_velocity=vp_km_s,
    shear_velocity=vs_km_s,
    rho0=reference_density_g_cm3,
    initial={
        "K_S0": 250.0,
        "K_S0_prime": 4.0,
        "G0": 175.0,
        "G0_prime": 1.7,
    },
    density_sigma=density_errors,
    compressional_velocity_sigma=vp_errors,
    shear_velocity_sigma=vs_errors,
    absolute_sigma=True,
)
```

With g/cm3 for density and km/s for velocity, `rho * velocity**2` is
numerically a modulus in GPa. `rho0` is a fixed measured reference state.
Supplying `density_sigma` makes each density a shared latent coordinate for its
Vp and Vs observations. A 2-by-2 `observation_covariance` describes correlated
Vp/Vs errors; a 3-by-3 matrix ordered as Vp, Vs, density enables a correlated
errors-in-variables fit. Individual sigma arguments and covariance matrices
cannot be combined.

The result contains the fitted `EulerianFiniteStrainAcoustic` model, covariance
and correlation matrices, raw Vp and Vs residuals, adjusted densities, and the
same solver/statistical diagnostics used by other Peritheos fits. Source papers
often omit their exact transformed residual definition, weights, or within-row
correlations. In that case an unweighted or diagonal-error reconstruction must
be reported as a sensitivity analysis rather than exact source parity; see the
[Chantel et al. reproduction](literature-reproductions/chantel-2012-bridgmanite.md).

## Linear `Us`-`up` Hugoniot fitting

Use `fit_linear_us_up` for ordinary least squares, weighted least squares, or
errors-in-variables fitting of shock and particle velocities. Initial volume,
density, and pressure are fixed physical state inputs; only `c0` and `s` are
identifiable from `Us`-`up` observations. See the complete
[Shock Hugoniot guide](hugoniots.md#fitting-us-up-observations).
The returned `HugoniotFitResult` supports the same `to_dict()` and `to_json()`
workflow as equilibrium EOS fits.

## Reporting and export

`FitResult.summary()` produces a compact report with free and fixed parameters,
standard errors, fit diagnostics, and solver status:

```python
print(result.summary())
```

Machine-readable results use a versioned, JSON-safe schema:

```python
payload = result.to_dict()
json_text = result.to_json()
result.to_json("bm3-fit.json")
```

The export contains the model's module, class, reconstructable parameter
values, and fixed equation configuration; free-parameter ordering; covariance
and correlation matrices; raw and weighted residuals; adjusted observations;
diagnostics; and solver metadata.
Non-finite diagnostics, such as reduced chi-square for a fit with no degrees of
freedom, are represented as JSON `null`. The export is intended as a durable
analysis record; it does not dynamically import and execute model classes.

The fit covariance can be propagated into subsequent EOS calculations without
supplying the parameter errors again:

```python
new_volumes = np.linspace(8.6, 10.0, 15)
eos_uncertainty = result.eos_uncertainty()
pressure_prediction = eos_uncertainty.pressure(new_volumes)
print(pressure_prediction.standard_error)
```

See [Uncertainty in EOS calculations](uncertainty.md) for correlated parameter
propagation, Monte Carlo intervals, and reference-EOS uncertainty.

Parameters in `fixed` are passed to the constructor but not optimized:

```python
result = fit_rt_eos(
    BM3,
    volumes,
    pressures,
    initial={"K0": 120.0, "K0_prime": 4.0},
    fixed={"V0": 10.0},
)
```

## Thermal fitting

The low-level `fit_thermal_eos` and `fit_joint_eos` functions pass volume
coordinates to the model without a unit conversion. For MGD, convert observed
cell volumes, their uncertainties, and the starting/reference volume to
J/bar/mol before fitting. The chosen molar entity determines `n`:

```python
from peritheos.units import cell_volume_to_molar_volume

V_cell_a3 = np.array([22.0, 21.0, 20.0, 19.0])  # measured cell volumes in Å³
# A whole two-atom hcp cell is the molar entity in this example.
V_cells = cell_volume_to_molar_volume(V_cell_a3, formula_units_per_cell=1)
V0_cells = cell_volume_to_molar_volume(22.81, formula_units_per_cell=1)
# Supply V_cells and V0_cells to the thermal fit with fixed n=2.
# Per-mole-Fe bookkeeping instead divides these volumes by two and uses n=1.
```

Here `formula_units_per_cell=1` treats one entire cell as the counted entity;
ordinary hcp Fe still has two Fe chemical formula units per cell. Material
library records can accept public cell volumes and convert them to their
internal basis automatically. The normalization inside the thermal model,
rather than the public input unit, determines the appropriate atom count.
See [atom count and molar-volume basis](units.md#atom-count-and-molar-volume-basis)
and the [Miozzi whole-cell fit experiment](literature-reproductions/miozzi-2020-iron.md#whole-hcp-cell-refit-with-peritheos-2026-10-03).

The thermal examples use this synthetic P-V-T table of a fictional material,
with molar volumes in J/bar/mol (1.1 J/bar/mol is 11 cm³/mol, typical of a
two-atom oxide) and two atoms per formula unit:

```python
from peritheos.eos.thermal import MieGruneisenEinstein

reference_eos = BM3(V0=1.1, K0=120.0, K0_prime=4.2)
volumes = np.tile(np.linspace(0.95, 1.1, 6), 4)
temperatures = np.repeat([300.0, 900.0, 1500.0, 2100.0], 6)
scatter = 0.02 * np.cos(np.arange(volumes.size))  # stands in for measurement noise
pressures = (
    MieGruneisenEinstein(reference_eos, 300.0, 800.0, 1.6, 1.2, 2.0).pressure(
        volumes, temperatures
    )
    + scatter
)
pressure_uncertainties = np.full(volumes.shape, 0.02)  # GPa
volume_uncertainties = np.full(volumes.shape, 0.0002)  # J/bar/mol
temperature_uncertainties = np.full(volumes.shape, 20.0)  # K
```

The reference EOS is deliberately held fixed so the thermal and reference
isotherm regressions remain inspectable:

```python
from peritheos.eos.thermal import MieGruneisenEinstein
from peritheos.fitting import fit_thermal_eos

result = fit_thermal_eos(
    MieGruneisenEinstein,
    rt_eos=reference_eos,
    volume=volumes,
    temperature=temperatures,
    pressure=pressures,
    initial={"gamma0": 1.5, "q": 1.0},
    fixed={"Tr": 300.0, "theta0": 800.0, "n": 2.0},
    bounds={"gamma0": (0.0, 3.0), "q": (-2.0, 4.0)},
    pressure_sigma=pressure_uncertainties,
    volume_sigma=volume_uncertainties,
    temperature_sigma=temperature_uncertainties,
    absolute_sigma=True,
)
```

Fixed equation choices belong in `configuration`, not in `initial` or
`fixed`. This keeps categorical mechanism choices separate from fitted numeric
parameters and preserves them in both the native solver and the returned model:

```python
from peritheos.eos.thermal import MieGruneisenDebye

result = fit_thermal_eos(
    MieGruneisenDebye,
    rt_eos=reference_eos,
    volume=volumes,
    temperature=temperatures,
    pressure=pressures,
    initial={"gamma0": 1.5},
    fixed={"Tr": 300.0, "theta0": 800.0, "q": 1.0, "n": 2.0},
    configuration={"debye_temperature_law": "variable_exponent"},
)
```

The same `configuration` keyword is accepted by `fit_joint_eos`, including
both `thermal_expansion_law` and `reference_volume_law` for
`ThermalReferenceStateEOS`.

## Joint reference and thermal fitting

Use `fit_joint_eos` when a single P-V-T dataset should constrain both the
reference isotherm and the thermal model. Reference parameters use the same
`rt_eos.*` names returned by `ThermalEOS.parameter_values()`, while thermal
parameters retain their constructor names:

```python
from peritheos.eos.rt import BM3
from peritheos.eos.thermal import MieGruneisenEinstein
from peritheos.fitting import fit_joint_eos

result = fit_joint_eos(
    MieGruneisenEinstein,
    BM3,
    volume=volumes,
    temperature=temperatures,
    pressure=pressures,
    initial={
        "rt_eos.V0": 1.1,
        "rt_eos.K0": 120.0,
        "rt_eos.K0_prime": 4.0,
        "gamma0": 1.5,
        "q": 1.0,
    },
    fixed={"Tr": 300.0, "theta0": 800.0, "n": 2.0},
    bounds={
        "rt_eos.K0": (50.0, 250.0),
        "gamma0": (0.0, 3.0),
        "q": (-2.0, 4.0),
    },
    pressure_sigma=pressure_uncertainties,
    absolute_sigma=True,
)
```

`result.model.rt_eos` is the fitted reference EOS. The rows and columns of
`result.covariance` follow `result.free_parameters` and include correlations
between reference and thermal parameters. Consequently,
`result.eos_uncertainty()` propagates the complete joint covariance without an
independence assumption.

Here is a complete synthetic q-compromise example using the analytic path.
It fits reference and thermal parameters together and retains uncertainty in
all three observed coordinates. Volumes are J/bar/mol, pressure is GPa,
temperature is kelvin and `n` counts atoms per formula unit:

```python
import numpy as np
from peritheos.eos.rt import BM3
from peritheos.eos.thermal import QCompromiseDebye
from peritheos.fitting import fit_joint_eos

volumes = np.tile(np.linspace(8.8, 11.3, 6), 8)
temperatures = np.repeat(np.linspace(250.0, 2100.0, 8), 6)
truth = QCompromiseDebye(BM3(11.3, 171.0, 4.7), 298.0, 820.0, 1.1, 20.0)
rng = np.random.default_rng(822)
pressures = truth.pressure(volumes, temperatures) + rng.normal(0, 0.02, volumes.size)

fit = fit_joint_eos(
    QCompromiseDebye,
    BM3,
    volumes,
    temperatures,
    pressures,
    initial={"rt_eos.K0": 163.0, "theta0": 750.0, "gamma0": 1.0},
    fixed={"rt_eos.V0": 11.3, "rt_eos.K0_prime": 4.7, "Tr": 298.0, "n": 20.0},
    bounds={"theta0": (100.0, 1800.0), "gamma0": (0.2, 2.0)},
    pressure_sigma=0.04,
    volume_sigma=0.008,
    temperature_sigma=4.0,
    absolute_sigma=True,
)
print(fit.summary())
print(fit.covariance)  # K0, theta0, gamma0, including their cross-covariances
```

## Errors in pressure, volume, and temperature

Pressure is the dependent observation. When only `pressure_sigma` is given,
the objective contains the familiar normalized pressure residuals.

When `volume_sigma` or `temperature_sigma` is supplied, Peritheos performs an
errors-in-variables fit. For each measurement it also fits an adjusted latent
volume and/or temperature. For a P-V-T observation, the minimized components
are:

\[
\begin{aligned}
\frac{P_{\mathrm{model}}(V^*,T^*)-P_{\mathrm{observed}}}
     {\sigma_P}, \qquad
\frac{V^*-V_{\mathrm{observed}}}{\sigma_V}, \qquad
\frac{T^*-T_{\mathrm{observed}}}{\sigma_T}.
\end{aligned}
\]

This is a nonlinear orthogonal-distance formulation for independent Gaussian
measurement errors. It does not merely evaluate the EOS at the measured
volume and temperature and pretend those coordinates are exact. Parameter
bounds continue to apply.

The fitted observation coordinates and corrections are available as
(`None` for a coordinate that had no uncertainty):

```python
result.adjusted_volume
result.volume_corrections
result.adjusted_temperature
result.temperature_corrections
```

`weighted_residuals` contains the pressure components first, followed by the
volume and temperature correction components when present. `residuals`
contains the unscaled pressure residuals evaluated at the adjusted state.

When separate sigma arguments are used, errors in P, V, and T are treated as
mutually independent. Correlated errors within each observation can instead be
supplied as `observation_covariance`. For an isothermal fit, component order is
`(pressure, volume)` and the accepted shape is `(2, 2)` or
`pressure.shape + (2, 2)`. For thermal and joint fits, order is
`(pressure, volume, temperature)` and the final dimensions are `(3, 3)`:

```python
standard_deviations = np.array([pressure_error, volume_error, temperature_error])
covariance = correlation * np.outer(standard_deviations, standard_deviations)

result = fit_joint_eos(
    ...,
    observation_covariance=covariance,
    absolute_sigma=True,
)
```

A single matrix is applied to every observation; an array of matrices supplies
different errors and correlations per observation. Matrices must be finite,
symmetric, and positive definite. `observation_covariance` cannot be combined
with individual sigma arguments. Correlations between different observations
are not represented.

## Robust losses

Every fitting function exposes SciPy's robust least-squares losses:

```python
result = fit_rt_eos(
    ...,
    loss="soft_l1",
    f_scale=1.0,
    max_nfev=2000,
)
```

Available named losses are `linear` (the default), `soft_l1`, `huber`,
`cauchy`, and `arctan`; a SciPy-compatible callable is also accepted.
`f_scale` defines the soft outlier threshold in weighted-residual units, so it
should be chosen relative to the supplied measurement errors. Robust losses
reduce the influence of outliers but do not replace investigation or
documentation of anomalous measurements. `chi_square`, AIC, and BIC remain
least-squares diagnostics of the final weighted residuals even when a robust
loss determined the optimum.

## Uncertainty semantics

- With no uncertainty arguments, pressure residuals are unweighted and
  covariance is scaled by the fitted reduced chi-square.
- With uncertainty arguments and `absolute_sigma=True`, supplied standard
  deviations define the absolute covariance scale.
- With uncertainty arguments and `absolute_sigma=False`, they provide relative
  weights and covariance is rescaled by reduced chi-square.
- `sigma` remains a compatibility alias for `pressure_sigma`; do not pass both.
- Fixed parameters have a reported standard error of zero and are excluded
  from the covariance matrix.
- Joint-fit covariance includes reference/thermal cross-terms. A separate
  reference fit can only be combined under an explicit block-independence
  assumption.

All supplied uncertainties must be finite, positive, and scalar or
broadcastable to the pressure array.

Always inspect `correlation`, residuals versus pressure, and results under
reasonable changes in fitting range. A small residual does not make a strongly
correlated higher-order parameter physically meaningful.
