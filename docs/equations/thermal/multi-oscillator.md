# Multi-oscillator Gruneisen thermal pressure

<nav class="eos-context" aria-label="Equation location">
<a href="../../../models/thermal/">Thermal equations</a>
<span aria-hidden="true">›</span>
<span>Multi-oscillator Gruneisen thermal pressure</span>
</nav>

[Notation and reference state](../../equation-reference.md#notation-and-reference-state) · [Units](../../units.md) · [Numerical inversion](../../equation-reference.md#numerical-inversion)

`MultiOscillatorGruneisenThermalEOS` combines an independently selected
reference isotherm, volume-dependent oscillator temperatures, and quadratic
anharmonic and electronic pressure terms. It needs pressure, bulk modulus, and
$K_TK_T'=-V\,dK_T/dV$ from the reference component. For Holzapfel (given
below), the Birch-Murnaghan orders, Murnaghan and Vinet this is the exact
derivative. Any other isotherm uses the fourth-order central difference
$[8(K(V+h)-K(V-h))-(K(V+2h)-K(V-2h))]/(12h)$ with $h=2\times10^{-4}V$,
accurate to about $10^{-12}$ relative; Python evaluates it one scalar volume
at a time, so an isotherm that accepts only scalars works. The reference's
`bulk_modulus_derivative` (`dK/dP`), and any override of it, is not used. The published Sokolova et al. catalog records compose the
thermal correction with Holzapfel; another reference isotherm is a valid API
composition, but a new scientific model rather than the published scale.

## Paper versus spreadsheet

> **Reproduction warning:** Peritheos follows the calculation path and
> numerical behavior of the Excel workbook distributed with Sokolova et al.
> (2016), not a literal transcription of the equations printed on page 163 of
> the journal article. The article is the bibliographic and conceptual source;
> the workbook is the computational reference where the two differ.

The differences relevant to this implementation are:

- The printed expression for the pressure derivative of the Holzapfel bulk
  modulus (paper equation 5) is not used directly because it does not reproduce
  the workbook values. Peritheos differentiates the implemented Holzapfel bulk
  modulus exactly, which matches the spreadsheet-derived regression values.
  With $y=(V/V_0)^{1/3}$ and the Holzapfel coefficients $c_0$ and $c_2$,
  \[
  K_TK_T'=-V\frac{dK_T}{dV}=\frac{K_0}{3}\,y^{-5}e^{c_0(1-y)}\,Q(y),
  \]
  \[
  \begin{aligned}
  Q(y)={}&25+(9c_0+16c_2-16)\,y+(c_0^2+7c_0c_2-7c_0-18c_2)\,y^2\\
  &+(c_0^2c_2-c_0^2-10c_0c_2+4c_2)\,y^3+(3c_0c_2-2c_0^2c_2)\,y^4+c_0^2c_2\,y^5,
  \end{aligned}
  \]
  which equals $K_0K_0'$ at $V_0$. Releases up to 0.18.0 approximated
  $K_T'$ by a central difference with a relative volume step of $10^{-6}$,
  whose rounding error (up to about $10^{-9}$ relative in the thermal
  pressure, more towards the pole described below) the exact form removes.
- The characteristic temperatures are not evaluated by inserting the printed
  equations 9 and 10 as a closed-form expression. The workbook calculation
  constructs the volume multiplier from the integral
  $\exp[\int_x^1\gamma(u)/u\,du]$. Intrinsic anharmonicity enters the pressure
  through its separate quadratic-temperature term.
- Rather than copying the compact paper equation 12 literally, the workbook
  path evaluates each active oscillator contribution explicitly at $T$ and
  $T_r$, subtracts the reference-temperature contributions, and then adds the
  anharmonic and electronic terms. This ensures
  $\Delta P_{\mathrm{th}}(V,T_r)=0$ for the reference isotherm used by
  Peritheos. The complete workbook expression also permits the optional Bose
  modes represented by `QBo`, `QB1o`, `d`, `d1`, `mb`, and `mb1`.
- The workbook calculation uses kbar for $K_0$ and bar for intermediate
  pressures. Peritheos accepts and returns GPa and applies the conversions
  explicitly.

The Gruneisen expression below is algebraically equivalent to the paper's
equation 11 when `beta=0`; the optional `beta` term retains the generalized
workbook form. Although the article states that its equations 10 and 11 correct
typos in earlier publications, that statement does not make the article and
workbook calculation paths identical.

- `QE1o`, `QE2o` and `mE1`, `mE2` are the two reference Einstein
  temperatures and their multiplicities.
- `QBo`, `QB1o`, `d`, `d1` and `mb`, `mb1` define two optional generalized
  Bose modes. Both multiplicities default to zero.
- `delta`, `t`, and `beta` control the Gruneisen function.
- `a_0`, `m` and `e_0`, `g` control the anharmonic and electronic terms.

With $x=V/V_0$, define the generalized parameter

\[
\widetilde t(x)=t-\beta x^{1/3}
\]

and the model Gruneisen function

\[
\gamma(x)=\delta+
\frac{-3K_T+2P\widetilde t+9K_TK_T'-6\widetilde tK_T}
{6(3K_T-2P\widetilde t)}.
\]

Here $P$, $K_T$, and $K_T'$ come from the selected reference isotherm at
$V=xV_0$. The Sokolova catalog compositions select Holzapfel. Each
characteristic temperature follows

\[
\Theta_i(x)=\Theta_{i0}\exp[I_\gamma(x)],
\qquad
I_\gamma(x)=\int_x^1\frac{\gamma(u)}{u}\,du.
\]

The Einstein-mode energy in kelvin is

\[
\varepsilon_E(\Theta,T)=
\frac{\Theta}{2}+\frac{\Theta}{\exp(\Theta/T)-1},
\]

and the generalized Bose-mode energy with dispersion $d$ is

\[
\varepsilon_B(\Theta,T,d)=
\frac{\Theta(d-1)}{2d}
+\frac{T\Theta d}
{(Td+\Theta)\left[\left(1+\frac{\Theta}{Td}\right)^d-1\right]}.
\]

For a mode with multiplicity $m_i$, its pressure contribution in bar is

\[
P_i(V,T)=\frac{m_iR\,\varepsilon_i[\Theta_i(V),T]\,\gamma(V)}{V}.
\]

The final referenced pressure is

\[
\Delta P_{\mathrm{th}}=10^{-4}\left\{
\sum_i[P_i(V,T)-P_i(V,T_r)]
+C_2(V)(T^2-T_r^2)
\right\},
\]

where

\[
C_2(V)=\frac{3nR}{2\times10^6V}
\left[a_0m\,x^m+e_0g\,x^g\right].
\]

The optional Bose-mode multiplicities default to zero, which recovers the
reduced configuration. This class provides mechanical thermal pressure but not
a complete caloric potential; consequently it does not expose $C_V$, $C_P$,
or $K_S$.

## Numerical evaluation

On expansion $3K_T-2P\widetilde t$ or $K_T$ reaches zero near the reference
isotherm's spinodal. Beyond the first such volume ratio $x_p$ the Gruneisen
parameter has a pole and $I_\gamma$ is undefined, so a volume at or beyond it
raises `EosValidationError`; the check runs on the state and on every
quadrature node between $V_0$ and $V$. Where $3K_T-2P\widetilde t$ vanishes,
the integrand grows as $1/(u-x_p)$ towards the lower limit and $I_\gamma$
diverges logarithmically as $x\to x_p$; where $K_T$ vanishes first it stays
finite.

$I_\gamma$ is integrated with a globally adaptive 21-point Gauss-Kronrod rule,
identical in Python and Rust: the interval with the largest error estimate
$|K_{21}-G_{10}|$ is bisected until the summed estimate is at most
$10^{-12}\max(1,|I_\gamma|)$, or for at most 200 intervals. At that cap the
current estimate is returned rather than an error: the cap is reached only
within about $10^{-6}$ of the pole, where the estimate is still far more
accurate than the double-precision integrand allows (below), and a noisy
user-supplied isotherm should degrade gracefully rather than fail. Away from
the pole one to three rules of 21 points suffice, and a state $10^{-7}$ below
it takes at most 8379 evaluations, under a millisecond in Rust.

Close to the pole the double-precision integrand is itself ill-conditioned,
because its denominator cancels. Compared with a 34-digit evaluation of the
same model for every Sokolova record, between 0.6 and 1.25 $V_0$ the thermal
pressure is within $4\times10^{-15}$ relative at 1000 and 2000 K and within
$2\times10^{-15}$ GPa absolute at 298.15 and 300 K, where it is close to zero.
Its relative error grows roughly as $4\times10^{-16}/(1-x/x_p)$ towards the
pole. Python and Rust agree to the same level.

`bulk_modulus` is a central difference of the total pressure with a relative
volume step $h=10^{-6}$, accurate to a few $10^{-9}$ relative between 0.6 and
1.25 $V_0$. Where the pole is $3K_T-2P\widetilde t=0$ (records with $t<0$) the
thermal pressure grows as $1/(x_p-x)$, so the difference has a relative
truncation error of about $(h/(1-x/x_p))^2$: $10^{-6}$ at $10^{-3}$ below the
pole, 1% at $10^{-5}$. `bulk_modulus` therefore raises `EosValidationError`
when the pole is within 100 difference steps, which bounds that error near
$10^{-4}$ and excludes a band of about $10^{-4}x_p$, physically negligible. The
distance is estimated from $D=3K_T-2P\widetilde t$ of the reference isotherm at
the two difference points $V\pm h$ as $h+D(V+h)/|dD/dV|$; the native,
Python and Rust paths apply the same rule, and so do the quantities derived
from the bulk modulus. Where $K_T=0$ comes first (records with $t>0$) $D$
stays large, nothing is refused, and the bulk modulus stays within about
$3\times10^{-8}$ up to the pole.

---

**End of Multi-oscillator Gruneisen thermal pressure.**

[All thermal models](../../models/thermal.md) · [Equation index](../../equation-reference.md)
