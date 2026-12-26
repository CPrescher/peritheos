# Pyrite: Thompson et al. (2016) and Merkel et al. (2002)

The material `pyrite` (FeS2, Pa-3, Z = 4) holds three published equations of
state. Refits of the bundled tables recover the coefficients of all three.

| Record | Model | Conditions |
|---|---|---|
| `pyrite_thompson_2016_vinet_debye_quadratic` | Vinet, Debye and quadratic thermal pressure | to 78.75 GPa and 2446 K |
| `pyrite_thompson_2016_bm3_debye_quadratic` | BM3, same thermal terms | same data |
| `pyrite_merkel_2002_bm3` | BM3 | neon medium, 293 K, to 41.44 GPa |

## Sources

- Thompson et al. (2016), American Mineralogist 101, 1046-1051,
  [DOI](https://doi.org/10.2138/am-2016-5527), read in the
  [accepted manuscript at OSTI](https://www.osti.gov/biblio/1338345), which
  includes Supplemental Table S1. The journal pages could not be opened.
- Merkel et al. (2002), Physics and Chemistry of Minerals 29, 1-9,
  [DOI](https://doi.org/10.1007/s002690100207).
- Fujii et al. (1986), Mineralogical Journal 13, 202-211,
  [DOI](https://doi.org/10.2465/minerj.13.202): 1 bar structure,
  a = 5.4170(1) Å and sulfur x = 0.3848(1).

## Abstract and Table 1 of Thompson et al. differ

| Coefficient | Abstract | Table 1, Vinet (1a) | Table 1, BM3 (1b) |
|---|---:|---:|---:|
| KT (GPa) | 141.2(18) | 139.7(15) | 140.2(15) |
| KT' | 5.56(24) | 5.69(19) | 5.52(19) |
| gamma0 | 1.41 | 1.39 | 1.40 |
| q | 2.06(27) | 2.04(28) | 2.14(29) |
| A2 (1e-3 J/K²/mol) | 2.53(27) | 2.53(27) | 2.51(45) |

The records store Table 1. The paper describes a room-temperature fit of its
own data together with run NE1 of Merkel et al.; that selection gives values
close to Table 1. A Vinet fit of the paper's own 12 rows alone gives
141.4(2.8) GPa and 5.55(32), close to the abstract. This suggests, but does
not prove, that the abstract kept an earlier fit.

## Equation mapping

The paper (p. 8) gives, per mole of FeS2,

\[
P=P_{300}(V)+\frac{\gamma}{V}\left[E_D(T)-E_D(300)+\tfrac12A_2(T^2-300^2)\right],
\qquad \gamma=\gamma_0(V/V_0)^q,\quad
\frac{d\ln\theta_D}{d\ln V}=-\gamma .
\]

`DebyeQuadraticThermalPressure` adds \(A(V/V_0)^m(T^2-T_r^2)\) to the Debye
pressure. With \(\gamma/V=(\gamma_0/V_0)(V/V_0)^{q-1}\) the two forms are
identical for \(A=\gamma_0A_2/(2V_0)\) and \(m=q-1\):

| Record | A (GPa/K²) | m |
|---|---:|---:|
| Vinet | 7.348e-8 | 1.04 |
| BM3 | 7.342e-8 | 1.14 |

Peritheos agrees with the equation written out from the paper to better than
1e-6 GPa on all 58 rows. `A` and `m` are derived, not printed. The error of
`A` contains only the printed A2 error; `m` carries no error of its own
because it equals q-1, so propagated uncertainties omit that link.

The mapping covers pressure only. A volume-independent A2 with a
volume-dependent gamma is not derivable from one free energy, so no heat
capacity or entropy should be taken from these records.

The printed gamma0 follows from the paper's relation
gamma0 = alpha KS V0/CP and Table 2: 1.397 (Vinet) and 1.402 (BM3).

## Refits

| Coefficient | Published | Refit | Unweighted |
|---|---:|---:|---:|
| Vinet: KT (GPa) | 139.7(15) | 139.9(2.6) | 136.0(4.6) |
| Vinet: KT' | 5.69(19) | 5.63(30) | 5.90(44) |
| Vinet: q | 2.04(28) | 1.92(28) | 2.02(26) |
| BM3: KT (GPa) | 140.2(15) | 140.6(2.7) | 136.8(4.7) |
| BM3: KT' | 5.52(19) | 5.45(31) | 5.71(47) |
| BM3: q | 2.14(29) | 2.02(30) | 2.16(28) |
| Merkel: KT (GPa) | 133.5(52) | 134.2(5.0) | 134.9(5.7) |
| Merkel: KT' | 5.73(58) | 5.68(64) | 5.57(57) |

Refit errors are scaled by the square root of reduced chi-square. The
Thompson refit is staged: KT and KT' from the 20 room-temperature rows, then
q from the 46 heated rows with the printed KT, KT', gamma0, theta0 and A2
held. Weights combine the reported P, V and, for heated rows, T errors. The
paper states neither the weights nor whether KT and KT' were held for q. A
simultaneous fit of KT, KT' and q to all 66 rows gives different values,
143.4(1.4) GPa, 5.21(13) and 1.03(33) for Vinet, so the agreement for q
depends on the staged reading.

The published Vinet fit describes the 66 rows with a pressure RMS of 1.30 GPa,
BM3 with 1.37 GPa; the Merkel fit describes its eight rows with 0.51 GPa.
Reduced chi-square is about 7 for the Thompson refits: the scatter exceeds the
reported errors.

## Not stored

- Merkel et al. runs NH1 and NH2 (no pressure medium) and the radial
  diffraction fits: with K0' = 4 the apparent bulk modulus runs from 121 to
  193 GPa with the angle to the load axis (p. 6). The paper concludes with
  run NE1 (p. 9).
- Fits with K0' fixed at 4, which the authors give only for comparison.
- Fujii et al. (1986): three cell parameters to 4.2 GPa with a linear a(P),
  no EOS fit.

Run `python -m scripts.reproduce_pyrite_thompson_2016 --check` to repeat the
numbers.
