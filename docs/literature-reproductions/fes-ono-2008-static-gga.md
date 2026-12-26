# Static GGA equations of state of the FeS polymorphs

Sources:

- Ono et al. (2008), *Earth and Planetary Science Letters* **272**, 481-487,
  [doi:10.1016/j.epsl.2008.05.017](https://doi.org/10.1016/j.epsl.2008.05.017);
  read in the [published version hosted by the authors](https://uspex-team.org/static/file/FeS-EPSL-paper-2008.pdf).
- Bazhanova, Roizen and Oganov (2017), *Physics-Uspekhi* **60**, 1025-1032,
  [doi:10.3367/UFNe.2017.03.038079](https://doi.org/10.3367/UFNe.2017.03.038079);
  read in the [journal PDF](https://ufn.ru/ufn17/ufn17_10/ufn1710d.pdf). Figure 2c
  was digitized from [arXiv:1703.01214v2](https://arxiv.org/abs/1703.01214v2),
  which prints the same coefficients.

Both papers fit a third-order Birch-Murnaghan equation to static 0 K VASP
PAW-GGA calculations. Neither prints coefficient errors or tabulates the
fitted states; three phases have them in a figure.

## Coefficients and cell basis

| Phase | Printed V0 (Å³) | Basis | Stored V0 (Å³/cell) | K0 (GPa) | K0' | Source |
|---|---|---|---|---|---|---|
| Troilite, FeS-I, P-62c | 682.80 | 24 FeS | 341.40 (Z = 12) | 65.2 | -1.28 | Ono Table 3 |
| FeS-II, antiferromagnetic MnP type, Pnma | 109.57 | 4 FeS | 109.57 | 73.1 | 0.94 | Ono Table 3 |
| FeS-III, P21/a | 293.57 | 12 FeS | 293.57 | 157.6 | 5.02 | Ono Table 3 |
| FeS-VI, non-magnetic MnP type, Pnma | 96.24 | 4 FeS | 96.24 | 175.7 | 4.39 | Ono Table 3 |
| Pmmn (FeS-VII of Ono) | 46.95 | 2 FeS | 46.95 | 176.0 | 4.35 | Ono Table 3 |
| CsCl type (B2), Pm-3m | 23.15 | 1 FeS | 23.15 | 172.5 | 4.54 | Ono Table 3 |
| Pmmn | 11.71 per atom | 4 atoms | 46.84 | 170.02 | 4.50 | Bazhanova Table 3, 25-450 GPa |

Ono's Table 3 does not state the troilite cell. Figure 4 plots volume per FeS
and starts at 28.45 Å³, which fixes the printed volume to 24 FeS, twice the
conventional cell. The King and Prewitt (1982) row of the same table, 723.84
Å³, is likewise twice their measured cell.

Sata et al. use the name FeS-VII for the CsCl-type phase, and Terranova and
de Leeuw (2017) call that phase FeS-VIII. Here `fes_vii_pmmn` and `fes_b2` are
separate materials.

## Checks

`scripts/reproduce_fes_ono_2008.py` (repository tool) evaluates the
coefficients with its own Birch-Murnaghan expression.

| Printed value | Printed | From the coefficients |
|---|---|---|
| FeS-VI cell, Table 2 | 56 GPa | 56.02 GPa |
| FeS-VI cell, Table 4 | 130 GPa | 129.95 GPa |
| Pmmn cell, Table 4 | 130 GPa | 130.90 GPa |
| Pmmn cell, Bazhanova Table 1 | 300 GPa | 299.89 GPa |
| FeS-II to FeS-III at 7 GPa | 5.8% | 5.83% |
| FeS-II to FeS-VI at 7 GPa | 7.1% | 7.07% |
| FeS-III to FeS-VI at 40 GPa | 1.0% | 0.98% |
| FeS-II cell, Table 2 | 4 GPa | 3.17 GPa |
| FeS-VI to Pmmn at 135 GPa | 3.7% | 2.54% |

The last two rows disagree inside the paper itself. Figure 2 plots the
105.00 Å³ FeS-II state near 2.9 GPa, not at the 4 GPa of Table 2. The two cells
of Table 4 differ by 2.7% at 130 GPa, close to the coefficients and not to the
printed 3.7%. The published coefficients are kept.

### Refits of the plotted states

The states of three phases are plotted. The refit ledger fits them with the
reading errors of both axes; the last two columns show unweighted fits in
pressure and in volume.

| Phase | States | | Published | Ledger refit | Pressure fit | Volume fit |
|---|---|---|---|---|---|---|
| FeS-VI | 6 | V0 (Å³) | 96.24 | 96.21(18) | 96.18 | 96.22 |
| | | K0 (GPa) | 175.7 | 171.0(4.6) | 171.8 | 170.7 |
| | | K0' | 4.39 | 4.59(12) | 4.57 | 4.60 |
| FeS-II | 4 | V0 (Å³) | 109.57 | 109.44(24) | 109.44 | 109.44 |
| | | K0 (GPa) | 73.1 | 73.5(7.2) | 73.6 | 73.6 |
| | | K0' | 0.94 | 1.0(1.6) | 0.99 | 0.98 |
| Pmmn, Bazhanova | 18 | V0 (Å³) | 46.84 | 47.04(13) | 46.90 | 47.16 |
| | | K0 (GPa) | 170.0 | 163.1(3.6) | 167.1 | 159.7 |
| | | K0' | 4.50 | 4.57(4) | 4.53 | 4.61 |

- FeS-VI and Pmmn are close to the published coefficients. For Pmmn the choice of
  residual moves K0 by 7 GPa; the paper does not state which one it used.
- The four FeS-II states leave one degree of freedom. Reading errors alone allow
  K0 of 66-80 GPa and K0' of -0.4 to 2.8.

Ono et al. plot no states of troilite, FeS-III, Pmmn and CsCl-type FeS. Their
fitted curves in Figure 4 follow the Table 3 coefficients within 0.024, 0.006,
0.024 and 0.046 Å³ per FeS. That confirms the coefficients and the cell basis but
is no independent refit, so these records stay `untested`.

## Limits of use

These are static calculations. The calculated V0 of troilite is 5.7% below the
measured 294 K cell, and the calculated FeS-II volumes are also below the
measured ones, so neither curve converts a measured volume to pressure.
Ono finds the CsCl-type phase metastable at every pressure.

## Structures

- Troilite: King and Prewitt (1982), 294 K, from COD 9007650; the article was
  not opened.
- FeS-II: calculated cell and coordinates, Ono Table 2.
- FeS-III: Nelmes et al. (1998), Table 1, 7.5 GPa, P21/a setting,
  [doi:10.4131/jshpreview.7.202](https://doi.org/10.4131/jshpreview.7.202).
- Pmmn: Ono Table 4, 130 GPa, origin choice 1; the coordinates reproduce the
  printed Fe-S, Fe-Fe and S-S distances.
- CsCl type: positions fixed by symmetry; the axis is the cube root of V0.
