# Iron sulfides: shocked pyrrhotite, liquid FeS and greigite

`python scripts/reproduce_fe_s_phases.py` (repository only) repeats every check below.

| Material | Source | Stored EOS | Check |
|---|---|---|---|
| `fe09s_liquid` | [Brown et al. (1984)](https://doi.org/10.1029/JB089iB07p06041) | Hugoniot, Figure 3 | refit gives the printed digits |
| `fes_liquid` | [Morard et al. (2018)](https://doi.org/10.2138/am-2018-6405) | 1650 K Vinet, Table 2 | refit is close to K0 and K0' |
| `greigite` | [Huang et al. (2017)](https://doi.org/10.1038/srep46334) | static BM3, Table 1 | three printed transitions reproduced |

## Shocked pyrrhotite

The table joins the shots of Brown et al. (1984, Table 2) and
[Ahrens (1979, Table 3)](https://doi.org/10.1029/JB084iB03p00985). Brown et al.
print two lines without coefficient errors. They state equal weights for their
Table 3 fits (page 6045), not for these lines; equal weights are assumed here.

| Branch | Shots | c0 printed | c0 refit | s printed | s refit |
|---|---|---|---|---|---|
| liquid | LGG19, 298, 299, 300, 307 | 3.865 | 3.865(59) | 1.351 | 1.351(13) |
| solid | 361, 240, 242, 245, 363, 364, 362, 308, 309 | 2.947 | 2.974(54) | 1.578 | 1.561(27) |

The paper does not list the solid shots. They are read from Figure 3; their mean
initial density, 4.602 g/cm³, equals the printed value. The two solid lines differ
by less than 0.03 km/s. No tested weighting of these shots gives the printed pair.

The phases are the authors' interpretation of a break in the Us-up trend. Neither
structure nor temperature was measured. The solid branch is not a catalog record,
because it has no diffraction model.
The isentropes of Brown et al. (Table 3) are reductions of the same shots with
transition energies and are not stored.

## Liquid FeS

Morard et al. print V0 = 11.8 cm³/mol per mole of atoms. Read per mole of FeS, the
liquid would have twice its measured density.

They fitted K0 and K0' to the sound velocities of Nishida et al. (2016) and their
own densities. The refit uses the four velocities plotted in Figure 9 and the two
densities of Table 1, weighted by their errors, with V0 and the expansion fixed.

| | K0 (GPa) | K0' |
|---|---|---|
| Table 2 | 16.5(5) | 6.21 |
| Refit, velocities at 1900 K | 16.8(7) | 6.28(29) |
| Refit, velocities at 1650 K | 14.9(7) | 6.61(32) |

The run temperatures are not published in the sources read; 1900 K is the
temperature printed on the figures. Nishida et al. (2016) was not opened.

Table 2 does not define its thermal symbols. With a Grüneisen parameter of 1 and
an expansion that falls as exp[-K0'(1 - V/V0)], its values return the FeS curves
of Figure 10 at 1900 K within 1 kg/m³ and 1 m/s. That reading is inferred from
the agreement, so the record stores only the 1650 K isotherm.

## Greigite

The equal-enthalpy pressures of the four equations of Table 1 return the printed
transitions.

| Transition | Printed (GPa) | Calculated (GPa) | Printed volume step | Calculated |
|---|---|---|---|---|
| FIM-SP to FIM-CS | 3.4 | 3.38 | 9.7% | 9.70% |
| FIM-CS to FM1-CS | 8.5 | 8.61 | 5.1% | 4.99% |
| FM1-CS to FM2-CS | 17 | 16.80 | 3.1% | 3.29% |

The authors fitted energies, which they do not publish; the supplement holds the
choice of U, structure drawings and a charge-density map. Figure 5 plots volume
against pressure. Its markers were read from the vector paths of the journal PDF,
to about 0.01 GPa.

| Phase | States | Largest difference from Table 1 (GPa) | Scatter about one fitted equation (GPa) |
|---|---|---|---|
| FIM-SP | 10 | 0.013 | 0.004 |
| FIM-CS | 11 | 0.039 | 0.003 |
| FM1-CS | 8 | 0.050 | 0.004 |
| FM2-CS | 7 | 0.081 | 0.003 |

Every difference is within the rounding of the Table 1 coefficients, and the
scatter is the drawing resolution. The plotted pressures therefore come from the
authors' own fit. Refitting the FIM-SP states returns it, 966.33(6) Å³, 56.4(2) GPa
and 3.89(9) against 966.4, 56.6 and 3.8, but tests nothing. The record stays
`untested`.

The structure is measured, not calculated: the cell edge is from
[Le Pape et al. (2026)](https://doi.org/10.5194/ejm-38-135-2026), and the sulfur
coordinate u = 0.2505 follows from their tetrahedral Fe-S distance of 2.1491 Å.
It returns their octahedral distance, 2.466 Å.
