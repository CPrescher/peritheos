# Bazhanova, Roizen and Oganov (2017): static Pnma Fe2S

Audit date: 2026-12-26. Record: `fe2s_c37_bazhanova_2017_bm3_1` in material
`fe2s_c37`.

**Outcome:** the published third-order Birch-Murnaghan EOS returns the paper's
300 GPa cell and the pressure change of its formation enthalpies. The compression
points behind the fit are not published, so no refit is possible and the
headline is `untested`.

## Source

Z. G. Bazhanova, V. V. Roizen and A. R. Oganov, "High-pressure behavior of the
Fe-S system and composition of the Earth's inner core", *Physics-Uspekhi* **60**,
1025-1032 (2017), [doi:10.3367/UFNe.2017.03.038079](https://doi.org/10.3367/UFNe.2017.03.038079).
The [journal PDF](https://ufn.ru/ufn17/ufn17_10/ufn1710d.pdf) was read, SHA-256
`fda902966dd9a568dc61a66cb6bd1828dbc879b84f2b83272bcf7b3573862fee`. The Table 3
coefficients are the same in the Russian original (*UFN* **187**, 1105) and in
arXiv:1703.01214.

## What the paper defines

| Quantity | Value | Location |
|---|---|---|
| V0 | 10.69 Å³/atom | Table 3, page 1030 |
| K0 | 210.11 GPa | Table 3 |
| K0' | 4.74 | Table 3 |
| Equation | third-order Birch-Murnaghan | page 1028 and Table 3 caption |
| State | static, nonmagnetic, GGA | Section 2, Table 3 caption |
| Cell at 300 GPa | a = 4.234, b = 3.178, c = 5.984 Å, Pnma | Table 1, page 1028 |

No coefficient errors are given. V0 is stored as 12 × 10.69 = 128.28 Å³ per
conventional cell (Z = 4). The paper studies 100-400 GPa, which is the stated
range of the record. It prints a fit interval (25-450 GPa) for FeS only.

## Check at 300 GPa

`scripts/reproduce_bazhanova_2017_fe2s.py` evaluates the equation without
Peritheos at the Table 1 cell.

| Quantity | Table 1 | Published EOS | Difference |
|---|---:|---:|---:|
| Volume at 300 GPa (Å³/cell) | 80.5186 | 80.5046 | -0.0140 |
| Pressure at the Table 1 volume (GPa) | 300 | 299.761 | -0.239 |

Rounding V0 to 0.01 Å³/atom changes this pressure by up to 0.64 GPa, so the
two tables agree within printed precision. This confirms the equation, units
and volume basis.

## Check against the formation enthalpies

Figure 3a plots the formation enthalpy of Fe2S. Its change with pressure is the
mean reaction volume, and with the Fe and S equations of Table 3 it gives the mean
Fe2S volume. The points were read to about 0.003 eV/atom.

| Interval (GPa) | From Figure 3a (Å³/atom) | Published EOS |
|---|---|---|
| 100-200 | 7.735(7) | 7.734 |
| 200-300 | 6.983(7) | 6.985 |
| 300-400 | 6.491(7) | 6.488 |

The enthalpies come from the calculated energies, not from the fitted equation of
Fe2S. They confirm its volumes but cannot fix three coefficients.

## Phase

The paper names only the space group Pnma, which both orthorhombic Fe2S
structures share. The C37 (Co2Si-type) assignment is ours:

- c/a is 1.41. [Zurkowski et al. (2022)](https://doi.org/10.2138/am-2022-7973)
  list 1.44 for C37 Co2Si, 1.16 for C23 Co2P and 1.21 for C23 Fe2S at 90 GPa.
- Both Fe sites have five S neighbours within 2.32 Å. In C23 Fe2S one Fe site
  has four ([Zurkowski et al., 2022](https://doi.org/10.1016/j.epsl.2022.117650)).

## Comparison with a measured cell

Zurkowski et al. (2022, *Earth Planet. Sci. Lett.*, Table 1) measured
95.18(9) Å³ for quenched C37 Fe2S at 118(1) GPa and room temperature, on the
Dewaele et al. (2006) hcp-Fe scale. The static EOS gives 96.52 Å³ at 118 GPa,
1.4% larger. This single cell is a comparison, not a validation of the EOS.
