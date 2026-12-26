# Fe3S: Thompson et al. (2020) and Valencia et al. (2022)

Run `python -m scripts.reproduce_fe3s_additions` in a repository checkout. It
prints every number below. No result replaces a published coefficient.

## Thompson et al. (2020)

Source: *Earth Planet. Sci. Lett.* 534, 116080,
[doi:10.1016/j.epsl.2020.116080](https://doi.org/10.1016/j.epsl.2020.116080),
read in the accepted manuscript of the Edinburgh repository. The typeset
article and supplementary Table S1 (the P-V-T rows) were not available.

### Cold equation

Table 1 gives `V0 = 377.0 Å³` (fixed, from Fei et al. 2000), `K0 = 126(2) GPa`
and `K0' = 5.1(1)`. The abstract and text print `K0' = 5.1 ± 1`.

An unweighted pressure fit to the 117 markers of Figure 3 gives
`K0 = 125.3(1.7) GPa` and `K0' = 5.08(8)`, in agreement with Table 1. The
standard error supports the Table 1 error of 0.1, not 1. The Seagle (2006) and
Chen (2007) markers are at the pressures recalculated by Thompson et al.

### Thermal terms

Both thermal rows keep the cold coefficients fixed.

| Term | Table 1 |
|---|---|
| Mie-Grüneisen-Debye | `gamma0 = 1.01(3)`, `q = 1` and `theta0 = 417 K` fixed |
| Linear thermal pressure | `alpha*K_T = 0.0035(1) GPa/K` |

Figure 4 gives the pressure and volume of 79 heated points; Figure 1 gives their
temperatures. The points were paired by marker, temperature bin and pressure.
An unweighted pressure fit with the cold curve fixed at Table 1 gives:

| Fit | Table 1 | Refit |
|---|---|---|
| gamma0, with q = 1 | 1.01(3) | 1.00(3) |
| gamma0 and q | 0.9(1), 0.6(5) | 0.88(12), 0.53(47) |
| alpha*K_T (GPa/K) | 0.0035(1) | 0.00343(11) |

The paper does not state its weights. With the cold curve of the refit above
instead of Table 1, gamma0 becomes 1.10 and alpha*K_T 0.0038 GPa/K, so the
thermal coefficients depend on the cold curve by more than their printed errors.

- Table 2 lists volumes at 140, 250 and 330 GPa and 300 and 5500 K. The
  Mie-Grüneisen-Debye equation returns all six to the last digit. Its bulk
  moduli are 0.9-1.6 GPa below the printed ones; the cause is not known.
- The published equations return the misfits of Figure 5 within 0.15%
  (Mie-Grüneisen-Debye) and 0.25% (linear) rms as observed minus calculated. The
  axis label states the opposite sign, for which the difference is 4.9%.

The variant with free `q` is not stored, because Table 1 (`q = 0.6(5)`) and the
text (`0.7 ± 0.5`) disagree.

## Valencia et al. (2022)

Source: *Am. Mineral.* 107, 248-256,
[doi:10.2138/am-2021-7268](https://doi.org/10.2138/am-2021-7268), read in the
accepted manuscript of the Bristol repository.

Table 1 prints no errors. The text describes a fit to the
ferromagnetic energies; the volume range is not stated. Unweighted energy fits to
the 16 ferromagnetic markers of Figure 2 give:

| States | V0 (Å³) | K0 (GPa) | K0' | RMS (meV per Fe3S) |
|---|---|---|---|---|
| Published | 339.0 | 175 | 5.1 | 31 over all 16 |
| All 16 | 338.4(2) | 173.0(1.8) | 5.74(13) | 8.0 |
| 12 below 50 GPa | 339.2(5) | 173.3(2.2) | 5.14(43) | 7.1 |

The paper treats Fe3S as non-magnetic above 50 GPa, and only the fit below that
pressure returns the printed K0'. The catalog reports the fit to all 16 states.

The paper's 300 K set (346.0 Å³, 166 GPa, 5.2) is not in the catalog. It does
not follow the paper's own 300 K curve in Figure 6: it is 0.6 Å³ low at
100 GPa and 2.2 Å³ low at 200 GPa.
