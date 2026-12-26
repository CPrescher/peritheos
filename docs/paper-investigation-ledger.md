# Paper investigation ledger

Generated from the primary-source audit, the record-level refit ledger, and
the explicit nonproduction investigation register. This page answers a
different question from the EOS catalog: it records what happened to every
primary paper that was actually investigated, including papers that did not
produce an executable record.

## Status definitions

- **Reproduced:** every executable record from the paper reached `parity` or
  `similar` in the documented independent check.
- **Partly reproduced:** at least one record was reproduced, while another
  has only a source reconstruction or could not be refitted directly.
- **Coefficient parity not achieved:** the refit ran, but at least one
  published coefficient was outside both the uncertainty and numerical
  similarity criteria, or a coupled source-level objective had a demonstrably
  different optimum. These are source-fit discrepancies, not software-run
  failures; the record may remain for faithful published-curve provenance.
- **Direct refit unavailable:** the equation and parameters were audited, but
  independent coefficient recovery was impossible because primary rows, an
  executable calibration, or the original reduction were unavailable or
  circular. Qualified subset or proxy fits may still provide diagnostics.
- **Source reconstruction:** a source calculation or composition of audited
  equations is reproduced without independently fitting the complete EOS.
  Component refits and remaining source-input gaps are documented separately.
- **Original unreproduced; independent refit available:** the original source EOS
  remains unresolved even when a separate Peritheos refit can be reproduced numerically.
- **Withheld/deferred:** investigation did not pass the executable-record
  acceptance gate, so no production EOS was added.

## Summary

The register covers **386 primary papers**: **282** support the 706 audited catalog records and **104** were investigated without adding a production record.
No numerical refit attempt failed before producing a comparison. The adverse
outcomes are instead explicit coefficient discrepancies, unavailable direct
refits, or acceptance-gate holds.

| Paper-level outcome | Papers |
|---|---:|
| Original unreproduced; independent refit available | 4 |
| Reproduced | 186 |
| Partly reproduced | 18 |
| Mixed: reproduced and discrepant records | 8 |
| Coefficient parity not achieved | 8 |
| Direct refit unavailable | 59 |
| Source reconstruction | 5 |
| Withheld: could not reproduce | 7 |
| Deferred: incomplete source/model mapping | 91 |

## Chen 2010: original-constant reconstruction and independent refit

**Original-constant reconstruction: DO NOT USE for scientific predictions or pressure calibration.** The record `argon_fcc_chen_2010_bm3_reported_constants` is retained for explicit diagnostic inspection. It is not a verified author equation: standard BM3 is reconstructed from the rounded P = 2 GPa, density = 2.18 g/cm³, KT = 15.1 GPa and KT′ = 5.4 constraints.

The separate `argon_fcc_chen_2010_bm3_digitized_refit` fits all 80 distinct digitized Brillouin-integrated density positions. It does not use the published fitted-line vertices or printed elastic constants. This numerical refit does **not** reproduce the original EOS.

![Chen published curve, printed-constant reconstruction and independent refit](data/chen-2010-argon-comparison.png)

| At the same pressure | Published plotted curve: volume difference from refit | Printed-constant reconstruction: volume difference from refit |
|---|---:|---:|
| 2 GPa | -0.21% | -0.24% |
| 5 GPa | +0.27% | +3.14% |
| 10 GPa | +0.09% | +6.82% |
| 20 GPa | -0.28% | +11.15% |
| 26 GPa | -0.04% | +12.90% |

Differences are 100 × (Vcomparison / Vrefit − 1). The printed-constant reconstruction has 6.880 GPa pressure RMS error at the original marker coordinates; the refit has 0.111 GPa. The paper's drawn curve closely follows the refit, with a maximum volume difference of 1.40% over 1.23–26.06 GPa. The alternative pressure-offset convention also fails the density comparison.

The 2 GPa constants are not zero-pressure coefficients. The density integration instead starts at 1.3 GPa. At 2 GPa the drawn curve's slope implies KT ≈ 11 GPa, the refit gives 12.62 GPa, and the paper prints 15.1 GPa. The cause is unresolved: **no error in Chen's pressure calibration or adiabatic-to-isothermal correction has been established**.

The refit is provisional and qualified only within the digitized interval at nominal 290 K. Its extrapolated rho0 = 1.6895 g/cm³ is higher than Chen's 1.52 ± 0.05 and the 1.564 room-temperature estimate Chen attributes to low-temperature measurements in ref. 22. We have not independently verified that temperature extrapolation. Parameter covariance and statistical uncertainties are unavailable; numerical reproducibility is not independent physical validation.

[Full source audit, equations, fit method and limitations](literature-reproductions/chen-2010-argon.md) · [Comparison data](data/chen-2010-argon-comparison.json) · [Refit report](data/chen-2010-argon-refit.json).


## Withheld or deferred papers

### [A modified Anderson–Grüneisen model for the pressure dependence of thermal expansivity (2019)](https://doi.org/10.1139/cjp-2019-0326)

**Outcome:** Deferred: incomplete source/model mapping (2026-09-06).

All 1 LitCurate candidate is explicitly citation-reported or adopted inputs rather than a source-owned EOS fit under this DOI.

Evidence: [literature-reproductions/litcurate-source-exhaustion-citation-audit.md](literature-reproductions/litcurate-source-exhaustion-citation-audit.md).

### [Ahrens and Gaffney (1975), Mg-Fe silicate shock interpretation](https://doi.org/10.1111/j.1365-246X.1975.tb06463.x)

**Outcome:** Deferred: incomplete source/model mapping (2026-09-06).

The legacy compressibility and modulus values lack reference volumes and mostly omit pressure derivatives; the pure-Mg endpoint is extrapolated or cited rather than an independent complete fit.

Evidence: [literature-reproductions/mgsio3-source-exhaustion.md](literature-reproductions/mgsio3-source-exhaustion.md).

### [Akaogi et al. (1996), natural-basalt majoritic garnet](https://doi.org/10.1029/96GL03027)

**Outcome:** Direct refit unavailable (2026-09-06).

The two candidate fits require the complex sample's reference volume and exact fit convention, but the final primary article was not recoverable; two further rows are citations.

Evidence: [literature-reproductions/mgsio3-source-exhaustion.md](literature-reproductions/mgsio3-source-exhaustion.md).

### [ANALYSIS OF THERMAL EXPANSIVITY OF SOLIDS UNDER HIGH PRESSURES (2012)](https://doi.org/10.1142/s0217984912501461)

**Outcome:** Deferred: incomplete source/model mapping (2026-09-06).

All 2 LitCurate candidates are explicitly citation-reported or adopted inputs rather than a source-owned EOS fit under this DOI.

Evidence: [literature-reproductions/litcurate-source-exhaustion-citation-audit.md](literature-reproductions/litcurate-source-exhaustion-citation-audit.md).

### [Anderson and Zou (1990), MgO thermodynamic functions](https://doi.org/10.1063/1.555873)

**Outcome:** Deferred: incomplete source/model mapping (2026-09-06).

The temperature-dependent thermodynamic construction is not a standalone complete BM record; the source row omits V0, K0 prime, equation order, and the full thermal parameterization.

Evidence: [literature-reproductions/mgo-oxide-litcurate-exhaustion.md](literature-reproductions/mgo-oxide-litcurate-exhaustion.md).

### [Braithwaite (2002), high-pressure solid/melt representations](https://doi.org/10.1063/1.1483512)

**Outcome:** Deferred: incomplete source/model mapping (2026-09-06).

The primary Vinet/thermal table omits V0. Its liquid-MgO row is therefore non-executable, while the solid row contains an obvious table-column extraction error.

Evidence: [literature-reproductions/mgo-oxide-litcurate-exhaustion.md](literature-reproductions/mgo-oxide-litcurate-exhaustion.md).

### [Caracas and Cohen (2005), MgSiO3-FeSiO3-Al2O3 pv/ppv chemistry](https://doi.org/10.1029/2005GL023164)

**Outcome:** Deferred: incomplete source/model mapping (2026-09-05).

All 16 LitCurate rows are held because the primary parameter table was unavailable and the accessible abstract does not establish the EOS equation, volume basis, or magnetic/electronic branch identities. No coefficients were promoted from discovery-only evidence.

Evidence: [literature-reproductions/caracas-cohen-2005-chemistry.md](literature-reproductions/caracas-cohen-2005-chemistry.md).

### [Chantel et al. (2012), bridgmanite acoustic velocities](https://doi.org/10.1029/2012GL053075)

**Outcome:** Deferred: incomplete source/model mapping (2026-09-08).

This is primarily an acoustic-elasticity study. Table 3 is a composite/adopted thermoelastic parameterization rather than a source-data EOS fit: the identical 252 GPa bulk coefficient is labeled K_S in acoustic Table 2 and K_T in Table 3 without a documented conversion, and the two high-temperature rows only validate thermal parameters adopted from Xu et al. (2008).

Evidence: [literature-reproductions/chantel-2012-bridgmanite.md](literature-reproductions/chantel-2012-bridgmanite.md).

### [Chen et al. (2024), stishovite velocities](https://doi.org/10.1029/2023GL107700)

**Outcome:** Deferred: incomplete source/model mapping (2026-09-05).

The new results are acoustic velocities and modulus derivatives rather than a pressure-volume fit, and the extracted rows omit V0.

Evidence: [literature-reproductions/tranche-c-zero-yield-audits.md](literature-reproductions/tranche-c-zero-yield-audits.md).

### [Comparative Analysis of Grüneisen Parameters for Selected Geophysical Minerals Using Advanced Equations of State (2024)](https://doi.org/10.69626/sea.2024.0152)

**Outcome:** Deferred: incomplete source/model mapping (2026-09-06).

All three MgO rows compare alternative laws using the same incomplete adopted input triplet and omit V0; the paper supplies no new independently fitted EOS.

Evidence: [literature-reproductions/litcurate-source-exhaustion-citation-audit.md](literature-reproductions/litcurate-source-exhaustion-citation-audit.md).

### [Compositional constraints on the equation of state and thermal properties of the lower mantle (2001)](https://doi.org/10.1046/j.1365-246x.2001.00437.x)

**Outcome:** Deferred: incomplete source/model mapping (2026-09-06).

All 17 LitCurate candidates are explicitly citation-reported or adopted inputs rather than a source-owned EOS fit under this DOI.

Evidence: [literature-reproductions/litcurate-source-exhaustion-citation-audit.md](literature-reproductions/litcurate-source-exhaustion-citation-audit.md).

### [Constraints on lower mantle composition and temperature from density and bulk sound velocity profiles (1990)](https://doi.org/10.1029/gl017i008p01153)

**Outcome:** Deferred: incomplete source/model mapping (2026-09-06).

All 6 LitCurate candidates are explicitly citation-reported or adopted inputs rather than a source-owned EOS fit under this DOI.

Evidence: [literature-reproductions/litcurate-source-exhaustion-citation-audit.md](literature-reproductions/litcurate-source-exhaustion-citation-audit.md).

### [Dewaele et al. (2005), high-pressure metrology abstract](https://doi.org/10.1107/S0108767305096972)

**Outcome:** Deferred: incomplete source/model mapping (2026-09-05).

Both LitCurate rows are publication-level misattributions: this DOI is a pressure-metrology abstract and does not report either claimed silicate EOS.

Evidence: [literature-reproductions/iucr-2005-s0108767305096972.md](literature-reproductions/iucr-2005-s0108767305096972.md).

### [Effect of Pressure on the Composition of the Lower Mantle End Member Fe x O (1993)](https://doi.org/10.1126/science.259.5091.66)

**Outcome:** Deferred: incomplete source/model mapping (2026-09-06).

All 5 LitCurate candidates are explicitly citation-reported or adopted inputs rather than a source-owned EOS fit under this DOI.

Evidence: [literature-reproductions/litcurate-source-exhaustion-citation-audit.md](literature-reproductions/litcurate-source-exhaustion-citation-audit.md).

### [Elastic properties of Fe-bearing Akimotoite at mantle conditions: Implications for composition and temperature in lower mantle transition zone (2022)](https://doi.org/10.1016/j.fmre.2021.12.013)

**Outcome:** Deferred: incomplete source/model mapping (2026-09-06).

All 3 LitCurate candidates are explicitly citation-reported or adopted inputs rather than a source-owned EOS fit under this DOI.

Evidence: [literature-reproductions/litcurate-source-exhaustion-citation-audit.md](literature-reproductions/litcurate-source-exhaustion-citation-audit.md).

### [Equation of State, Phase Stability of (Mg0.92, Fe0.08)SiO3 Perovskite from Shock Wave Study and Its Geophysical Implications (2004)](https://doi.org/10.1063/1.1780510)

**Outcome:** Deferred: incomplete source/model mapping (2026-09-06).

The source-labelled proceedings row is a publication duplicate of the data-backed Gong et al. shock EOS already accepted under the primary GRL DOI 10.1029/2003GL019132; it is not an independent fit.

Evidence: [literature-reproductions/litcurate-source-exhaustion-citation-audit.md](literature-reproductions/litcurate-source-exhaustion-citation-audit.md).

### [Exploring the High-Pressure Equation of State in Earth’s Mantle with a Focus on the MgSiO3−MgO System (2025)](https://doi.org/10.15407/mfint.47.06.0601)

**Outcome:** Deferred: incomplete source/model mapping (2026-09-06).

All 2 LitCurate candidates are explicitly citation-reported or adopted inputs rather than a source-owned EOS fit under this DOI.

Evidence: [literature-reproductions/litcurate-source-exhaustion-citation-audit.md](literature-reproductions/litcurate-source-exhaustion-citation-audit.md).

### [EXTREME COMPRESSION BEHAVIOUR OF SOLIDS BASED ON THE ROY-ROY INVERTED EQUATION OF STATE (2008)](https://doi.org/10.1142/s0217979208038910)

**Outcome:** Deferred: incomplete source/model mapping (2026-09-06).

All 1 LitCurate candidate is explicitly citation-reported or adopted inputs rather than a source-owned EOS fit under this DOI.

Evidence: [literature-reproductions/litcurate-source-exhaustion-citation-audit.md](literature-reproductions/litcurate-source-exhaustion-citation-audit.md).

### [Faust and Knittle (1994), natural chondrodite](https://doi.org/10.1029/94GL01592)

**Outcome:** Deferred: incomplete source/model mapping (2026-09-05).

The real BM3 fit belongs to a natural F-rich sample whose exact reusable composition and site occupancies could not be established.

Evidence: [literature-reproductions/tranche-b-mineral-eos-audit.md](literature-reproductions/tranche-b-mineral-eos-audit.md).

### [Fei and Mao (1993), brucite static and thermal compression](https://doi.org/10.1029/93JB00701)

**Outcome:** Deferred: incomplete source/model mapping (2026-10-16).

Primary abstract inspected, but final full paper and authoritative V0, original equations and complete observations not recovered. Abstract-only coefficients are preserved as discovery evidence, not an executable EOS.

Evidence: [literature-reproductions/brucite.md](literature-reproductions/brucite.md).

### [Ferre et al. (2009), dislocations in CaSiO3 perovskite](https://doi.org/10.2138/am.2009.3003)

**Outcome:** Deferred: incomplete source/model mapping (2026-09-06).

The dislocation and Peierls-Nabarro study's source and comparison pairs omit V0 and do not define an executable pressure-volume fit.

Evidence: [literature-reproductions/ca-other-source-exhaustion-2026-09-06.md](literature-reproductions/ca-other-source-exhaustion-2026-09-06.md).

### [Finding the isentropic density of perovskite: Implications for iron concentration in the lower mantle (1997)](https://doi.org/10.1029/96gl03951)

**Outcome:** Deferred: incomplete source/model mapping (2026-09-06).

All 5 LitCurate candidates are explicitly citation-reported or adopted inputs rather than a source-owned EOS fit under this DOI.

Evidence: [literature-reproductions/litcurate-source-exhaustion-citation-audit.md](literature-reproductions/litcurate-source-exhaustion-citation-audit.md).

### [Fuchizaki (2019), updated MgO melting curve](https://doi.org/10.7566/JPSJ.88.065003)

**Outcome:** Direct refit unavailable (2026-09-06).

The source-labelled row has no V0 and an anomalous fixed derivative; the access-controlled primary equation/table could not be inspected to repair the suspected extraction error.

Evidence: [literature-reproductions/mgo-oxide-litcurate-exhaustion.md](literature-reproductions/mgo-oxide-litcurate-exhaustion.md).

### [Funamori et al. (1996), MgSiO3 perovskite thermoelasticity](https://doi.org/10.1029/95JB03732)

**Outcome:** Deferred: incomplete source/model mapping (2026-09-05).

The two apparent LitCurate records are run-specific ambient-volume normalizations of a single combined thermal EOS, not two independently fitted equations. Both adopt K0=261 GPa and K0-prime=4 from Mao et al. (1991), while the source's executable thermal parameterization is not represented by either split candidate. No production EOS was added.

Evidence: [literature-reproductions/funamori-1996-mgsio3-perovskite.md](literature-reproductions/funamori-1996-mgsio3-perovskite.md).

### [Fundamental thermodynamic relations and silicate melting with implications for the constitution of D″ (1990)](https://doi.org/10.1029/jb095ib12p19311)

**Outcome:** Deferred: incomplete source/model mapping (2026-09-06).

All 1 LitCurate candidate is explicitly citation-reported or adopted inputs rather than a source-owned EOS fit under this DOI.

Evidence: [literature-reproductions/litcurate-source-exhaustion-citation-audit.md](literature-reproductions/litcurate-source-exhaustion-citation-audit.md).

### [Haavik et al. (2000), defect-clustered wuestite](https://doi.org/10.1039/B006026G)

**Outcome:** Deferred: incomplete source/model mapping (2026-09-05).

The accessible primary evidence does not supply a complete executable coefficient set and reference volume for any source-owned branch.

Evidence: [literature-reproductions/haavik-2000-wustite.md](literature-reproductions/haavik-2000-wustite.md).

### [Hama and Suito (1998), Mg-Fe bridgmanite](https://doi.org/10.1029/97JB03672)

**Outcome:** Deferred: incomplete source/model mapping (2026-09-05).

The closed primary and incomplete thermal/model lineage do not support the apparent independent source branches.

Evidence: [literature-reproductions/tranche-c-zero-yield-audits.md](literature-reproductions/tranche-c-zero-yield-audits.md).

### [Hama and Suito (2000), Vinet-Debye mineral parameterizations](https://doi.org/10.2138/am-2000-2-310)

**Outcome:** Direct refit unavailable (2026-09-06).

The final article was not recoverable, so exact same-DOI coefficients, compositions, and reference states for the three apparent Vinet inputs could not be independently established.

Evidence: [literature-reproductions/mgsio3-source-exhaustion.md](literature-reproductions/mgsio3-source-exhaustion.md).

### [High pressure and high temperature in situ X‐ray observation of MgSiO3 Perovskite under lower mantle conditions (1993)](https://doi.org/10.1029/92gl02960)

**Outcome:** Deferred: incomplete source/model mapping (2026-09-06).

All 1 LitCurate candidate is explicitly citation-reported or adopted inputs rather than a source-owned EOS fit under this DOI.

Evidence: [literature-reproductions/litcurate-source-exhaustion-citation-audit.md](literature-reproductions/litcurate-source-exhaustion-citation-audit.md).

### [Inbar and Cohen (1995), MgO thermal properties](https://doi.org/10.1029/95GL01086)

**Outcome:** Deferred: incomplete source/model mapping (2026-09-05).

The source reports thermodynamic derivatives at four temperatures but no analytical pressure-volume EOS family or numerical P-V grid; BM3 would be an unsupported assignment.

Evidence: [literature-reproductions/inbar-cohen-1995-mgo.md](literature-reproductions/inbar-cohen-1995-mgo.md).

### [Indoor seismology by probing the Earth's interior by using sound velocity measurements at high pressures and temperatures (2007)](https://doi.org/10.1073/pnas.0608609104)

**Outcome:** Deferred: incomplete source/model mapping (2026-09-06).

All 5 LitCurate candidates are explicitly citation-reported or adopted inputs rather than a source-owned EOS fit under this DOI.

Evidence: [literature-reproductions/litcurate-source-exhaustion-citation-audit.md](literature-reproductions/litcurate-source-exhaustion-citation-audit.md).

### [Isaak et al. (1990), calculated MgO properties](https://doi.org/10.1029/JB095iB05p07055)

**Outcome:** Deferred: incomplete source/model mapping (2026-09-05).

All fourth-order discovery rows omit K0-double-prime and the third-order sensitivity omits V0; the inaccessible primary could not repair them.

Evidence: [literature-reproductions/tranche-c-zero-yield-audits.md](literature-reproductions/tranche-c-zero-yield-audits.md).

### [Ito et al. (2011), Kawai apparatus](https://doi.org/10.4131/jshpreview.21.272)

**Outcome:** Deferred: incomplete source/model mapping (2026-09-05).

The apparatus paper quotes two alternative modulus/derivative pairs but no V0 and does not fit an independent material EOS.

Evidence: [literature-reproductions/tranche-c-zero-yield-audits.md](literature-reproductions/tranche-c-zero-yield-audits.md).

### [Jackson et al. (1990), wuestite elasticity](https://doi.org/10.1029/JB095iB13p21671)

**Outcome:** Deferred: incomplete source/model mapping (2026-09-05).

The source rows are acoustic extrapolations that omit V0, not three independent pressure-volume fits.

Evidence: [literature-reproductions/tranche-c-zero-yield-audits.md](literature-reproductions/tranche-c-zero-yield-audits.md).

### [Jackson et al. (2006), ferropericlase elasticity](https://doi.org/10.1029/2005JB004052)

**Outcome:** Deferred: incomplete source/model mapping (2026-09-05).

The source-owned quantities are acoustic moduli and derivatives; the apparent EOS rows do not define independent pressure-volume fits.

Evidence: [literature-reproductions/jackson-2006-ferropericlase-elasticity.md](literature-reproductions/jackson-2006-ferropericlase-elasticity.md).

### [Jacobs and Oonk (2000), GGK MgO EOS](https://doi.org/10.1039/A910247G)

**Outcome:** Deferred: incomplete source/model mapping (2026-09-05).

The source uses an unsupported GGK pressure law; its ambient derivative triple cannot be re-labelled as BM3.

Evidence: [literature-reproductions/jacobs-oonk-2000-mgo.md](literature-reproductions/jacobs-oonk-2000-mgo.md).

### [Karki and Stixrude (1999), lower-mantle elastic moduli](https://doi.org/10.1029/1999JB900069)

**Outcome:** Deferred: incomplete source/model mapping (2026-09-05).

The five source rows are finite-strain fits of elastic moduli M(P), not pressure-volume equations of state, and they contain no V0. Encoding them as volumetric BM records would be scientifically false, so all five were rejected from production.

Evidence: [literature-reproductions/oganov-wang-chizmeshya-karki-eos-audit.md#karki-and-stixrude-1999-0-accepted-5-rejected](literature-reproductions/oganov-wang-chizmeshya-karki-eos-audit.md#karki-and-stixrude-1999-0-accepted-5-rejected).

### [Karki et al. (2000), theoretical MgSiO3 akimotoite](https://doi.org/10.2138/am-2000-2-309)

**Outcome:** Direct refit unavailable (2026-09-06).

The complete-looking static BM3 row could not be checked because the final primary article was unavailable; the remaining three rows are earlier experimental citations.

Evidence: [literature-reproductions/mgsio3-source-exhaustion.md](literature-reproductions/mgsio3-source-exhaustion.md).

### [Karki et al. (2001), MgSiO3 thermodynamic derivatives](https://doi.org/10.1029/2001GL012910)

**Outcome:** Deferred: incomplete source/model mapping (2026-09-05).

The source prints derivative triples from quasiharmonic free energies but does not specify an executable analytical volume-EOS family.

Evidence: [literature-reproductions/tranche-b-mineral-eos-audit.md](literature-reproductions/tranche-b-mineral-eos-audit.md).

### [Katsura et al. (2004), Mg2SiO4 ringwoodite](https://doi.org/10.1029/2004JB003094)

**Outcome:** Withheld: could not reproduce (2026-09-05).

All 127 official Table 2 observations were transcribed, but the published BM3-MGD coefficients miss them by 1.890 GPa RMSE when the chemically required n=7 atoms per formula unit is used. A refit moves gamma0 far outside its reported uncertainty, while an unphysical and unpublished n=5 normalization fits much better. The hidden normalization, Debye-temperature law, and energy/volume convention remain unresolved, so no production EOS was added.

Evidence: [literature-reproductions.md#ringwoodite-katsura-2004](literature-reproductions.md#ringwoodite-katsura-2004).

### [Katsura et al. (2009), forsterite thermal expansion](https://doi.org/10.1016/j.pepi.2008.08.002)

**Outcome:** Direct refit unavailable (2026-10-15).

The supplied final article and all 52 original Table 1 observations are recovered. The original combined fit still requires the Takeuchi et al. (1984) thermal-expansion observations, row selection and normalization audit. The corrected 2022 workbook supports conditional numerical parity for the separate Katsura (2022) script and table parameterizations; it does not reproduce the original 2009 combined fit. The 2022 full-precision author-script vector is the recommended thermal option.

Evidence: [literature-reproductions/forsterite-katsura-2009-2022.md](literature-reproductions/forsterite-katsura-2009-2022.md).

### [Kawai and Tsuchiya (2015), CaSiO3 thermoelasticity](https://doi.org/10.1002/2015GL063446)

**Outcome:** Deferred: incomplete source/model mapping (2026-09-06).

The candidate is a citation-reported earlier thermoelastic parameterization already represented from primary DOI 10.1002/2013JB010905; this extracting paper adds no independent EOS.

Evidence: [literature-reproductions/ca-other-source-exhaustion-2026-09-06.md](literature-reproductions/ca-other-source-exhaustion-2026-09-06.md).

### [Kholiya et al. (2014), MgO EOS comparison](https://doi.org/10.1155/2014/289353)

**Outcome:** Withheld: could not reproduce (2026-09-06).

All eight rows quote earlier publications; the source compares normalized-volume predictions and reports no absolute V0 or new fit.

Evidence: [literature-reproductions/mgo-oxide-litcurate-exhaustion.md](literature-reproductions/mgo-oxide-litcurate-exhaustion.md).

### [Knittle and Jeanloz (1991), MgSiO3 perovskite transition and thermal expansion](https://doi.org/10.1126/science.251.4992.410)

**Outcome:** Deferred: incomplete source/model mapping (2026-09-06).

The paper reports a phase transition and thermal expansion; its assumed modulus and derivative do not form a complete source-owned EOS with a stated equation.

Evidence: [literature-reproductions/mgsio3-source-exhaustion.md](literature-reproductions/mgsio3-source-exhaustion.md).

### [Kumari and Dass (1990), EOS applied to 50 solids II](https://doi.org/10.1088/0953-8984/2/39/003)

**Outcome:** Deferred: incomplete source/model mapping (2026-09-06).

The MgO source row omits the absolute V0 and does not resolve the equation identity; its second row is citation-reported.

Evidence: [literature-reproductions/mgo-oxide-litcurate-exhaustion.md](literature-reproductions/mgo-oxide-litcurate-exhaustion.md).

### [Lakshtanov et al. (2007), Al-H stishovite elasticity](https://doi.org/10.2138/am.2007.2294)

**Outcome:** Deferred: incomplete source/model mapping (2026-09-05).

The source's composition-specific elastic results do not include a complete source-defined volume EOS model.

Evidence: [literature-reproductions/lakshtanov-2007-alh-stishovite-elasticity.md](literature-reproductions/lakshtanov-2007-alh-stishovite-elasticity.md).

### [Li-and-Zhang-data elastic refit (2010)](https://doi.org/10.1016/j.pnsc.2009.09.002)

**Outcome:** Deferred: incomplete source/model mapping (2026-09-06).

The source row re-fits earlier elastic data without a new pressure-volume dataset, exact Fe content, or reference volume; the other two rows are citations.

Evidence: [literature-reproductions/mgsio3-source-exhaustion.md](literature-reproductions/mgsio3-source-exhaustion.md).

### [Liu (2008), MgO bulk modulus method](https://doi.org/10.1515/zna-2008-1-209)

**Outcome:** Deferred: incomplete source/model mapping (2026-09-06).

The method paper adopts its ambient modulus from a cited result and does not provide V0, a derivative, or a complete source-owned executable EOS.

Evidence: [literature-reproductions/mgo-oxide-litcurate-exhaustion.md](literature-reproductions/mgo-oxide-litcurate-exhaustion.md).

### [Liu (2011), two-parameter MgO EOS analysis](https://doi.org/10.1139/p11-040)

**Outcome:** Withheld: could not reproduce (2026-09-06).

All five temperature-dependent modulus pairs are citation-reported adopted inputs and omit V0; the paper generates no independent fit.

Evidence: [literature-reproductions/mgo-oxide-litcurate-exhaustion.md](literature-reproductions/mgo-oxide-litcurate-exhaustion.md).

### [Lower-mantle MgSiO3 thermoelastic parameter review (1996)](https://doi.org/10.1098/rsta.1996.0053)

**Outcome:** Deferred: incomplete source/model mapping (2026-09-06).

The apparent bridgmanite parameters cannot be separated into a complete pure-endmember source fit from accessible primary evidence; the ferropericlase row is explicitly cited.

Evidence: [literature-reproductions/mgsio3-source-exhaustion.md](literature-reproductions/mgsio3-source-exhaustion.md).

### [Matsui (1993), molecular dynamics of high-pressure silicates](https://doi.org/10.5940/jcrsj.35.190)

**Outcome:** Deferred: incomplete source/model mapping (2026-09-06).

The source molecular-dynamics row reports V0 and K0 but neither an analytical EOS family nor K0-prime; the experimental row is a cited comparison.

Evidence: [literature-reproductions/ca-other-source-exhaustion-2026-09-06.md](literature-reproductions/ca-other-source-exhaustion-2026-09-06.md).

### [Matsui (2002), MgSiO3-Al2O3 simulations](https://doi.org/10.2465/jmps.97.13)

**Outcome:** Deferred: incomplete source/model mapping (2026-09-05).

The source calls the fits BM4 but reports only bulk moduli; V0, K0-prime, K0-double-prime, and fit observations are absent.

Evidence: [literature-reproductions/tranche-c-zero-yield-audits.md](literature-reproductions/tranche-c-zero-yield-audits.md).

### [Matsui et al. (1994), MgSiO3 simulations](https://doi.org/10.1029/94GL01370)

**Outcome:** Deferred: incomplete source/model mapping (2026-09-05).

The primary reports isolated volumes and moduli but no K0-prime or numerical pressure-volume grid for its stated BM3 reductions.

Evidence: [literature-reproductions/tranche-c-zero-yield-audits.md](literature-reproductions/tranche-c-zero-yield-audits.md).

### [Matsui et al. (2000), MgO pressure standard](https://doi.org/10.2138/am-2000-2-308)

**Outcome:** Deferred: incomplete source/model mapping (2026-09-05).

The complete-looking row remains held because the primary full text was unavailable and equation, reference state, and fit basis could not be audited.

Evidence: [literature-reproductions/tranche-c-zero-yield-audits.md](literature-reproductions/tranche-c-zero-yield-audits.md).

### [McCarthy and Harrison (1994), MgO bulk properties](https://doi.org/10.1103/PhysRevB.49.8574)

**Outcome:** Deferred: incomplete source/model mapping (2026-09-05).

The reported values are zero-pressure elastic bulk moduli from local distortion fits, not pressure-volume EOS parameterizations.

Evidence: [literature-reproductions/mccarthy-harrison-1994-mgo.md](literature-reproductions/mccarthy-harrison-1994-mgo.md).

### [MgSiO3 elasticity temperature-derivative study (2004)](https://doi.org/10.1029/2003GL018762)

**Outcome:** Deferred: incomplete source/model mapping (2026-09-06).

All five candidate rows are comparison or citation values and none supplies a source-owned reference volume and executable pressure-volume equation.

Evidence: [literature-reproductions/mgsio3-source-exhaustion.md](literature-reproductions/mgsio3-source-exhaustion.md).

### [MgSiO3 interaction-potential study (2007)](https://doi.org/10.1088/1674-0068/20/05/547-551)

**Outcome:** Deferred: incomplete source/model mapping (2026-09-06).

The source reports only an equilibrium volume for a new interaction potential, not a complete EOS parameterization.

Evidence: [literature-reproductions/mgsio3-source-exhaustion.md](literature-reproductions/mgsio3-source-exhaustion.md).

### [MgSiO3 molecular-dynamics compression study (2006)](https://doi.org/10.1360/CJCP2006.19(4).311.4)

**Outcome:** Deferred: incomplete source/model mapping (2026-09-06).

The article reports an ambient molar volume and plots pressure-volume behavior but gives no complete analytical EOS and coefficient set; its derivative-only row is cited.

Evidence: [literature-reproductions/mgsio3-source-exhaustion.md](literature-reproductions/mgsio3-source-exhaustion.md).

### [Miyajima et al. (2025), electron diffraction of a dense hydrous magnesium silicate](https://doi.org/10.1029/2025GL115280)

**Outcome:** Deferred: incomplete source/model mapping (2026-09-06).

The paper reports a single-state electron-diffraction structure and ambient volume plus literature comparisons, not a fitted EOS.

Evidence: [literature-reproductions/ca-other-source-exhaustion-2026-09-06.md](literature-reproductions/ca-other-source-exhaustion-2026-09-06.md).

### [Mookherjee et al. (2019), phase Egg accepted-manuscript alias](https://doi.org/10.2138/am-2018-6694)

**Outcome:** Deferred: incomplete source/model mapping (2026-09-06).

This noncanonical accepted-manuscript alias directs citation to final DOI 10.2138/am-2019-6694, whose two records are already bundled; no duplicate was created.

Evidence: [literature-reproductions/ca-other-source-exhaustion-2026-09-06.md](literature-reproductions/ca-other-source-exhaustion-2026-09-06.md).

### [Morishima et al. (1994), fixed-pressure CaSiO3 thermal expansion](https://doi.org/10.1029/94GL00844)

**Outcome:** Deferred: incomplete source/model mapping (2026-09-06).

The experiment measures thermal expansion at fixed pressure; the candidate compression coefficients are assumed inputs and V0 is absent.

Evidence: [literature-reproductions/ca-other-source-exhaustion-2026-09-06.md](literature-reproductions/ca-other-source-exhaustion-2026-09-06.md).

### [Myhill (2022), anisotropic high-P-T EOS](https://doi.org/10.1093/gji/ggac180)

**Outcome:** Deferred: incomplete source/model mapping (2026-09-05).

The source's coupled anisotropic SLB2005 tensor/thermal formulation is not representable by a scalar Peritheos volume EOS without changing its meaning.

Evidence: [literature-reproductions/myhill-2022-anisotropic-eos.md](literature-reproductions/myhill-2022-anisotropic-eos.md).

### [Pamato et al. (2016), NAL elasticity](https://doi.org/10.1002/2016JB013136)

**Outcome:** Deferred: incomplete source/model mapping (2026-09-05).

Both rows are elastic finite-strain summaries missing the pressure derivatives required for the claimed BM4 mapping.

Evidence: [literature-reproductions/tranche-c-zero-yield-audits.md](literature-reproductions/tranche-c-zero-yield-audits.md).

### [Performance of an ab initio equation of state for magnesium oxide (2004)](https://doi.org/10.1088/0953-8984/16/30/006)

**Outcome:** Deferred: incomplete source/model mapping (2026-09-06).

All 1 LitCurate candidate is explicitly citation-reported or adopted inputs rather than a source-owned EOS fit under this DOI.

Evidence: [literature-reproductions/litcurate-source-exhaustion-citation-audit.md](literature-reproductions/litcurate-source-exhaustion-citation-audit.md).

### [Pressure Dependence of Interatomic Separation and Thermal Expansivity for Alkali Halides and Periclase (MgO) (2009)](https://doi.org/10.12693/aphyspola.115.709)

**Outcome:** Deferred: incomplete source/model mapping (2026-09-06).

All 1 LitCurate candidate is explicitly citation-reported or adopted inputs rather than a source-owned EOS fit under this DOI.

Evidence: [literature-reproductions/litcurate-source-exhaustion-citation-audit.md](literature-reproductions/litcurate-source-exhaustion-citation-audit.md).

### [Pressure-Induced Magnetization in FeO: Evidence from Elasticity and Mössbauer Spectroscopy (2004)](https://doi.org/10.1103/physrevlett.93.215502)

**Outcome:** Deferred: incomplete source/model mapping (2026-09-06).

All 1 LitCurate candidate is explicitly citation-reported or adopted inputs rather than a source-owned EOS fit under this DOI.

Evidence: [literature-reproductions/litcurate-source-exhaustion-citation-audit.md](literature-reproductions/litcurate-source-exhaustion-citation-audit.md).

### [Pressure-volume equation of state of the high-pressureB2phase of NaCl (2002)](https://doi.org/10.1103/physrevb.65.104114)

**Outcome:** Deferred: incomplete source/model mapping (2026-09-06).

All 1 LitCurate candidate is explicitly citation-reported or adopted inputs rather than a source-owned EOS fit under this DOI.

Evidence: [literature-reproductions/litcurate-source-exhaustion-citation-audit.md](literature-reproductions/litcurate-source-exhaustion-citation-audit.md).

### [Refinement of enthalpy measurement of MgSiO3 perovskite and negative pressure‐temperature slopes for Perovskite‐forming reactions (1993)](https://doi.org/10.1029/93gl01265)

**Outcome:** Deferred: incomplete source/model mapping (2026-09-06).

All 2 LitCurate candidates are explicitly citation-reported or adopted inputs rather than a source-owned EOS fit under this DOI.

Evidence: [literature-reproductions/litcurate-source-exhaustion-citation-audit.md](literature-reproductions/litcurate-source-exhaustion-citation-audit.md).

### [Reichmann et al. (2008), MgO elasticity](https://doi.org/10.2138/am.2008.2717)

**Outcome:** Deferred: incomplete source/model mapping (2026-09-05).

The sole source row is an adiabatic acoustic bulk-modulus fit without compression V0, not a volumetric EOS.

Evidence: [literature-reproductions/tranche-c-zero-yield-audits.md](literature-reproductions/tranche-c-zero-yield-audits.md).

### [Research progresses on the structure, phase transition and physical properties of MgSiO&amp;lt;sub&amp;gt;3&amp;lt;/sub&amp;gt; under high temperature and high pressure (2025)](https://doi.org/10.3724/j.issn.1007-2802.20240151)

**Outcome:** Deferred: incomplete source/model mapping (2026-09-06).

All 22 rows are review-level summaries of earlier MgSiO3 and Fe/Al-bearing primary studies, so their source lineage remains with those cited papers.

Evidence: [literature-reproductions/litcurate-source-exhaustion-citation-audit.md](literature-reproductions/litcurate-source-exhaustion-citation-audit.md).

### [Satta et al. (2025), Fe-bearing delta-AlOOH elasticity](https://doi.org/10.1007/s00269-025-01319-7)

**Outcome:** Deferred: incomplete source/model mapping (2026-09-05).

The source reports elastic-modulus finite-strain fits, not standalone volumetric P(V) equations with a complete reference state.

Evidence: [literature-reproductions/satta-2025-delta-alooh-elasticity.md](literature-reproductions/satta-2025-delta-alooh-elasticity.md).

### [Schoelmerich et al. (2020), shock-compressed stishovite](https://doi.org/10.1038/s41598-020-66340-y)

**Outcome:** Direct refit unavailable (2026-09-08).

The source reports BM3 coefficients but shows the shock-corrected 300 K fit states only graphically and omits the complete thermal-reduction inputs, corrected-state uncertainties and covariance, EosFit objective and weights, and explicit LCLS-233 selection. Figure digitization would be circular evidence for reproducing coefficients plotted in the same figure, so no production EOS is retained.

Evidence: [literature-reproductions/schoelmerich-2020-stishovite.md](literature-reproductions/schoelmerich-2020-stishovite.md).

### [Sherman et al. (1993), stishovite and modified-fluorite SiO2](https://doi.org/10.1029/93JB00783)

**Outcome:** Deferred: incomplete source/model mapping (2026-09-05).

The accessible primary abstract reports a static HF-LCAO stishovite BM3 parameterization, but the calculated energy-volume grid is confined to an inaccessible figure and the abstract conflicts with body values extracted by LitCurate. The modified-fluorite candidate also has an unresolved conventional-cell basis. Both source fits are therefore documented but withheld, and ten comparison values are retained only as citation traces.

Evidence: [literature-reproductions/sherman-1993-stishovite.md](literature-reproductions/sherman-1993-stishovite.md).

### [Shieh et al. (2002), MgSiO3 post-perovskite](https://doi.org/10.1103/PhysRevLett.89.255507)

**Outcome:** Deferred: incomplete source/model mapping (2026-09-05).

The source gives fixed K0 and fitted K0-prime but omits V0, preventing an executable EOS without importing a value from elsewhere.

Evidence: [literature-reproductions/tranche-b-mineral-eos-audit.md](literature-reproductions/tranche-b-mineral-eos-audit.md).

### [Shukla et al. (2016), Fe3+- and Al-bearing bridgmanite](https://doi.org/10.1002/2016GL069332)

**Outcome:** Deferred: incomplete source/model mapping (2026-09-05).

Three composition-specific calculated rows are held because the primary article prints V0, K0, and K0-prime but never identifies the analytical cold-compression equation. Three further rows are comparisons owned by cited primary papers.

Evidence: [literature-reproductions/shukla-2016-ferric-al-bridgmanite.md](literature-reproductions/shukla-2016-ferric-al-bridgmanite.md).

### [Singh and Singh (2021), alkaline-earth oxide EOS formulation](https://doi.org/10.12693/aphyspola.140.131)

**Outcome:** Withheld: could not reproduce (2026-09-06).

The MgO and CaO modulus pairs are explicitly cited inputs; plots use only V/V0, and no new absolute-volume fit is reported.

Evidence: [literature-reproductions/mgo-oxide-litcurate-exhaustion.md](literature-reproductions/mgo-oxide-litcurate-exhaustion.md).

### [Sinogeikin and Bass (1999), MgO elasticity](https://doi.org/10.1103/PhysRevB.59.R14141)

**Outcome:** Deferred: incomplete source/model mapping (2026-09-05).

The complete fourth-order elastic finite-strain coefficients omit V0; the reference volume cannot be reconstructed without invention.

Evidence: [literature-reproductions/tranche-b-mineral-eos-audit.md](literature-reproductions/tranche-b-mineral-eos-audit.md).

### [Sinogeikin et al. (2004), MgSiO3 elasticity](https://doi.org/10.1029/2004GL019559)

**Outcome:** Deferred: incomplete source/model mapping (2026-09-05).

The paper measures elastic properties and does not publish the complete independent volumetric EOS implied by the discovery rows.

Evidence: [literature-reproductions/sinogeikin-2004-mgsio3-elasticity.md](literature-reproductions/sinogeikin-2004-mgsio3-elasticity.md).

### [Sokolova et al. (2018), MgO-MgSiO3 spreadsheets](https://doi.org/10.1080/08957959.2018.1465056)

**Outcome:** Deferred: incomplete source/model mapping (2026-09-05).

The spreadsheet parameterizations use the same unsupported coupled Kunc/two-Einstein/Altshuler model and cannot be reduced to BM triplets.

Evidence: [literature-reproductions/tranche-c-zero-yield-audits.md](literature-reproductions/tranche-c-zero-yield-audits.md).

### [Sokolova et al. (2021), Ca-silicate EOS](https://doi.org/10.3390/min11030322)

**Outcome:** Deferred: incomplete source/model mapping (2026-09-05).

The coupled Kunc/two-Einstein/Altshuler Helmholtz model is not currently supported as one faithful Peritheos EOS.

Evidence: [literature-reproductions/tranche-c-zero-yield-audits.md](literature-reproductions/tranche-c-zero-yield-audits.md).

### [Sound-velocity temperature coefficients of MgSiO3 perovskite (2000)](https://doi.org/10.1088/0256-307X/17/3/022)

**Outcome:** Deferred: incomplete source/model mapping (2026-09-06).

The sole 263 GPa value is citation-reported and has neither a reference volume nor pressure derivative, so it is not an executable source EOS.

Evidence: [literature-reproductions/mgsio3-source-exhaustion.md](literature-reproductions/mgsio3-source-exhaustion.md).

### [Spin crossover and Mott—Hubbard transition under high pressure and high temperature in the low mantle of the Earth (2015)](https://doi.org/10.1088/1742-6596/653/1/012095)

**Outcome:** Deferred: incomplete source/model mapping (2026-09-06).

All 2 LitCurate candidates are explicitly citation-reported or adopted inputs rather than a source-owned EOS fit under this DOI.

Evidence: [literature-reproductions/litcurate-source-exhaustion-citation-audit.md](literature-reproductions/litcurate-source-exhaustion-citation-audit.md).

### [Stixrude et al. (1992), thermoelasticity and mantle stratification](https://doi.org/10.1126/science.257.5073.1099)

**Outcome:** Deferred: incomplete source/model mapping (2026-09-06).

The Fe-bearing assemblage rows do not establish exact Birch-Murnaghan order and reference state; one is additionally missing both modulus coefficients.

Evidence: [literature-reproductions/mgo-oxide-litcurate-exhaustion.md](literature-reproductions/mgo-oxide-litcurate-exhaustion.md).

### [Taniguchi et al. (1995), Ca-silicate calculation models](https://doi.org/10.2465/minerj.17.290)

**Outcome:** Deferred: incomplete source/model mapping (2026-09-05).

A calculated V0-K0-K0-prime triple is printed without identifying the analytical EOS or reference temperature, so no model is inferred.

Evidence: [literature-reproductions/taniguchi-1995-casilicates.md](literature-reproductions/taniguchi-1995-casilicates.md).

### [The effect of temperature on the product of bulk modulus and volume thermal expansion coefficient, and its application to the thermal expansion of MgO and other minerals (2004)](https://doi.org/10.1002/pssb.200302047)

**Outcome:** Deferred: incomplete source/model mapping (2026-09-06).

All 2 LitCurate candidates are explicitly citation-reported or adopted inputs rather than a source-owned EOS fit under this DOI.

Evidence: [literature-reproductions/litcurate-source-exhaustion-citation-audit.md](literature-reproductions/litcurate-source-exhaustion-citation-audit.md).

### [The sound velocity of wüstite at high pressures: implications for low-velocity anomalies at the base of the lower mantle (2020)](https://doi.org/10.1186/s40645-020-00333-3)

**Outcome:** Deferred: incomplete source/model mapping (2026-09-06).

All 1 LitCurate candidate is explicitly citation-reported or adopted inputs rather than a source-owned EOS fit under this DOI.

Evidence: [literature-reproductions/litcurate-source-exhaustion-citation-audit.md](literature-reproductions/litcurate-source-exhaustion-citation-audit.md).

### [The texture of the post-perovskite phase controls the characteristics of the D” seismic discontinuity (2025)](https://doi.org/10.1038/s43247-025-02383-1)

**Outcome:** Deferred: incomplete source/model mapping (2026-09-06).

All 2 LitCurate candidates are explicitly citation-reported or adopted inputs rather than a source-owned EOS fit under this DOI.

Evidence: [literature-reproductions/litcurate-source-exhaustion-citation-audit.md](literature-reproductions/litcurate-source-exhaustion-citation-audit.md).

### [Thermal pressure in MgO and MgSiO 3 perovskite at lower mantle conditions (2000)](https://doi.org/10.2138/am-2000-1013)

**Outcome:** Deferred: incomplete source/model mapping (2026-09-06).

All 1 LitCurate candidate is explicitly citation-reported or adopted inputs rather than a source-owned EOS fit under this DOI.

Evidence: [literature-reproductions/litcurate-source-exhaustion-citation-audit.md](literature-reproductions/litcurate-source-exhaustion-citation-audit.md).

### [Thermo-chemical and thermo-physical properties of the high-pressure phase anhydrous B (Mg14Si5O24): An ab-initio all-electron investigation (2010)](https://doi.org/10.2138/am.2010.3368)

**Outcome:** Deferred: incomplete source/model mapping (2026-09-06).

All 1 LitCurate candidate is explicitly citation-reported or adopted inputs rather than a source-owned EOS fit under this DOI.

Evidence: [literature-reproductions/litcurate-source-exhaustion-citation-audit.md](literature-reproductions/litcurate-source-exhaustion-citation-audit.md).

### [Thermodynamic estimation the compressibility of ferropericlase under high pressure (2016)](https://doi.org/10.1063/1.4967779)

**Outcome:** Deferred: incomplete source/model mapping (2026-09-06).

All 31 rows are a compilation of earlier MgO, FeO, and ferropericlase moduli across composition rather than source-owned complete EOS fits.

Evidence: [literature-reproductions/litcurate-source-exhaustion-citation-audit.md](literature-reproductions/litcurate-source-exhaustion-citation-audit.md).

### [Thermoelasticity of perovskite: An emerging consensus (1994)](https://doi.org/10.1029/94eo01093)

**Outcome:** Deferred: incomplete source/model mapping (2026-09-06).

All 1 LitCurate candidate is explicitly citation-reported or adopted inputs rather than a source-owned EOS fit under this DOI.

Evidence: [literature-reproductions/litcurate-source-exhaustion-citation-audit.md](literature-reproductions/litcurate-source-exhaustion-citation-audit.md).

### [Tsuchiya and Kawamura (2001), B1 oxide elasticity](https://doi.org/10.1063/1.1371498)

**Outcome:** Deferred: incomplete source/model mapping (2026-09-06).

The source MgO BM3 row omits V0 and primary observations; the other five entries are citation comparisons.

Evidence: [literature-reproductions/mgo-oxide-litcurate-exhaustion.md](literature-reproductions/mgo-oxide-litcurate-exhaustion.md).

### [Tsuchiya et al. (2004), MgSiO3 phase transition](https://doi.org/10.1016/j.epsl.2004.05.017)

**Outcome:** Deferred: incomplete source/model mapping (2026-09-05).

Table 1 merges the uncertainty ranges of BM3 and Vinet fits without publishing either model's individual coefficients or the calculated P-V rows.

Evidence: [literature-reproductions/tsuchiya-2004-mgsio3-phase-transition.md](literature-reproductions/tsuchiya-2004-mgsio3-phase-transition.md).

### [Tsuchiya et al. (2004), post-perovskite elasticity](https://doi.org/10.1029/2004GL020278)

**Outcome:** Deferred: incomplete source/model mapping (2026-09-05).

The paper reports elastic tensors and quotes EOS summaries from a separate study; it does not own a complete executable P(V) fit.

Evidence: [literature-reproductions/tsuchiya-2004-post-perovskite-elasticity.md](literature-reproductions/tsuchiya-2004-post-perovskite-elasticity.md).

### [Vijay (2024), generalized Rydberg-Vinet and Stacey thermoelasticity](https://doi.org/10.32908/hthp.v53.1503)

**Outcome:** Withheld: could not reproduce (2026-09-06).

Both MgO rows reuse the same citation-reported modulus pair under comparison equations and omit V0 and reference temperature.

Evidence: [literature-reproductions/mgo-oxide-litcurate-exhaustion.md](literature-reproductions/mgo-oxide-litcurate-exhaustion.md).

### [Wang et al. (2026), KAlSi3O8 liebermannite and K-hollandite II](https://doi.org/10.2138/am-2024-9562)

**Outcome:** Deferred: incomplete source/model mapping (2026-09-04).

The deposited temperature-indexed BM3 curves can be reproduced, but they are derived grids rather than primary fit observations. Their V0(T), K0(T), and K0-prime(T) behavior is not faithfully represented by the current thermal wrapper, and the primary methods, uncertainty/covariance information, exact reference-state convention, and authoritative symmetry-reduced structures were unavailable. The candidate remains deliberately non-executable.

Evidence: [material-eos-candidates.md](material-eos-candidates.md).

### [Wentzcovitch et al. (1993), MgSiO3 molecular dynamics](https://doi.org/10.1103/PhysRevLett.70.3947)

**Outcome:** Deferred: incomplete source/model mapping (2026-09-05).

The source reports modulus/derivative pairs but no equilibrium volume or numerical pressure-volume grid for an executable EOS.

Evidence: [literature-reproductions/tranche-c-zero-yield-audits.md](literature-reproductions/tranche-c-zero-yield-audits.md).

### [Wu et al. (2016), Fe-Al phase D elasticity](https://doi.org/10.1002/2016JB013209)

**Outcome:** Deferred: incomplete source/model mapping (2026-09-05).

The extracted rows are acoustic finite-strain elasticity results rather than complete pressure-volume EOS parameterizations.

Evidence: [literature-reproductions/wu-2016-feal-phase-d.md](literature-reproductions/wu-2016-feal-phase-d.md).

### [Xia et al. (1998), brucite volume thermal EOS](https://doi.org/10.2138/am-1998-0107)

**Outcome:** Deferred: incomplete source/model mapping (2026-10-16).

All 54 printed Table 6 PVT observations recovered. Final Table 7 omits fitted V0 and dKprime/dT despite Eqs. (5)-(8) requiring them; Fei-Mao ambient inputs and exact original combined fit remain unrecovered. No omitted derivative set to zero and no abstract coefficients mixed into the final fit.

Evidence: [literature-reproductions/brucite.md](literature-reproductions/brucite.md).

### [Xian et al. (2022), rhenium thermal pressure scale](https://doi.org/10.1063/5.0089292)

**Outcome:** Deferred: incomplete source/model mapping (2026-09-15).

Complete primary paper audited. Unpublished velocity-density fit coefficients prevent exact quasi-Debye reconstruction; the printed alternative Eq. (40) has negative thermal expansion and other thermal equations contain unresolved notation errors. No signs, missing parameters, or gold reference volume were guessed.

Evidence: [literature-reproductions/xian-2022-rhenium.md](literature-reproductions/xian-2022-rhenium.md).

### [Xu et al. (2024), Al-bearing superhydrous phase B](https://doi.org/10.1029/2023GL107818)

**Outcome:** Withheld: could not reproduce (2026-09-05).

The official EarthChem archive contains all 45 P-T-V rows, but none of the four published Birch-Murnaghan parameterizations reproduces those observations: direct refits shift K0 by roughly 18-32 GPa and K0-prime substantially. Three additional rows are coupled acoustic-elasticity fits rather than standalone P(V) equations, and three are citation-only comparisons. No production EOS was added.

Evidence: [literature-reproductions/xu-2024-al-bearing-superhydrous-phase-b.md](literature-reproductions/xu-2024-al-bearing-superhydrous-phase-b.md).

### [Zha, Mao, and Hemley (2000), MgO elasticity pressure scale](https://doi.org/10.1073/pnas.240466697)

**Outcome:** Deferred: incomplete source/model mapping (2026-09-06).

The primary source reports adiabatic and corrected isothermal modulus pairs but no absolute V0 in the EOS parameter table; the discovery row also mislabels the adiabatic fit order.

Evidence: [literature-reproductions/mgo-oxide-litcurate-exhaustion.md](literature-reproductions/mgo-oxide-litcurate-exhaustion.md).

### [Zhang and Weidner (1999), Al-enriched silicate perovskite](https://doi.org/10.1126/science.284.5415.782)

**Outcome:** Direct refit unavailable (2026-09-05).

The three apparent records describe separate runs on the same 5 mol% Al2O3 sample, correctly normalized as Mg0.95Al0.10Si0.95O3, but the closed primary article exposes neither a numerical P-V-T table nor a recoverable pressure-volume figure. The extracted coefficients have no source uncertainties or independent observations with which to verify the run fits, so all three remain on hold and five comparison rows are citation traces.

Evidence: [literature-reproductions/zhang-weidner-1999-aluminous-perovskite.md](literature-reproductions/zhang-weidner-1999-aluminous-perovskite.md).

### [Zhang et al. (2009), Mg-Fe silicate phase stability](https://doi.org/10.1142/S0217979209053047)

**Outcome:** Deferred: incomplete source/model mapping (2026-09-05).

All purported BM4 branches omit K0-double-prime and the inaccessible primary could not resolve collapsed phase identities.

Evidence: [literature-reproductions/tranche-c-zero-yield-audits.md](literature-reproductions/tranche-c-zero-yield-audits.md).


## Papers with coefficient discrepancies

These **22 papers** account for all 61 records
classified as `parity_not_achieved`. Papers with other successful records
are marked as mixed in the complete register.

| Paper | Affected record | Published-to-refit discrepancy |
|---|---|---|
| [Anzellini et al. (2019)](https://doi.org/10.1038/s41598-019-51931-1) | `silicon_vii_anzellini_2019_vinet_1` | K0 96.9 -> 4.845 |
| [Baty et al. (2024)](https://doi.org/10.1063/5.0179469) | `palladium_baty_2024_bm3_1` | K0 190 -> 152.057 |
| [Benedict et al. (2014)](https://doi.org/10.1103/physrevb.89.224109) | `diamond_benedict_2014_double_debye_4` | Refit coefficients not determined: at the refit minimum the scaled Jacobian of the 16 free coefficients has rank 13 (singular values below 1e-8 of the largest); kappa is at a bound. No coefficient is compared; the published fit counts as reproduced only if the refit minimum of the objective is not lower than the objective at the published coefficients. |
| [Campbell et al. (2009)](https://doi.org/10.1016/j.epsl.2009.07.022) | `fe_fcc_campbell_2009_bm3_mgd` | published coefficients were not recovered |
|  | `feo_campbell_2009_bm3_mgd` | published coefficients were not recovered |
|  | `nickel_oxide_b1_campbell_2009_bm3_mgd` | rt_eos.K0_prime 5.4 -> 4.31613 |
| [Clendenen and Drickamer (1966)](https://doi.org/10.1063/1.1726610) | `coo_clendenen_1966_murnaghan_1` | K0_prime 3.9 -> 5.1481 |
| [Correa et al. (2008)](https://doi.org/10.1103/physrevb.78.024101) | `diamond_correa_2008_double_debye_log_moment_5` | Refit coefficients not determined: at the refit minimum the scaled Jacobian of the 14 free coefficients has rank 12 (singular values below 1e-8 of the largest); theta_0_0 is at a bound. No coefficient is compared; the published fit counts as reproduced only if the refit minimum of the objective is not lower than the objective at the published coefficients. |
| [Dewaele (2019)](https://doi.org/10.3390/min9110684) | `lead_hcp_dewaele_2019_dor_vinet` | K0_prime 4.77 -> 3.30377 |
|  | `lead_hcp_dewaele_2019_mao_vinet` | K0_prime 4.4 -> 3.30377 |
| [Dorfman et al. (2012)](https://doi.org/10.1029/2012jb009292) | `gold_dorfman_2012_tange_mgo_k0_fixed_vinet` | K0_prime 5.88 -> 5.86027 |
|  | `gold_dorfman_2012_tange_mgo_k0_free_vinet` | K0 167 -> 178.713; K0_prime 5.84 -> 5.46833 |
|  | `molybdenum_dorfman_2012_tange_mgo_k0_fixed_vinet` | K0_prime 4.19 -> 4.1381 |
|  | `molybdenum_dorfman_2012_tange_mgo_k0_free_vinet` | K0 271 -> 255.46; K0_prime 3.89 -> 4.2951 |
|  | `platinum_dorfman_2012_tange_mgo_k0_fixed_vinet` | K0_prime 5.43 -> 5.36541 |
|  | `platinum_dorfman_2012_tange_mgo_k0_free_vinet` | K0 280 -> 294.309; K0_prime 5.29 -> 4.89884 |
| [Dorogokupets et al. (2015)](https://doi.org/10.1016/j.rgg.2015.01.011) | `akimotoite_dorogokupets_2015_298k_rydberg_stacey` | K0 215.3 -> 254.928; K0_prime 4.91 -> 2.29614 |
|  | `bridgmanite_dorogokupets_2015_298k_rydberg_stacey` | Only a partial 298 K slice of the source's joint thermoelastic objective is recoverable, and that transparent slice does not reproduce the published coefficient pair. |
|  | `mgsio3_post_perovskite_dorogokupets_2015_298k_rydberg_stacey` | Only a partial 298 K slice of the source's joint thermoelastic objective is recoverable, and that transparent slice does not reproduce the published coefficient pair. |
| [Fei et al. (2004)](https://doi.org/10.1016/j.pepi.2003.09.018) | `platinum_fei_2004_bm3_mgd` | K0 273 -> 289.739; K0_prime 4.8 -> 2.6363; gamma0 2.69 -> 2.5594; q 0.5 -> -0.977205 |
| [Fei et al. (2007)](https://doi.org/10.1073/pnas.0609013104) | `nacl_b2_fei_2007` | q 0.5 -> 0.993385 |
|  | `platinum_fei_2007_vinet_mgd` | gamma0 2.72 -> 2.6124; q 0.5 -> -1.66064 |
| [Fei et al. (2007)](https://doi.org/10.1029/2007gl030712) | `mg080fe020o_fei_2007_ls_b1_bm3` | K0 170 -> 144.186 |
| [Fu et al. (2023)](https://doi.org/10.2138/am-2022-8435) | `ca_perovskite_fu_2023_bm3_mgd_refit` | gamma0 1.42 -> 2.44196; q 2.65 -> 1.83946 |
| [Gleason et al. (2008)](https://doi.org/10.2138/am.2008.2942) | `goethite_gleason_2008_bm3_1` | rt_eos.K0 140.3 -> 183.338; rt_eos.K0_prime 4.6 -> 0 |
| [Katsura et al. (2009)](https://doi.org/10.1029/2009gl038107) | `wadsleyite_katsura_2009_bm3_1` | gamma0 1.64 -> 1.12567 |
| [Miozzi et al. (2020)](https://doi.org/10.3390/min10020100) | `iron_miozzi_2020_bm3` | K0 129 -> 163.357; K0_prime 6.2 -> 5.49869 |
|  | `iron_miozzi_2020_bm3_mgd` | gamma0 1.11 -> 1.22374; q 0.3 -> 1.36127 |
|  | `iron_miozzi_2020_vinet` | K0 125 -> 156.193; K0_prime 6.5 -> 5.94292 |
| [Ono et al. (2000)](https://doi.org/10.1007/s002690000108) | `sno2_cubic_27gpa_ono_2000_bm3_1` | K0 252 -> 379.59 |
|  | `sno2_pa_3_at_48gpa_ono_2000_bm3_1` | K0 252 -> 379.59 |
| [Sakai et al. (2014)](https://doi.org/10.1016/j.pepi.2013.12.010) | `fe09ni01_hcp_sakai_2014_p1_bm3` | K0 195.3 -> 200.034; K0_prime 4.37 -> 4.22433 |
|  | `fe09ni01_hcp_sakai_2014_p1_v0_dewaele_bm3` | K0 171 -> 179.69; K0_prime 4.73 -> 4.43129 |
|  | `fe09ni01_hcp_sakai_2014_p1_v0_dewaele_vinet` | K0 165.2 -> 171.305; K0_prime 5.23 -> 4.98932 |
|  | `fe09ni01_hcp_sakai_2014_p1_v0_mao_bm3` | K0 179.8 -> 187.033; K0_prime 4.59 -> 4.35389 |
|  | `fe09ni01_hcp_sakai_2014_p1_v0_mao_vinet` | K0 173.9 -> 178.821; K0_prime 5.07 -> 4.88588 |
|  | `fe09ni01_hcp_sakai_2014_p1_vinet` | K0 189.6 -> 192.274; K0_prime 4.81 -> 4.70656 |
|  | `fe09ni01_hcp_sakai_2014_p4_bm3` | K0 213 -> 218.414; K0_prime 4.41 -> 4.25546 |
|  | `fe09ni01_hcp_sakai_2014_p4_vinet` | K0 207 -> 210.036; K0_prime 4.85 -> 4.73938 |
|  | `fe09ni01_hcp_sakai_2014_p5_bm3` | K0 211.5 -> 214.915; K0_prime 4.42 -> 4.31354 |
|  | `fe09ni01_hcp_sakai_2014_p6_bm3` | K0 191.2 -> 196.589; K0_prime 4.82 -> 4.63821 |
|  | `fe09ni01_hcp_sakai_2014_p6_vinet` | K0 185.1 -> 187.477; K0_prime 5.31 -> 5.21182 |
|  | `fe09ni01_hcp_sakai_2014_type1_thermal` | gamma0 2.169 -> 5.21861; theta0 1162 -> 2214.82 |
|  | `fe09ni01_hcp_sakai_2014_type2_thermal` | gamma0 2.609 -> 8; beta 1.309 -> 2.21084; theta0 600 -> 1636.98 |
|  | `fe09ni01_hcp_sakai_2014_type4_1_thermal` | gamma0 2.882 -> 8; gamma_inf 1.087 -> 2.19477; theta0 577 -> 1664.48 |
|  | `fe09ni01_hcp_sakai_2014_type4_2_thermal` | gamma0 2.883 -> 2.26261; gamma_inf 0.968 -> 1.20623e-25 |
|  | `fe09ni01_hcp_sakai_2014_type4_3_thermal` | beta 1.161 -> 10 |
|  | `iron_sakai_2014_p1_bm3` | K0 179.6 -> 183.743 |
|  | `iron_sakai_2014_p1_v0_dewaele_bm3` | K0 155.3 -> 162.129; K0_prime 5.37 -> 5.11867 |
|  | `iron_sakai_2014_p1_v0_dewaele_vinet` | K0 150.8 -> 155.138; K0_prime 5.84 -> 5.69068 |
|  | `iron_sakai_2014_p1_v0_mao_bm3` | K0 164.8 -> 170.629; K0_prime 5.18 -> 4.99322 |
|  | `iron_sakai_2014_p1_v0_mao_vinet` | K0 160.1 -> 163.404 |
|  | `iron_sakai_2014_p4_bm3` | K0 195.1 -> 198.589 |
|  | `iron_sakai_2014_p6_bm3` | K0 171.7 -> 175.551 |
| [Shen and Smith (2026)](https://doi.org/10.1103/fxgq-96sg) | `mgo_shen_2026_vinet_3` | published coefficients were not recovered |
|  | `nacl_b2_shen_2026_vinet_2` | published coefficients were not recovered |
| [Solomatova et al. (2016)](https://doi.org/10.2138/am-2016-5510) | `mg075fe025o_solomatova_2016_hs_bm3_reference_1` | published coefficients were not recovered |
|  | `mg075fe025o_solomatova_2016_ls_bm3_reference_2` | published coefficients were not recovered |
| [Somayazulu et al. (2023)](https://doi.org/10.1098/rsta.2022.0331) | `b4c_somayazulu_2023_bm3_1` | q 2.1 -> 1.04991 |
| [Yamazaki et al. (2012)](https://doi.org/10.1029/2012gl053540) | `iron_yamazaki_2012_bm3_thermal` | V0 22.15 -> 22.2627; K0 202 -> 188.536; K0_prime 4.5 -> 4.76253 |
|  | `iron_yamazaki_2012_vinet_thermal` | V0 22.17 -> 22.2948; K0 196 -> 182.302; K0_prime 4.8 -> 5.15619 |

The full data selection, model mapping, residuals, and bounded explanation
for every row above are in the
[primary EOS refit validation](primary-eos-refits.md#detailed-non-parity-investigations).

## Papers with unavailable direct refits

These **69 papers** contain 182 records for which a
source-faithful coefficient refit could not be performed. A paper can also
have other records that were reproduced.

See [incomplete datasets and author requests](dataset-requests.md) for
reviewed outreach recommendations, exact requests, and contact status.
Papers not yet listed there remain unassessed for outreach.

| Paper | Affected records | Why direct refitting was unavailable |
|---|---|---|
| [Akber-Knutson et al. (2002)](https://doi.org/10.1029/2001gl013523) | `ca_perovskite_akber_knutson_2002_vib_pm3m_300k_bm3`, `ca_perovskite_akber_knutson_2002_vibc_pm3m_300k_bm3`, `ca_perovskite_akber_knutson_2002_vibc_pnma_300k_bm3`, `stishovite_akber_knutson_2002_vibc_300k_bm3` | The paper does not tabulate the calculated energy-volume grid. The paper tabulates coefficients but not the calculated energy-volume grid. |
| [Akber-Knutson et al. (2005)](https://doi.org/10.1029/2005gl023192) | `al2o3_perovskite_akber_knutson_2005_gga_bm3`, `al2o3_post_perovskite_akber_knutson_2005_gga_bm3`, `bridgmanite_akber_knutson_2005_gga_bm3`, `mg09375al0125si09375o3_bridgmanite_akber_knutson_2005_gga_bm3`, `mg09375al0125si09375o3_post_perovskite_akber_knutson_2005_gga_bm3`, `mgal00625h00625si09375o3_bridgmanite_akber_knutson_2005_gga_bm3`, `mgal00625h00625si09375o3_post_perovskite_akber_knutson_2005_gga_bm3`, `mgal0125si0875o29375_bridgmanite_akber_knutson_2005_gga_bm3`, `mgal0125si0875o29375_post_perovskite_akber_knutson_2005_gga_bm3`, `mgsio3_post_perovskite_akber_knutson_2005_gga_bm3` | The source states the E(V) volume envelope but does not tabulate the individual calculated E(V) observations, fit weights, residuals, or covariance. The E(V) rows, weights, residuals, and covariance are not tabulated. |
| [Anderson and Swenson (1975)](https://doi.org/10.1016/0022-3697(75)90004-9) | `argon_fcc_anderson_swenson_1975_20p0k`, `argon_fcc_anderson_swenson_1975_40p0k`, `argon_fcc_anderson_swenson_1975_4p2k`, `argon_fcc_anderson_swenson_1975_60p0k`, `argon_fcc_anderson_swenson_1975_77p0k` | Observed-volume residuals use nearest nominal T within 1.1 K; actual T preserved. The source used isobaric reductions to common T, not reconstructed here. Table11 corrections applied literally in the diagnostic only; small-holder discrepancy is unresolved, so no original-fit reproduction or coefficient uncertainties are claimed. |
| [Anderson et al. (1989)](https://doi.org/10.1063/1.342969) | `gold_anderson_1989_bm3_1` | Tables I-IV contain heterogeneous literature properties, separately regressed coefficients, and derived thermodynamic diagnostics, while Table V is output from Equation (29). The source performs staged smoothing, one-dimensional regressions, numerical integrations, and qualitative K0' trials; it does not define a global observation matrix, objective, weights, integration protocol, or covariance that could be reproduced as a direct EOS coefficient refit. |
| [Angel et al. (2022)](https://doi.org/10.1007/s00410-022-01918-5) | `grossular_angel_2022_bm3_q_compromise_debye` | All 52 Gwanmesia rows and the other recovered source tables are available separately. Original Thiéblot measurement errors, exact author volume normalization/anchors, assigned coordinate errors, Isaak expansion specimen processing and original joint-fit confidence/covariance remain unresolved. Diagnostic estimates are not source errors. |
| [Baty et al. (2024)](https://doi.org/10.1063/5.0179469) | `palladium_baty_2024_bm3_dft_2` | The calculated P(V) grid is not published as independent row-level fit input. Table S3 contains pressures generated from the already fitted EOS at selected volumes. |
| [Caracas et al. (2005)](https://doi.org/10.1029/2004gl022144) | `ca_perovskite_caracas_2005_bm3_3`, `ca_perovskite_caracas_2005_bm4_4`, `ca_perovskite_tetragonal_caracas_2005_bm3_1`, `ca_perovskite_tetragonal_caracas_2005_bm4_2` | The article publishes fitted EOS coefficients and relative energies but not the first-principles E(V) observations, fit weights, residuals, or covariance. No supporting-information or official data attachment is listed on the publisher article page or the UCL deposit, so an independent coefficient refit is not possible. Complete coefficients and density checkpoints are published; the underlying E(V) grid is not. |
| [Chen (2010)](https://doi.org/10.1103/physrevb.81.144110) | `argon_fcc_chen_2010_bm3_reported_constants` | DO NOT USE. Diagnostic BM3 reconstruction of rounded local constants at 2 GPa, not a verified author equation. Pressure RMS 6.880 GPa against digitized densities; the separate Peritheos refit has 0.111 GPa RMS. Original equation convention and regression inputs are unresolved; no pressure-calibration error has been established. See literature-reproductions/chen-2010-argon.md. |
| [Chizmeshya et al. (1996)](https://doi.org/10.1029/96gl02624) | `ca_perovskite_chizmeshya_1996_lapw7_static_bm3`, `ca_perovskite_chizmeshya_1996_lapw8_static_bm3`, `ca_perovskite_chizmeshya_1996_lapw9_300k_bm3`, `ca_perovskite_chizmeshya_1996_lapw9_300k_kp4_bm3`, `ca_perovskite_chizmeshya_1996_lapw9_static_bm3` | Coefficients are tabulated; energy-volume points and weights are unavailable. No E-V grid is published. The coefficients are complete but the corrected E-V grid is not published. Thermally corrected E-V points are not published. |
| [Cohen and Lin (2014)](https://doi.org/10.1103/physrevb.90.140102) | `fesio3_bridgmanite_cohen_lin_2014_vinet_1`, `fesio3_post_perovskite_cohen_lin_2014_vinet_1`, `fesio3_post_perovskite_ii_cohen_lin_2014_vinet_1` | The eight energy-volume observations remain plot-only after source exhaustion. Table III independently prints V100=34.27 A3/FeSiO3, K100=597 GPa, and K100'=3.34; the stored curve is within 0.0108 A3/FeSiO3, 0.110 GPa, and 0.00114, respectively. The energy-volume observations remain plot-only after source exhaustion. Table III independently prints V100=33.98 A3/FeSiO3, K100=579 GPa, and K100'=3.47; the Table I lattice product gives 33.9343 A3/FeSiO3. The energy-volume observations remain plot-only after source exhaustion. Table III independently prints V100=34.49 A3/FeSiO3, K100=580 GPa, and K100'=3.44; the Table I lattice product gives 34.4492 A3/FeSiO3. |
| [Crichton et al. (2016)](https://doi.org/10.1080/08957959.2015.1123256) | `vanadium_bcc_crichton_2016_bm3_thermal` | Only a temperature-binned subset is plotted. The exact 62 P-V-T observations, their errors, and simultaneous NaCl/Au lattice readings were not recovered. A 29-point nominal-temperature proxy fit is diagnostic only; the 24 digitized curve checkpoints independently test the published parameterization. |
| [Deng et al. (2006)](https://doi.org/10.1088/0256-307x/23/8/101) | `bridgmanite_deng_2006_lda_bm3` | Calculations were performed every 10 GPa through 120 GPa, but their numerical volume grid is plotted rather than tabulated. |
| [Dewaele (2019)](https://doi.org/10.3390/min9110684) | `beryllium_hcp_dewaele_2019_dor_vinet`, `beryllium_hcp_dewaele_2019_mao_vinet` | Published coefficients are executable; this import does not claim a new refit of row-level observations. |
| [Dewaele et al. (2006)](https://doi.org/10.1103/physrevlett.97.215504) | `iron_dewaele_2006_vinet_thermal` | The bundled EPAPS rows constrain the near-room-temperature Vinet reference isotherm. The high-temperature Gruneisen coefficients were determined with separate shock-wave data and the anharmonic/electronic terms with ab-initio pressures, so the complete thermal fit input is not available for an independent joint refit. |
| [Dorogokupets and Oganov (2007)](https://doi.org/10.1103/physrevb.75.024115) | `platinum_dorogokupets_oganov_2007_vinet_4` | The 36 bundled Dewaele static rows are a recoverable stage-2 subset, and the seven Holmes shots are an independent Equation-15 diagnostic. The published result is nevertheless a two-stage weighted optimization of six metals: the complete observation inventory and weights, selected Shock Wave Database rows, Collard-McLellan Figure 1 K_S(T) coordinates, and platinum-specific thermochemical row mapping are not published. The dedicated audit therefore validates exact calculated outputs and partial source subsets without claiming a numerical reconstruction of the global objective. |
| [Driver et al. (2010)](https://doi.org/10.1073/pnas.0912130107) | `alpha_quartz_driver_2010_qmc_300k_vinet`, `seifertite_driver_2010_qmc_300k_vinet`, `sio2_stv_andr_driver_2010_qmc_300k_vinet` | The source describes approximately six volumes spanning +/-10% and plots the statistical envelope, but does not tabulate the individual QMC energies or pressures. |
| [Dubrovinsky et al. (2000)](https://doi.org/10.1103/physrevlett.84.1720) | `iron_dubrovinsky_2000_bm3_thermal` | The 188 input P-V-T points are not tabulated in the attached publication. |
| [Errandonea et al. (2006)](https://doi.org/10.1103/physrevb.73.092106) | `argon_fcc_errandonea_2006_bm3` | Eight resolved figure observations are retained. The incomplete digitization does not identify the original regression; no replacement coefficients are adopted. |
| [Fei et al. (2004)](https://doi.org/10.1016/j.pepi.2003.09.018) | `gold_fei_2004_bm3_mgd` | Unweighted pressure residuals, printed volumes and pressures; residual-scaled linearized standard errors are diagnostic only. No source weights, covariance, confidence or calibration-error correlations. Pt V0 and theta0 fixed for this diagnostic; source does not enumerate its full fitted/fixed list. Au q fit excludes upstream shock observations and is not the source joint compromise. |
| [Fei et al. (2016)](https://doi.org/10.1002/2016gl069456) | `iron_fei_2016_bm3`, `iron_fei_2016_bm3_debye_quadratic`, `iron_fei_2016_free_density_bm3` | Partial supplementary-data diagnostics, not the published combined fits. Prior-study 300 K rows and shock P-V-T reductions/weights are not supplied by these supplements. No diagnostic coefficients replace published records. Independent equation and partial-data checks: [Fei 2016 audit](literature-reproductions/fei-2016-iron.md). |
| [Fortes (2019)](https://doi.org/10.5286/raltr.2019002) | `lead_fcc_fortes_2019_bm4_1` | The published pressure surface is executable and three exact Kuznetsov fcc transition P-V-T anchors are bundled, but the compiled coefficient fit cannot be independently reproduced. The full 295-788 K Kuznetsov table was supplied privately to Fortes, while the exhaustive source-row selection, pressure-scale treatment, residual coordinate, weights, and covariance procedure are not published. See the [dedicated Fortes audit](literature-reproductions/fortes-2019-fcc-pb.md). |
| [Fratanduono et al. (2020)](https://doi.org/10.1103/physrevlett.124.015701) | `copper_fratanduono_2020_vinet3_298k` | Table S1 contains reduced-isentrope observations, not 298 K isothermal rows. No numerical 298 K fit dataset, weights, coefficient covariance, or confidence level for the Table I coefficient errors is published in the inspected article and supplement. The upper/lower isotherm rows describe separate envelope fits, not coefficient errors or independent 298 K observations. A refit of the published 298 K EOS is not possible with the current information. Fratanduono explicitly describes the Gruneisen prescription for reducing measured stress to the principal isentrope, but does not explicitly specify the Debye isentrope-to-298 K calculation used in our diagnostic. Applying Kraus (2016) Eq. (16), its Debye caloric model, and theta0=343.5 K is our inference, not a confirmed reproduction of the 2020 reduction. The 53 candidate points also use an unconfirmed graphical Hugoniot input and omit 46 higher-compression rows. Their 1.562 GPa RMS agreement with the published curve does not establish recovery of the original data, coefficient parity, or a superior EOS. |
| [Funamori et al. (1998)](https://doi.org/10.1029/98jb01575) | `mgal2o4_cafe2o4_funamori_1998_bm2_1`, `mgal2o4_cati2o4_funamori_1998_bm2_1` | The source construction is not a regression: recovered V0 is held fixed, K0-prime=4 is assumed, and the only compressed observation determines K0 algebraically. The article has no supplement, and the audit found no associated repository series; the complete reported endpoint evidence is bundled, but it leaves zero independent residual degrees of freedom. |
| [Ghosh and Karki (2016)](https://doi.org/10.1038/srep37269) | `mgo_liquid_ghosh_karki_2016_3000k_bm3_1` | The source plots but does not tabulate the pure-liquid P-V simulation states; no graphical pseudo-precision was introduced. |
| [Gong et al. (2004)](https://doi.org/10.1029/2003gl019132) | `mg092fe008sio3_bridgmanite_gong_2004_adiabatic_bm3` | The tabulated P-density observations are Hugoniot states, whereas this BM3 is a shock-reduced reference isentrope. Directly fitting the Hugoniot states to this isentrope is not a source-EOS reproduction. The thermal reduction inputs are not recoverable from this table; retain the shock observations without an invalid isentropic regression. |
| [Grimsditch et al. (1986)](https://doi.org/10.1103/physrevb.33.7192) | `argon_fcc_grimsditch_1986_density_polynomial` | Approximate internal consistency is reproduced with equal weighting on 74 derived-density rows, excluding source row 98 only in the sensitivity check. All 75 solid rows and original coefficients remain preserved. This does not reproduce the original X-ray regression, whose independent observations are unavailable. |
| [Guigue et al. (2020)](https://doi.org/10.1063/1.5138697) | `palladium_guigue_2020_vinet_1` | The underlying pure-Pd observations are plotted but not tabulated in the accessible primary article; no numerical refit is claimed. |
| [Hama and Suito (1996)](https://doi.org/10.1088/0953-8984/8/1/008) | `mgo_hama_suito_1996_qsm_static_vinet` | The theoretical comparison curves are plotted but no pressure-volume calculation table is published; validation uses the exact printed equation and coefficients without inventing pseudo-observations. |
| [Hamahata et al. (2000)](https://doi.org/10.2465/jmps.95.236) | `bridgmanite_hamahata_2000_md_300k_bm3` | The complete fit coefficients are printed; the simulated 300 K volumes are plotted but not tabulated, so no pseudo-observations were digitized. |
| [Holland et al. (2013)](https://doi.org/10.1093/petrology/egt035) | `al2o3_perovskite_holland_2013_apv_modified_tait`, `bridgmanite_holland_2013_mpv_modified_tait`, `ca_perovskite_holland_2013_cpv_modified_tait`, `feo_holland_2013_fper_modified_tait`, `fesio3_bridgmanite_holland_2013_fpv_modified_tait`, `mgo_holland_2013_per_modified_tait`, `sio2_stv_andr_holland_2013_stv_modified_tait` | The official tc-ds62 apv block provides all four coefficients. The official tc-ds62 mpv block provides V0, K0, K0', and K0'' without model-family conversion. The official tc-ds62 cpv block provides all four coefficients. The official tc-ds62 fper block provides all four coefficients. The official tc-ds62 fpv block provides all four coefficients. The official tc-ds62 per block provides all four coefficients. The official tc-ds62 stv block provides all four coefficients. |
| [Holmes et al. (1989)](https://doi.org/10.1063/1.344177) | `platinum_holmes_1989_vinet_1` | Equation (11) and Table IV make the published 300 K Vinet curve exactly reconstructable, but the source does not tabulate its LMTO E0(V), P0(V), density-of-states, or 300 K fit grid. The bundled Table III rows are shock-Hugoniot qualification experiments and must not be fitted as a 300 K isotherm; the source-derived equation checkpoints are circular fit inputs. The underlying theoretical regression therefore remains not independently refittable. |
| [Ismailova et al. (2016)](https://doi.org/10.1126/sciadv.1600427) | `fe088sio3_bridgmanite_ismailova_2016_300k_bm2` | Supplementary Table S2 bundles only four selected crystallographic states, while Figure 3A plots substantially more compression and decompression markers for the published BM2 fit. The source gives no complete row list, inclusion/exclusion flags, regression objective, numerical weights, or row-wise Ne calibrant volumes. The four exact rows are checkpoint data, not a defensible reconstruction of the source fit input. |
| [Karki and Crain (1998)](https://doi.org/10.1029/98gl51952) | `ca_perovskite_karki_crain_1998_static_bm3` | The source reports the complete EOS coefficients and plotted calculated curves but no reusable energy-volume table or fit covariance. |
| [Karki and Wentzcovitch (2002)](https://doi.org/10.1029/2001jb000702) | `akimotoite_karki_2002_1000k_bm4_3`, `akimotoite_karki_2002_2000k_bm4_4`, `akimotoite_karki_2002_300k_bm4_2`, `akimotoite_karki_2002_static_bm4_1` | The fitted coefficients and plotted curve are published, but the numerical free-energy-volume grid is unavailable. The fitted coefficients and curve are published, but the numerical free-energy-volume grid is unavailable. Complete BM4 coefficients are tabulated, but the underlying free-energy-volume grid is shown only graphically and is not deposited. |
| [Karki et al. (1997)](https://doi.org/10.2138/am-1997-1-207) | `mgo_karki_1997_lda_static_bm3`, `mgo_karki_1997_lda_static_bm4` | The calculated states are plotted but not tabulated; no pseudo-observations were constructed. The calculated states are plotted in Figure 1 but not tabulated; validation therefore checks the published equation, coefficients, derivative identities, and inverse curve rather than inventing row-level data. |
| [Kawai and Tsuchiya (2014)](https://doi.org/10.1002/2013jb010905) | `ca_perovskite_kawai_2014_vinet_mgd_3` | The publisher page exposes no supporting-information or data file, and the article plots but does not tabulate the underlying FPMD P-V-T stress averages. A direct refit is therefore impossible. All 60 printed Table 1 fitted-isotherm benchmark states are bundled separately for numerical reproduction; they are model values, not primary observations. |
| [Kiefer et al. (2002)](https://doi.org/10.1029/2002gl014683) | `bridgmanite_kiefer_2002_gga_bm3`, `mg075fe025sio3_bridgmanite_kiefer_2002_gga_bm3` | Complete coefficients are printed, but the underlying energy-volume grid is not tabulated. |
| [Kuznetsov et al. (2002)](https://doi.org/10.1016/s0038-1098(02)00112-6) | `lead_fcc_kuznetsov_2002_bm3_2`, `lead_hcp_kuznetsov_2002_bm3_3` | The three bundled Table 1 rows are rounded fcc states at the phase transition, not the complete P-V-T observations used to fit the source's nine-coefficient thermal BM3 surface. The full numerical dataset, row selection, residual coordinate, weights, and covariance procedure are not published. See the [dedicated Fortes/Kuznetsov audit](literature-reproductions/fortes-2019-fcc-pb.md). The bundled Figure 3 coordinates are plot-digitized room-temperature and source-reduced markers, not the complete original P-V-T observations used to fit the nine-coefficient hcp thermal BM3 surface. The original rows, residual coordinate, weights, and covariance procedure are not published. See the [dedicated Fortes/Kuznetsov audit](literature-reproductions/fortes-2019-fcc-pb.md). |
| [Lee and Wan (2008)](https://doi.org/10.1103/physrevb.78.224103) | `mgo_lee_wan_2008_gga_static_bm3`, `mgo_lee_wan_2008_lda_static_bm3` | The exact BM3 coefficients and plotted curves are published, but the underlying pressure-volume calculation table and fitting weights are not. |
| [Leonov et al. (2017)](https://doi.org/10.1103/physrevb.96.075136) | `feo_leonov_2017_hs_bm3_1`, `mg0125fe0875o_leonov_2017_hs_bm3_1`, `mg025fe075o_leonov_2017_hs_bm3_1`, `mg0375fe0625o_leonov_2017_hs_bm3_1`, `mg05fe05o_leonov_2017_hs_bm3_1`, `mg0625fe0375o_leonov_2017_hs_bm3_1`, `mg075fe025o_leonov_2017_hs_bm3_1`, `mg0875fe0125o_leonov_2017_hs_bm3_1` | Independent equation checkpoints verify transcription without claiming a refit. Coefficients and plotted energy-volume curves are published, but the numerical grid is not deposited; independent equation checkpoints verify transcription without claiming a refit. Independent checkpoints only; no grid deposited. |
| [Li and Zeng (2009)](https://doi.org/10.1142/s0129183109014242) | `bridgmanite_li_zeng_2009_gga_bm3`, `bridgmanite_li_zeng_2009_gga_natural_strain3`, `bridgmanite_li_zeng_2009_gga_vinet`, `mgsio3_post_perovskite_li_zeng_2009_gga_bm3`, `mgsio3_post_perovskite_li_zeng_2009_gga_natural_strain3`, `mgsio3_post_perovskite_li_zeng_2009_gga_vinet` | Figure 1 plots E(V), but the individual energy grid is not tabulated. |
| [Liu et al. (2007)](https://doi.org/10.1088/0953-8984/19/24/246103) | `ca_perovskite_liu_2007_lda_static_bm3` | The source plots its calculated EOS but does not tabulate the energy-volume grid. |
| [Liu et al. (2010)](https://doi.org/10.1142/s0217984910022391) | `mgsio3_post_perovskite_liu_2010_lda_static_bm3` | Figure 1 plots the EOS, but the underlying calculated E-V points and regression covariance are not tabulated; validation uses the exact printed equation and coefficients. |
| [Liu et al. (2011)](https://doi.org/10.1088/1674-0068/24/06/703-710) | `bridgmanite_liu_2011_gga_static_bm3` | The calculated 0-150 GPa volume series is plotted in Figure 1 but not tabulated; Table I provides the complete fitted coefficients. |
| [Luo et al. (2023)](https://doi.org/10.1103/physrevb.107.134116) | `mgo_b1_luo_2023_vinet_thermal_5` | A 12-residual primary-row sensitivity fit is executable, but it is not the source global refit: Kono's exact velocity-density regressions, the selected upstream shock/PVT rows, temperature/density error propagation, cross-observable normalization, and covariance are still unavailable. Tables II-III are excluded because they are derived EOS output. |
| [Maltby et al. (2024)](https://doi.org/10.1063/5.0237497) | `argon_fcc_maltby_2024_published` | Published coefficients are available, but the Table 8 calculation is not reproduced. No complete row-level global fitting dataset and weighting recipe is registered; the separate diagnostic refit is not an original-fit reproduction. |
| [Marcondes et al. (2020)](https://doi.org/10.1103/physrevb.102.104112) | `mg09375fe00625o_marcondes_2020_11nn_hs_bm3_1`, `mg09375fe00625o_marcondes_2020_11nn_ls_bm3_2`, `mg09375fe00625o_marcondes_2020_11nn_ms_bm3_3`, `mg09375fe00625o_marcondes_2020_2nn_hs_bm3_4`, `mg09375fe00625o_marcondes_2020_2nn_ls_bm3_5`, `mg09375fe00625o_marcondes_2020_2nn_ms_bm3_6`, `mg096875fe003125o_marcondes_2020_hs_bm3_1`, `mg096875fe003125o_marcondes_2020_ls_bm3_2` | The source publishes complete coefficients but no numerical energy-volume grid; independent BM3 checkpoints verify every stored curve. |
| [Marquardt et al. (2009)](https://doi.org/10.1016/j.epsl.2009.08.017) | `mg090fe010o_marquardt_2009b_hs_bm3` | EPSL Table 2 supplies the P-V observations, but the published HS fit also uses a room-pressure Brillouin constraint whose weighting is unspecified. Only the 14 rows below 45 GPa belong to this fit. The separate script scripts/reproduce_marquardt_2009_epsl.py performs a P-V-only validation; it cannot reproduce the complete source objective. |
| [Matsui et al. (2009)](https://doi.org/10.1063/1.3054331) | `platinum_matsui_2009_vinet_300k` | Marsh inputs, original Hugoniot/expansion sampling, weights and joint-fit objective remain unavailable. The pressure parameterization is reproduced at source nodes; sub-grid linear interpolation is an implementation choice. |
| [Metsue and Tsuchiya (2012)](https://doi.org/10.1111/j.1365-246x.2012.05511.x) | `bridgmanite_metsue_2012_static_bm3_1`, `mg09375fe00625sio3_bridgmanite_metsue_2012_hs_model1_bm3`, `mg09375fe00625sio3_bridgmanite_metsue_2012_hs_model2_bm3`, `mg09375fe00625sio3_bridgmanite_metsue_2012_hs_model3_bm3`, `mg09375fe00625sio3_bridgmanite_metsue_2012_ls_model1_bm3`, `mg09375fe00625sio3_bridgmanite_metsue_2012_ls_model2_bm3`, `mg09375fe00625sio3_bridgmanite_metsue_2012_ls_model3_bm3` | The coefficients and six calculation pressures are stated; row-wise calculated P-V values are not tabulated. The six calculation pressures and full coefficients are stated; row-wise calculated P-V values are not tabulated. Coefficients and calculation pressures are given; row-wise P-V values are not tabulated. |
| [Mookherjee et al. (2015)](https://doi.org/10.2138/am-2015-5312) | `mgsioh6_365a_phase_mookherjee_2015_gga_bm4_model_crystal_3` | The full four-coefficient BM4 is tabulated and the computed P-V markers are plotted, but the numerical energy-volume grid is not deposited; no false-precision digitization is bundled. |
| [Muñoz and Kunc (1993)](https://doi.org/10.1088/0953-8984/5/33/010) | `indium_nitride_munoz_1993_murnaghan_1` | This is a first-principles study. The calculated E(V) points are plotted but not tabulated; Table 1 contains only the fitted theoretical parameters. |
| [Oganov and Dorogokupets (2003)](https://doi.org/10.1103/physrevb.67.224110) | `mgo_oganov_2003_ecp_large_core_static_bm3`, `mgo_oganov_2003_ecp_small_core_static_bm3`, `mgo_oganov_2003_paw_large_core_static_bm3`, `mgo_oganov_2003_pressure_corrected_0k_bm3`, `mgo_oganov_2003_pressure_corrected_1000k_bm3`, `mgo_oganov_2003_pressure_corrected_2000k_bm3`, `mgo_oganov_2003_pressure_corrected_298k_bm3`, `mgo_oganov_2003_pressure_corrected_3000k_bm3`, `mgo_oganov_2003_pressure_corrected_4000k_bm3` | The complete coefficients are tabulated but the fitted energy-volume grid is not published. No numerical energy-volume grid is published. The coefficients and plotted curve are published; no row-level thermal grid is deposited. No row-level thermal grid is published. Coefficients and curve are published; underlying thermal grid is not. |
| [Ono (2013)](https://doi.org/10.3390/e15104300) | `ca_perovskite_ono_2013_bm3_log_thermal` | The article states that 27 high-temperature AIMD states were fitted but does not tabulate their P-V-T values, fit weights, residual statistic, or covariance. |
| [Ono et al. (2008)](https://doi.org/10.1016/j.epsl.2008.05.017) | `fes_b2_ono_2008_gga_bm3`, `fes_iii_ono_2008_gga_bm3`, `fes_vii_pmmn_ono_2008_gga_bm3`, `troilite_ono_2008_gga_bm3` | The calculated states are neither tabulated nor plotted. Figure 4 draws the fitted curve, which follows the Table 3 coefficients within 0.046 Å³ per FeS; that is not independent data for a refit. The calculated states are neither tabulated nor plotted. Figure 4 draws the fitted curve, which follows the Table 3 coefficients within 0.006 Å³ per FeS; that is not independent data for a refit. The calculated states are neither tabulated nor plotted. Figure 4 draws the fitted curve, which follows the Table 3 coefficients within 0.024 Å³ per FeS; that is not independent data for a refit. |
| [Sagatova et al. (2021)](https://doi.org/10.1134/s0016702921080073) | `breyite_sagatova_2021_gga_300k_vinet`, `ca_perovskite_tetragonal_sagatova_2021_gga_300k_vinet`, `ca_perovskite_tetragonal_sagatova_2021_lda_300k_vinet`, `casio2o5_titanite_sagatova_2021_gga_300k_vinet`, `larnite_sagatova_2021_gga_300k_vinet`, `pseudowollastonite_sagatova_2021_gga_300k_vinet`, `wollastonite_sagatova_2021_gga_300k_vinet` | Relative-volume curves are plotted in Figure 6; calculated P-V points are not tabulated. The 300 and 2000 K P-V curves are plotted in Figure 7, but calculated P-V points are not tabulated. |
| [Sakai et al. (2014)](https://doi.org/10.1016/j.pepi.2013.12.010) | `fe09ni01_hcp_sakai_2014_p2_bm3`, `fe09ni01_hcp_sakai_2014_p2_vinet`, `fe09ni01_hcp_sakai_2014_p3_bm3`, `fe09ni01_hcp_sakai_2014_p3_vinet`, `iron_sakai_2014_p2_bm3`, `iron_sakai_2014_p2_vinet`, `iron_sakai_2014_p3_bm3`, `iron_sakai_2014_p3_vinet`, `nacl_b2_sakai_2014_yokoo_pt_bm3` | Table 2 does not tabulate P2 pressures. Complete scale re-reduction and source g-G V0 regression remain unavailable. Table 2 does not tabulate P3 pressures. Complete scale re-reduction and source g-G V0 regression remain unavailable. Original Sakai (2011a) paired NaCl/Pt calibration observations are not attached to this 2014 paper. Table 2 NaCl values are downstream measurements, not independent P5 calibration constraints. |
| [Sakai et al. (2025)](https://doi.org/10.1038/s43246-025-00792-5) | `copper_sakai_2025_rydberg_stacey_1`, `iron_sakai_2025_rydberg_stacey_1`, `mgo_sakai_2025_rydberg_stacey_1`, `molybdenum_sakai_2025_rydberg_stacey_1`, `nacl_b2_sakai_2025_rydberg_stacey_1`, `platinum_sakai_2025_rydberg_stacey_1`, `rhenium_sakai_2025_rydberg_stacey_1`, `tungsten_sakai_2025_rydberg_stacey_1` | The bundled grid is calculated from the reported coefficients. Raw simultaneous-volume observations exist in Tables S1-S8, but the multi-stage fit also incorporates earlier studies and does not publish one flat pressure-volume regression table or covariance. Conditional measured-pair subset regressions are replayable. The complete source multi-stage regression and uncertainty remain unreproduced; subset coefficient differences do not establish failure of the full published fit. |
| [Sherman (1993)](https://doi.org/10.1029/93jb02175) | `ca_perovskite_sherman_1993_basis_b_static_bm3` | The complete calculated E-V grid and weighting are not tabulated. |
| [Solomatova et al. (2016)](https://doi.org/10.2138/am-2016-5510) | `mg083fe017o_solomatova_2016_hs_bm3_reference_1`, `mg083fe017o_solomatova_2016_ls_bm3_reference_2`, `mgfe60o_solomatova_2016_hs_bm3_reference_1`, `mgfe60o_solomatova_2016_ls_bm3_reference_2` | The primary figure supplies 43 V/V0,HS observations but not the absolute V0,HS normalization, so all six absolute Table 7 coefficients are not independently identifiable. Lin et al. report the 84-102 GPa spectroscopic interval and an approximately 1.6% volume drop at 95 GPa, but no P-V series for this composition; those constraints are not observations. |
| [Sun et al. (2019)](https://doi.org/10.1029/2018gl081421) | `fesio3_liquid_sun_2019_2500k_bm4_1` | Figure 1 resolves state membership exactly: the 40 circles are the liquid states used in the source fit and the six squares are excluded. Supporting Figures S3-S4 contain only high-resolution raster plots, but their regression-line slopes are digitized at nine volumes and reproduce the paper's stated Cv and gamma ranges. The digitized Cv function is close to the published Gaussian; the gamma polynomial remains sensitive to the unavailable source weighting. Subtracting either published or digitized thermal coefficients and freely fitting four BM4 parameters is nearly singular and hits the K0-double-prime audit bound. A stabilized check with V0 and K0-double-prime fixed recovers K0=2.24587 GPa and K0'=23.0422, but the unstable four-parameter sensitivity result must not be reported as a refitted EOS. Exact reproduction still requires the unrounded source values, constraints, weighting, and covariance treatment. |
| [Wittlinger et al. (1997)](https://doi.org/10.1107/s0108768197005739) | `argon_hcp_wittlinger_1997_bm2_1` | NOT REPRODUCED: the available digitization does not establish a source-faithful reproduction of the published fit. Original observations, regression settings and covariance are unavailable; the shared fitted V0 normalization limits independent coefficient recovery. The numerical fits below are diagnostics only. Broad error-bar overlap is not successful reproduction. Comparison uses atomic volume: hcp cell/2 and fcc cell/4. Different phases are compared, not identified. Nine digitized points have large volume errors and share the fitted 78 A^3 normalization; unknown covariance limits coefficient inference. No replacement EOS is promoted from this diagnostic. Original article could not be reopened without institutional access on 2026-09-24; source transcription relies on the existing primary-source audit. |
| [Wu et al. (2013)](https://doi.org/10.7498/aps.62.049101) | `bridgmanite_wu_2013_gga_bm3`, `mg075fe025sio3_bridgmanite_wu_2013_gga_bm3` | Pressure-dependent calculations are plotted, but the numerical P-V grid is not tabulated. |
| [Xiao et al. (2013)](https://doi.org/10.2138/am.2013.4470) | `srsio3_6h_xiao_2013_gga_bm2_1`, `srsio3_cubic_xiao_2013_gga_bm2_2` | Calculated states are plotted but not tabulated; no graphical pseudo-precision was introduced. |
| [Xiao et al. (2025)](https://doi.org/10.1007/s10765-024-03469-2) | `argon_fcc_xiao_2025_helmholtz` | Published parameterization matches the official workbook; the complete global fit remains unreproduced. With equal weights on relative residuals, the best converged nine-parameter 22-volume refit lowers volume RMS from 0.0952% to 0.0322%, but gives a much too low bulk modulus and poorly constrained, bound-dependent parameters. The best converged 27-entry refit gives 0.0603% volume RMS and 0.0818% bulk-modulus RMS, but Cv = -13.88 J/mol/K at 77 K is physically unacceptable. Neither diagnostic replaces the published coefficients. Table 2 weights are published; complete legacy rows and quantitative penalties remain unavailable. Next: recover the remaining multiproperty inputs, then refit with physical constraints and assess parameter stability. [Detailed comparison and scope](literature-reproductions/argon-xiao-2025.md#review-conclusion-2026-09-27). |
| [Yang et al. (2015)](https://doi.org/10.1038/srep17188) | `mg092fe008o_yang_2015_hs_bm3_reference` | No machine-readable P-V table is published. Analytical BM3 checkpoints and inverse-volume round trips independently verify executable transcription of the source coefficients. |
| [Yokoo et al. (2009)](https://doi.org/10.1103/physrevb.80.104114) | `gold_yokoo_2009_bm3_300k`, `gold_yokoo_2009_vinet_300k`, `platinum_yokoo_2009_vinet_300k` | Table II publishes separate 300 K BM3/Vinet fits. Table III is derived full thermal model output, not independent observations. Corrected upstream electronic pressure nodes are recovered. Complete Au shock/ambient selections, numerical electronic energy/DOS, original objective/weights and exact cold/phonon normalization remain unavailable. See [Au audit](literature-reproductions/yokoo-2009-gold.md). Table IV reconstructs the 300 K Vinet fit, but Table V is full-model output and the seven Holmes rows are shock states. Electronic-pressure nodes are recovered and support the separately registered derived PVT reconstruction. Original Pt ambient thermodynamic inputs, complete shock selection, electronic energy, exact author normalization and row-level objective/weights remain unavailable. These cannot be fitted as static 300 K observations. See [Yokoo audit](literature-reproductions/yokoo-2009-platinum.md). |
| [Zhang and Bukowinski (1991)](https://doi.org/10.1103/physrevb.44.2495) | `mgo_b1_zhang_bukowinski_1991_mpib_bm3`, `mgo_b2_zhang_bukowinski_1991_mpib_bm3`, `stishovite_zhang_bukowinski_1991_mpib_bm3` | Calculated states are plotted but not tabulated. |
| [Zhang and Wentzcovitch (2022)](https://doi.org/10.1103/physrevb.106.054103) | `bridgmanite_zhang_wentzcovitch_2022_phq_lda_300k_bm3`, `bridgmanite_zhang_wentzcovitch_2022_phq_pbe_300k_bm3`, `mgsio3_post_perovskite_zhang_wentzcovitch_2022_phq_lda_300k_bm3`, `mgsio3_post_perovskite_zhang_wentzcovitch_2022_phq_pbe_300k_bm3` | Five F(V) states per temperature are described and the curves are plotted, but numerical free-energy rows, weights, residuals, and covariance are not deposited. Five F(V) states per temperature are described and plotted but not numerically deposited. |

## Complete investigated-paper register

This is the exhaustive paper-level index. `Bundled` means numerical primary
rows are stored; `bundled indirect` means source coefficient or derived-output
tables are stored but do not form a common direct-fit observation matrix;
`plot only` means observations were digitized;
`parameterization only` means only the published equation/coefficients can
be checked; `partial reconstruction` means a documented subset of a
larger source objective is executable. Record-level links, fit metrics, and evidence locations are in
the primary-source and refit ledgers.

| Paper | Final disposition | Catalog records | Record-level results | Primary-data form |
|---|---|---:|---|---|
| [A modified Anderson–Grüneisen model for the pressure dependence of thermal expansivity (2019)](https://doi.org/10.1139/cjp-2019-0326) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [Ahrens and Gaffney (1975), Mg-Fe silicate shock interpretation](https://doi.org/10.1111/j.1365-246X.1975.tb06463.x) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [AIP Handbook Cu low-pressure Vinet m=8 refit](https://doi.org/10.1515/zna-2010-1-202) | Reproduced | 1 | 1 parity |  |
| [Akaogi et al. (1996), natural-basalt majoritic garnet](https://doi.org/10.1029/96GL03027) | Direct refit unavailable | 0 | no production record | investigation evidence only |
| [Akber-Knutson et al. (2002)](https://doi.org/10.1029/2001gl013523) | Direct refit unavailable | 4 | 4 direct refit unavailable | 4 parameterization only |
| [Akber-Knutson et al. (2005)](https://doi.org/10.1029/2005gl023192) | Direct refit unavailable | 10 | 10 direct refit unavailable | 10 parameterization only |
| [Akins et al. (2004)](https://doi.org/10.1029/2004gl020237) | Reproduced | 1 | 1 similar | 1 bundled |
| [ANALYSIS OF THERMAL EXPANSIVITY OF SOLIDS UNDER HIGH PRESSURES (2012)](https://doi.org/10.1142/s0217984912501461) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [Anderson and Swenson (1975)](https://doi.org/10.1016/0022-3697(75)90004-9) | Direct refit unavailable | 5 | 5 direct refit unavailable | 5 bundled |
| [Anderson and Zou (1990), MgO thermodynamic functions](https://doi.org/10.1063/1.555873) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [Anderson et al. (1989)](https://doi.org/10.1063/1.342969) | Direct refit unavailable | 1 | 1 direct refit unavailable | 1 bundled indirect |
| [Andrault et al. (2003)](https://doi.org/10.2138/am-2003-2-307) | Reproduced | 1 | 1 parity | 1 bundled |
| [Angel and Jackson (2002)](https://doi.org/10.2138/am-2002-0419) | Reproduced | 1 | 1 parity | 1 plot only/digitized |
| [Angel et al. (1997)](https://doi.org/10.1107/s0021889897000861) | Reproduced | 1 | 1 parity | 1 bundled |
| [Angel et al. (2022)](https://doi.org/10.1007/s00410-022-01918-5) | Partly reproduced | 2 | 1 parity; 1 direct refit unavailable |  |
| [Anzellini et al. (2014)](https://doi.org/10.1063/1.4863300) | Reproduced | 1 | 1 parity | 1 bundled |
| [Anzellini et al. (2019)](https://doi.org/10.1038/s41598-019-51037-8) | Reproduced | 1 | 1 similar | 1 bundled |
| [Anzellini et al. (2019)](https://doi.org/10.1038/s41598-019-51931-1) | Mixed: reproduced and discrepant records | 4 | 1 parity; 2 similar; 1 parity not achieved | 4 bundled |
| [Anzellini et al. (2022)](https://doi.org/10.1038/s41598-022-10523-2) | Reproduced | 1 | 1 parity | 1 bundled |
| [Anzellini et al. (2025)](https://doi.org/10.1038/s43246-025-00963-4) | Reproduced | 1 | 1 parity | 1 bundled |
| [B8 Fe0.94O, Fischer et al. (2011)](https://doi.org/10.1016/j.epsl.2011.02.025) | Reproduced | 2 | 2 parity | 2 bundled |
| [Baty et al. (2024)](https://doi.org/10.1063/5.0179469) | Partly reproduced | 2 | Experimental Pd BM3 fit not reproduced and not recommended; separate 0 K DFT record preserved. Pd automatic default selection is on hold after the separate Frost audit. | 1 bundled; 1 theoretical parameterization only |
| [Bazhanova et al. (2017)](https://doi.org/10.3367/ufne.2017.03.038079) | Partly reproduced | 2 | 1 similar; 1 source reconstruction | 1 plot only/digitized |
| [Bejina et al. (2021)](https://doi.org/10.5194/ejm-33-519-2021) | Reproduced | 1 | 1 parity | 1 bundled |
| [Belmonte (2017)](https://doi.org/10.3390/min7100183) | Reproduced | 1 | 1 similar | 1 bundled |
| [Benedict et al. (2014)](https://doi.org/10.1103/physrevb.89.224109) | Coefficient parity not achieved | 1 | 1 parity not achieved | 1 bundled |
| [Besson et al. (1994)](https://doi.org/10.1103/physrevb.49.12540) | Reproduced | 1 | 1 similar | 1 bundled |
| [Bezacier et al. (2014)](https://doi.org/10.1063/1.4894421) | Reproduced | 2 | 1 parity; 1 similar | 2 bundled |
| [Boffa Ballaran et al. (2007)](https://doi.org/10.2138/am.2007.2715) | Reproduced | 2 | 2 parity | 2 bundled |
| [Braithwaite (2002), high-pressure solid/melt representations](https://doi.org/10.1063/1.1483512) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [Brown et al. (1984)](https://doi.org/10.1029/jb089ib07p06041) | Reproduced | 1 | 1 similar | 1 bundled |
| [Brown et al. (2000)](https://doi.org/10.1063/1.1319320) | Reproduced | 1 | 1 parity | 1 bundled |
| [Bykova et al. (2018)](https://doi.org/10.1038/s41467-018-07265-z) | Partly reproduced | 3 | 2 parity; 1 source reconstruction; Coesite-I/II/III central-coefficient parity is achieved; the author's fit values are reproduced at reported precision using the original files. The recovered 22-row author export contains 21 measured entries plus a derived literature ambient EOS anchor. The pressure-only weights effectively pin V0; volume errors, original EoSFit settings and covariance are not reproduced. The earlier 24-row unweighted failure is preserved as a historical diagnostic. Published coefficients are unchanged. See the [author-file audit](literature-reproductions/bykova-2018-author-fit.md). | 3 bundled |
| [Campbell and Heinz (1991)](https://doi.org/10.1016/0022-3697(91)90181-x) | Reproduced | 1 | 1 parity | 1 bundled |
| [Campbell and Heinz (1993)](https://doi.org/10.1016/0022-3697(93)90106-2) | Reproduced | 1 | 1 parity | 1 bundled |
| [Campbell and Heinz (1994)](https://doi.org/10.1029/94jb00127) | Reproduced | 2 | 2 parity | 2 bundled |
| [Campbell et al. (2009)](https://doi.org/10.1016/j.epsl.2009.07.022) | Mixed: reproduced and discrepant records | 4 | 1 similar; 3 parity not achieved | 4 bundled |
| [Caracas and Cohen (2005), MgSiO3-FeSiO3-Al2O3 pv/ppv chemistry](https://doi.org/10.1029/2005GL023164) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [Caracas et al. (2005)](https://doi.org/10.1029/2004gl022144) | Direct refit unavailable | 4 | 4 direct refit unavailable | 4 theoretical parameterization only |
| [Chantel et al. (2012), bridgmanite acoustic velocities](https://doi.org/10.1029/2012GL053075) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [Chen (2010)](https://doi.org/10.1103/physrevb.81.144110) | Original unreproduced; independent refit available | 2 | 1 parity; 1 direct refit unavailable; DO NOT USE the original-constant reconstruction. Separate Peritheos density refit; [comparison and explanation](#chen-2010-original-constant-reconstruction-and-independent-refit). | 2 digitized |
| [Chen et al. (2018)](https://doi.org/10.2138/am-2018-6087) | Reproduced | 1 | 1 parity | 1 bundled |
| [Chen et al. (2024), stishovite velocities](https://doi.org/10.1029/2023GL107700) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [Chidester et al. (2018)](https://doi.org/10.2138/am-2018-6212) | Reproduced | 2 | 2 parity | 2 bundled |
| [Chidester et al. (2021)](https://doi.org/10.1103/physrevb.104.094107) | Reproduced | 2 | 2 parity | 2 bundled |
| [Chizmeshya et al. (1996)](https://doi.org/10.1029/96gl02624) | Direct refit unavailable | 5 | 5 direct refit unavailable | 5 theoretical parameterization only |
| [Clendenen and Drickamer (1966)](https://doi.org/10.1063/1.1726610) | Coefficient parity not achieved | 1 | 1 parity not achieved | 1 bundled |
| [Cohen and Lin (2014)](https://doi.org/10.1103/physrevb.90.140102) | Direct refit unavailable | 3 | 3 direct refit unavailable |  |
| [Comparative Analysis of Grüneisen Parameters for Selected Geophysical Minerals Using Advanced Equations of State (2024)](https://doi.org/10.69626/sea.2024.0152) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [Compositional constraints on the equation of state and thermal properties of the lower mantle (2001)](https://doi.org/10.1046/j.1365-246x.2001.00437.x) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [Constraints on lower mantle composition and temperature from density and bulk sound velocity profiles (1990)](https://doi.org/10.1029/gl017i008p01153) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [Correa et al. (2008)](https://doi.org/10.1103/physrevb.78.024101) | Coefficient parity not achieved | 1 | 1 parity not achieved | 1 plot only/digitized |
| [Crichton and Ross (2000)](https://doi.org/10.1180/002646100549427) | Reproduced | 1 | 1 parity; Fe-bearing phase E volume EOS successfully recovered: parity within reported uncertainty on all 11 primary rows. Published coefficients are preserved. Largest weighted-refit shift is 0.123 reported error widths; maximum curve difference is about 0.0096 GPa. Exact original workflow availability is separate provenance, not a failed-fit classification. See the [audit, coefficient differences and residual plot](literature-reproductions/phase-e-crichton-ross-2000.md). | 1 bundled |
| [Crichton et al. (2002)](https://doi.org/10.2138/am-2002-2-316) | Reproduced | 1 | 1 parity | 1 bundled |
| [Crichton et al. (2016)](https://doi.org/10.1080/08957959.2015.1123256) | Direct refit unavailable | 1 | 1 direct refit unavailable | 1 plot only/digitized |
| [Criniti et al. (2021)](https://doi.org/10.1029/2020jb020967) | Reproduced | 1 | 1 parity | 1 bundled |
| [Criniti et al. (2023)](https://doi.org/10.2138/am-2022-8559) | Reproduced | 2 | 2 similar | 2 bundled |
| [Cynn and Yoo (1999)](https://doi.org/10.1103/physrevb.59.8526) | Reproduced | 1 | 1 parity | 1 bundled |
| [Daniel et al. (2004)](https://doi.org/10.1029/2004gl020213) | Reproduced | 2 | 2 parity | 2 bundled |
| [data from JCPDS and Levien and Prewitt, 1981](https://msaweb.org/AmMin/AM66/AM66_324.pdf) | Reproduced | 1 | 1 similar | 1 bundled |
| [Datchi et al. (2007)](https://doi.org/10.1103/physrevb.75.214104) | Reproduced | 3 | 2 parity; 1 similar | 2 bundled; 1 plot only/digitized |
| [Deng et al. (2006)](https://doi.org/10.1088/0256-307x/23/8/101) | Direct refit unavailable | 1 | 1 direct refit unavailable | 1 theoretical parameterization only |
| [Dewaele (2019)](https://doi.org/10.3390/min9110684) | Mixed: reproduced and discrepant records | 33 | 29 parity; 2 parity not achieved; 2 direct refit unavailable | 29 bundled; 2 partial primary rows bundled; 2 parameterization only |
| [Dewaele and Torrent (2013)](https://doi.org/10.1103/physrevb.88.064107) | Reproduced | 1 | 1 parity | 1 bundled |
| [Dewaele et al. (2000)](https://doi.org/10.1029/1999jb900364) | Reproduced | 5 | 5 parity | 1 bundled; 4 partial primary rows bundled |
| [Dewaele et al. (2004)](https://doi.org/10.1103/physrevb.70.094112) | Reproduced | 12 | 12 parity | 12 bundled |
| [Dewaele et al. (2005), high-pressure metrology abstract](https://doi.org/10.1107/S0108767305096972) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [Dewaele et al. (2006)](https://doi.org/10.1103/physrevlett.97.215504) | Partly reproduced | 2 | 1 parity; 1 direct refit unavailable | 2 bundled |
| [Dewaele et al. (2008)](https://doi.org/10.1103/physrevb.78.104102) | Reproduced | 13 | 13 parity | 13 bundled |
| [Dewaele et al. (2008)](https://doi.org/10.1103/physrevb.77.094106) | Partly reproduced | 3 | 1 parity; 2 source reconstruction | 3 bundled |
| [Dewaele et al. (2012)](https://doi.org/10.1103/physrevb.85.214105) | Reproduced | 4 | 4 similar | 4 bundled |
| [Dewaele et al. (2015)](https://doi.org/10.1103/physrevb.91.134108) | Reproduced | 2 | 2 parity | 2 bundled |
| [Dewaele et al. (2021)](https://doi.org/10.1038/s41598-021-93995-y) | Reproduced | 1 | 1 similar | 1 bundled |
| [Dobrosavljevic et al. (2019)](https://doi.org/10.3390/min9120762) | Reproduced | 2 | 2 parity | 2 bundled |
| [Dorfman et al. (2012)](https://doi.org/10.1029/2012jb009292) | Coefficient parity not achieved | 6 | 6 parity not achieved | 6 bundled |
| [Dorogokupets and Oganov (2007)](https://doi.org/10.1103/physrevb.75.024115) | Direct refit unavailable | 1 | 1 direct refit unavailable | 1 partial primary rows bundled |
| [Dorogokupets et al. (2015)](https://doi.org/10.1016/j.rgg.2015.01.011) | Coefficient parity not achieved | 3 | 3 parity not achieved | 3 partial reconstruction |
| [Driver et al. (2010)](https://doi.org/10.1073/pnas.0912130107) | Direct refit unavailable | 3 | 3 direct refit unavailable |  |
| [Dubrovinsky et al. (2000)](https://doi.org/10.1103/physrevlett.84.1720) | Direct refit unavailable | 1 | 1 direct refit unavailable |  |
| [Dubrovinsky et al. (2002)](https://doi.org/10.1080/08957950212807) | Reproduced | 1 | 1 parity | 1 plot only/digitized |
| [Duffy and Ahrens (1995)](https://doi.org/10.1029/94jb02065) | Reproduced | 1 | 1 parity | 1 bundled |
| [Duffy et al. (1995)](https://doi.org/10.1103/physrevlett.74.1371) | Reproduced | 1 | 1 parity | 1 plot only/digitized |
| [Effect of Pressure on the Composition of the Lower Mantle End Member Fe x O (1993)](https://doi.org/10.1126/science.259.5091.66) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [Elastic properties of Fe-bearing Akimotoite at mantle conditions: Implications for composition and temperature in lower mantle transition zone (2022)](https://doi.org/10.1016/j.fmre.2021.12.013) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [Equation of State, Phase Stability of (Mg0.92, Fe0.08)SiO3 Perovskite from Shock Wave Study and Its Geophysical Implications (2004)](https://doi.org/10.1063/1.1780510) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [Errandonea et al. (2006)](https://doi.org/10.1103/physrevb.73.092106) | Partly reproduced | 2 | 1 parity; 1 direct refit unavailable | 1 bundled; 1 parameterization only |
| [Exploring the High-Pressure Equation of State in Earth’s Mantle with a Focus on the MgSiO3−MgO System (2025)](https://doi.org/10.15407/mfint.47.06.0601) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [EXTREME COMPRESSION BEHAVIOUR OF SOLIDS BASED ON THE ROY-ROY INVERTED EQUATION OF STATE (2008)](https://doi.org/10.1142/s0217979208038910) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [Farla et al. (2025)](https://doi.org/10.1063/5.0248905) | Reproduced | 3 | 3 parity | 3 bundled |
| [Faust and Knittle (1994), natural chondrodite](https://doi.org/10.1029/94GL01592) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [Fedotenko et al. (2020)](https://doi.org/10.1016/j.jallcom.2020.156179) | Reproduced | 2 | 2 parity; Corrected Fedotenko Pd weighting retains all 14 printed positive-pressure coordinate errors with explicit ambient-datum handling. Both Pd fits achieve conditional coefficient parity; fixed-Kprime=4 has poor data agreement (source pressure RMS 0.934246 GPa; corrected diagnostic reduced chi-square about 25). The constrained curve is not recommended for quantitative use. Published coefficients and observations are unchanged. See the [Fedotenko audit](literature-reproductions/palladium-fedotenko-2020-audit.md). | 2 bundled |
| [Fei and Mao (1993), brucite static and thermal compression](https://doi.org/10.1029/93JB00701) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [Fei et al. (2000)](https://doi.org/10.2138/am-2000-11-1229) | Reproduced | 1 | 1 similar | 1 plot only/digitized |
| [Fei et al. (2004)](https://doi.org/10.1016/j.pepi.2003.09.018) | Mixed: reproduced and discrepant records | 3 | 1 parity; 1 parity not achieved; 1 direct refit unavailable | 3 bundled |
| [Fei et al. (2007)](https://doi.org/10.1073/pnas.0609013104) | Original unreproduced; independent refit available | 7 | 5 parity; 2 parity not achieved; Conditional Au numerical parity reproduces K0-prime/q within printed widths using a staged equal-pressure-weight replay; source weights, exact MgO reduction and error confidence/covariance remain unresolved. See the [Au replay](literature-reproductions/fei-2007-gold.md). The Pt Vinet-MGD equation is independently reproduced, including the printed variable-exponent Debye law. A 78-row joint diagnostic reconstructs the upstream Au pressure reduction but does not recover the published thermal coefficients; source weights and constraints remain unspecified. The complete published Au PVT equation is independently verified, with Figure 1 vector-curve agreement at graphical precision and recovered hot MgO/cold ruby comparisons; see the [Au PVT audit](literature-reproductions/gold-pvt-validation.md). See the [Pt audit](literature-reproductions/fei-2007-platinum.md). | 3 bundled; 4 plot only/digitized |
| [Fei et al. (2007)](https://doi.org/10.1029/2007gl030712) | Mixed: reproduced and discrepant records | 6 | 4 parity; 1 similar; 1 parity not achieved | 6 bundled |
| [Fei et al. (2016)](https://doi.org/10.1002/2016gl069456) | Direct refit unavailable | 3 | 3 direct refit unavailable | 3 bundled |
| [Ferre et al. (2009), dislocations in CaSiO3 perovskite](https://doi.org/10.2138/am.2009.3003) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [Finding the isentropic density of perovskite: Implications for iron concentration in the lower mantle (1997)](https://doi.org/10.1029/96gl03951) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [Finger et al. (1979)](https://hazen.carnegiescience.edu/sites/default/files/043-FH-SiSpinels.pdf) | Reproduced | 1 | 1 parity | 1 bundled |
| [Finger et al. (1981)](https://doi.org/10.1063/1.92597) | Reproduced | 1 | 1 parity | 1 bundled |
| [Finkelstein et al. (2014)](https://doi.org/10.2138/am.2014.4526) | Reproduced | 1 | 1 parity | 1 bundled |
| [Finkelstein et al. (2017)](https://doi.org/10.2138/am-2017-5966) | Reproduced | 2 | 2 parity | 2 bundled |
| [Fiquet et al. (2000)](https://doi.org/10.1029/1999gl008397) | Reproduced | 1 | 1 parity | 1 bundled |
| [Fischer et al. (2014)](https://doi.org/10.1002/2013jb010898) | Reproduced | 9 | 9 parity; Two published B2 FeSi candidates withheld: unresolved thermal normalization; two independent Peritheos refits added; see [source audit](literature-reproductions/fischer-2014-fesi.md). | 9 bundled |
| [Fortes (2019)](https://doi.org/10.5286/raltr.2019002) | Direct refit unavailable | 1 | 1 direct refit unavailable | 1 partial primary rows bundled |
| [Frank et al. (2004)](https://doi.org/10.1016/j.gca.2003.12.007) | Reproduced | 1 | 1 parity | 1 bundled |
| [Fratanduono et al. (2020)](https://doi.org/10.1103/physrevlett.124.015701) | Direct refit unavailable | 1 | 1 direct refit unavailable | 1 parameterization only |
| [Fratanduono et al. (2021)](https://doi.org/10.1126/science.abh0364) | Reproduced | 1 | 1 parity | 1 bundled |
| [Frost et al. (2023)](https://doi.org/10.1063/5.0161038) | Coefficient parity not achieved | 2 | Final-paper protocol recheck: both Pd refits remain numerically similar; the two-width uncertainty comparison fails with absolute-error covariance but passes with residual-scaled covariance. Author objective, ambient treatment, constraints and covariance convention remain unrecovered. Scientific status not_reproduced denotes an unrecovered original fit, not a demonstrated failed author-protocol replay. Quantitative recommendation and Pd automatic default remain on hold pending clarification. The earlier adjusted-volume RMS comparison is corrected in the dedicated Frost audit. | 2 bundled |
| [Fu et al. (2023)](https://doi.org/10.2138/am-2022-8435) | Partly reproduced | 4 | Bridgmanite fits retained; published CaSiO3 thermal parameterization not reproduced and not recommended. Its historical _refit identifier denotes Fu's published coefficients, not the separately attributed Peritheos refit. | 4 bundled |
| [Fu et al. (2024)](https://doi.org/10.2138/am-2023-8969) | Reproduced | 2 | 1 parity; 1 similar | 2 bundled |
| [Fuchizaki (2019), updated MgO melting curve](https://doi.org/10.7566/JPSJ.88.065003) | Direct refit unavailable | 0 | no production record | investigation evidence only |
| [Fujihisa and Takemura (1996)](https://doi.org/10.1103/physrevb.54.5) | Reproduced | 1 | 1 parity | 1 plot only/digitized |
| [Fukui et al. (2003)](https://doi.org/10.1007/s00269-003-0353-z) | Partly reproduced | 3 | Three individual isotherms source-checked; full published thermal EOS not reproduced and not recommended. Unresolved source curves and all independent refits withheld as diagnostic evidence; Full published thermal EOS: parity not achieved, not recommended. Only individually source-checked 300/473/673 K isotherms remain executable. The original 873 K normalization and continuous source reconstruction are unresolved. All seven Peritheos refits are historical diagnostics, withheld from executable selection; numerical replay of those fits is not publication parity or a validated replacement. Further model development is outside this curation task. See the [audit](literature-reproductions/brucite.md). | 3 bundled |
| [Funamori et al. (1996), MgSiO3 perovskite thermoelasticity](https://doi.org/10.1029/95JB03732) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [Funamori et al. (1998)](https://doi.org/10.1029/98jb01575) | Direct refit unavailable | 2 | 2 direct refit unavailable | 2 bundled |
| [Fundamental thermodynamic relations and silicate melting with implications for the constitution of D″ (1990)](https://doi.org/10.1029/jb095ib12p19311) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [Gerward et al. (2005)](https://doi.org/10.1016/j.jallcom.2005.04.008) | Reproduced | 2 | 1 parity; 1 similar | 2 plot only/digitized |
| [Ghosh and Karki (2016)](https://doi.org/10.1038/srep37269) | Direct refit unavailable | 1 | 1 direct refit unavailable | 1 theoretical parameterization only |
| [Gleason et al. (2008)](https://doi.org/10.2138/am.2008.2942) | Mixed: reproduced and discrepant records | 2 | 1 parity; 1 parity not achieved | 2 bundled |
| [Gong et al. (2004)](https://doi.org/10.1029/2003gl019132) | Direct refit unavailable | 1 | 1 direct refit unavailable | 1 bundled |
| [Grimsditch et al. (1986)](https://doi.org/10.1103/physrevb.33.7192) | Direct refit unavailable | 1 | 1 direct refit unavailable | 1 bundled |
| [Guigue et al. (2020)](https://doi.org/10.1063/1.5138697) | Direct refit unavailable | 1 | 1 direct refit unavailable | 1 plot only/digitized |
| [Haavik et al. (2000), defect-clustered wuestite](https://doi.org/10.1039/B006026G) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [Haines et al. (2001)](https://doi.org/10.1088/0953-8984/13/11/303) | Reproduced | 2 | 1 parity; 1 similar | 2 plot only/digitized |
| [Hama and Suito (1996)](https://doi.org/10.1088/0953-8984/8/1/008) | Direct refit unavailable | 1 | 1 direct refit unavailable |  |
| [Hama and Suito (1998), Mg-Fe bridgmanite](https://doi.org/10.1029/97JB03672) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [Hama and Suito (2000), Vinet-Debye mineral parameterizations](https://doi.org/10.2138/am-2000-2-310) | Direct refit unavailable | 0 | no production record | investigation evidence only |
| [Hamahata et al. (2000)](https://doi.org/10.2465/jmps.95.236) | Direct refit unavailable | 1 | 1 direct refit unavailable |  |
| [Hanfland et al. (1989)](https://doi.org/10.1103/physrevb.39.12598) | Reproduced | 1 | 1 parity | 1 plot only/digitized |
| [Hanfland et al. (1999)](https://doi.org/10.1016/s0038-1098(99)00322-1) | Reproduced | 1 | 1 parity | 1 bundled |
| [Hanna et al. (2011)](https://doi.org/10.1063/1.3644969) | Reproduced | 2 | 1 parity; 1 similar | 2 plot only/digitized |
| [Hazen and Finger (1979)](https://msaweb.org/AmMin/AM64/AM64_196.pdf) | Reproduced | 1 | 1 parity | 1 bundled |
| [Hazen and Finger (1981)](https://doi.org/10.1016/0022-3697(81)90074-3) | Reproduced | 2 | 2 similar | 2 bundled |
| [Heinz and Jeanloz (1984)](https://doi.org/10.1103/physrevb.30.6045) | Reproduced | 1 | 1 parity | 1 bundled |
| [Hemley et al. (1989)](https://doi.org/10.1103/physrevb.39.11820) | Reproduced | 1 | 1 parity | 1 bundled |
| [High pressure and high temperature in situ X‐ray observation of MgSiO3 Perovskite under lower mantle conditions (1993)](https://doi.org/10.1029/92gl02960) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [Hirose et al. (2005)](https://doi.org/10.2138/am.2005.1702) | Reproduced | 2 | 1 parity; 1 similar | 2 bundled |
| [Hirose et al. (2008)](https://doi.org/10.1016/j.pepi.2008.03.002) | Original unreproduced; independent refit available | 4 | 4 parity | 4 bundled |
| [Holland et al. (2013)](https://doi.org/10.1093/petrology/egt035) | Direct refit unavailable | 7 | 7 direct refit unavailable |  |
| [Holmes et al. (1989)](https://doi.org/10.1063/1.344177) | Direct refit unavailable | 1 | 1 direct refit unavailable | 1 bundled |
| [Hu et al. (2019)](https://doi.org/10.1029/2019gl084545) | Reproduced | 1 | 1 parity | 1 bundled |
| [Huang et al. (2017)](https://doi.org/10.1038/srep46334) | Source reconstruction | 1 | 1 source reconstruction | 1 plot only/digitized |
| [Inbar and Cohen (1995), MgO thermal properties](https://doi.org/10.1029/95GL01086) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [Indoor seismology by probing the Earth's interior by using sound velocity measurements at high pressures and temperatures (2007)](https://doi.org/10.1073/pnas.0608609104) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [Irifune et al. (2002)](https://doi.org/10.1007/s00269-002-0275-1) | Reproduced | 1 | 1 parity | 1 bundled |
| [Isaak et al. (1990), calculated MgO properties](https://doi.org/10.1029/JB095iB05p07055) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [Ismailova et al. (2016)](https://doi.org/10.1126/sciadv.1600427) | Direct refit unavailable | 1 | 1 direct refit unavailable | 1 partial published table/checkpoints |
| [Ito et al. (2011), Kawai apparatus](https://doi.org/10.4131/jshpreview.21.272) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [Jackson et al. (1990), wuestite elasticity](https://doi.org/10.1029/JB095iB13p21671) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [Jackson et al. (2006), ferropericlase elasticity](https://doi.org/10.1029/2005JB004052) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [Jacobs and Oonk (2000), GGK MgO EOS](https://doi.org/10.1039/A910247G) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [Jacobsen et al. (2002)](https://doi.org/10.1029/2001jb000490) | Reproduced | 3 | 3 parity | 3 bundled |
| [Jacobsen et al. (2005)](https://doi.org/10.1107/s0909049505022326) | Reproduced | 3 | 3 parity | 3 bundled |
| [Jacobsen et al. (2008)](https://doi.org/10.2138/am.2008.2988) | Reproduced | 2 | 2 parity | 2 bundled |
| [Karki and Crain (1998)](https://doi.org/10.1029/98gl51952) | Direct refit unavailable | 1 | 1 direct refit unavailable | 1 theoretical parameterization only |
| [Karki and Stixrude (1999), lower-mantle elastic moduli](https://doi.org/10.1029/1999JB900069) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [Karki and Wentzcovitch (2002)](https://doi.org/10.1029/2001jb000702) | Direct refit unavailable | 4 | 4 direct refit unavailable |  |
| [Karki et al. (1997)](https://doi.org/10.2138/am-1997-1-207) | Direct refit unavailable | 2 | 2 direct refit unavailable |  |
| [Karki et al. (2000), theoretical MgSiO3 akimotoite](https://doi.org/10.2138/am-2000-2-309) | Direct refit unavailable | 0 | no production record | investigation evidence only |
| [Karki et al. (2001), MgSiO3 thermodynamic derivatives](https://doi.org/10.1029/2001GL012910) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [Katsura (2022)](https://doi.org/10.1029/2021jb023562) | Reproduced | 2 | 2 parity; Conditional numerical parity for the three free forsterite coefficients using all 51 reconstructed observations and printed Table 2 error widths. The recommended thermal record is `forsterite_katsura_2022_author_script_bm3_mgd`: full-precision author-script K0-prime=4.21116896988574, gamma0=0.997258584556838, q=2.43854091371459, theta0=760 K; V0=289.58 A3 and K0=127.4 GPa are fixed. The theta0=768 K printed-table alternative is retained. Table errors are comparison widths only for the script vector; script-specific errors and exact bootstrap reproduction remain unavailable. The original 2009 combined fit remains a separate unresolved investigation. See the [source comparison](literature-reproductions/forsterite-katsura-2022-refit-comparison.md). | 2 bundled |
| [Katsura et al. (2004), Mg2SiO4 ringwoodite](https://doi.org/10.1029/2004JB003094) | Withheld: could not reproduce | 0 | no production record | investigation evidence only |
| [Katsura et al. (2009)](https://doi.org/10.1029/2008gl035658) | Reproduced | 2 | 1 parity; 1 similar | 2 bundled |
| [Katsura et al. (2009)](https://doi.org/10.1029/2009gl038107) | Withheld: could not reproduce | 1 | Wadsleyite default on hold and deferred pending pressure-calibration and MGD mapping review; published coefficients and all 85 source rows preserved, no replacement default selected. | 1 bundled |
| [Katsura et al. (2009), forsterite thermal expansion](https://doi.org/10.1016/j.pepi.2008.08.002) | Direct refit unavailable | 0 | no production record | investigation evidence only |
| [Kawai and Tsuchiya (2012)](https://doi.org/10.2138/am.2012.3915) | Reproduced | 2 | 2 similar | 2 plot only/digitized |
| [Kawai and Tsuchiya (2014)](https://doi.org/10.1002/2013jb010905) | Direct refit unavailable | 1 | 1 direct refit unavailable | 1 theoretical parameterization only |
| [Kawai and Tsuchiya (2015), CaSiO3 thermoelasticity](https://doi.org/10.1002/2015GL063446) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [Kholiya et al. (2014), MgO EOS comparison](https://doi.org/10.1155/2014/289353) | Withheld: could not reproduce | 0 | no production record | investigation evidence only |
| [Kiefer et al. (2002)](https://doi.org/10.1029/2002gl014683) | Direct refit unavailable | 2 | 2 direct refit unavailable | 2 theoretical parameterization only |
| [Knittle and Jeanloz (1987)](https://doi.org/10.1126/science.235.4789.668) | Reproduced | 1 | 1 similar | 1 bundled |
| [Knittle and Jeanloz (1991), MgSiO3 perovskite transition and thermal expansion](https://doi.org/10.1126/science.251.4992.410) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [Knorr et al. (2003)](https://doi.org/10.1140/epjb/e2003-00034-6) | Reproduced | 1 | 1 parity | 1 plot only/digitized |
| [Koemets et al. (2023)](https://doi.org/10.3389/fchem.2023.1258389) | Reproduced | 1 | 1 parity | 1 bundled |
| [Komabayashi et al. (2008)](https://doi.org/10.1016/j.epsl.2007.10.036) | Reproduced | 1 | 1 parity | 1 bundled |
| [Kubo et al. (2000)](https://doi.org/10.2183/pjab.76.103) | Reproduced | 2 | 2 parity | 2 bundled |
| [Kubo et al. (2006)](https://doi.org/10.1029/2006gl025686) | Reproduced | 2 | 2 parity | 2 bundled |
| [Kumari and Dass (1990), EOS applied to 50 solids II](https://doi.org/10.1088/0953-8984/2/39/003) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [Kuznetsov et al. (2002)](https://doi.org/10.1016/s0038-1098(02)00112-6) | Direct refit unavailable | 2 | 2 direct refit unavailable | 2 partial primary rows bundled |
| [Lakshtanov et al. (2007), Al-H stishovite elasticity](https://doi.org/10.2138/am.2007.2294) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [Le Godec et al. (2014)](https://doi.org/10.3103/s1063457614010092) | Reproduced | 1 | 1 parity | 1 plot only/digitized |
| [Lee and Wan (2008)](https://doi.org/10.1103/physrevb.78.224103) | Direct refit unavailable | 2 | 2 direct refit unavailable | 2 theoretical parameterization only |
| [Leonov et al. (2017)](https://doi.org/10.1103/physrevb.96.075136) | Direct refit unavailable | 8 | 8 direct refit unavailable |  |
| [Li and Zeng (2009)](https://doi.org/10.1142/s0129183109014242) | Direct refit unavailable | 6 | 6 direct refit unavailable |  |
| [Li et al. (2002)](https://doi.org/10.1007/s00269-001-0224-4) | Reproduced | 1 | 1 parity; Conditional K0/K0-prime parameter parity on all 12 nonambient Table 1 rows with fixed measured V0. Published coefficients/errors and all 14 source rows are preserved. Five graphical source-curve checks pass. Original weights, confidence, covariance and ruby/neon reduction workflow remain unrecovered. See the [Li audit and integration](literature-reproductions/li-2002-fe3c.md). |  |
| [Li et al. (2006)](https://doi.org/10.1029/2005jb004251) | Reproduced | 1 | 1 similar | 1 bundled |
| [Li-and-Zhang-data elastic refit (2010)](https://doi.org/10.1016/j.pnsc.2009.09.002) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [Litasov et al. (2007)](https://doi.org/10.1016/j.pepi.2007.06.003) | Reproduced | 7 | 7 parity | 7 bundled |
| [Litasov et al. (2013)](https://doi.org/10.1016/j.pepi.2013.07.011) | Reproduced | 3 | 2 parity; 1 similar | 3 bundled |
| [Liu (2008), MgO bulk modulus method](https://doi.org/10.1515/zna-2008-1-209) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [Liu (2011), two-parameter MgO EOS analysis](https://doi.org/10.1139/p11-040) | Withheld: could not reproduce | 0 | no production record | investigation evidence only |
| [Liu and Bassett (1973)](https://doi.org/10.1029/jb078i035p08470) | Reproduced | 1 | 1 parity | 1 bundled |
| [Liu et al. (2007)](https://doi.org/10.1088/0953-8984/19/24/246103) | Direct refit unavailable | 1 | 1 direct refit unavailable |  |
| [Liu et al. (2010)](https://doi.org/10.1142/s0217984910022391) | Direct refit unavailable | 1 | 1 direct refit unavailable |  |
| [Liu et al. (2011)](https://doi.org/10.1088/1674-0068/24/06/703-710) | Direct refit unavailable | 1 | 1 direct refit unavailable |  |
| [Lower-mantle MgSiO3 thermoelastic parameter review (1996)](https://doi.org/10.1098/rsta.1996.0053) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [Luo et al. (2023)](https://doi.org/10.1103/physrevb.107.134116) | Direct refit unavailable | 1 | 1 direct refit unavailable | 1 bundled |
| [Lv et al. (2016)](https://doi.org/10.1007/s00269-015-0794-1) | Reproduced | 2 | 2 parity | 2 bundled |
| [Lv et al. (2020)](https://doi.org/10.2138/am-2020-7279) | Reproduced | 2 | 1 parity; 1 similar | 2 bundled |
| [Ma, Sumita and Murakami (2024)](https://doi.org/10.1029/2024jb028819) | Reproduced | 1 | 1 parity; Reproduction covers Ma's final reduced acoustic/Walker inputs and model grids; source weights/covariance and exact original-lattice Walker recalibration remain unresolved. High-temperature coverage is modeled. See the [Ma audit](literature-reproductions/ma-2024-kcl.md). | 1 bundled |
| [Magad-Weiss et al. (2021)](https://doi.org/10.1103/physrevb.103.014101) | Reproduced | 1 | 1 parity | 1 plot only/digitized |
| [Maltby et al. (2024)](https://doi.org/10.1063/5.0237497) | Direct refit unavailable | 1 | 1 direct refit unavailable | 1 parameterization only |
| [Mao et al. (1974)](https://doi.org/10.1029/jb079i008p01165) | Reproduced | 1 | 1 parity | 1 bundled |
| [Mao et al. (1989)](https://doi.org/10.1029/jb094ib12p17889) | Reproduced | 1 | 1 parity | 1 bundled |
| [Mao et al. (1990)](https://doi.org/10.1029/jb095ib13p21737) | Reproduced | 1 | 1 similar | 1 bundled |
| [Mao et al. (1991)](https://doi.org/10.1029/91jb00176) | Reproduced | 3 | 3 parity | 3 bundled |
| [Mao et al. (2011)](https://doi.org/10.1029/2011gl049519) | Reproduced | 3 | 2 parity; 1 similar | 3 plot only/digitized |
| [Mao et al. (2011)](https://doi.org/10.1029/2011gl049915) | Reproduced | 2 | 2 parity |  |
| [Mao et al. (2015)](https://doi.org/10.1002/2015gl064400) | Reproduced | 1 | 1 similar | 1 bundled |
| [Marcondes et al. (2020)](https://doi.org/10.1103/physrevb.102.104112) | Direct refit unavailable | 8 | 8 direct refit unavailable |  |
| [Marquardt et al. (2009)](https://doi.org/10.1016/j.epsl.2009.08.017) | Partly reproduced | 13 | 9 parity; 3 similar; 1 direct refit unavailable |  |
| [Martin et al. (2007)](https://doi.org/10.2138/am.2007.2473) | Reproduced | 1 | 1 parity | 1 bundled |
| [Martinez et al. (1996)](https://doi.org/10.2138/am-1996-5-608) | Reproduced | 1 | 1 parity | 1 bundled |
| [Matsui (1993), molecular dynamics of high-pressure silicates](https://doi.org/10.5940/jcrsj.35.190) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [Matsui (2002), MgSiO3-Al2O3 simulations](https://doi.org/10.2465/jmps.97.13) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [Matsui et al. (1994), MgSiO3 simulations](https://doi.org/10.1029/94GL01370) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [Matsui et al. (2000), MgO pressure standard](https://doi.org/10.2138/am-2000-2-308) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [Matsui et al. (2009)](https://doi.org/10.1063/1.3054331) | Source reconstruction | 2 | 1 direct refit unavailable; 1 source reconstruction; The complete Vinet/integrated-q Debye plus electronic pressure scale is registered using 51 recovered Tsuchiya-Kawamura Pt nodes; the erratum corrects Au only. Linear interpolation is explicitly a numerical implementation choice. All 35 source pressure-grid states agree within 0.0071 GPa. Original shock/expansion sampling, weights and joint-fit objective remain unresolved; equation reconstruction is distinct from author-fit parity. See the [Matsui audit](literature-reproductions/matsui-2009-platinum.md). | 2 bundled |
| [Matsui et al. (2012)](https://doi.org/10.2138/am.2012.3937) | Reproduced | 2 | 1 parity; 1 similar | 2 bundled |
| [McCarthy and Harrison (1994), MgO bulk properties](https://doi.org/10.1103/PhysRevB.49.8574) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [McHardy et al. (2026)](https://doi.org/10.1103/zp3m-kjpc) | Reproduced | 3 | 3 parity | 3 bundled |
| [Meng et al. (1994)](https://doi.org/10.1007/bf00203299) | Reproduced | 1 | 1 parity | 1 bundled |
| [Merkel et al. (2002)](https://doi.org/10.1007/s002690100207) | Reproduced | 1 | 1 parity | 1 bundled |
| [Metsue and Tsuchiya (2012)](https://doi.org/10.1111/j.1365-246x.2012.05511.x) | Direct refit unavailable | 7 | 7 direct refit unavailable |  |
| [MgSiO3 elasticity temperature-derivative study (2004)](https://doi.org/10.1029/2003GL018762) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [MgSiO3 interaction-potential study (2007)](https://doi.org/10.1088/1674-0068/20/05/547-551) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [MgSiO3 molecular-dynamics compression study (2006)](https://doi.org/10.1360/CJCP2006.19(4).311.4) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [Milani et al. (2015)](https://doi.org/10.1016/j.lithos.2015.03.017) | Reproduced | 2 | 2 parity | 2 bundled |
| [Miozzi et al. (2018)](https://doi.org/10.1029/2018je005582) | Reproduced | 2 | 1 parity; 1 similar | 2 bundled |
| [Miozzi et al. (2020)](https://doi.org/10.3390/min10020100) | Original unreproduced; independent refit available | 5 | 2 parity; 3 parity not achieved | 5 bundled |
| [Miyajima et al. (2025), electron diffraction of a dense hydrous magnesium silicate](https://doi.org/10.1029/2025GL115280) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [Mookherjee et al. (2015)](https://doi.org/10.2138/am-2015-5312) | Partly reproduced | 3 | 1 parity; 1 similar; 1 direct refit unavailable |  |
| [Mookherjee et al. (2019)](https://doi.org/10.2138/am-2019-6694) | Reproduced | 2 | 1 parity; 1 similar | 2 bundled |
| [Mookherjee et al. (2019), phase Egg accepted-manuscript alias](https://doi.org/10.2138/am-2018-6694) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [Morard et al. (2018)](https://doi.org/10.2138/am-2018-6405) | Reproduced | 1 | 1 similar |  |
| [Morard et al. (2026)](https://doi.org/10.1103/h4pj-rvxx) | Reproduced | 1 | 1 parity; FeS source record accepted unchanged on parameter agreement within reported uncertainties (maintainer decision, 2026-10-19). Table S1, paired KCl markers, the selected 167-row author input and the reference cold datasets are bundled separately. Author-input staged fit reproduction is classified similar; the residual-range discrepancy is retained separately. Distributed-GUI fits agree with the console; the residual discrepancy is informational. Exact original workflow remains unverified; see the [source audit](literature-reproductions/morard-2026-fes.md). | 1 bundled |
| [Morishima et al. (1994), fixed-pressure CaSiO3 thermal expansion](https://doi.org/10.1029/94GL00844) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [Mosenfelder et al. (2009)](https://doi.org/10.1029/2008jb005900) | Reproduced | 1 | 1 parity | 1 bundled |
| [Muhammad et al. (2024)](https://doi.org/10.1039/d4nr00093e) | Reproduced | 1 | 1 parity | 1 plot only/digitized |
| [Muñoz and Kunc (1993)](https://doi.org/10.1088/0953-8984/5/33/010) | Direct refit unavailable | 1 | 1 direct refit unavailable | 1 theoretical parameterization only |
| [Myhill (2022), anisotropic high-P-T EOS](https://doi.org/10.1093/gji/ggac180) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [Nisr et al. (2017)](https://doi.org/10.1002/2017jb014055) | Reproduced | 3 | 3 parity | 3 bundled |
| [Noguchi et al. (1999)](https://doi.org/10.1016/s0022-3697(98)00296-0) | Reproduced | 2 | 1 parity; 1 similar | 2 bundled |
| [Noguchi et al. (2013)](https://doi.org/10.1007/s00269-012-0549-1) | Reproduced | 1 | 1 parity | 1 bundled |
| [Oganov and Dorogokupets (2003)](https://doi.org/10.1103/physrevb.67.224110) | Partly reproduced | 11 | 2 similar; 9 direct refit unavailable | 2 partial published table/checkpoints; 9 theoretical parameterization only |
| [Ono (2013)](https://doi.org/10.3390/e15104300) | Direct refit unavailable | 1 | 1 direct refit unavailable |  |
| [Ono (2020)](https://doi.org/10.1038/s41598-020-58252-8) | Reproduced | 1 | 1 parity | 1 bundled |
| [Ono and Mibe (2010)](https://doi.org/10.1016/j.pepi.2010.03.008) | Source reconstruction | 1 | 1 source reconstruction | 1 bundled |
| [Ono et al. (2000)](https://doi.org/10.1007/s002690000108) | Coefficient parity not achieved | 2 | 2 parity not achieved | 2 bundled |
| [Ono et al. (2006)](https://doi.org/10.2138/am.2006.2347) | Reproduced | 1 | 1 parity | 1 bundled |
| [Ono et al. (2006)](https://doi.org/10.1007/s00269-006-0068-z) | Reproduced | 1 | 1 parity | 1 bundled |
| [Ono et al. (2006)](https://doi.org/10.2138/am.2006.2118) | Reproduced | 3 | 3 parity | 3 bundled |
| [Ono et al. (2008)](https://doi.org/10.1016/j.epsl.2008.05.017) | Partly reproduced | 6 | 2 similar; 4 direct refit unavailable | 2 plot only/digitized |
| [Pamato et al. (2016), NAL elasticity](https://doi.org/10.1002/2016JB013136) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [Pepin et al. (2014)](https://doi.org/10.1103/physrevlett.113.265504) | Reproduced | 2 | 2 parity | 2 plot only/digitized |
| [Performance of an ab initio equation of state for magnesium oxide (2004)](https://doi.org/10.1088/0953-8984/16/30/006) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [Prescher et al. (2012)](https://doi.org/10.1103/physrevb.85.140402) | Reproduced | 1 | 1 parity; Only the full-range published BM3 is offered in the catalog. Its K0, K0-prime agree at printed precision with the 19-numbered-row conditional replay at fixed, graph-derived V0; the K0 formal error is not reproduced. Published coefficients and errors are unchanged. Retired split fits remain audit evidence. Original V0 constraints, inputs, weighting and confidence convention remain unresolved. See the [integration and comparisons](literature-reproductions/prescher-2012-recovery.md#database-integration-full-range-only). |  |
| [Prescher et al. (2015)](https://doi.org/10.1038/ngeo2370) | Reproduced | 1 | 1 parity | 1 bundled |
| [Pressure Dependence of Interatomic Separation and Thermal Expansivity for Alkali Halides and Periclase (MgO) (2009)](https://doi.org/10.12693/aphyspola.115.709) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [Pressure-Induced Magnetization in FeO: Evidence from Elasticity and Mössbauer Spectroscopy (2004)](https://doi.org/10.1103/physrevlett.93.215502) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [Pressure-volume equation of state of the high-pressureB2phase of NaCl (2002)](https://doi.org/10.1103/physrevb.65.104114) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [Qin et al. (2023)](https://doi.org/10.2138/am-2022-8432) | Reproduced | 2 | 2 parity | 2 bundled |
| [Redfern and Angel (1999)](https://doi.org/10.1007/s004100050471) | Reproduced | 1 | 1 parity | 1 bundled |
| [Redfern et al. (1993)](https://doi.org/10.1029/93gl02507) | Reproduced | 2 | 1 parity; 1 similar | 2 bundled |
| [Refinement of enthalpy measurement of MgSiO3 perovskite and negative pressure‐temperature slopes for Perovskite‐forming reactions (1993)](https://doi.org/10.1029/93gl01265) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [Reichmann et al. (2008), MgO elasticity](https://doi.org/10.2138/am.2008.2717) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [Research progresses on the structure, phase transition and physical properties of MgSiO&amp;lt;sub&amp;gt;3&amp;lt;/sub&amp;gt; under high temperature and high pressure (2025)](https://doi.org/10.3724/j.issn.1007-2802.20240151) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [Reynard et al. (1996)](https://doi.org/10.2138/am-1996-1-206) | Reproduced | 2 | 2 parity | 2 bundled |
| [Richet et al. (1988)](https://doi.org/10.1029/jb093ib12p15279) | Reproduced | 2 | 2 parity | 2 bundled |
| [Richet et al. (1989)](https://doi.org/10.1029/jb094ib03p03037) | Reproduced | 1 | 1 parity | 1 bundled |
| [Ricolleau et al. (2009)](https://doi.org/10.1029/2008gl036759) | Reproduced | 4 | 2 parity; 2 similar | 4 bundled |
| [Rodrigo-Ramon et al. (2024)](https://doi.org/10.1038/s41598-024-78006-0) | Reproduced | 1 | 1 parity | 1 bundled |
| [Ross (1997)](https://doi.org/10.2138/am-1997-7-805) | Reproduced | 1 | 1 parity | 1 bundled |
| [Ross and Angel (1999)](https://doi.org/10.2138/am-1999-0309) | Reproduced | 2 | 2 parity | 2 bundled |
| [Sagatova et al. (2021)](https://doi.org/10.1134/s0016702921080073) | Direct refit unavailable | 7 | 7 direct refit unavailable |  |
| [Sakai et al. (2011)](https://doi.org/10.1063/1.3573393) | Reproduced | 8 | 8 parity | 8 bundled; 8 conditional fixed-V0 refits; source weights and marker averaging unspecified |
| [Sakai et al. (2014)](https://doi.org/10.1016/j.pepi.2013.12.010) | Partly reproduced | 38 | Five Fe-Ni thermal records not recommended: about 7.1 GPa RMS on the P7 hot data versus about 1.1 GPa reported. Separate isotherms retain their source-specific qualifications; Table 8 checkpoints do not resolve the thermal-data discrepancy. | 37 bundled |
| [Sakai et al. (2016)](https://doi.org/10.1038/srep22652) | Reproduced | 1 | 1 parity | 1 bundled |
| [Sakai et al. (2018)](https://doi.org/10.1080/08957959.2018.1448082) | Reproduced | 1 | 1 parity | 1 plot only/digitized |
| [Sakai et al. (2025)](https://doi.org/10.1038/s43246-025-00792-5) | Partly reproduced | 9 | 1 parity; 8 direct refit unavailable | 7 bundled |
| [Sata et al. (2010)](https://doi.org/10.1029/2009jb006975) | Reproduced | 1 | 1 parity | 1 bundled |
| [Sato and Jeanloz (1981)](https://doi.org/10.1029/jb086ib12p11773) | Reproduced | 1 | 1 parity | 1 bundled |
| [Satta et al. (2025), Fe-bearing delta-AlOOH elasticity](https://doi.org/10.1007/s00269-025-01319-7) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [Saxena et al. (1999)](https://doi.org/10.2138/am-1999-0303) | Reproduced | 1 | 1 similar | 1 bundled |
| [Schoelmerich et al. (2020), shock-compressed stishovite](https://doi.org/10.1038/s41598-020-66340-y) | Direct refit unavailable | 0 | no production record | investigation evidence only |
| [Schouwink et al. (2011)](https://doi.org/10.2138/am.2011.3775) | Reproduced | 1 | 1 parity | 1 bundled |
| [Schulze et al. (2018)](https://doi.org/10.2138/am-2018-6562) | Reproduced | 1 | 1 parity | 1 bundled |
| [Scott et al. (2001)](https://doi.org/10.1029/2000gl012606) | Reproduced | 1 | 1 similar; Qualified similarity of 21 digitized observations, not coefficient parity or author-workflow reproduction. The source reports weighted least squares; the reconstruction uses equal pressure weights because plotted errors are incomplete. K0 differs by 8% and K0-prime by 19%; both lie outside their printed source error widths despite broader uncertainty overlap. Published coefficients and observations are unchanged. See the [Fe3C audit](literature-reproductions/cementite.md). | 1 plot only/digitized |
| [Shen and Smith (2026)](https://doi.org/10.1103/fxgq-96sg) | Partly reproduced | 10 | Eight phase fits retain conditional coefficient parity. MgO and NaCl-B2 are not_reproduced and not recommended: the published curves give 1.161 and 0.622 GPa pressure RMS, versus 0.476 and 0.293 GPa for direct fixed-V0 diagnostic refits. Table S1 accounts for all 194 published DAC-2 MgO observations and 131 NaCl-B2 observations (125 above 35 GPa). Exact author fit-input completeness remains unconfirmed: the fitting description identifies this study's data, but data availability mentions other author-held data. See the [source-input audit](literature-reproductions/shen-smith-2026-cu-refits.md). | 10 bundled |
| [Sherman (1993)](https://doi.org/10.1029/93jb02175) | Direct refit unavailable | 1 | 1 direct refit unavailable | 1 parameterization only |
| [Sherman et al. (1993), stishovite and modified-fluorite SiO2](https://doi.org/10.1029/93JB00783) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [Shi et al. (2022)](https://doi.org/10.1029/2021jb023805) | Reproduced | 2 | 1 parity; 1 similar | 2 bundled |
| [Shieh et al. (2000)](https://doi.org/10.1016/s0012-821x(00)00033-9) | Reproduced | 2 | 2 parity | 2 bundled |
| [Shieh et al. (2002), MgSiO3 post-perovskite](https://doi.org/10.1103/PhysRevLett.89.255507) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [Shieh et al. (2006)](https://doi.org/10.1073/pnas.0506811103) | Reproduced | 3 | 3 parity | 3 plot only/digitized |
| [Shim et al. (2000)](https://doi.org/10.1029/2000jb900183) | Reproduced | 1 | 1 similar | 1 bundled |
| [Shim et al. (2000)](https://doi.org/10.1016/s0031-9201(00)00154-0) | Reproduced | 1 | 1 similar | 1 bundled |
| [Shim et al. (2002)](https://doi.org/10.1029/2002gl016148) | Reproduced | 1 | 1 parity |  |
| [Shukla et al. (2016), Fe3+- and Al-bearing bridgmanite](https://doi.org/10.1002/2016GL069332) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [Siersch et al. (2021)](https://doi.org/10.1016/j.pepi.2021.106786) | Reproduced | 1 | 1 parity | 1 bundled |
| [Singh and Singh (2021), alkaline-earth oxide EOS formulation](https://doi.org/10.12693/aphyspola.140.131) | Withheld: could not reproduce | 0 | no production record | investigation evidence only |
| [Sinogeikin and Bass (1999), MgO elasticity](https://doi.org/10.1103/PhysRevB.59.R14141) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [Sinogeikin et al. (2004), MgSiO3 elasticity](https://doi.org/10.1029/2004GL019559) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [Sokolova et al. (2013)](https://doi.org/10.1016/j.rgg.2013.01.005) | Source reconstruction | 11 | 11 source reconstruction | 11 parameterization only |
| [Sokolova et al. (2018), MgO-MgSiO3 spreadsheets](https://doi.org/10.1080/08957959.2018.1465056) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [Sokolova et al. (2021), Ca-silicate EOS](https://doi.org/10.3390/min11030322) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [Solomatova et al. (2016)](https://doi.org/10.2138/am-2016-5510) | Mixed: reproduced and discrepant records | 16 | 5 parity; 5 similar; 2 parity not achieved; 4 direct refit unavailable |  |
| [Somayazulu et al. (2023)](https://doi.org/10.1098/rsta.2022.0331) | Mixed: reproduced and discrepant records | 3 | 1 parity; 1 similar; 1 parity not achieved | 3 bundled |
| [Sound-velocity temperature coefficients of MgSiO3 perovskite (2000)](https://doi.org/10.1088/0256-307X/17/3/022) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [Speziale et al. (2001)](https://doi.org/10.1029/2000jb900318) | Reproduced | 1 | 1 parity | 1 bundled |
| [Speziale et al. (2007)](https://doi.org/10.1029/2006jb004730) | Reproduced | 1 | 1 similar | 1 bundled |
| [Spin crossover and Mott—Hubbard transition under high pressure and high temperature in the low mantle of the Earth (2015)](https://doi.org/10.1088/1742-6596/653/1/012095) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [Stinton et al. (2014)](https://doi.org/10.1103/physrevb.90.134105) | Reproduced | 2 | 2 parity | 2 plot only/digitized |
| [Stixrude et al. (1992), thermoelasticity and mantle stratification](https://doi.org/10.1126/science.257.5073.1099) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [Sueda et al. (2009)](https://doi.org/10.1016/j.pepi.2008.07.046) | Reproduced | 2 | 2 parity | 2 bundled |
| [Sun et al. (2016)](https://doi.org/10.1002/2016jb013062) | Reproduced | 1 | 1 parity | 1 bundled |
| [Sun et al. (2019)](https://doi.org/10.1029/2018gl081421) | Direct refit unavailable | 1 | 1 direct refit unavailable | 1 bundled |
| [Sun et al. (2019)](https://doi.org/10.1029/2019jb017853) | Reproduced | 2 | 2 similar | 2 bundled |
| [Sun et al. (2022)](https://doi.org/10.2138/am-2021-7913) | Reproduced | 1 | 1 parity | 1 bundled |
| [Suzuki (2016)](https://doi.org/10.2465/jmps.160719c) | Reproduced | 1 | 1 parity | 1 bundled |
| [Takahashi et al. (2019)](https://doi.org/10.3390/min9120744) | Reproduced | 2 | 2 parity; Independent source-equation density benchmarks pass at declared printed and graphical precision. Both equal-pressure-weight, all-60-row coefficient reconstructions remain similar, with central-value differences beyond printed source widths. Source weights and exact fit mask are unknown; author-workflow reproduction and experimental accuracy are not established. The two pressure-scale variants describe the same experiment. | 2 bundled |
| [Takemura (2004)](https://doi.org/10.1103/physrevb.70.012101) | Reproduced | 1 | 1 parity | 1 bundled |
| [Takemura and Dewaele (2008)](https://doi.org/10.1103/physrevb.78.104119) | Reproduced | 1 | 1 parity; Conditional numerical K0-prime parity on both ruby coordinates using all 86 observed rows with V0/K0 fixed. Original weights and uncertainty estimation remain unresolved; no exact author-fit claim. See the [dedicated audit](literature-reproductions/takemura-2008-gold.md). | 1 bundled |
| [Takemura and Singh (2006)](https://doi.org/10.1103/physrevb.73.224119) | Reproduced | 1 | 1 parity | 1 bundled |
| [Tange et al. (2009)](https://doi.org/10.1029/2008jb005813) | Reproduced | 1 | 1 similar | 1 bundled |
| [Tange et al. (2012)](https://doi.org/10.1029/2011jb008988) | Reproduced | 2 | 2 parity | 2 bundled |
| [Taniguchi et al. (1995), Ca-silicate calculation models](https://doi.org/10.2465/minerj.17.290) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [Tateno et al. (2019)](https://doi.org/10.2138/am-2019-6779) | Reproduced | 4 | 4 parity | 4 bundled |
| [The effect of temperature on the product of bulk modulus and volume thermal expansion coefficient, and its application to the thermal expansion of MgO and other minerals (2004)](https://doi.org/10.1002/pssb.200302047) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [The sound velocity of wüstite at high pressures: implications for low-velocity anomalies at the base of the lower mantle (2020)](https://doi.org/10.1186/s40645-020-00333-3) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [The texture of the post-perovskite phase controls the characteristics of the D” seismic discontinuity (2025)](https://doi.org/10.1038/s43247-025-02383-1) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [Thermal pressure in MgO and MgSiO 3 perovskite at lower mantle conditions (2000)](https://doi.org/10.2138/am-2000-1013) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [Thermo-chemical and thermo-physical properties of the high-pressure phase anhydrous B (Mg14Si5O24): An ab-initio all-electron investigation (2010)](https://doi.org/10.2138/am.2010.3368) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [Thermodynamic estimation the compressibility of ferropericlase under high pressure (2016)](https://doi.org/10.1063/1.4967779) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [Thermoelasticity of perovskite: An emerging consensus (1994)](https://doi.org/10.1029/94eo01093) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [Thompson and Downs (2008)](https://doi.org/10.2138/am.2008.2684) | Reproduced | 1 | 1 parity | 1 bundled |
| [Thompson et al. (2016)](https://doi.org/10.2138/am-2016-5527) | Reproduced | 2 | 2 parity | 2 bundled |
| [Thompson et al. (2017)](https://doi.org/10.1002/2017jb014168) | Reproduced | 1 | 1 parity | 1 bundled |
| [Thompson et al. (2020)](https://doi.org/10.1016/j.epsl.2020.116080) | Reproduced | 3 | 3 parity | 3 plot only/digitized |
| [Tsuchiya and Kawamura (2001), B1 oxide elasticity](https://doi.org/10.1063/1.1371498) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [Tsuchiya and Mookherjee (2015)](https://doi.org/10.1038/srep15534) | Reproduced | 1 | 1 parity | 1 bundled |
| [Tsuchiya et al. (2004), MgSiO3 phase transition](https://doi.org/10.1016/j.epsl.2004.05.017) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [Tsuchiya et al. (2004), post-perovskite elasticity](https://doi.org/10.1029/2004GL020278) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [Valencia et al. (2022)](https://doi.org/10.2138/am-2021-7268) | Reproduced | 1 | 1 similar | 1 plot only/digitized |
| [Vanpeteghem et al. (2002)](https://doi.org/10.1029/2001gl014224) | Reproduced | 2 | 2 parity | 2 bundled |
| [Vanpeteghem et al. (2006)](https://doi.org/10.1029/2005gl024955) | Reproduced | 1 | 1 parity | 1 bundled |
| [Vijay (2024), generalized Rydberg-Vinet and Stacey thermoelasticity](https://doi.org/10.32908/hthp.v53.1503) | Withheld: could not reproduce | 0 | no production record | investigation evidence only |
| [Vocadlo (1999)](https://doi.org/10.2138/am-1999-1017) | Reproduced | 1 | 1 parity | 1 bundled |
| [Walker et al. (2002)](https://doi.org/10.2138/am-2002-0701) | Reproduced | 2 | 2 similar | 2 bundled |
| [Wang and Weidner (1994)](https://doi.org/10.1029/94gl00976) | Reproduced | 1 | 1 parity | 1 plot only/digitized |
| [Wang et al. (1996)](https://doi.org/10.1029/95jb03254) | Partly reproduced | 5 | 1 rounded source fit reproduced; room-temperature parameters within source errors; pressure-weighted source fits unresolved; independent thermal refit reproduced. See the [dedicated audit](literature-reproductions/wang-1996-casio3.md). | 1 bundled |
| [Wang et al. (2004)](https://doi.org/10.1016/j.pepi.2003.08.007) | Reproduced | 2 | 2 parity | 2 bundled |
| [Wang et al. (2012)](https://doi.org/10.1029/2011jb009100) | Reproduced | 1 | 1 parity | 1 bundled |
| [Wang et al. (2026), KAlSi3O8 liebermannite and K-hollandite II](https://doi.org/10.2138/am-2024-9562) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [Wentzcovitch et al. (1993), MgSiO3 molecular dynamics](https://doi.org/10.1103/PhysRevLett.70.3947) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [Wittlinger et al. (1997)](https://doi.org/10.1107/s0108768197005739) | Direct refit unavailable | 1 | 1 direct refit unavailable | 1 plot only/digitized |
| [Wolf et al. (2015)](https://doi.org/10.1002/2015jb012108) | Reproduced | 2 | 2 parity | 2 bundled |
| [Wu et al. (2013)](https://doi.org/10.7498/aps.62.049101) | Direct refit unavailable | 2 | 2 direct refit unavailable | 2 theoretical parameterization only |
| [Wu et al. (2016), Fe-Al phase D elasticity](https://doi.org/10.1002/2016JB013209) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [Xia et al. (1998), brucite volume thermal EOS](https://doi.org/10.2138/am-1998-0107) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [Xian et al. (2022), rhenium thermal pressure scale](https://doi.org/10.1063/5.0089292) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [Xiao et al. (2013)](https://doi.org/10.2138/am.2013.4470) | Partly reproduced | 3 | 1 similar; 2 direct refit unavailable | 1 bundled |
| [Xiao et al. (2025)](https://doi.org/10.1007/s10765-024-03469-2) | Direct refit unavailable | 1 | 1 direct refit unavailable | 1 bundled |
| [Xu et al. (2020)](https://doi.org/10.1029/2020gl088877) | Reproduced | 1 | 1 parity | 1 bundled |
| [Xu et al. (2024), Al-bearing superhydrous phase B](https://doi.org/10.1029/2023GL107818) | Withheld: could not reproduce | 0 | no production record | investigation evidence only |
| [Yagi et al. (1992)](https://doi.org/10.1016/0031-9201(92)90063-2) | Reproduced | 1 | 1 similar | 1 bundled |
| [Yamazaki et al. (2012)](https://doi.org/10.1029/2012gl053540) | Coefficient parity not achieved | 2 | 2 parity not achieved | 2 bundled |
| [Yang et al. (2015)](https://doi.org/10.1038/srep17188) | Direct refit unavailable | 1 | 1 direct refit unavailable |  |
| [Ye et al. (2017)](https://doi.org/10.1002/2016jb013811) | Reproduced | 3 | 3 parity | 3 bundled |
| [Yokoo et al. (2009)](https://doi.org/10.1103/physrevb.80.104114) | Source reconstruction | 5 | 3 direct refit unavailable; 2 source reconstruction; The published fitted 300 K Au BM3/Vinet and Pt Vinet branches are bundled with density-derived four-atom volume normalizations. Their equations are independently reproduced. The Pt Vinet branch resolves Sakai (2018)'s named reference; paired calibrant observations remain missing. All 168 Pt Table V states and all 162 populated Au Table III states are full-model output, not fitted-isotherm observations. Au liquid markers and blank cells are retained. The Au thermal pressure reconstruction is numerically verified against derived Table III output (156 unmarked states, RMS 0.008923 GPa); its coefficients are not the published parameter set. Both Au and Pt bounded PVT reconstructions are now registered in the library; Pt additionally retains a derived residual-pressure correction and agrees with unmarked Table V states within 0.00594 GPa. These two records are nondefault, explicit-selection diagnostics with scientific validation status not_reproduced; source reconstruction here means numerical table-output verification, not validation of the published analytical PVT EOS. The [pressure-convention audit](literature-reproductions/yokoo-2009-pressure-conventions.md) tests the remaining thermal-increment mismatch without empirical corrections. The Au/Pt PVT investigation was closed for now on 2026-10-09, pending author inputs; the published analytical EOS remains unreproduced. Reopen when the authors' Table III/V pressure code or spreadsheet, or an equivalent complete specification/correction, resolves the discrepancy. Required inputs are the adopted phonon parameters and conventions, electronic-pressure routine and reference conventions, and cold Vc separately from ambient V0 for absolute pressure. Missing electronic energy concerns the original shock/caloric calculation, not bounded pressure evaluation. See the [Au PVT validation](literature-reproductions/gold-pvt-validation.md), [Pt audit](literature-reproductions/yokoo-2009-platinum.md) and [Au audit](literature-reproductions/yokoo-2009-gold.md). | 5 parameterization only |
| [Yu et al. (2024)](https://doi.org/10.1029/2023jb028026) | Reproduced | 1 | 1 similar | 1 bundled |
| [Zha et al. (2004)](https://doi.org/10.1063/1.1765752) | Reproduced | 1 | 1 parity | 1 bundled |
| [Zha, Mao, and Hemley (2000), MgO elasticity pressure scale](https://doi.org/10.1073/pnas.240466697) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [Zhang and Bukowinski (1991)](https://doi.org/10.1103/physrevb.44.2495) | Direct refit unavailable | 3 | 3 direct refit unavailable |  |
| [Zhang and Weidner (1999), Al-enriched silicate perovskite](https://doi.org/10.1126/science.284.5415.782) | Direct refit unavailable | 0 | no production record | investigation evidence only |
| [Zhang and Wentzcovitch (2022)](https://doi.org/10.1103/physrevb.106.054103) | Direct refit unavailable | 4 | 4 direct refit unavailable |  |
| [Zhang et al. (2009), Mg-Fe silicate phase stability](https://doi.org/10.1142/S0217979209053047) | Deferred: incomplete source/model mapping | 0 | no production record | investigation evidence only |
| [Zhang et al. (2025)](https://doi.org/10.3390/cryst15030221) | Reproduced | 3 | 3 parity | 3 bundled; 3 final-input parity, upstream reduction partial |
| [Zhao et al. (1997)](https://doi.org/10.1029/96gl03769) | Reproduced | 1 | 1 parity | 1 bundled |
| [Zhao et al. (1998)](https://doi.org/10.4131/jshpreview.7.25) | Reproduced | 1 | 1 parity | 1 bundled |
| [Zhou et al. (2014)](https://doi.org/10.1016/j.pepi.2013.06.005) | Reproduced | 1 | 1 parity | 1 bundled |
| [Zhu et al. (2020)](https://doi.org/10.1029/2020jb019964) | Reproduced | 3 | 3 parity | 3 bundled |
| [Zhu et al. (2025)](https://doi.org/10.22541/essoar.176236186.65259830/v1) | Reproduced | 3 | 3 parity | 3 bundled |
| [Zhuravlev et al. (2010)](https://doi.org/10.1007/s00269-009-0347-6) | Reproduced | 1 | 1 parity | 1 bundled |

## Withheld alternatives in catalog papers

- [Crichton et al. (2016)](https://doi.org/10.1080/08957959.2015.1123256), BM3 K0_prime fixed at 3.5: Alternative V0, alpha0, alpha1 and dK0/dT not reported; main-fit coefficients cannot be borrowed. [Audit](literature-reproductions/crichton-2016-vanadium.md).
- [Crichton et al. (2016)](https://doi.org/10.1080/08957959.2015.1123256), BM3 K0_prime fixed at 4: Alternative V0, alpha0, alpha1 and dK0/dT not reported; main-fit coefficients cannot be borrowed. [Audit](literature-reproductions/crichton-2016-vanadium.md).
- [Yokoo et al. (2009)](https://doi.org/10.1103/physrevb.80.104114), Source-exact Yokoo (2009) cold-BM3 + phonon + first-principles electronic Au pressure scale: **Closed for now (2026-10-09); awaiting author inputs.** The published analytical PVT remains unreproduced. Separate nondefault table-output diagnostics have status not_reproduced; close output agreement is not source-equation validation. Reopen when author code/spreadsheet for Tables III/V, or an equivalent complete specification/correction, resolves the thermal-pressure mismatch. Required inputs are exact adopted phonon parameters and conventions, the electronic-pressure routine with volume/interpolation/reference conventions, and cold Vc separately from ambient V0 for absolute pressure. Tested last-digit rounding and cold-reference offsets cannot explain the thermal-increment mismatch. Electronic energy, entropy, heat capacity, original fit observations and weights are not PVT evaluation dependencies. [Audit](literature-reproductions/yokoo-2009-pressure-conventions.md#remaining-evidence-needed).
- [Yokoo et al. (2009)](https://doi.org/10.1103/physrevb.80.104114), Complete Yokoo (2009) cold-BM3 + phonon + first-principles electronic Pt pressure scale: **Closed for now (2026-10-09); awaiting author inputs.** The published analytical PVT remains unreproduced. Separate nondefault table-output diagnostics have status not_reproduced; close output agreement is not source-equation validation. Reopen when author code/spreadsheet for Tables III/V, or an equivalent complete specification/correction, resolves the thermal-pressure mismatch. Required inputs are exact adopted phonon parameters and conventions, the electronic-pressure routine with volume/interpolation/reference conventions, and cold Vc separately from ambient V0 for absolute pressure. Tested last-digit rounding and cold-reference offsets cannot explain the thermal-increment mismatch. Electronic energy, entropy, heat capacity, original fit observations and weights are not PVT evaluation dependencies. [Audit](literature-reproductions/yokoo-2009-pressure-conventions.md#remaining-evidence-needed).

## Maintenance

This page is generated by `scripts/generate_paper_investigation_ledger.py`.
Update record-level evidence first, add nonproduction investigations to
`docs/data/nonproduction-paper-investigations.json`, regenerate this page,
and run the generator with `--check` in validation.
