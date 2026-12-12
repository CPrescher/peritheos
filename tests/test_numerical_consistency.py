"""Representative records pass the independent numerical consistency sweep.

``scripts/sweep_numerical_consistency.py`` runs the same checks over the whole
catalog. This test keeps one record per EOS model whose sweep is clean, so a
change that breaks a round trip, a derivative, a thermodynamic identity or
array handling for any model fails here.
"""

import pytest

from scripts.sweep_numerical_consistency import bundled_records, model_name, sweep

REPRESENTATIVE_RECORDS = {
    "AsymptoticPowerLawMieGruneisenDebyeExcess/Vinet": "gold_zhu_2025_pvt",
    "BM2": "argon_hcp_wittlinger_1997_bm2_1",
    "BM2Reference": "coesite_iv_v_bykova_2018_experimental_bm2_reference",
    "BM3": "akimotoite_reynard_1996_bm3_ruby_2",
    "BM4": "akimotoite_karki_2002_static_bm4_1",
    "DebyeAnharmonicHelmholtz/NaturalStrain4": "argon_fcc_xiao_2025_helmholtz",
    "DebyeQuadraticThermalPressure/BM3": "iron_fei_2016_bm3_debye_quadratic",
    "DensityPolynomial3": "argon_fcc_grimsditch_1986_density_polynomial",
    "Dewaele2006/BM3": "fe09ni01_hcp_sakai_2014_type1_thermal",
    "Dewaele2006/SecondOrderMurnaghan": "argon_fcc_finger_1981_murnaghan2_debye",
    "Dewaele2006/Vinet": "argon_fcc_dewaele_2021_vinet_mgd",
    "DorogokupetsOganov2007/Vinet": "platinum_dorogokupets_oganov_2007_vinet_4",
    "DoubleDebyeHelmholtz/Vinet": "diamond_benedict_2014_double_debye_4",
    "DoubleDebyeLogMomentHelmholtz/Vinet": "diamond_correa_2008_dewaele_anchored",
    "HollandPowellThermalPressure/BM3": "iridium_anzellini_2025_bm3_1",
    "LinearThermalPressure/BM3": (
        "ca_perovskite_wang_1996_unweighted_bm3_linear_thermal_refit"
    ),
    "LinearThermalPressure/Vinet": "platinum_holmes_1989_vinet_1",
    "LogVolumeThermalPressure/BM3": "ca_perovskite_ono_2013_bm3_log_thermal",
    "MieGruneisenDebye/BM2": "ca_perovskite_noguchi_2013_bm2_mgd_1",
    "MieGruneisenDebye/BM3": "alumina_shi_2022_bm3_mgd_2",
    "MieGruneisenDebye/Vinet": "boron_nitride_datchi_2007_vinet_mgd_2",
    "ModifiedTait": "al2o3_perovskite_holland_2013_apv_modified_tait",
    "MultiOscillatorGruneisenThermalEOS/Holzapfel": "diamond_sokolova_2013_holzapfel_3",
    "Murnaghan": "coo_clendenen_1966_murnaghan_1",
    "NaturalStrain3": "bridgmanite_li_zeng_2009_gga_natural_strain3",
    "OddInversePower": "argon_fcc_anderson_swenson_1975_4p2k",
    "QCompromiseDebye/BM3": "grossular_angel_2022_bm3_q_compromise_debye",
    "RydbergStacey": "akimotoite_dorogokupets_2015_298k_rydberg_stacey",
    "Tange2009Debye/Vinet": "sio2_stv_andr_wang_2012_vinet_mgd_2",
    "ThermalReferenceStateEOS/BM2": "aragonite_martinez_1996_bm2_2",
    "ThermalReferenceStateEOS/BM3": "b4c_somayazulu_2023_berman_2",
    "Vinet": "alpha_quartz_driver_2010_qmc_300k_vinet",
    "Vinet3": "copper_fratanduono_2020_vinet3_298k",
}


@pytest.mark.parametrize("model", sorted(REPRESENTATIVE_RECORDS))
def test_representative_record_passes_the_consistency_sweep(model):
    (record,) = bundled_records(REPRESENTATIVE_RECORDS[model])
    assert model_name(record.eos) == model
    result = sweep([record])
    assert result.findings == []
    # The sweep compared something for this model, not merely nothing.
    assert any(model in models for models in result.largest.values())
