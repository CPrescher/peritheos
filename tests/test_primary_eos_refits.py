import json
from collections import Counter
from pathlib import Path

import pytest

from peritheos import get_eos_record, get_material_document, list_eos_record_documents
from scripts.validate_primary_eos_refits import (
    check_ledger_values,
    shen_cu_pressure_gpa,
    shen_cu_reference_volume_a3,
)
from tests.catalog_state import added_records, expected, record_count

ROOT = Path(__file__).resolve().parents[1]
LEDGER_PATH = ROOT / "docs" / "data" / "primary-eos-refits.json"
MARKDOWN_PATH = ROOT / "docs" / "primary-eos-refits.md"


def load_ledger():
    return json.loads(LEDGER_PATH.read_text(encoding="utf-8"))


def test_ledger_check_tolerates_only_small_calculated_roundoff():
    import copy

    saved = {
        "status": "similar",
        "observations": 14,
        "parameters": [{"published": 118.0, "refit": 117.86417767}],
    }
    current = copy.deepcopy(saved)
    current["parameters"][0]["refit"] += 1e-6
    check_ledger_values(saved, current)
    current["parameters"][0]["published"] += 1e-10
    with pytest.raises(ValueError, match="published"):
        check_ledger_values(saved, current)
    current = copy.deepcopy(saved)
    current["parameters"][0]["refit"] += 0.1
    with pytest.raises(ValueError, match="calculated value"):
        check_ledger_values(saved, current)
    for field, value in [("status", "parity"), ("observations", 15)]:
        current = {**saved, field: value}
        with pytest.raises(ValueError, match=field):
            check_ledger_values(saved, current)


def test_fixed_name_order_does_not_change_values_or_ordered_numerical_arrays():
    check_ledger_values(
        {"fixed_parameters": ["Tr", "beta", "anharmonic_a"]},
        {"fixed_parameters": ["Tr", "anharmonic_a", "beta"]},
    )
    with pytest.raises(ValueError):
        check_ledger_values(
            {"fixed_parameters": ["V0", "K0"]}, {"fixed_parameters": ["V0", "q"]}
        )
    with pytest.raises(ValueError):
        check_ledger_values({"parameters": [1.0, 2.0]}, {"parameters": [2.0, 1.0]})


def test_freshness_check_retains_document_precision_within_numerical_tolerance(
    tmp_path, monkeypatch
):
    import scripts.validate_primary_eos_refits as campaign

    saved = load_ledger()
    current = json.loads(json.dumps(saved))
    row = next(r for r in current["records"] if r.get("parameters"))
    parameter = row["parameters"][0]
    parameter["refit"] *= 1.000005
    document = campaign.render_markdown(saved)
    assert campaign.render_markdown(current) != document
    numerical = tmp_path / "ledger.json"
    markdown = tmp_path / "ledger.md"
    numerical.write_bytes(json.dumps(saved).encode("utf-8"))
    markdown.write_bytes(document.encode("utf-8"))
    monkeypatch.setattr(campaign, "validate_all", lambda: current)
    monkeypatch.setattr(
        "sys.argv",
        ["validate", "--check", "--json", str(numerical), "--markdown", str(markdown)],
    )
    assert campaign.main() == 0
    assert markdown.read_text(encoding="utf-8") == document


def test_primary_refit_ledger_covers_every_bundled_record_once():
    ledger = load_ledger()
    identifiers = [item["record_identifier"] for item in ledger["records"]]

    assert ledger["format"] == "peritheos.primary-eos-refit-validation"
    assert ledger["format_version"] == 1
    assert len(identifiers) == len(set(identifiers)) == record_count()
    assert set(identifiers) == set(list_eos_record_documents())


def test_primary_refit_summary_and_results_are_internally_consistent():
    ledger = load_ledger()
    statuses = Counter(item["status"] for item in ledger["records"])

    assert ledger["summary"] == {
        "total": record_count(),
        **dict(sorted(statuses.items())),
    }
    assert dict(statuses) == expected()["refit_status"]
    # Rows of the records curated before the catalog revision ledger.
    added = added_records()
    statuses = Counter(
        item["status"]
        for item in ledger["records"]
        if item["record_identifier"] not in added
    )
    assert statuses == {
        "not_refittable": 178,
        "parity": 358,
        "parity_not_achieved": 61,
        "similar": 72,
        "source_reconstruction": 18,
    }
    assert all(
        item.get("reason")
        for item in ledger["records"]
        if item["status"] == "not_refittable"
    )


def test_integrated_additions_keep_source_workflow_and_conditional_results_separate():
    records = {r["record_identifier"]: r for r in load_ledger()["records"]}
    for identifier in ("diopside_thompson_2008_bm3", "diopside_zhao_1998_thermal_bm3"):
        record = records[identifier]
        assert record["status"] == "parity"
        assert record["parity_basis"] == "within_reported_parameter_errors"
        assert record["original_author_workflow_parity"] is False
    thermal = records["diopside_zhao_1998_thermal_bm3"]
    assert thermal["dataset_identifiers"] == ["diopside_zhao_1998_table1_corrected_pvt"]
    assert thermal["original_source_dataset_identifiers"] == [
        "diopside_zhao_1998_table1"
    ]
    for compound in ("rbcl", "rbbr", "rbi"):
        record = records[f"{compound}_b2_farla_2025_bm3_mgd_cscl"]
        assert record["status"] == "parity"
        assert record["original_author_workflow_parity"] is False
        assert record["original_author_coefficient_rounding_parity"] is False
    sakai = records["gold_sakai_2025_rydberg_stacey_1"]
    assert sakai["status"] == "parity"
    assert sakai["observations"] == 210
    assert sakai["full_sequential_calibration_reproduced"] is False
    assert sakai["uncertainty_parity_achieved"] is False
    combined = records["gold_hirose_2008_fei_2004_speziale_2001_bm3_refit"]
    assert combined["parity_basis"] == "registered_peritheos_refit_reproduced"
    assert combined["original_publication_reproduction_status"] == "not_reproduced"


def test_primary_refit_regression_examples_and_documentation_coverage():
    ledger = load_ledger()
    by_identifier = {item["record_identifier"]: item for item in ledger["records"]}
    markdown = MARKDOWN_PATH.read_text(encoding="utf-8")

    sakai = by_identifier["rhenium_sakai_2018_yokoo_pt_vinet"]
    assert sakai["status"] == "parity"
    assert sakai["parity_basis"] == "within_reported_parameter_errors"

    correa_composite = by_identifier["diamond_correa_2008_dewaele_anchored"]
    benedict_composite = by_identifier["diamond_benedict_2014_dewaele_anchored"]
    assert (
        correa_composite["status"]
        == benedict_composite["status"]
        == ("source_reconstruction")
    )
    assert correa_composite["composite_coefficient_optimization_performed"] is False
    assert benedict_composite["composite_coefficient_optimization_performed"] is False
    assert correa_composite["anchor_refit"]["status"] == "parity"
    assert benedict_composite["anchor_refit"]["status"] == "parity"
    assert correa_composite["thermal_model_validation"]["observations"] == 57
    assert benedict_composite["thermal_model_validation"]["observations"] == 96
    assert (
        correa_composite["complete_composite_identity"][
            "max_abs_composition_pressure_error_gpa"
        ]
        < 2.0e-12
    )
    assert "## Composite reconstructions" in markdown

    luo = by_identifier["mgo_b1_luo_2023_vinet_thermal_5"]
    assert luo["status"] == "not_refittable"
    assert luo["dataset_identifiers"] == [
        "mgo_luo_2023_table1_shock",
        "mgo_li_2006_table1_elasticity",
    ]
    assert luo["observations"] == 12
    assert "derived EOS output" in luo["reason"]
    tange = by_identifier["mgo_b1_tange_2009_vinet"]
    assert tange["status"] == "similar"
    assert tange["primary_data_status"] == "bundled"
    assert tange["observations"] == 164
    assert tange["partial_validation"]["scope"] == (
        "partial_validation_not_global_refit"
    )
    assert tange["approximate_validation"]["result"] == "similar"
    assert tange["approximate_validation"]["observations"]["rows_reconstructed"] == 164
    tange_metrics = tange["partial_validation"]["published_coefficient_metrics"]
    assert tange_metrics["lasl_hugoniot_pressure_gpa"]["rmse"] == pytest.approx(
        1.3722854174
    )
    assert tange_metrics["li_2006_adiabatic_bulk_modulus_gpa"]["rmse"] == pytest.approx(
        1.5022244272
    )
    assert all(parameter["similar"] for parameter in tange["parameters"])
    assert "classified as similar, not parity" in tange["qualification"]
    jadeite = by_identifier["naalsi2o6_zhao_1997_bm3_1"]
    assert jadeite["status"] == "parity"
    assert jadeite["parity_basis"] == "within_reported_parameter_errors"
    assert jadeite["observations"] == 31
    assert jadeite["objective"] == "pressure_residuals"
    assert jadeite["absolute_sigma"] is False
    assert jadeite["fixed_parameters"] == ["V0", "K0_prime", "Tr"]
    assert jadeite["free_parameters"] == [
        "rt_eos.K0",
        "alpha0",
        "alpha1",
        "dK_dT",
    ]
    assert [item["refit"] for item in jadeite["parameters"]] == pytest.approx(
        [123.765323309, 2.690777815e-5, 1.412020425e-9, -0.01527449748], rel=5e-6
    )
    assert jadeite["published_rmse_gpa"] == pytest.approx(0.1100101303)
    assert jadeite["rmse_gpa"] == pytest.approx(0.1005779893)
    assert all(
        abs(item["difference"]) <= item["published_error"]
        for item in jadeite["parameters"]
    )
    assert "does not report its EOS residual definition" in jadeite["qualification"]
    li = by_identifier["mgo_li_2006_bm3_absolute_acoustic"]
    assert li["status"] == "similar"
    assert li["fit_kind"] == "acoustic_finite_strain_then_isothermal_conversion"
    assert li["observations"] == 11
    assert li["columns"]["pressure"] is None
    assert li["excluded_derived_columns"] == [
        "adiabatic_bulk_modulus_gpa",
        "shear_modulus_gpa",
        "calculated_absolute_pressure_gpa",
    ]
    assert [item["refit"] for item in li["parameters"]] == pytest.approx(
        [161.18805678, 4.25565253]
    )
    assert [item["refit"] for item in li["acoustic_parameters"]] == pytest.approx(
        [163.51148591, 4.21800240, 129.71748417, 2.43179077]
    )
    assert all(item["within_published_1sigma"] for item in li["acoustic_parameters"])
    assert li["rmse_p_wave_velocity_km_s"] == pytest.approx(0.02164856)
    assert li["rmse_s_wave_velocity_km_s"] == pytest.approx(0.01473844)
    assert "never used as observations" in li["qualification"]
    assert [parameter["refit"] for parameter in luo["parameters"]] == pytest.approx(
        [83.8757019344, 58.0914562018, 6.5792403474], rel=3e-5
    )
    reynard_ruby = by_identifier["akimotoite_reynard_1996_bm3_ruby_2"]
    reynard_ice = by_identifier["akimotoite_reynard_1996_bm3_ice_vii_3"]
    assert reynard_ruby["status"] == reynard_ice["status"] == "parity"
    assert reynard_ruby["observations"] == 16
    assert reynard_ice["observations"] == 14
    assert reynard_ruby["columns"]["pressure"] == "ruby_pressure_gpa"
    assert reynard_ice["columns"]["pressure"] == "ice_vii_pressure_gpa"
    assert reynard_ruby["fixed_parameters"] == reynard_ice["fixed_parameters"] == ["K0"]
    assert [item["refit"] for item in reynard_ruby["parameters"]] == pytest.approx(
        [262.421420404, 6.915511476]
    )
    assert [item["refit"] for item in reynard_ice["parameters"]] == pytest.approx(
        [262.580091892, 5.055863026]
    )
    assert (
        "same 16-row compression/decompression experiment"
        in reynard_ruby["source_notes"]
    )
    assert (
        "experiment also used by the ruby-scale record" in (reynard_ice["source_notes"])
    )
    # "Distinct fit, not a duplicate" is curation wording kept as the original.
    ice_record = get_eos_record("akimotoite_reynard_1996_bm3_ice_vii_3")
    assert "distinct fit" in (dict(ice_record.audit)["superseded_record_text"]["notes"])

    assert by_identifier["aragonite_martinez_1996_bm2_2"]["status"] == "parity"
    chen = by_identifier["ca_perovskite_tetragonal_chen_2018_vinet"]
    assert chen["status"] == "parity"
    assert chen["parity_basis"] == "conditional_combined_error_parameter_agreement"
    assert chen["automatic_status"] == "parity"
    assert chen["observations"] == 7
    assert chen["dataset_identifiers"] == [
        "ca_perovskite_tetragonal_chen_2018_table1_compression"
    ]
    assert chen["columns"] == {
        "pressure": "pressure_pt_ye_gpa",
        "volume": "i4mcm_volume_a3_conventional_cell",
        "temperature": None,
    }
    assert chen["fixed_parameters"] == ["K0_prime"]
    assert [item["refit"] for item in chen["parameters"]] == pytest.approx(
        [185.978098985, 215.291647167]
    )
    assert "residual direction" in chen["qualification"]
    assert "do not define a replacement EOS" in chen["qualification"]
    assert by_identifier["kcl_campbell_1991_bm2_1"]["status"] == "parity"
    phase_egg = by_identifier["phase_egg_mookherjee_2019_bm3_lp_1"]
    assert phase_egg["status"] == "parity"
    assert phase_egg["observations"] == 11
    assert phase_egg["published_rmse_gpa"] == pytest.approx(0.03011320577)
    assert phase_egg["rmse_gpa"] == pytest.approx(0.02339254240)
    assert [item["refit"] for item in phase_egg["parameters"]] == pytest.approx(
        [210.2176007194, 164.8339602796, 7.0813721266]
    )
    assert (
        "cannot reconstruct the source energy-fit protocol"
        in phase_egg["qualification"]
    )
    sun = by_identifier["fesio3_liquid_sun_2019_2500k_bm4_1"]
    assert sun["status"] == "not_refittable"
    assert sun["observations"] == 40
    assert sun["dataset_identifiers"] == [
        "fesio3_liquid_sun_2019_table1_pvt",
        "fesio3_liquid_sun_2019_figures_s3_s4_digitized",
    ]
    assert sun["published_rmse_gpa"] == pytest.approx(0.6409268656)
    assert sun["source_fit_diagnostics"][
        "non_source_unweighted_40_state_thermal_reduction_sensitivity"
    ]["k0_double_prime_lower_audit_bound_hit"]
    assert (
        sun["source_fit_diagnostics"][
            "non_source_unweighted_40_state_thermal_reduction_sensitivity"
        ]["jacobian_condition_number"]
        > 1.0e7
    )
    assert "must not be reported as a refitted EOS" in sun["reason"]
    assert "parameters" not in sun
    assert (
        "gamma(V)*Cv(V)"
        in sun["source_fit_diagnostics"]["pvt_only_structural_nonidentifiability"]
    )
    constrained_sun = sun["source_fit_diagnostics"][
        "non_source_k0_k0_prime_check_with_v0_and_k0_double_prime_fixed"
    ]
    assert constrained_sun["parameters"] == pytest.approx(
        {"K0": 2.2405443, "K0_prime": 23.0040505}
    )
    assert constrained_sun["rmse_gpa"] == pytest.approx(0.59851832)
    assert "not the source regression" in constrained_sun["purpose"]
    walker = by_identifier["kcl_walker_2002_bm3_2"]
    assert walker["status"] == "similar"
    assert walker["free_parameters"] == [
        "rt_eos.K0",
        "rt_eos.K0_prime",
        "alpha_KT",
    ]
    assert [item["refit"] for item in walker["parameters"]] == pytest.approx(
        [23.7753978405, 4.4158737620, 0.002766245688]
    )
    assert walker["stages"][0]["observations"] == 8
    assert walker["stages"][1]["observations"] == 39
    assert "not a simultaneous four-parameter fit" in walker["qualification"]
    simultaneous = walker["simultaneous_fit_diagnostic"]
    simultaneous_parameters = simultaneous["peritheos_four_parameter_refit"]
    assert simultaneous_parameters["rt_eos.V0"] == pytest.approx(55.39232501)
    assert simultaneous_parameters["rt_eos.K0"] == pytest.approx(14.188725516)
    assert simultaneous_parameters["rt_eos.K0_prime"] == pytest.approx(7.156559906)
    assert simultaneous_parameters["alpha_KT"] == pytest.approx(0.002696920764)
    tateno = by_identifier["kcl_b2_tateno_2019_vinet_4"]
    assert tateno["status"] == "parity"
    assert tateno["dataset_identifiers"] == ["kcl_tateno_2019_table_s1_pvt"]
    assert [item["refit"] for item in tateno["parameters"]] == pytest.approx(
        [18.344616371, 5.600955151, 2.295185193, 0.824899722]
    )
    assert "Corrected final-publication reproduction" in tateno["qualification"]
    chidester = by_identifier["kcl_b2_chidester_2021_bm3_5"]
    assert chidester["status"] == "parity"
    assert chidester["observations"] == 278
    assert chidester["dataset_identifiers"] == [
        "kcl_dewaele_2012_table1_compression",
        "kcl_chidester_2021_supplemental_pvt",
    ]
    assert [item["refit"] for item in chidester["parameters"]] == pytest.approx(
        [53.203552571, 23.972141965, 4.557980658, 2.917137053, 0.965242582]
    )
    assert chidester["high_temperature_refit_rmse_gpa"] == pytest.approx(1.581924568)
    assert chidester["source_reported_pressure_rmse_gpa"] == 1.6
    assert "155 new high-temperature rows" in chidester["qualification"]
    assert by_identifier["b4c_somayazulu_2023_bm3_1"]["status"] == (
        "parity_not_achieved"
    )
    assert by_identifier["b4c_somayazulu_2023_berman_refit"]["status"] == ("parity")
    assert by_identifier["gold_shen_2026_vinet_3"]["status"] == "parity"
    noguchi = by_identifier["ca_perovskite_noguchi_2013_bm2_mgd_1"]
    assert noguchi["status"] == "parity"
    assert noguchi["observations"] == 51
    assert noguchi["source_table_sha256"] == (
        "f6e599a617516126b898d320bfec9c836aa0dc6b86c68a395e138d12bbbec38a"
    )
    assert [item["refit"] for item in noguchi["parameters"]] == pytest.approx(
        [46.5004858667, 207.3687833523, 1292.4153082753, 2.7214885828, 1.2646275685]
    )
    assert noguchi["stages"][0]["observations"] == 9
    assert noguchi["stages"][1]["observations"] == 42
    assert by_identifier["ca_perovskite_sun_2016_bm3_3"]["status"] == ("parity")
    assert by_identifier["ca_perovskite_tetragonal_sun_2022_bm3_1"]["status"] == (
        "parity"
    )
    wang_weidner = by_identifier["ca_perovskite_wang_weidner_1994_bm2"]
    assert wang_weidner["status"] == "parity"
    assert wang_weidner["primary_data_status"] == "plot_only"
    assert wang_weidner["observations"] == 4
    assert wang_weidner["dataset_identifiers"] == [
        "ca_perovskite_wang_weidner_1994_figure3_digitized"
    ]
    assert [item["refit"] for item in wang_weidner["parameters"]] == pytest.approx(
        [45.832161459, 279.27071645]
    )
    iridium = by_identifier["iridium_anzellini_2025_bm3_1"]
    assert iridium["status"] == "parity"
    assert iridium["fit_kind"] == "conditional_holland_powell_thermal_pressure"
    assert iridium["complete_combined_fit_status"] == (
        "plot_derived_reconstruction_only"
    )
    assert "Complete plot-scope" in wang_weidner["qualification"]

    sokolova = by_identifier["mgo_sokolova_2013_holzapfel_4"]
    assert sokolova["status"] == "source_reconstruction"
    assert sokolova["marker_count"] == 11
    assert sokolova["global_observations"] == 392
    assert sokolova["independent_eos_refit"] is False
    reconstructed = iridium["plot_derived_combined_fit"]
    assert reconstructed["status"] == (
        "reconstructed_from_vector_figure_not_source_parity"
    )
    assert reconstructed["observations"] == 172
    assert [item["refit"] for item in reconstructed["parameters"]] == pytest.approx(
        [56.626690638, 326.155456485, 5.581046757, 1.829165666e-5]
    )
    assert reconstructed["within_published_one_sigma"] == {
        "rt_eos.V0": True,
        "rt_eos.K0": True,
        "rt_eos.K0_prime": False,
        "alpha0": True,
    }
    coesite = by_identifier["coesite_i_iii_bykova_2018_300k_bm3"]
    assert coesite["status"] == "parity"
    assert coesite["observations"] == 22
    assert coesite["measured_entries"] == 21
    assert coesite["derived_anchor_entries"] == 1
    assert coesite["dataset_identifiers"] == [
        "coesite_i_iii_bykova_2018_author_fit_export"
    ]
    assert [item["refit"] for item in coesite["parameters"]] == pytest.approx(
        [547.2645278326402, 102.72949806087128, 3.024480753153906]
    )
    assert coesite["original_author_workflow_parity"] is False
    assert coesite["historical_diagnostic"]["observations"] == 24
    assert coesite["historical_diagnostic"]["status"] == "parity_not_achieved"
    fu_bm2 = by_identifier["mg088fe010al014si090o3_bridgmanite_fu_2024_bm2_1"]
    fu_bm3 = by_identifier["mg088fe010al014si090o3_bridgmanite_fu_2024_bm3_2"]
    assert fu_bm2["status"] == "similar"
    assert fu_bm3["status"] == "parity"
    nio_isotherm = by_identifier["nickel_oxide_noguchi_1999_bm3_1"]
    assert nio_isotherm["status"] == "similar"
    assert nio_isotherm["fit_kind"] == "shock_to_300k_mie_gruneisen_debye_then_bm3"
    assert nio_isotherm["observations"] == 8
    assert nio_isotherm["calculated_shock_temperature_range_k"] == pytest.approx(
        [338.32401535, 1784.71564289]
    )
    assert [item["refit"] for item in nio_isotherm["parameters"]] == pytest.approx(
        [182.43511205, 4.124651957]
    )
    assert nio_isotherm["rmse_gpa"] == pytest.approx(2.0843189525)
    nio_hugoniot = by_identifier["nickel_oxide_noguchi_1999_linear_hugoniot_2"]
    assert nio_hugoniot["status"] == "parity"
    assert nio_hugoniot["observations"] == 8
    assert nio_hugoniot["rmse_shock_velocity_km_s"] == pytest.approx(0.0556367146096)
    mgo_hugoniot = by_identifier["mgo_b1_duffy_ahrens_1995_hugoniot_5"]
    assert mgo_hugoniot["status"] == "parity"
    assert mgo_hugoniot["observations"] == 4
    assert mgo_hugoniot["dataset_identifiers"] == [
        "mgo_duffy_ahrens_1995_table3_hugoniot"
    ]
    assert mgo_hugoniot["columns"] == {
        "particle_velocity": "particle_velocity_km_s",
        "particle_velocity_sigma": "particle_velocity_standard_deviation_km_s",
        "shock_velocity": "shock_velocity_km_s",
        "shock_velocity_sigma": "shock_velocity_standard_deviation_km_s",
    }
    assert [item["refit"] for item in mgo_hugoniot["parameters"]] == pytest.approx(
        [6.87043987023, 1.23798631265]
    )
    assert mgo_hugoniot["rmse_shock_velocity_km_s"] == pytest.approx(0.01666132694)
    neon_bm3 = by_identifier["neon_fcc_fei_2007_bm3_1"]
    neon_vinet = by_identifier["neon_fcc_fei_2007_vinet_2"]
    assert neon_bm3["status"] == "parity"
    assert neon_vinet["status"] == "parity"
    for neon in (neon_bm3, neon_vinet):
        assert neon["observations"] == 54
        assert set(neon["dataset_identifiers"]) == {
            "neon_fei_2007_figure5_digitized",
            "neon_hemley_1989_table1_fei_recalculated",
            "neon_finger_1981_table1",
            "neon_fei_2007_figure5_1000k_digitized",
        }
        assert neon["fit_kind"] == "diagnostic_joint_pvt"
        assert neon["free_parameters"] == ["K0", "K0_prime", "q"]
        assert neon["observed_temperature_range_k"] == [300.0, 1000.0]
        assert all(p["within_published_error_width"] for p in neon["parameters"])
        assert "source confidence" in neon["parity_basis"]
    hemley = by_identifier["neon_fcc_hemley_1989_bm3_refit"]
    assert hemley["status"] == "parity"
    assert hemley["observations"] == 21
    assert hemley["free_parameters"] == ["K0", "K0_prime"]
    stishovite = by_identifier["sio2_stv_andr_wang_2012_vinet_mgd_2"]
    assert stishovite["status"] == "parity"
    assert stishovite["observations"] == 56
    assert stishovite["objective"] == "errors_in_variables"
    assert stishovite["fixed_parameters"] == ["V0", "Tr", "a", "n"]
    assert [item["refit"] for item in stishovite["parameters"]] == pytest.approx(
        [294.6773736503, 4.8789956491, 1134.709214856, 1.6555196866, 3.0469258011]
    )
    assert all(item["within_combined_2sigma"] for item in stishovite["parameters"])
    mo2c = by_identifier["molybenum_carbide_mo2c_haines_2001_bm3_1"]
    assert mo2c["status"] == "similar"
    assert mo2c["observations"] == 16
    assert mo2c["fixed_parameters"] == ["V0"]
    assert mo2c["free_parameters"] == ["K0", "K0_prime"]
    assert [item["refit"] for item in mo2c["parameters"]] == pytest.approx(
        [325.874185450, 4.909198583]
    )
    assert all(item["within_combined_2sigma"] for item in mo2c["parameters"])
    assert "Corrected source-scope reproduction" in mo2c["qualification"]
    mo2c_refit = by_identifier["molybenum_carbide_mo2c_haines_2001_bm3_refit"]
    assert mo2c_refit["status"] == "parity"
    assert mo2c_refit["observations"] == 16
    assert mo2c_refit["fixed_parameters"] == ["V0"]
    assert mo2c_refit["free_parameters"] == ["K0", "K0_prime"]
    assert [item["refit"] for item in mo2c_refit["parameters"]] == pytest.approx(
        [325.8744132414, 4.9091866068]
    )
    assert "Explicit Peritheos refit record" in mo2c_refit["qualification"]
    palladium = by_identifier["palladium_baty_2024_bm3_1"]
    assert palladium["status"] == "parity_not_achieved"
    assert palladium["observations"] == 78
    assert "dedicated palladium reproduction" in palladium["qualification"]
    palladium_diagnostic = palladium["fit_protocol_diagnostic"]
    assert (
        palladium_diagnostic["source_table_rows_verified_against_official_latex"] == 78
    )
    assert palladium_diagnostic["source_equation"] == (
        "standard third-order Birch-Murnaghan, Equation (1)"
    )
    assert palladium_diagnostic["unweighted_volume_all_rows"][
        "parameters"
    ] == pytest.approx(
        {"V0": 59.470126905, "K0": 178.823784858, "K0_prime": 5.009936202}
    )
    assert palladium_diagnostic["fixed_published_V0_all_rows"][
        "parameters"
    ] == pytest.approx({"V0": 58.88, "K0": 207.476522488, "K0_prime": 4.296362911})
    assert palladium_diagnostic["fixed_published_V0_pressure_at_least_40_gpa"][
        "parameters"
    ] == pytest.approx({"V0": 58.88, "K0": 193.664031670, "K0_prime": 5.024310596})
    assert palladium_diagnostic["upper_bound_errors_in_variables_all_rows"][
        "reduced_chi_square"
    ] == pytest.approx(8.107727533)
    frost_cross_check = palladium_diagnostic["frost_2023_vinet_cross_check"]
    assert frost_cross_check["parameters"] == pytest.approx(
        {"V0": 58.678, "K0": 189.3, "K0_prime": 5.473}
    )
    assert frost_cross_check["pressure_residual_rmse_gpa"] == pytest.approx(2.039354740)
    assert frost_cross_check["observation_minus_curve_volume_atomic_a3"] == (
        pytest.approx(
            {
                "rows_positive": 77,
                "mean": 0.076869666,
                "rmse": 0.093553190,
                "maximum": 0.200033281,
            }
        )
    )
    assert palladium_diagnostic["table_monotonicity"] == pytest.approx(
        {
            "adjacent_volume_increases_after_sorting_by_pressure": 12,
            "largest_increase_a3_conventional_cell": 0.1678738,
        }
    )
    fedotenko_bm3 = by_identifier["palladium_fedotenko_2020_bm3_1"]
    assert fedotenko_bm3["status"] == "parity"
    assert fedotenko_bm3["observations"] == 15
    assert [item["refit"] for item in fedotenko_bm3["parameters"]] == (
        pytest.approx([58.867987839, 157.332722412, 9.906463419])
    )
    fedotenko_bm2 = by_identifier["palladium_fedotenko_2020_bm2_2"]
    assert fedotenko_bm2["status"] == "parity"
    assert fedotenko_bm2["coefficient_comparison_status"] == "parity"
    assert fedotenko_bm2["data_agreement_status"] == "poor"
    assert [item["refit"] for item in fedotenko_bm2["parameters"]] == (
        pytest.approx([202.659286585])
    )
    assert by_identifier["palladium_baty_2024_bm3_dft_2"]["status"] == (
        "not_refittable"
    )
    assert by_identifier["palladium_guigue_2020_vinet_1"]["status"] == (
        "not_refittable"
    )
    frost_vinet = by_identifier["palladium_frost_2023_vinet_1"]
    assert frost_vinet["status"] == "similar"
    assert frost_vinet["reproduction_status"] == "not_reproduced"
    assert frost_vinet["rmse_gpa"] == pytest.approx(0.82532275)
    assert frost_vinet["adjusted_volume_pressure_rmse_gpa"] == pytest.approx(0.27635881)
    assert frost_vinet["observations"] == 93
    assert frost_vinet["dataset_identifiers"] == [
        "palladium_frost_2023_tables_i_iii_compression"
    ]
    assert [item["refit"] for item in frost_vinet["parameters"]] == pytest.approx(
        [58.766517848, 184.190604957, 5.603711668]
    )
    frost_bm3 = by_identifier["palladium_frost_2023_bm3_2"]
    assert frost_bm3["status"] == "similar"
    assert frost_bm3["reproduction_status"] == "not_reproduced"
    assert frost_bm3["rmse_gpa"] == pytest.approx(0.91538047)
    assert frost_bm3["observations"] == 93
    assert frost_bm3["dataset_identifiers"] == [
        "palladium_frost_2023_tables_i_iii_compression"
    ]
    assert [item["refit"] for item in frost_bm3["parameters"]] == pytest.approx(
        [58.684580564, 191.476720898, 5.147381676]
    )
    rbcl = by_identifier["rbcl_b2_campbell_1994_bm3_1"]
    assert rbcl["status"] == "parity"
    assert rbcl["observations"] == 24
    assert rbcl["dataset_identifiers"] == ["rbcl_campbell_1994_table1_compression"]
    assert [item["refit"] for item in rbcl["parameters"]] == pytest.approx(
        [17.8808436600, 5.2381519592]
    )
    cscl = by_identifier["cscl_campbell_1994_bm3_1"]
    assert cscl["status"] == "parity"
    assert cscl["observations"] == 22
    assert cscl["dataset_identifiers"] == [
        "cscl_campbell_1994_table1_compression",
        "cscl_yagi_1978_table1_compression",
    ]
    assert [item["refit"] for item in cscl["parameters"]] == pytest.approx(
        [17.6967334851, 5.2026008383]
    )
    assert "Complete source-data reproduction" in cscl["qualification"]
    dewaele_mgo = by_identifier["mgo_dewaele_2000_bm3_mgd_5"]
    assert dewaele_mgo["status"] == "parity"
    assert dewaele_mgo["observations"] == 41
    assert dewaele_mgo["selection"] == "41 heated Table 2 rows"
    assert dewaele_mgo["free_parameters"] == ["q"]
    assert dewaele_mgo["fixed_parameters"] == [
        "V0",
        "K0",
        "K0_prime",
        "Tr",
        "theta0",
        "gamma0",
        "n",
    ]
    assert dewaele_mgo["parameters"][0]["refit"] == pytest.approx(0.847089125)
    assert (
        "Conditional current-study thermal reproduction"
        in (dewaele_mgo["qualification"])
    )
    phase_egg = by_identifier["phase_egg_schulze_2018_bm3_1"]
    assert phase_egg["status"] == "parity"
    assert phase_egg["observations"] == 15
    assert phase_egg["selection"] == "used_in_published_fit=1"
    assert phase_egg["dataset_identifiers"] == [
        "phase_egg_schulze_2018_table1_compression"
    ]
    assert [item["refit"] for item in phase_egg["parameters"]] == pytest.approx(
        [214.0810595, 152.8459201, 8.597514758]
    )
    assert phase_egg["reduced_chi_square"] == pytest.approx(5.486063469)
    rh2o3 = by_identifier["alumina_rh2o3_ii_shi_2022_bm3_mgd_1"]
    assert rh2o3["status"] == "similar"
    assert rh2o3["observations"] == 75
    assert rh2o3["dataset_identifiers"] == ["alumina_rh2o3_ii_shi_2022_table_s2_pvt"]
    assert rh2o3["fixed_parameters"] == ["K0_prime", "Tr", "q", "n"]
    assert rh2o3["free_parameters"] == [
        "rt_eos.V0",
        "rt_eos.K0",
        "theta0",
        "gamma0",
    ]
    assert [item["refit"] for item in rh2o3["parameters"]] == pytest.approx(
        [167.1940050282, 239.4153140110, 766.2583682877, 1.5502121628], rel=5e-6
    )
    assert rh2o3["published_rmse_gpa"] == pytest.approx(1.1433652954)
    assert rh2o3["rmse_gpa"] == pytest.approx(0.8659771871)
    assert all(item["within_combined_2sigma"] for item in rh2o3["parameters"])
    coo = by_identifier["coo_clendenen_1966_murnaghan_1"]
    assert coo["status"] == "parity_not_achieved"
    tradeoff = coo["coefficient_tradeoff_diagnostic"]
    assert tradeoff["K0_K0_prime_correlation"] == pytest.approx(-0.971026845)
    assert tradeoff["conditional_fits"]["K0_fixed"]["refit_value"] == (
        pytest.approx(3.839109480)
    )
    assert tradeoff["conditional_fits"]["K0_prime_fixed"]["refit_value"] == (
        pytest.approx(189.0898192)
    )
    assert tradeoff["rounding_intervals"]["rows_outside_published_curve"] == 4
    assert tradeoff["rounding_intervals"]["minimum_pressure_gaps_kbar"] == (
        pytest.approx([1.975447794, 4.436419298, 0.633380963, 3.635154586])
    )
    assert tradeoff["published_pair_delta_chi_square"] == pytest.approx(3.561705438)
    assert (
        "insensitive to their individual values when the pair is balanced"
        in (coo["source_notes"])
    )
    goethite = by_identifier["goethite_gleason_2008_bm3_1"]
    assert goethite["status"] == "parity_not_achieved"
    assert goethite["fit_kind"] == "joint_pvt"
    assert goethite["observations"] == 65
    assert goethite["free_parameters"] == [
        "rt_eos.K0",
        "rt_eos.K0_prime",
    ]
    assert [item["refit"] for item in goethite["parameters"]] == pytest.approx(
        [183.337839186, 0.0]
    )
    anomaly = goethite["source_table_anomaly_diagnostic"]
    assert anomaly["depository_row"] == 32
    assert anomaly["published_model_volume_a3"] == pytest.approx(133.105228337)
    assert anomaly["published_model_pressure_residual_gpa"] == pytest.approx(
        16.293430720
    )
    assert anomaly["published_curve_rmse_gpa"] == pytest.approx(
        {"all_65_rows": 2.540000975, "excluding_row_32": 1.550596848}
    )
    clean_goethite = anomaly["refit_sensitivity"][
        "errors_in_variables_excluding_row_32"
    ]
    assert clean_goethite["rt_eos.K0"] == pytest.approx(177.642304461)
    assert clean_goethite["rt_eos.K0_prime"] == pytest.approx(1.541879108)
    # The usage restriction is the record's coded warning, not note text.
    goethite_record = next(
        record
        for record in get_material_document("goethite", format_version=5)["eos_records"]
        if record["identifier"] == "goethite_gleason_2008_bm3_1"
    )
    assert (
        goethite_record["check"]["warning"] == "Not recommended for quantitative use."
    )
    assert goethite["source_notes"] == goethite_record["notes"]
    ice_vi = by_identifier["ice_vi_bezacier_2014_bm2_1"]
    assert ice_vi["status"] == "parity"
    assert ice_vi["observations"] == 30
    assert ice_vi["selection"] == (
        "23 rows at 298.7-300.7 K and seven rows at 340.0-340.7 K"
    )
    assert [item["refit"] for item in ice_vi["parameters"]] == pytest.approx(
        [235.353768434, 14.015825054, 0.000148152628]
    )
    assert "Figure 2 displays" in ice_vi["qualification"]
    all_ice_vi_rows = ice_vi["all_table_rows_diagnostic"]
    assert all_ice_vi_rows["observations"] == 45
    assert all_ice_vi_rows["parameters"]["alpha0"] == pytest.approx(0.000052865775)
    assert all_ice_vi_rows["parameters"]["rt_eos.K0"] == pytest.approx(15.562571244)
    redfern_bm2 = by_identifier["mg0991fe0008mn0001co3_redfern_1993_bm2_1"]
    assert redfern_bm2["status"] == "parity"
    assert redfern_bm2["observations"] == 18
    assert redfern_bm2["fixed_parameters"] == ["V0", "K0_prime"]
    assert redfern_bm2["objective"] == "pressure_residuals"
    assert redfern_bm2["parameters"][0]["refit"] == pytest.approx(142.85474643)
    redfern_bm3 = by_identifier["mg0991fe0008mn0001co3_redfern_1993_bm3_2"]
    assert redfern_bm3["status"] == "similar"
    assert redfern_bm3["observations"] == 9
    assert redfern_bm3["selection"] == "fit_included_bm3=1"
    assert redfern_bm3["fixed_parameters"] == ["V0"]
    assert redfern_bm3["objective"] == "weighted_volume_residuals"
    assert [item["refit"] for item in redfern_bm3["parameters"]] == pytest.approx(
        [150.775580938, 2.724669769]
    )
    explained = [
        item
        for item in ledger["records"]
        if item["status"] in {"similar", "parity_not_achieved", "refit_failed"}
    ]
    reconstructed = [
        item
        for item in ledger["records"]
        if item.get("reconstruction_kind") == "derived_reference_isotherm_composition"
        or item.get("fit_kind") == "sound_velocity_quasi_debye_bounded_partial"
    ]
    assert markdown.count("### `") == len(explained) + len(reconstructed)
    assert all(identifier in markdown for identifier in by_identifier)
    failed = [
        item
        for item in ledger["records"]
        if item["status"] in {"parity_not_achieved", "refit_failed"}
    ]
    for item in failed:
        anchor = f"investigation-{item['record_identifier']}"
        assert markdown.count(f'<a id="{anchor}"></a>') == 1
        assert markdown.count(f"](#{anchor})") >= 2


def test_shen_smith_cu_pressure_reconstruction_and_all_fixed_v0_refits():
    ledger = load_ledger()
    by_identifier = {item["record_identifier"]: item for item in ledger["records"]}
    expected = {
        "fe_shen_2026_vinet_1": ("parity", 42, 162.351481044, 5.345415186),
        "gold_shen_2026_vinet_3": ("parity", 228, 167.641501844, 5.843889939),
        "iron_shen_2026_vinet_2": ("parity", 380, 169.011430224, 5.497551611),
        "mgo_shen_2026_vinet_3": (
            "parity_not_achieved",
            194,
            161.827434484,
            3.953583035,
        ),
        "molybdenum_shen_2026_vinet_1": (
            "parity",
            283,
            260.686918487,
            4.053530585,
        ),
        "nacl_b1_shen_2026_vinet_1": ("parity", 55, 23.474248787, 5.230899183),
        "nacl_b2_shen_2026_vinet_2": (
            "parity_not_achieved",
            125,
            25.447259252,
            5.582768069,
        ),
        "platinum_shen_2026_vinet_2": ("parity", 387, 261.261958425, 5.722331509),
        "tantalum_shen_2026_vinet_2": ("parity", 198, 195.309129528, 3.613634035),
        "tungsten_shen_2026_vinet_3": ("parity", 335, 304.921448469, 4.114318637),
    }

    assert shen_cu_reference_volume_a3() == pytest.approx(47.218085048721)
    assert float(shen_cu_pressure_gpa(shen_cu_reference_volume_a3())) == pytest.approx(
        0.0,
        abs=1.0e-12,
    )
    assert float(shen_cu_pressure_gpa(45.94823)) == pytest.approx(3.908992349216)

    for identifier, (status, observations, k0, k0_prime) in expected.items():
        result = by_identifier[identifier]
        assert result["status"] == status
        assert result["observations"] == observations
        assert result["fixed_parameters"] == ["V0"]
        assert result["objective"] == "unweighted_pressure_residuals"
        assert result["absolute_sigma"] is False
        assert [item["refit"] for item in result["parameters"]] == pytest.approx(
            [k0, k0_prime]
        )
        reconstruction = result["pressure_reconstruction"]
        assert reconstruction["doi"] == "10.1103/PhysRevLett.124.015701"
        assert reconstruction["model"] == "vinet_3"
        assert reconstruction["parameters"] == {
            "K0_gpa": 133.6,
            "eta": 6.29,
            "beta": 2.06,
            "psi": 1.65,
        }
        assert "no pressure weights" in result["qualification"]


@pytest.mark.parametrize(
    "identifier,raw_count,excluded,published_rms",
    [
        ("mgo_shen_2026_vinet_3", 194, 0, 1.16124094155),
        ("nacl_b2_shen_2026_vinet_2", 131, 6, 0.622380976445),
    ],
)
def test_shen_source_discrepancies_override_broad_coefficient_similarity(
    identifier, raw_count, excluded, published_rms
):
    row = next(
        r for r in load_ledger()["records"] if r["record_identifier"] == identifier
    )
    assert row["status"] == "parity_not_achieved"
    assert row["coefficient_comparison_status"] == "similar"
    assert row["reproduction_status"] == "not_reproduced"
    assert row["author_workflow_reproduced"] is False
    assert row["source_fit_input_completeness"] == "unconfirmed"
    assert row["source_phase_observations"] == raw_count
    assert row["excluded_phase_observations"] == excluded
    assert row["published_rmse_gpa"] == pytest.approx(published_rms)
    assert row["published_rmse_gpa"] > 2 * row["rmse_gpa"]


def test_chen_independent_refit_does_not_promote_source_author_coefficients():
    row = next(
        item
        for item in load_ledger()["records"]
        if item["record_identifier"] == "argon_fcc_chen_2010_bm3_digitized_refit"
    )
    assert row["reproduction_status"] == "independent_digitized_data_refit_reproduced"
    assert row["original_publication_reproduction_status"] == "not_reproduced"
    assert row["observations"] == 80
    assert row["refit"]["pressure_rms_original_coordinates_gpa"] < 0.12


def test_successful_stop_conditions_preserve_source_values_and_scientific_verdicts():
    from copy import deepcopy

    from scripts.validate_primary_eos_refits import check_ledger_values

    saved = {
        "status": "parity",
        "solver_success": True,
        "solver_message": "`ftol` termination condition is satisfied.",
        "parameters": [{"published": 160.0, "refit": 159.99}],
    }
    current = deepcopy(saved)
    current["solver_message"] = "`xtol` termination condition is satisfied."
    check_ledger_values(saved, current)
    for field, value in [
        ("status", "similar"),
        ("solver_success", False),
        ("solver_message", "Maximum evaluations exceeded"),
    ]:
        changed = deepcopy(current)
        changed[field] = value
        with pytest.raises(ValueError):
            check_ledger_values(saved, changed)
    current["parameters"][0]["published"] = 160.000001
    with pytest.raises(ValueError):
        check_ledger_values(saved, current)


def test_self_consistency_maxima_use_an_absolute_1e_9_tolerance():
    for key in (
        "native_equation_max_difference_gpa",
        "native_max_difference_gpa",
        "max_abs_thermal_energy_increment_error_j_per_mol",
    ):
        # Roundoff of an identity that is zero: 2.5e-10 against 1.4e-13.
        check_ledger_values({key: 2.4997959258143965e-10}, {key: 1.42e-13})
        with pytest.raises(ValueError, match=key):
            check_ledger_values({key: 2.5e-10}, {key: 2.0e-9})
    # The rule is tied to the named keys, not to every small number.
    with pytest.raises(ValueError, match="calculated value"):
        check_ledger_values({"rmse_gpa": 2.5e-10}, {"rmse_gpa": 1.42e-13})


def test_absolute_difference_is_compared_on_the_coefficient_scale():
    saved = {
        "published": 3.2,
        "fitted": 3.2012154,
        "absolute_difference": 0.0012154,
    }
    current = {**saved, "fitted": 3.2012156, "absolute_difference": 0.0012156}
    check_ledger_values(saved, current)
    with pytest.raises(ValueError, match="absolute_difference"):
        check_ledger_values(saved, {**current, "absolute_difference": 0.0013})
    # Without a published sibling there is no coefficient scale.
    with pytest.raises(ValueError, match="absolute_difference"):
        check_ledger_values(
            {"absolute_difference": 0.0012154}, {"absolute_difference": 0.0012156}
        )


def test_covariance_off_diagonals_are_compared_on_the_correlation_scale():
    saved = {
        "covariance": [
            [162.87450695105198, -0.22600771727261582, 21.7196834245582],
            [-0.22600771727265578, 0.004248750117696759, -0.0028956965481152213],
            [21.719683424557893, -0.002895696548109457, 3.21199240724892],
        ]
    }
    current = json.loads(json.dumps(saved))
    # Campbell (2009) fcc Fe: gamma0-q covariance moves 1.2e-5 relative.
    current["covariance"][1][2] = current["covariance"][2][1] = -0.00289566
    check_ledger_values(saved, current)
    # A change of 1e-4 on the correlation scale is not roundoff.
    current["covariance"][1][2] = -0.0028956965481152213 + 0.117 * 1e-4
    with pytest.raises(ValueError, match=r"covariance\[1\]\[2\]"):
        check_ledger_values(saved, current)
    # Diagonal elements keep the ordinary relative tolerance.
    current = json.loads(json.dumps(saved))
    current["covariance"][1][1] *= 1 + 2e-5
    with pytest.raises(ValueError, match=r"covariance\[1\]\[1\]"):
        check_ledger_values(saved, current)
    # Another matrix keeps the element-wise rule.
    with pytest.raises(ValueError, match="correlation_matrix"):
        check_ledger_values(
            {"correlation_matrix": [[1.0, -0.0289570], [-0.0289570, 1.0]]},
            {"correlation_matrix": [[1.0, -0.0289566], [-0.0289566, 1.0]]},
        )


def test_solver_work_counts_need_not_match_when_both_fits_succeed():
    for key in ("solver_evaluations", "effective_variance_iterations"):
        saved = {"solver_success": True, key: 2002, "refit": 1.0}
        check_ledger_values(saved, {**saved, key: 2004})
        # A failed fit, or one side without success, keeps the count exact.
        failed = {**saved, "solver_success": False}
        unknown = {k: v for k, v in saved.items() if k != "solver_success"}
        for base in (failed, unknown):
            with pytest.raises(ValueError, match=key):
                check_ledger_values(base, {**base, key: 2004})
        # Other integers stay exact even next to a successful solver.
        with pytest.raises(ValueError, match="observations"):
            check_ledger_values(
                {**saved, "observations": 40}, {**saved, "observations": 41}
            )


def test_jacobian_condition_number_uses_a_relative_1e_3_tolerance():
    saved = {"solver_success": True, "jacobian_condition_number": 1.25043e8}
    check_ledger_values(saved, {**saved, "jacobian_condition_number": 1.25045e8})
    with pytest.raises(ValueError, match="jacobian_condition_number"):
        check_ledger_values(saved, {**saved, "jacobian_condition_number": 1.3e8})
    failed = {**saved, "solver_success": False}
    with pytest.raises(ValueError, match="jacobian_condition_number"):
        check_ledger_values(failed, {**failed, "jacobian_condition_number": 1.25045e8})


def test_active_bound_mask_is_decided_from_the_distance_to_the_bound():
    import inspect

    import scripts.reproduce_argon_errandonea_2006 as errandonea
    from scripts.validate_primary_eos_refits import (
        ERRANDONEA_DIAGNOSTIC_BOUNDS,
        active_bound_mask,
    )

    lower, upper = ERRANDONEA_DIAGNOSTIC_BOUNDS
    # Both stopping points of the 300 A^3 V0 bound seen on different builds.
    for v0 in (299.99999999846654, 299.99999999999994):
        assert active_bound_mask([v0, 0.078, 14.48], lower, upper) == [1, 0, 0]
    assert active_bound_mask([299.9, 0.01, 14.48], lower, upper) == [0, -1, 0]
    with pytest.raises(ValueError, match="same length"):
        active_bound_mask([299.9, 0.01], lower, upper)
    # The bounds are those the reproduction script passes to least_squares.
    assert "bounds=([80, 0.01, 1], [300, 50, 15])" in inspect.getsource(errandonea)
    row = next(
        r
        for r in load_ledger()["records"]
        if r["record_identifier"] == "argon_fcc_errandonea_2006_bm3"
    )
    refit = row["reproduction"]["diagnostic_equal_pressure_weight_refit"]
    assert refit["active_bound_mask"] == active_bound_mask(
        refit["parameters"], lower, upper
    )


def _row(identifier, material, refit):
    return {
        "record_identifier": identifier,
        "material_identifier": material,
        "parameters": [{"published": 1.0, "refit": refit}],
    }


def test_ledger_check_matches_rows_by_identifier_and_reports_every_row():
    from scripts.validate_primary_eos_refits import ledger_differences

    saved = {
        "policy": {"parity": "text"},
        "records": [_row("b", "m", 1.0), _row("a", "m", 1.0), _row("c", "n", 1.0)],
    }
    # Order alone is no difference.
    current = {**saved, "records": list(reversed(saved["records"]))}
    assert ledger_differences(saved, current) == []
    # Every differing row is listed with its first differing leaf, and rows
    # on only one side are named.
    current = {
        "policy": {"parity": "other"},
        "records": [_row("a", "m", 1.1), _row("b", "m", 1.2), _row("d", "n", 1.0)],
    }
    differences = ledger_differences(saved, current)
    assert differences[0].startswith("ledger.policy.parity")
    assert differences[1].startswith("records[b].parameters[0].refit")
    assert differences[2].startswith("records[a].parameters[0].refit")
    assert differences[3:] == [
        "c: row only in the saved ledger",
        "d: row only in the fresh computation",
    ]
    duplicated = {**saved, "records": saved["records"] + [_row("a", "m", 1.0)]}
    assert "saved ledger lists a 2 times" in ledger_differences(duplicated, saved)


def test_rewritten_ledger_keeps_the_saved_row_order():
    from scripts.validate_primary_eos_refits import order_like_saved

    saved = [_row("b", "m", 1.0), _row("a", "m", 1.0), _row("c", "n", 1.0)]
    fresh = [_row("a", "m", 2.0), _row("new", "m", 1.0), _row("b", "m", 2.0)]
    ordered = order_like_saved(fresh, saved)
    # Saved order, row "c" gone, the new row after its material's last row.
    assert [r["record_identifier"] for r in ordered] == ["b", "a", "new"]
    assert ordered[0]["parameters"][0]["refit"] == 2.0


def test_recommendation_reason_is_stated_once_in_the_qualification():
    from scripts.validate_primary_eos_refits import validate_all

    material = "cementite_nonmagnetic"
    record = next(
        r
        for r in get_material_document(material)["eos_records"]
        if r["identifier"] == "cementite_nonmagnetic_sata_2010_bm3"
    )
    reason = record["scientific_validation"]["recommendation_reason"]
    row = next(
        r
        for r in validate_all([material])["records"]
        if r["record_identifier"] == record["identifier"]
    )
    assert row["qualification"].count(reason) == 1
    assert (
        row["recommendation_date"]
        == record["scientific_validation"]["recommendation_date"]
    )


def _staged_row():
    """A two-stage row: K0 from a cold stage, then held in the final stage."""
    comparison = {
        "parameter": "K0",
        "published": 223.2,
        "published_error": 0.2,
        "refit": 223.17,
        "refit_error": 0.57,
        "similar": True,
    }
    return {
        "status": "parity",
        "free_parameters": ["K0", "alpha1"],
        "fixed_parameters": ["V0"],
        "parameters": [
            comparison,
            {"parameter": "alpha1", "published": 1e-9, "refit": 1.1e-9},
        ],
        "stages": [
            {"stage": "cold", "free_parameters": ["K0"], "fixed_parameters": ["V0"]},
            {
                "stage": "thermal",
                "free_parameters": ["alpha1"],
                "fixed_parameters": ["V0", "K0"],
            },
        ],
    }


def test_a_first_stage_coefficient_held_fixed_is_a_stage_result():
    from scripts.validate_primary_eos_refits import (
        FIRST_STAGE_HINT,
        FIRST_STAGE_KEY,
        separate_first_stage,
    )

    row = _staged_row()
    # While the record leaves K0 free, the row is unchanged.
    assert separate_first_stage(row, ["V0"]) == row
    held = separate_first_stage(row, ["V0", "K0"])
    assert [p["parameter"] for p in held["parameters"]] == ["alpha1"]
    # The first-stage comparison is kept verbatim, nothing is recomputed.
    assert held[FIRST_STAGE_KEY] == [row["parameters"][0]]
    assert held["free_parameters"] == ["alpha1"]
    assert held["fixed_parameters"] == ["V0", "K0"]
    assert held["status"] == row["status"]
    # The derived assessment compares alpha1 and keeps K0's stage result.
    from scripts.standardize_reconstruction_metadata import assessment_for_record

    assessment = assessment_for_record(
        {"identifier": "x"}, {**held, "record_identifier": "x"}
    )
    assert [p["parameter"] for p in assessment["parameters"]] == ["alpha1"]
    assert assessment["fit"][FIRST_STAGE_KEY] == held[FIRST_STAGE_KEY]
    assert "K0" not in assessment["fit"]["free_parameters"]
    # A producer without stages names the coefficient (any prefix); the
    # hint itself is never stored.
    hinted = {
        **{k: v for k, v in row.items() if k != "stages"},
        "parameters": [{**row["parameters"][0], "parameter": "rt_eos.K0"}],
        FIRST_STAGE_HINT: ["rt_eos.K0"],
    }
    result = separate_first_stage(hinted, ["K0"])
    assert FIRST_STAGE_HINT not in result
    assert result["parameters"] == []
    assert result[FIRST_STAGE_KEY][0]["parameter"] == "rt_eos.K0"
    assert FIRST_STAGE_HINT not in separate_first_stage(hinted, [])
    # A coefficient fixed in the record but not determined by an earlier
    # stage stays compared (the revision tool then refuses the record).
    unstaged = {k: v for k, v in row.items() if k != "stages"}
    assert separate_first_stage(unstaged, ["K0"]) == unstaged


def test_the_saved_ledger_has_no_first_stage_hint():
    from scripts.validate_primary_eos_refits import FIRST_STAGE_HINT

    assert not any(FIRST_STAGE_HINT in row for row in load_ledger()["records"])


def _undetermined_outcome(**changes):
    outcome = {
        "status": "parity_not_achieved",
        "observations": 96,
        "objective": "pressure_residuals",
        "free_parameters": ["K0", "b_a"],
        "rmse_gpa": 0.9415488724060389,
        "published_rmse_gpa": 3.177925436805747,
        "reduced_chi_square": 1.0638171349549002,
        "identification": {
            "free_parameters": 2,
            "scaled_jacobian_rank": 1,
            "rank_threshold": 1e-8,
            "bound_active_parameters": ["b_a"],
            "weighted": False,
        },
        "parameters": [
            {
                "parameter": "b_a",
                "published": 0.913,
                "published_error": None,
                "refit": -0.0068,
                "refit_error": 0.17,
                "difference": -0.92,
                "relative_difference": 1.007,
                "similar": True,
                "within_combined_2sigma": None,
            }
        ],
    }
    outcome.update(changes)
    return outcome


def test_an_undetermined_refit_is_judged_by_its_objective_not_its_coefficients():
    from scripts.validate_primary_eos_refits import (
        DETERMINATION_KEY,
        NOT_DETERMINED,
        OBJECTIVE_MINIMUM,
        mark_not_determined,
    )

    outcome = _undetermined_outcome()
    row = mark_not_determined(outcome)
    assert row[DETERMINATION_KEY] == NOT_DETERMINED
    assert "rank 1" in row["reason"] and "b_a is at a bound" in row["reason"]
    # The coefficient's own flag said similar; the verdict comes from the
    # objective: the refit minimum lies far below the published objective.
    assert row["status"] == "parity_not_achieved"
    assert row["parameters"] == [
        {
            "parameter": "b_a",
            "published": 0.913,
            "published_error": None,
            "refit": None,
            "refit_error": None,
            "similar": False,
            "similar_criterion": OBJECTIVE_MINIMUM,
        }
    ]
    for key in ("rmse_gpa", "published_rmse_gpa", "free_parameters"):
        assert row[key] == outcome[key]
    # The published coefficients at the minimum (within 0.1%) reproduce it,
    # whatever the coefficient flags said.
    at_minimum = mark_not_determined(
        _undetermined_outcome(rmse_gpa=3.177, status="parity_not_achieved")
    )
    assert at_minimum["status"] == "parity"
    assert at_minimum["parameters"][0]["similar"] is True
    # A listed fit the data do determine, or another objective, is refused.
    full = {**outcome["identification"], "scaled_jacobian_rank": 2}
    full["bound_active_parameters"] = []
    with pytest.raises(ValueError, match="full rank"):
        mark_not_determined(_undetermined_outcome(identification=full))
    with pytest.raises(ValueError, match="objective"):
        mark_not_determined(_undetermined_outcome(objective="errors_in_variables"))


def test_only_an_undetermined_rows_rmse_and_chi_square_get_the_wider_tolerance():
    from scripts.validate_primary_eos_refits import (
        DETERMINATION_KEY,
        mark_not_determined,
    )

    row = mark_not_determined(_undetermined_outcome())
    # Another numerical build: RMSE and chi-square move by ~1e-4 relative
    # (measured on the diamond fits), which such a row accepts.
    other = {
        **row,
        "rmse_gpa": 0.9414942399220609,
        "reduced_chi_square": 1.0636936845677032,
    }
    check_ledger_values(row, other)
    with pytest.raises(ValueError, match="calculated value"):
        check_ledger_values(row, {**row, "rmse_gpa": 0.95})
    # Every other number keeps its own rule.
    with pytest.raises(ValueError, match="calculated value"):
        check_ledger_values(
            row, {**row, "published_rmse_gpa": row["published_rmse_gpa"] * 1.0001}
        )
    with pytest.raises(ValueError, match="published"):
        check_ledger_values(
            row, {**row, "parameters": [{**row["parameters"][0], "published": 0.9}]}
        )
    with pytest.raises(ValueError, match="scaled_jacobian_rank"):
        identification = {**row["identification"], "scaled_jacobian_rank": 2}
        check_ledger_values(row, {**row, "identification": identification})
    # A determined row keeps the 1e-5 tolerance.
    determined = {k: v for k, v in row.items() if k != DETERMINATION_KEY}
    with pytest.raises(ValueError, match="calculated value"):
        check_ledger_values(determined, {**determined, "rmse_gpa": 0.9414942399220609})


def test_the_diamond_identification_is_computed_at_the_refit_minimum():
    from scripts.validate_primary_eos_refits import NOT_DETERMINED_REFITS

    rows = {r["record_identifier"]: r for r in load_ledger()["records"]}
    for identifier in NOT_DETERMINED_REFITS:
        found = rows[identifier].get("identification")
        if found is None:
            pytest.skip("the reassessment of the diamond rows is not applied yet")
        assert found["scaled_jacobian_rank"] < found["free_parameters"]


def test_a_failed_first_stage_coefficient_is_not_moved():
    from scripts.validate_primary_eos_refits import separate_first_stage

    row = _staged_row()
    row["parameters"][0]["similar"] = False
    with pytest.raises(ValueError, match="failed a criterion"):
        separate_first_stage(row, ["V0", "K0"])


def test_a_coefficient_fixed_at_a_literature_value_stays_compared():
    """A record that fixes K0 at a literature value, without a stage that
    determined it, keeps the comparison; the revision tool then refuses the
    request as row_disagrees."""
    from scripts.apply_catalog_revision import _row_disagreements
    from scripts.validate_primary_eos_refits import separate_first_stage

    row = {k: v for k, v in _staged_row().items() if k != "stages"}
    record = {
        "parameters": {
            "V0": {"value": 1.0, "fixed": True},
            "K0": {"value": 223.2, "error": 0.2, "fixed": True},
            "alpha1": {"value": 1e-9},
        }
    }
    kept = separate_first_stage(row, ["V0", "K0"])
    assert [p["parameter"] for p in kept["parameters"]] == ["K0", "alpha1"]
    assert _row_disagreements(record, kept, {"K0"}) == ["K0 fixed True vs row"]


def test_a_staged_covariance_keeps_its_coefficient_order():
    from scripts.validate_primary_eos_refits import (
        COVARIANCE_ORDER_KEY,
        separate_first_stage,
    )

    row = {**_staged_row(), "parameter_covariance": [[1.0, 0.1], [0.1, 1.0]]}
    held = separate_first_stage(row, ["V0", "K0"])
    assert held[COVARIANCE_ORDER_KEY] == ["K0", "alpha1"]
    assert held["parameter_covariance"] == row["parameter_covariance"]
    assert COVARIANCE_ORDER_KEY not in separate_first_stage(row, ["V0"])


def test_generic_statements_are_rendered_once_and_records_keep_their_own_text():
    from scripts.validate_primary_eos_refits import (
        CONDITIONAL_PARITY_ANCHOR,
        CONDITIONAL_PARITY_STATEMENT,
        NO_FINDING_STATEMENT,
        UNCERTAINTY_BUDGET_REFERENCE,
        render_markdown,
    )

    ledger = load_ledger()
    page = render_markdown(ledger)
    assert page.count(CONDITIONAL_PARITY_STATEMENT) == 1
    assert page.count(NO_FINDING_STATEMENT) == 1
    assert "**Assessment and likely origin.**\n- No single" not in page
    # Each conditional-parity row links the statement and keeps the rest of
    # its qualification verbatim.
    opening = CONDITIONAL_PARITY_STATEMENT + " "
    closing = " " + UNCERTAINTY_BUDGET_REFERENCE
    linked = 0
    for row in ledger["records"]:
        text = row.get("reason") or row.get("qualification")
        if not text:
            continue
        shown = text.replace("|", "\\|").replace("\n", " ")
        if text.startswith(opening) and text.endswith(closing):
            linked += 1
            specific = shown[len(opening) : -len(closing)]
            assert f"[parity](#{CONDITIONAL_PARITY_ANCHOR}) — {specific} |" in page
    assert linked == page.count(f"](#{CONDITIONAL_PARITY_ANCHOR}) — ") > 0
