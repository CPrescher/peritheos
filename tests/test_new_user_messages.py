"""Mistakes a first-time user makes must be answered with the value and the choices."""

import copy
import warnings

import numpy as np
import pytest

from peritheos import (
    ConfigurationError,
    EosmatError,
    EosNumericalError,
    EOSUncertainty,
    EosValidationError,
    FitValidationError,
    Material,
    MaterialError,
    ValidationError,
    create_eosmat,
    get_eos_record,
    load_eosmat,
    save_eosmat,
)
from peritheos.__main__ import main
from peritheos.eos.rt import BM3
from peritheos.eos.thermal import MieGruneisenDebye
from peritheos.fitting import fit_joint_eos, fit_rt_eos, fit_thermal_eos

VOLUMES = np.linspace(60.0, 74.7, 8)
PRESSURES = BM3(74.7, 160.0, 4.1).pressure(VOLUMES)
START = {"V0": 75.0, "K0": 150.0, "K0_prime": 4.0}


def _document():
    return create_eosmat(
        "my_oxide",
        "XO",
        "BM3",
        {"V0": 74.7, "K0": 160.0, "K0_prime": 4.0},
        temperature_ref=300,
    )


def test_unknown_file_model_names_the_version_the_record_and_the_choices():
    document = _document()
    document["eos_records"][0]["model"] = "bm3"

    with pytest.raises(EosmatError) as caught:
        Material.from_eosmat(document, require_primary_validation=False)

    message = str(caught.value)
    assert "Unknown EOSMAT v5 model 'bm3' in record 'my_oxide_bm3'" in message
    assert "Did you mean: BM3?" in message
    assert "Vinet" in message and "ModifiedTait" in message


def test_missing_file_model_says_so_and_lists_the_choices():
    document = _document()
    del document["eos_records"][0]["model"]

    with pytest.raises(EosmatError, match="'my_oxide_bm3' needs a model.*BM3"):
        Material.from_eosmat(document, require_primary_validation=False)


def test_unsupported_version_names_the_value_and_includes_version_5():
    document = _document()
    document["format_version"] = 6

    with pytest.raises(EosmatError) as caught:
        Material.from_eosmat(document, require_primary_validation=False)

    message = str(caught.value)
    assert "format_version 6" in message
    assert "3, 4 or 5" in message


def test_wrong_units_are_named_with_the_required_spelling():
    document = _document()
    document["units"]["volume"] = "cm^3/mol"

    with pytest.raises(EosmatError) as caught:
        Material.from_eosmat(document, require_primary_validation=False)

    message = str(caught.value)
    assert "'cm^3/mol'" in message
    assert "angstrom^3/conventional_unit_cell" in message


@pytest.mark.parametrize(
    ("change", "expected"),
    [
        (lambda p: p.pop("K0_prime"), "missing K0_prime. BM3 takes V0, K0, K0_prime"),
        (
            lambda p: p.__setitem__("Kprime", p.pop("K0_prime")),
            "missing K0_prime; unknown Kprime. BM3 takes V0, K0, K0_prime",
        ),
        (lambda p: p.__setitem__("K0", -5.0), "K0 must be greater than zero"),
    ],
)
def test_invalid_file_parameters_say_which_and_why(change, expected):
    document = _document()
    change(document["eos_records"][0]["parameters"])

    with pytest.raises(MaterialError) as caught:
        Material.from_eosmat(document, require_primary_validation=False)

    assert "Invalid parameters for equation model 'birch_murnaghan_3'" in str(
        caught.value
    )
    assert expected in str(caught.value)
    assert caught.value.__cause__ is not None


def test_a_file_path_given_as_a_document_points_to_load_eosmat(tmp_path):
    path = tmp_path / "my_oxide.eosmat"
    save_eosmat(path, _document())

    for value in (path, str(path)):
        with pytest.raises(EosmatError, match=r"not a file path.*load_eosmat\(path\)"):
            Material.from_eosmat(value, require_primary_validation=False)
    loaded = Material.from_eosmat(load_eosmat(path), require_primary_validation=False)
    assert loaded.eos_records[0].pressure(74.7) == pytest.approx(0.0, abs=1e-12)


def test_creation_errors_name_the_value_and_the_valid_models():
    parameters = {"V0": 10.0, "K0": 160.0, "K0_prime": 4.0}

    with pytest.raises(EosmatError, match="Unknown EOS model 'BM5'.*Did you mean.*BM3"):
        create_eosmat("m", "X", "BM5", parameters, temperature_ref=300)
    with pytest.raises(EosmatError, match="got 'My Material'"):
        create_eosmat("My Material", "X", "BM3", parameters, temperature_ref=300)


def test_isothermal_record_refusing_a_temperature_says_what_to_do():
    record = get_eos_record("mgo_duffy_1995_bm3_1")

    with pytest.raises(MaterialError) as caught:
        record.pressure(70.0, temperature=1000.0)

    message = str(caught.value)
    assert "isothermal 300 K EOS record" in message
    assert "omit temperature (or pass 300)" in message
    assert "is_thermal" in message
    assert record.pressure(70.0, temperature=300.0) == record.pressure(70.0)


def test_record_evaluation_errors_name_the_record_and_the_state():
    record = get_eos_record("mgo_speziale_2001_bm3_2")

    with pytest.raises(EosNumericalError) as expanded:
        record.pressure(200.0)
    message = str(expanded.value)
    assert message.startswith("model returned a non-finite result; ")
    assert "mgo_speziale_2001_bm3_2 was evaluated at volume 200 angstrom^3" in message
    assert "V/V0 = 2.677" in message and "temperature 300 K" in message
    assert expanded.value.code == expanded.value.__cause__.code

    with pytest.raises(EosValidationError) as inverted:
        record.volume(-50.0, 1000.0)
    assert "pressure -50 GPa, temperature 1000 K" in str(inverted.value)

    with pytest.raises(EosNumericalError, match="volume 70 to 200 angstrom"):
        record.pressure([70.0, 200.0])
    assert record.volume(record.pressure(70.0, 2000.0), 2000.0) == pytest.approx(70.0)


def test_fit_names_missing_and_unknown_parameters_before_fitting():
    with pytest.raises(ConfigurationError) as caught:
        fit_rt_eos(BM3, VOLUMES, PRESSURES, initial={"V0": 75.0, "K0": 150.0, "Kp": 4})

    message = str(caught.value)
    assert "no value for K0_prime" in message
    assert "unknown parameter Kp" in message
    assert "V0, K0, K0_prime" in message
    # The built-in category of the former bare constructor error is kept.
    assert isinstance(caught.value, TypeError)


@pytest.mark.parametrize("model", [BM3(75.0, 150.0, 4.0), "BM3"])
def test_fit_rejects_an_instance_or_a_name_as_the_model(model):
    with pytest.raises(ConfigurationError, match="needs eos_class to be an EOS class"):
        fit_rt_eos(model, VOLUMES, PRESSURES, initial=START)


def test_thermal_and_joint_fits_name_missing_parameters_with_their_prefix():
    reference = BM3(11.25, 160.0, 4.0)
    volumes = np.tile(np.linspace(9.5, 11.25, 5), 2)
    temperatures = np.repeat([300.0, 1500.0], 5)
    truth = MieGruneisenDebye(reference, 300.0, 760.0, 1.5, 1.0, 2)
    pressures = truth.pressure(volumes, temperatures)

    with pytest.raises(ConfigurationError) as thermal:
        fit_thermal_eos(
            MieGruneisenDebye,
            reference,
            volumes,
            temperatures,
            pressures,
            initial={"gamma0": 1.2},
            fixed={"Tr": 300.0, "theta0": 760.0, "q": 1.0},
        )
    assert "fit_thermal_eos(): no value for n." in str(thermal.value)
    assert "optional: debye_temperature_law" in str(thermal.value)

    with pytest.raises(ConfigurationError) as joint:
        fit_joint_eos(
            MieGruneisenDebye,
            BM3,
            volumes,
            temperatures,
            pressures,
            initial={"rt_eos.K0": 150.0, "gamma0": 1.2},
            fixed={"rt_eos.V0": 11.25, "Tr": 300.0, "theta0": 760.0, "q": 1.0, "n": 2},
        )
    assert "no value for rt_eos.K0_prime" in str(joint.value)
    assert "rt_eos.V0, rt_eos.K0, rt_eos.K0_prime" in str(joint.value)


def test_a_complete_fit_and_a_factory_function_are_unaffected():
    direct = fit_rt_eos(BM3, VOLUMES, PRESSURES, initial=START)

    def factory(V0, K0, K0_prime):
        return BM3(V0, K0, K0_prime)

    through_factory = fit_rt_eos(factory, VOLUMES, PRESSURES, initial=START)

    assert direct.parameters["K0"] == pytest.approx(160.0, rel=1e-6)
    assert through_factory.parameters == pytest.approx(direct.parameters, rel=1e-9)


def test_initial_value_outside_its_bounds_names_the_parameter_and_interval():
    with pytest.raises(FitValidationError) as caught:
        fit_rt_eos(
            BM3, VOLUMES, PRESSURES, initial=START, bounds={"K0": (200.0, 300.0)}
        )

    assert "Initial value K0=150 lies outside its bounds (200, 300)" in str(
        caught.value
    )
    with pytest.raises(FitValidationError, match=r"Invalid bounds for K0.*\(3.*, 2"):
        fit_rt_eos(BM3, VOLUMES, PRESSURES, initial=START, bounds={"K0": (3e2, 2e2)})


def test_uncertainty_options_name_the_value_and_the_available_quantities():
    uncertainty = EOSUncertainty(
        BM3(74.7, 160.0, 4.1), parameter_errors={"K0": 2.0, "K0_prime": 0.1}
    )

    with pytest.raises(ValidationError, match="such as 0.95.*got 95"):
        uncertainty.pressure(70.0, confidence=95)
    with pytest.raises(ValidationError) as caught:
        uncertainty.evaluate("bulk", 70.0)
    assert "Unknown public EOS quantity: bulk" in str(caught.value)
    assert "bulk_modulus" in str(caught.value)


def test_command_line_reports_version_and_shell_hints(tmp_path, capsys):
    with pytest.raises(SystemExit) as version:
        main(["--version"])
    assert version.value.code == 0
    assert capsys.readouterr().out.startswith("peritheos ")

    assert main(["show", "mgoo"]) == 2
    unknown = capsys.readouterr().err
    assert "Did you mean: mgo" in unknown
    assert "python -m peritheos list [TEXT]" in unknown
    assert "list_materials()" not in unknown

    assert main(["show", "mgo", "mgo_speziale"]) == 2
    record = capsys.readouterr().err
    assert "mgo_speziale_2001_bm3_2" in record
    assert "python -m peritheos show MATERIAL" in record

    path = tmp_path / "mine.eosmat"
    save_eosmat(path, _document())
    assert main(["show", str(path)]) == 2
    own_file = capsys.readouterr().err
    assert "bundled materials, not files" in own_file
    assert "validate" in own_file and "load_eosmat" in own_file


def test_command_line_states_a_problem_once(tmp_path, capsys):
    broken = tmp_path / "broken.eosmat"
    broken.write_bytes(b'{"format_version": 5,')
    with pytest.raises(SystemExit):
        main(["validate", str(broken)])
    message = capsys.readouterr().err
    assert message.count("Expecting property name") == 1
    assert "line 1, column 22" in message

    with pytest.raises(SystemExit):
        main(
            [
                "create",
                str(tmp_path / "new.eosmat"),
                "--formula",
                "X",
                "--model",
                "BM3",
                "--temperature",
                "300",
                "--parameters",
                "V0=10",
                "K0=160",
            ]
        )
    message = capsys.readouterr().err
    assert "missing K0_prime. BM3 takes V0, K0, K0_prime" in message
    assert "__init__" not in message


def test_messages_do_not_change_a_valid_document():
    document = _document()
    before = copy.deepcopy(document)

    record = Material.from_eosmat(
        document, require_primary_validation=False
    ).eos_records[0]

    assert document == before
    assert record.volume(record.pressure(70.0)) == pytest.approx(70.0)


def test_command_line_says_how_to_avoid_an_existing_file_or_a_bad_file_name(
    tmp_path, capsys
):
    arguments = [
        "--formula",
        "X",
        "--model",
        "BM3",
        "--temperature",
        "300",
        "--parameters",
        "V0=10",
        "K0=160",
        "K0_prime=4",
    ]
    existing = tmp_path / "mine.eosmat"
    existing.write_bytes(b"keep me")
    with pytest.raises(SystemExit):
        main(["create", str(existing), *arguments])
    message = capsys.readouterr().err
    assert "already exists and is kept" in message
    assert existing.read_bytes() == b"keep me"

    with pytest.raises(SystemExit):
        main(["create", str(tmp_path / "My-File.eosmat"), *arguments])
    message = capsys.readouterr().err
    assert "got 'My-File'" in message
    assert "defaults to the file name, so pass --id" in message

    assert (
        main(["create", str(tmp_path / "My-File.eosmat"), "--id", "x", *arguments]) == 0
    )


def test_unresolved_observation_view_names_the_missing_optional_datasets(
    monkeypatch,
):
    from peritheos import (
        DatasetError,
        _optional_data,
        get_material_document,
        observations,
    )
    from peritheos.observations import resolve_dataset_observations

    # A base installation: no data package, so no reviewed migration views,
    # and the distributed material file marks its datasets as optional.
    monkeypatch.setattr(_optional_data, "data_package", lambda: None)
    monkeypatch.setattr(observations, "observation_registry", lambda: {"datasets": []})
    dataset = "shen_smith_2026_table_s1_simultaneous_volumes"
    document = get_material_document("nacl_b2")
    own = copy.deepcopy(document)
    document["data_availability"] = {
        "package": "peritheos-datasets",
        "dataset_identifiers": [d["identifier"] for d in document["datasets"]],
    }
    with pytest.raises(DatasetError) as caught:
        resolve_dataset_observations(document, "nacl_b2_shen_2026_vinet_2", dataset)
    message = str(caught.value)
    assert message.startswith("Unresolved observation view: ")
    assert 'pip install "peritheos[datasets]"' in message

    # A user's own document has no optional-package reference: no install hint.
    with pytest.raises(DatasetError) as caught:
        resolve_dataset_observations(own, "nacl_b2_shen_2026_vinet_2", dataset)
    assert str(caught.value).startswith("Unresolved observation view: ")
    assert "peritheos[datasets]" not in str(caught.value)


NONFINITE_INPUTS = [
    (np.array([np.nan, np.nan]), "only 2 non-finite values (NaN)"),
    (np.array([np.nan, 70.0]), "70 plus 1 non-finite value (NaN)"),
    (np.array([np.inf, 70.0]), "70 plus 1 non-finite value (inf)"),
    (np.nan, "nan"),
    (np.array([[np.nan, 70.0], [71.0, 72.0]]), "70 to 72 plus 1 non-finite value"),
]


@pytest.mark.parametrize(
    "identifier", ["mgo_duffy_1995_bm3_1", "mgo_speziale_2001_bm3_2"]
)
@pytest.mark.parametrize("method", ["pressure", "volume"])
@pytest.mark.parametrize(("values", "described"), NONFINITE_INPUTS)
def test_non_finite_evaluation_input_is_named_without_a_warning(
    identifier, method, values, described
):
    record = get_eos_record(identifier)

    with warnings.catch_warnings():
        warnings.simplefilter("error")
        with pytest.raises(EosValidationError, match="must be finite") as caught:
            getattr(record, method)(values)

    message = str(caught.value)
    assert f"{identifier} was evaluated at" in message
    assert described in message
    assert caught.value.__cause__ is not caught.value


@pytest.mark.parametrize("method", ["pressure", "volume"])
def test_empty_and_scalar_evaluation_input_does_not_warn(method):
    record = get_eos_record("mgo_speziale_2001_bm3_2")

    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert getattr(record, method)(np.array([])).size == 0
        with pytest.raises(EosValidationError) as caught:
            record.pressure(-1.0, np.array([]))
    assert "temperature (empty array) K" in str(caught.value)
    assert caught.value.__cause__ is not caught.value


def test_an_undescribable_state_reraises_the_original_error(monkeypatch):
    from peritheos import materials

    def fail(values):
        raise ValueError("cannot describe")

    monkeypatch.setattr(materials, "_describe_values", fail)
    record = get_eos_record("mgo_speziale_2001_bm3_2")

    for call in (lambda: record.pressure(-1.0), lambda: record.volume(np.nan)):
        with pytest.raises(EosValidationError) as caught:
            call()
        assert "was evaluated at" not in str(caught.value)
        assert caught.value.__cause__ is not caught.value


def test_command_line_cause_walk_stops_at_a_cycle(tmp_path, capsys, monkeypatch):
    from peritheos import __main__ as cli

    def cyclic(*args, **kwargs):
        first = ValueError("outer problem")
        second = ValueError("inner problem")
        first.__cause__ = second
        second.__cause__ = first
        raise first

    monkeypatch.setattr(cli, "load_eosmat", cyclic)
    path = tmp_path / "x.eosmat"
    path.write_text("{}", encoding="utf-8")
    with pytest.raises(SystemExit):
        main(["validate", str(path)])
    assert "outer problem" in capsys.readouterr().err


def test_rt_fit_reports_invalid_data_before_parameter_names():
    volumes = VOLUMES.copy()
    volumes[2] = np.nan

    with pytest.raises(FitValidationError, match="Volume must be finite"):
        fit_rt_eos(BM3, volumes, PRESSURES, initial={"V0": 75.0, "K0": 150.0, "Kp": 4})


@pytest.mark.parametrize(
    ("bounds", "expected"),
    [
        ({"c0": (4.0, 5.0)}, r"c0=3\.66 .*below its lower bound in bounds c0=\(4, 5\)"),
        ({"s": (0.1, 1.0)}, r"s=1\.53 .*above its upper bound in bounds s=\(0\.1, 1\)"),
    ],
)
def test_derived_hugoniot_start_outside_bounds_says_it_was_derived(bounds, expected):
    from peritheos.fitting import fit_linear_us_up

    particle = np.linspace(0.5, 2.0, 6)
    shock = 3.66 + 1.53 * particle

    with pytest.raises(FitValidationError, match=expected) as caught:
        fit_linear_us_up(particle, shock, V0=10.0, rho0=5.0, bounds=bounds)
    assert "derived from a straight-line fit to the data" in str(caught.value)


def test_command_line_file_hint_is_only_for_an_unknown_path(
    tmp_path, capsys, monkeypatch
):
    monkeypatch.chdir(tmp_path)
    (tmp_path / "mgo").write_text("not a material", encoding="utf-8")

    assert main(["show", "mgo", "nosuchrec"]) == 2
    message = capsys.readouterr().err
    assert "not files" not in message
    assert "nosuchrec" in message

    assert main(["show", "subdir/mine.json"]) == 2
    assert "bundled materials, not files" in capsys.readouterr().err
    assert main(["show", "mine.EOSMAT"]) == 2
    assert "bundled materials, not files" in capsys.readouterr().err
