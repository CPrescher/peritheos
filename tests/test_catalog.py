import os
import subprocess
import sys
from collections import Counter

import numpy as np
import pytest

from peritheos import (
    EOSRecord,
    Material,
    get_eos_record,
    get_material,
    get_material_document,
    search_eos_records,
    search_materials,
)
from peritheos.catalog_compat import LEGACY_RECORD_AUDIT
from peritheos.errors import EosmatError
from peritheos.materials import _EOS_RECORD_CATALOG
from peritheos.materials import (
    search_eos_records as materials_search_eos_records,
)
from peritheos.materials import (
    search_materials as materials_search_materials,
)
from tests.catalog_state import validation_count


def identifiers(items):
    return tuple(item.identifier for item in items)


def test_canonical_catalog_objects_execute_directly_from_normal_api():
    material = get_material("aragonite")
    record = get_eos_record("aragonite_martinez_1996_bm2_2")

    assert isinstance(material, Material)
    assert isinstance(record, EOSRecord)
    assert record in material.eos_records
    assert np.isfinite(record.pressure(record.reference_volume, 873.0))
    assert materials_search_materials(formula="MgO") == search_materials(formula="MgO")
    assert materials_search_eos_records(formula="MgO") == search_eos_records(
        formula="MgO"
    )


def test_every_historical_record_has_an_explicit_audited_disposition():
    canonical = set(identifiers(search_eos_records(include_reference_variants=True)))

    assert set(LEGACY_RECORD_AUDIT) == set(_EOS_RECORD_CATALOG)
    assert Counter(entry.relationship for entry in LEGACY_RECORD_AUDIT.values()) == {
        "equivalent": 11,
        "different": 17,
        "absent": 9,
    }
    assert all(
        entry.canonical_identifier in canonical
        for entry in LEGACY_RECORD_AUDIT.values()
        if entry.canonical_identifier is not None
    )


def test_material_text_name_formula_phase_and_alias_discovery():
    assert identifiers(search_materials(name="lithium fluoride")) == ("lif_b1",)
    assert identifiers(search_materials(formula="MgO")) == (
        "mgo",
        "mgo_b2",
        "mgo_liquid",
    )
    assert "zinc_oxide_wurtzite" in identifiers(search_materials(phase="wurtzite"))
    assert "mgo" in identifiers(search_materials(alias="periclase"))
    assert identifiers(search_materials("post aragonite Pmmn")) == (
        "calcium_carbonate_post_aragonite",
    )
    assert get_material("Periclase") is get_material("mgo")
    assert search_materials("") == tuple(
        sorted(search_materials(), key=lambda x: x.identifier)
    )


def test_record_model_reference_and_capability_discovery():
    vinet = search_eos_records(model_family="Vinet")
    dewaele = search_eos_records(doi="https://doi.org/10.1103/PhysRevB.78.104102")

    assert vinet
    assert all(isinstance(record, EOSRecord) for record in vinet)
    assert identifiers(dewaele) == (
        "cobalt_hcp_dewaele_2008_table4_us_k0_184_vinet",
        "cobalt_hcp_dewaele_2008_table4_us_k0_190_vinet",
        "cobalt_hcp_dewaele_2008_table4_vinet",
        "fe_dewaele_2008_table4_us_k0_165_vinet",
        "fe_dewaele_2008_table4_vinet",
        "molybdenum_dewaele_2008_table4_us_k0_261_vinet",
        "molybdenum_dewaele_2008_table4_vinet",
        "nickel_dewaele_2008_table4_us_k0_183_vinet",
        "nickel_dewaele_2008_table4_vinet",
        "silver_dewaele_2008_table4_us_k0_101_vinet",
        "silver_dewaele_2008_table4_vinet",
        "zinc_hcp_dewaele_2008_table4_us_k0_60_vinet",
        "zinc_hcp_dewaele_2008_table4_vinet",
    )
    assert (
        search_eos_records(doi=" HTTP://DX.DOI.ORG/10.1103/PhysRevB.78.104102 ")
        == dewaele
    )
    assert "rhenium_anzellini_2014_vinet_1" in identifiers(
        search_eos_records(author="Anzellini")
    )
    assert "silver_dewaele_2008_table4_vinet" in identifiers(
        search_eos_records(reference="PhysRevB.78.104102")
    )
    assert search_eos_records(thermal=True)
    assert search_eos_records(caloric=True)
    assert all(record.is_thermal for record in search_eos_records(thermal=True))
    assert all(
        record.parameter_errors or record.parameter_covariance
        for record in search_eos_records(uncertainty=True)
    )


def test_search_filters_are_combined_on_one_record_per_material():
    assert identifiers(
        search_materials(
            formula="C",
            model_family="double debye",
            caloric=True,
            pressure_gpa=500.0,
            temperature_k=5000.0,
        )
    ) == ("diamond",)
    assert not search_materials(formula="C", model_family="double debye", thermal=False)
    # These authors occur in separate gold records; text cannot leak across
    # records merely because both belong to the same material.
    assert search_materials("Anderson Fei") == ()


def test_calibration_range_queries_are_closed_and_have_explicit_semantics():
    zinc = "zinc_oxide_wurtzite_hanna_2011_bm2_1"

    assert zinc in identifiers(
        search_eos_records(pressure_gpa=(8.0, 8.3), temperature_k=300.0)
    )
    assert zinc not in identifiers(
        search_eos_records(pressure_gpa=(8.0, 9.0), temperature_k=300.0)
    )
    assert zinc in identifiers(
        search_eos_records(
            pressure_gpa=(8.0, 9.0),
            temperature_k=300.0,
            range_semantics="overlaps",
        )
    )
    assert zinc not in identifiers(search_eos_records(temperature_k=301.0))


def test_missing_calibration_ranges_do_not_claim_unbounded_coverage():
    assert "gold_sokolova_2013_holzapfel_4" not in identifiers(
        search_eos_records(pressure_gpa=0.0)
    )
    assert "gold_fei_2007_vinet_2" in identifiers(
        search_eos_records(temperature_k=2000.0)
    )
    assert "gold_fei_2007_vinet_2" not in identifiers(
        search_eos_records(temperature_k=2331.0)
    )
    assert search_eos_records(pressure_gpa=1.0e9) == ()


def test_isothermal_reference_temperature_is_searchable_without_rewriting_metadata():
    identifier = "alumina_dewaele_2013_vinet_1"
    record = get_eos_record(identifier)

    assert identifier in identifiers(search_eos_records(temperature_k=300.0))
    assert identifier not in identifiers(search_eos_records(temperature_k=301.0))
    assert np.isinf(record.validity.temperature_k[1])
    exported = get_material("alumina").to_eosmat()["eos_records"][0]
    assert "experimental_temperature_range_k" not in exported
    assert "temperature_k" not in exported.get("validity", {})


@pytest.mark.parametrize(
    ("options", "message"),
    [
        ({"pressure_gpa": (2.0, 1.0)}, "ordered"),
        ({"temperature_k": 0.0}, "greater than zero"),
        ({"range_semantics": "inside"}, "contains.*overlaps"),
        ({"validation_status": "reviewed"}, "validation status"),
        ({"thermal": 1}, "thermal must be true"),
        ({"pressure_gpa": object()}, "finite number or two-value range"),
    ],
)
def test_search_rejects_ambiguous_or_invalid_range_options(options, message):
    with pytest.raises(ValueError, match=message):
        search_eos_records(**options)


def test_validation_status_filter_and_ordering_are_deterministic():
    records = search_eos_records(
        validation_status=("primary_source_validated",), include_reference_variants=True
    )
    assert len(records) == validation_count("primary_source_validated")
    assert identifiers(records) == tuple(sorted(identifiers(records)))
    assert search_eos_records(validation_status="deferred") == ()


def test_lookup_errors_offer_close_identifier_matches():
    with pytest.raises(KeyError, match="zirconium_alpha") as material_error:
        get_material("zirconum_alpha")
    with pytest.raises(KeyError, match="gold_fei_2007_vinet_2"):
        get_eos_record("gold_fei_2007_vinet")
    with pytest.raises(KeyError, match="zirconium_alpha") as document_error:
        get_material_document("zirconum_alpha")
    assert material_error.value.operation == "lookup_material"
    assert document_error.value.operation == "lookup_material_document"
    assert document_error.value.context == {"identifier": "zirconum_alpha"}


def test_ambiguous_material_alias_requires_a_stable_identifier():
    with pytest.raises(KeyError, match="Ambiguous material alias.*Fe27") as error:
        get_material("Fe27")

    assert error.value.context == {
        "identifier": "Fe27",
        "matches": ("ferropericlase_fe27", "mg073fe027o"),
    }


def test_document_aliases_survive_executable_round_trip():
    material = get_material("mgo")
    payload = material.to_eosmat()

    assert "Periclase" in material.aliases
    assert payload["aliases"] == list(material.aliases)
    assert Material.from_eosmat(payload).aliases == material.aliases

    payload["eos_records"][0]["aliases"] = ["historical-mgo-record"]
    loaded = Material.from_eosmat(payload)
    aliased_record = loaded.get_eos_record("historical-mgo-record")
    assert aliased_record.aliases == ("historical-mgo-record",)
    assert loaded.to_eosmat()["eos_records"][0]["aliases"] == ["historical-mgo-record"]


def _bundled_copy(tmp_path, monkeypatch, corrupt=None):
    """Serve the catalog from a copy of the bundled record files."""
    import json
    import shutil
    import sys
    from importlib import resources

    import peritheos.eosmat as eosmat_module

    name = "peritheos_bundled_copy"
    package = tmp_path / name
    package.mkdir()
    (package / "__init__.py").write_bytes(b"")
    for resource in resources.files("peritheos.data.materials").iterdir():
        if resource.name.endswith(".eosmat"):
            target = package / resource.name
            if corrupt is not None and resource.name == f"{corrupt[0]}.eosmat":
                document = json.loads(resource.read_text(encoding="utf-8"))
                corrupt[1](document)
                target.write_bytes(json.dumps(document).encode("utf-8"))
            else:
                with resources.as_file(resource) as path:
                    shutil.copyfile(path, target)
    monkeypatch.syspath_prepend(str(tmp_path))
    monkeypatch.delitem(sys.modules, name, raising=False)
    monkeypatch.setattr(eosmat_module, "_MATERIAL_PACKAGE", name)


def test_catalog_validates_each_bundled_document_once(tmp_path, monkeypatch):
    import peritheos.catalog as catalog
    import peritheos.eosmat as eosmat_module

    expected = catalog._catalog_index()
    _bundled_copy(tmp_path, monkeypatch)
    checked = []
    validate = eosmat_module.validate_eosmat_document

    def counting(document):
        if document.get("format_version") != 3:  # not a converted v3 view
            checked.append(document["identifier"])
        return validate(document)

    monkeypatch.setattr(eosmat_module, "validate_eosmat_document", counting)
    index = catalog._catalog_index.__wrapped__()
    assert list(index.materials) == list(expected.materials)
    assert list(index.records) == list(expected.records)
    assert dict(index.document_only_records) == dict(expected.document_only_records)
    assert sorted(checked) == sorted(catalog.list_material_documents())


def test_catalog_rejects_a_corrupted_bundled_document(tmp_path, monkeypatch):
    import peritheos.catalog as catalog
    from peritheos.eosmat import validate_eosmat_document

    def corrupt(document):
        document["eos_records"][0]["parameters"]["V0"] = "not a number"

    reference = get_material_document("gold", format_version=None)
    corrupt(reference)
    with pytest.raises(EosmatError) as rejected:
        validate_eosmat_document(reference)
    _bundled_copy(tmp_path, monkeypatch, corrupt=("gold", corrupt))
    with pytest.raises(EosmatError) as error:
        catalog._catalog_index.__wrapped__()
    assert str(error.value) == str(rejected.value)


def test_concurrent_first_catalog_calls_build_one_catalog():
    # functools.cache would run the build in every thread that missed it and
    # leave all but one thread with objects the cache does not hold.
    import subprocess
    import sys

    script = """
import threading

import peritheos
from peritheos import catalog

barrier = threading.Barrier(8)
listed = []


def first_call():
    barrier.wait()
    listed.append(peritheos.list_materials())


threads = [threading.Thread(target=first_call) for _ in range(8)]
for thread in threads:
    thread.start()
for thread in threads:
    thread.join()
held = tuple(catalog._catalog_index().materials[key] for key in sorted(
    catalog._catalog_index().materials))
assert len(listed) == 8 and held
assert all(a is b for materials in listed for a, b in zip(materials, held))
print("ok")
"""
    result = subprocess.run(
        [sys.executable, "-c", script], capture_output=True, encoding="utf-8"
    )
    assert result.returncode == 0, result.stderr
    assert result.stdout == "ok\n", result.stdout


def test_build_once_runs_one_build_for_concurrent_callers():
    import threading
    import time

    import peritheos.catalog as catalog

    builds = []

    def build():
        builds.append(None)
        time.sleep(0.2)
        if len(builds) == 1:
            raise RuntimeError("first build fails")
        return object()

    cached = catalog._build_once(build)
    with pytest.raises(RuntimeError):
        cached()  # a failed build is not kept
    barrier = threading.Barrier(8)
    results = []

    def call():
        barrier.wait()
        results.append(cached())

    threads = [threading.Thread(target=call) for _ in range(8)]
    for thread in threads:
        thread.start()
    for thread in threads:
        thread.join()
    assert len(builds) == 2
    assert len(results) == 8 and all(result is cached() for result in results)
    assert cached.__wrapped__ is build
    cached.cache_clear()
    assert cached() is not results[0] and len(builds) == 3


# A thread is building the catalog when the main thread forks. The fork must
# wait for that build, so the child can list materials instead of waiting
# forever on the build lock held by a thread that does not exist there.
FORK_DURING_BUILD_SCRIPT = r"""
import os
import sys
import threading
import time
import warnings

from peritheos import catalog

# Python 3.12+ warns that forking a multi-threaded process may deadlock.
warnings.simplefilter("ignore", DeprecationWarning)
started = threading.Event()
bundled_documents = catalog.list_material_documents


def slow_documents():
    started.set()
    time.sleep(0.5)
    return bundled_documents()


catalog.list_material_documents = slow_documents
listed = []
builder = threading.Thread(target=lambda: listed.append(catalog.list_materials()))
builder.start()
assert started.wait(60)
pid = os.fork()
if pid == 0:
    try:
        os._exit(0 if len(catalog.list_materials()) > 0 else 1)
    except BaseException:
        os._exit(2)
builder.join()
deadline = time.monotonic() + 30
while time.monotonic() < deadline:
    done, status = os.waitpid(pid, os.WNOHANG)
    if done:
        print("child", os.waitstatus_to_exitcode(status), len(listed[0]) > 0)
        break
    time.sleep(0.05)
else:
    os.kill(pid, 9)
    print("child hung")
"""


@pytest.mark.skipif(not hasattr(os, "fork"), reason="needs os.fork")
def test_fork_during_a_catalog_build_leaves_the_child_a_usable_catalog():
    import subprocess
    import sys

    result = subprocess.run(
        [sys.executable, "-c", FORK_DURING_BUILD_SCRIPT],
        capture_output=True,
        encoding="utf-8",
        timeout=300,
    )
    assert result.returncode == 0, result.stderr
    assert result.stdout == "child 0 True\n", result.stdout


def test_catalog_loads_with_floating_point_exceptions_enabled():
    # A record without a temperature bound gets the smallest positive float as
    # its lower bound. np.nextafter(0.0, 1.0) produced it and raised
    # FloatingPointError on import under np.seterr(under="raise").
    script = (
        "import math, numpy as np\n"
        "np.seterr(all='raise')\n"
        "from peritheos import get_eos_record, search_eos_records\n"
        "record = get_eos_record('akimotoite_karki_2002_static_bm4_1')\n"
        "assert record.validity.temperature_k[0] == math.ulp(0.0)\n"
        "assert record.overview()['ranges']['validity']['temperature_k'] is None\n"
        "assert search_eos_records(temperature_k=300.0)\n"
    )
    result = subprocess.run(
        [sys.executable, "-c", script],
        capture_output=True,
        text=True,
        encoding="utf-8",
        check=False,
    )
    assert result.returncode == 0, result.stderr
