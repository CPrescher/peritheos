"""The Python examples of the user-facing pages run as printed, in page order."""

import contextlib
import io
import json
import re
import shutil
import warnings
from pathlib import Path

import pytest

from peritheos import DatasetError, Material, create_eosmat, load_eosmat

ROOT = Path(__file__).resolve().parents[1]

# Pages a new user follows. Each page is one script: its blocks share names.
PAGES = (
    "README.md",
    "docs/getting-started.md",
    "docs/how-to.md",
    "docs/catalog.md",
    "docs/api.md",
    "docs/fitting.md",
    "docs/uncertainty.md",
    "docs/eosmat-authoring.md",
    "docs/units.md",
    "docs/error-handling.md",
    "docs/thermoelastic-properties.md",
    "docs/dac-thermal-pressure.md",
    "docs/hugoniots.md",
    "docs/pressure-standards.md",
    "docs/pressure-scale-normalization.md",
)
# Pages whose examples read the optional ``peritheos[datasets]`` tables.
DATA_PAGES = ("docs/datasets.md", "docs/observation-views.md")
_BLOCK = re.compile(r"```python\n(.*?)```", re.DOTALL)
# A call written as ``f(...)``, a lone ``...,`` argument or a ``path/to/``
# placeholder marks a sketch, not an example to run.
_SKETCH = re.compile(r"\(\s*\.\.\.\s*[,)]|^\s*\.\.\.,?\s*$|path/to/", re.MULTILINE)


def _blocks(page):
    text = (ROOT / page).read_text(encoding="utf-8")
    for match in _BLOCK.finditer(text):
        yield text.count("\n", 0, match.start()) + 2, match.group(1)


@pytest.mark.parametrize("page", PAGES)
def test_python_examples_run_as_printed(page, tmp_path, monkeypatch):
    _run_page(page, tmp_path, monkeypatch)


@pytest.mark.parametrize("page", DATA_PAGES)
def test_dataset_examples_run_as_printed(page, tmp_path, monkeypatch):
    pytest.importorskip("peritheos_datasets")
    _run_page(page, tmp_path, monkeypatch)


def _run_page(page, tmp_path, monkeypatch):
    # Example files the pages link to are read from the working directory.
    for example in (ROOT / "docs/examples").glob("*.eosmat"):
        shutil.copy(example, tmp_path / example.name)
    monkeypatch.chdir(tmp_path)
    namespace = {"__name__": "__main__"}
    executed = 0
    for line, code in _blocks(page):
        if _SKETCH.search(code):
            continue
        try:
            with contextlib.redirect_stdout(io.StringIO()), warnings.catch_warnings():
                warnings.simplefilter("ignore")
                exec(compile(code, f"{page}:{line}", "exec"), namespace)
        except DatasetError as error:
            # Observation tables are an optional package; EOS examples are not.
            if "is not installed" not in str(error):
                raise AssertionError(f"{page}:{line} failed: {error!r}") from error
        except Exception as error:
            raise AssertionError(f"{page}:{line} failed: {error!r}") from error
        executed += 1
    assert executed, f"{page} has no runnable Python example"


def test_how_to_page_covers_the_first_tasks():
    headings = re.findall(
        r"^## (.+)$", (ROOT / "docs/how-to.md").read_text(encoding="utf-8"), re.M
    )
    for task in (
        "Find a material",
        "Calculate P(V) and V(P)",
        "Calculate the thermal pressure",
        "Calculate the bulk modulus",
        "Compare two records",
        "Check whether a state is inside",
        "Export or convert",
        "Write my own EOSMAT file",
        "Fit a P-V dataset",
        "Fit a P-V-T dataset",
        "confidence band",
        "command line",
    ):
        assert any(task in heading for heading in headings), task


def test_how_to_hand_written_file_is_what_create_eosmat_builds(tmp_path):
    text = (ROOT / "docs/how-to.md").read_text(encoding="utf-8")
    (printed,) = re.findall(r"```json\n(.*?)```", text, re.DOTALL)
    path = tmp_path / "my_oxide.eosmat"
    path.write_bytes(printed.encode("utf-8"))

    document = load_eosmat(path)
    assert document == create_eosmat(
        "my_oxide",
        "XO",
        "BM3",
        {"V0": 74.7, "K0": 160, "K0_prime": 4},
        temperature_ref=300,
        name="My oxide",
        parameter_errors={"K0": 2},
        fixed_parameters=["K0_prime"],
        reference="My measurement, 2026",
    )
    assert json.loads(printed)["units"]["volume"] == "angstrom^3/conventional_unit_cell"
    record = Material.from_eosmat(
        document, require_primary_validation=False
    ).eos_records[0]
    assert record.pressure(74.7) == pytest.approx(0.0, abs=1e-12)
    assert record.parameter_errors == {"K0": 2.0}


def test_how_to_bulk_modulus_recipe_matches_the_record_pressure_derivative():
    """``record.eos`` with ``volume_scale`` is K_T = -V dP/dV of the record."""
    from peritheos import get_eos_record

    for identifier, temperature in (
        ("mgo_speziale_2001_bm3_2", 2000.0),
        ("mgo_duffy_1995_bm3_1", None),
    ):
        record = get_eos_record(identifier)
        volume, step = 70.0, 1.0e-3
        arguments = () if temperature is None else (temperature,)
        slope = (
            record.pressure(volume + step, *arguments)
            - record.pressure(volume - step, *arguments)
        ) / (2.0 * step)
        modulus = record.eos.bulk_modulus(volume * record.volume_scale, *arguments)
        assert modulus == pytest.approx(-volume * slope, rel=1.0e-6)
