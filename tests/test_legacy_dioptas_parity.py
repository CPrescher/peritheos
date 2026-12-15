"""Rust and Python readers of the pinned Dioptas format-2 files agree.

Repository-only and opt-in: it needs a Rust toolchain and the 120 material
files of Dioptas 0.10.0 (``dioptas/resources/eos_database`` at the commit
pinned in ``scripts/import_dioptas_eos_database.py``), which Peritheos does not
vendor. Point ``PERITHEOS_DIOPTAS_EOS_DATABASE`` at that directory to run it::

    PERITHEOS_DIOPTAS_EOS_DATABASE=/path/to/eos_database \\
        uv run pytest tests/test_legacy_dioptas_parity.py

The Rust crate reads each unmodified format-2 file with ``load_eosmat``
(``crates/peritheos/tests/legacy_dioptas_parity_driver.rs``). It is compared
with two Python routes:

- ``Material.from_eosmat(load_eosmat(path), require_primary_validation=False)``
  reads the same unmodified file; every pressure must be bit-identical when
  SciPy's gas constant is the exact CODATA value the crate uses, and agree to
  1e-10 relative otherwise (see ``_EXACT_GAS_CONSTANT``).
- The importer's ``migrate_document`` followed by ``Material.from_eosmat``;
  pressures must agree to round-off. The importer corrects the Debye law of
  the Fei et al. (2007) records, so records with ``migration_corrections``
  are not compared on this route.

Both routes must reject the same files as Rust. A material card without EOS
records loads in Rust with ``eos_records`` empty, while Python's executable
``Material`` needs a record.
"""

from __future__ import annotations

import json
import math
import os
import shutil
import subprocess
import warnings
from pathlib import Path
from typing import Any, Callable

import pytest
import scipy.constants

from peritheos.eosmat import load_eosmat
from peritheos.materials import EOSRecord, Material
from scripts.import_dioptas_eos_database import migrate_document

ROOT = Path(__file__).resolve().parents[1]
DATABASE = os.environ.get("PERITHEOS_DIOPTAS_EOS_DATABASE")

pytestmark = [
    pytest.mark.skipif(
        not DATABASE, reason="set PERITHEOS_DIOPTAS_EOS_DATABASE to run"
    ),
    pytest.mark.skipif(shutil.which("cargo") is None, reason="needs cargo"),
]

_EMPTY_MATERIAL = "An executable Material requires at least one EOS record"


@pytest.fixture(scope="module")
def rust_outcomes(tmp_path_factory: pytest.TempPathFactory) -> dict[str, Any]:
    output = tmp_path_factory.mktemp("legacy_dioptas") / "rust_outcomes.json"
    environment = dict(os.environ)
    environment["PERITHEOS_LEGACY_DIOPTAS_DIR"] = str(DATABASE)
    environment["PERITHEOS_LEGACY_DIOPTAS_OUTCOMES"] = str(output)
    completed = subprocess.run(
        [
            "cargo",
            "test",
            "--quiet",
            "-p",
            "peritheos",
            "--test",
            "legacy_dioptas_parity_driver",
            "--",
            "--ignored",
        ],
        cwd=ROOT,
        env=environment,
        check=False,
        capture_output=True,
        encoding="utf-8",
    )
    assert completed.returncode == 0, completed.stdout + completed.stderr
    outcomes = json.loads(output.read_text(encoding="utf-8"))
    assert outcomes, f"no *.json files in {DATABASE}"
    return outcomes


def _direct(path: Path) -> list[tuple[dict[str, Any], EOSRecord]]:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        material = Material.from_eosmat(
            load_eosmat(path), require_primary_validation=False
        )
    return [({}, record) for record in material.eos_records]


def _imported(path: Path) -> list[tuple[dict[str, Any], EOSRecord]]:
    document = migrate_document(path)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        material = Material.from_eosmat(document, require_primary_validation=False)
    records = {record.identifier: record for record in material.eos_records}
    # Records keep document order; the importer's identifiers differ from the
    # ones the readers generate from the label.
    return [
        (source, records[source["identifier"]]) for source in document["eos_records"]
    ]


# The Rust crate uses the exact CODATA 2018 gas constant. SciPy releases that
# give scipy.constants.R as the rounded 8.314462618 make Python's Debye and
# Einstein heat capacities about 1.8e-11 smaller in relative terms, so values
# are bit-identical only where SciPy's R is the exact one.
_EXACT_GAS_CONSTANT = scipy.constants.R == 8.31446261815324
_REL_TOL = 1.0e-12 if _EXACT_GAS_CONSTANT else 1.0e-10


def _same(left: float, right: float, exact: bool) -> bool:
    if exact and _EXACT_GAS_CONSTANT:
        return left == right
    return math.isclose(left, right, rel_tol=_REL_TOL, abs_tol=1.0e-12)


def _compare(
    rust: dict[str, Any],
    read: Callable[[Path], list[tuple[dict[str, Any], EOSRecord]]],
    exact: bool,
) -> None:
    directory = Path(DATABASE or "")
    compared = 0
    problems: list[str] = []
    for name, native in sorted(rust.items()):
        try:
            records = read(directory / name)
        except Exception as error:  # noqa: BLE001 - every rejection counts
            python_error = f"{type(error).__name__}: {error}"
            assert not isinstance(error, KeyError), f"{name}: {python_error}"
            if native["outcome"] == "error":
                continue
            if _EMPTY_MATERIAL in python_error and not native["records"]:
                continue
            problems.append(f"{name}: Python rejects ({python_error}), Rust loads")
            continue
        if native["outcome"] == "error":
            problems.append(f"{name}: Rust rejects ({native['detail']}), Python loads")
            continue

        assert len(native["records"]) == len(records), name
        for native_record, (source, record) in zip(native["records"], records):
            label = f"{name} {native_record['identifier']}"
            if exact and record.identifier != native_record["identifier"]:
                problems.append(f"{label}: Python identifier {record.identifier!r}")
            if source.get("migration_corrections"):
                continue
            for key, value in (
                ("reference_volume", record.reference_volume),
                ("reference_temperature", record.reference_temperature),
            ):
                if not _same(value, native_record[key], exact):
                    problems.append(f"{label}: {key} {value!r}")
            for state in native_record["states"]:
                volume, temperature = state["volume"], state["temperature"]
                try:
                    expected: Any = float(record.pressure(volume, temperature))
                except Exception as error:  # noqa: BLE001 - every rejection counts
                    expected = f"{type(error).__name__}: {error}"
                actual = state["pressure"]
                where = f"{label} at V={volume!r}, T={temperature!r}"
                if isinstance(expected, str) or isinstance(actual, str):
                    if isinstance(expected, str) != isinstance(actual, str):
                        problems.append(
                            f"{where}: Python {expected!r}, Rust {actual!r}"
                        )
                    continue
                compared += 1
                if not _same(expected, actual, exact):
                    problems.append(f"{where}: Python {expected!r}, Rust {actual!r}")

    assert not problems, "\n".join(problems)
    assert compared, "no pressure was compared"


def test_python_reads_unmodified_files_bit_identically_to_rust(
    rust_outcomes: dict[str, Any],
) -> None:
    _compare(rust_outcomes, _direct, exact=True)


def test_rust_legacy_reader_matches_the_python_importer(
    rust_outcomes: dict[str, Any],
) -> None:
    _compare(rust_outcomes, _imported, exact=False)
