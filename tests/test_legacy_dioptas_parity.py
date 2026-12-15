"""Rust legacy-reader parity with the Python importer on the pinned Dioptas files.

Repository-only and opt-in: it needs a Rust toolchain and the 120 material
files of Dioptas 0.10.0 (``dioptas/resources/eos_database`` at the commit
pinned in ``scripts/import_dioptas_eos_database.py``), which Peritheos does not
vendor. Point ``PERITHEOS_DIOPTAS_EOS_DATABASE`` at that directory to run it::

    PERITHEOS_DIOPTAS_EOS_DATABASE=/path/to/eos_database \\
        uv run pytest tests/test_legacy_dioptas_parity.py

The Rust crate reads each unmodified format-2 file with ``load_eosmat``
(``crates/peritheos/tests/legacy_dioptas_parity_driver.rs``). The Python side
migrates the same file with the importer's ``migrate_document`` and builds an
executable ``Material`` from it. Both must reject the same files; where both
accept, every record's pressure must agree to round-off on a small V-T grid.
The documented differences are listed in ``_KNOWN_DIFFERENCE``.
"""

from __future__ import annotations

import json
import math
import os
import shutil
import subprocess
import warnings
from pathlib import Path
from typing import Any

import pytest

from peritheos.materials import Material
from scripts.import_dioptas_eos_database import migrate_document

ROOT = Path(__file__).resolve().parents[1]
DATABASE = os.environ.get("PERITHEOS_DIOPTAS_EOS_DATABASE")

pytestmark = [
    pytest.mark.skipif(
        not DATABASE, reason="set PERITHEOS_DIOPTAS_EOS_DATABASE to run"
    ),
    pytest.mark.skipif(shutil.which("cargo") is None, reason="needs cargo"),
]

# Material cards without EOS records: Python's executable Material needs a
# record; the Rust Material loads with ``eos_records`` empty.
_EMPTY_MATERIAL = "An executable Material requires at least one EOS record"


def _rust_outcomes(directory: Path, scratch: Path) -> dict[str, Any]:
    output = scratch / "rust_outcomes.json"
    environment = dict(os.environ)
    environment["PERITHEOS_LEGACY_DIOPTAS_DIR"] = str(directory)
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
    return json.loads(output.read_text(encoding="utf-8"))


def _python_material(path: Path) -> tuple[dict[str, Any], Material]:
    document = migrate_document(path)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        material = Material.from_eosmat(document, require_primary_validation=False)
    return document, material


def _close(left: float, right: float) -> bool:
    return math.isclose(left, right, rel_tol=1.0e-12, abs_tol=1.0e-12)


def test_rust_legacy_reader_matches_the_python_importer(tmp_path: Path) -> None:
    directory = Path(DATABASE or "")
    rust = _rust_outcomes(directory, tmp_path)
    assert rust, f"no *.json files in {directory}"

    compared = 0
    problems: list[str] = []
    for name, native in sorted(rust.items()):
        try:
            document, material = _python_material(directory / name)
        except Exception as error:  # noqa: BLE001 - every rejection counts
            python_error = f"{type(error).__name__}: {error}"
            if native["outcome"] == "error":
                continue
            if _EMPTY_MATERIAL in python_error and not native["records"]:
                continue
            problems.append(f"{name}: Python rejects ({python_error}), Rust loads")
            continue
        if native["outcome"] == "error":
            problems.append(f"{name}: Rust rejects ({native['detail']}), Python loads")
            continue

        # Records keep document order on both sides; identifiers differ
        # (Rust generates them from the label, the importer from the source).
        source_records = document["eos_records"]
        python_records = {record.identifier: record for record in material.eos_records}
        assert len(native["records"]) == len(source_records), name
        for native_record, source in zip(native["records"], source_records):
            label = f"{name} {native_record['identifier']}"
            if source.get("migration_corrections"):
                # The importer corrects a source model law from primary
                # evidence (Fei et al. 2007 Debye temperature); the Rust
                # reader evaluates the unmodified Dioptas record.
                continue
            record = python_records[source["identifier"]]
            if not _close(record.reference_volume, native_record["reference_volume"]):
                problems.append(f"{label}: reference volume differs")
            if not _close(
                record.reference_temperature, native_record["reference_temperature"]
            ):
                problems.append(f"{label}: reference temperature differs")
            for state in native_record["states"]:
                volume, temperature = state["volume"], state["temperature"]
                try:
                    expected = float(record.pressure(volume, temperature))
                except Exception as error:  # noqa: BLE001 - every rejection counts
                    expected = f"{type(error).__name__}: {error}"
                actual = state["pressure"]
                where = f"{label} at V={volume:g}, T={temperature:g}"
                if isinstance(expected, str) or isinstance(actual, str):
                    if isinstance(expected, str) != isinstance(actual, str):
                        problems.append(
                            f"{where}: Python {expected!r}, Rust {actual!r}"
                        )
                    continue
                compared += 1
                if not _close(expected, actual):
                    problems.append(f"{where}: Python {expected!r}, Rust {actual!r}")

    assert not problems, "\n".join(problems)
    assert compared, "no pressure was compared"
