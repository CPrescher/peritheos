"""Pyrite records: source values, tables, equation mapping and refits."""

import hashlib
import json

import numpy as np
import pytest

from peritheos import get_material_document
from scripts import reproduce_pyrite_thompson_2016 as audit

SHA256 = {
    audit.S1: "58992b469116dfe5a049ef6c58411dca85275c94e667a581757b2e3e8e1d9985",
    audit.NE1: "655d18e136776369f6346459c8b7c16b5ef11a83d4d044a729ca4755017af1aa",
}


@pytest.mark.parametrize("path", SHA256)
def test_tables_are_the_checked_transcriptions(path):
    assert hashlib.sha256(path.read_bytes()).hexdigest() == SHA256[path]


def test_table_shapes_and_source_extrema():
    pressure, _, volume, _, temperature, _ = audit.thompson_rows()
    assert len(pressure) == 58
    assert np.count_nonzero(temperature == 300) == 12
    assert (pressure.min(), pressure.max(), temperature.max()) == (3.10, 78.75, 2446)
    assert (volume.min(), volume.max()) == (18.321, 23.448)
    assert len(audit.merkel_rows()[0]) == 8


def test_peritheos_matches_the_source_equations():
    for check in audit.native_checks(audit.CARD).values():
        assert check["max_pressure_difference_gpa"] < 1e-6
        assert check["max_volume_roundtrip_a3"] < 1e-6


def test_debye_term_against_high_temperature_limit():
    # Dulong-Petit: 9R per mole of FeS2, with the first quantum correction.
    theta, t = 100.0, 3000.0
    expected = 9 * audit.GAS_CONSTANT * (t - 3 * theta / 8 + theta**2 / (20 * t))
    assert audit.debye_energy(theta, t) == pytest.approx(expected, rel=1e-7)


def test_gamma0_follows_from_table_2():
    gamma = audit.reproduce()["gamma0_from_table2"]
    assert gamma[audit.VINET] == pytest.approx(1.39, abs=0.01)
    assert gamma[audit.BM3] == pytest.approx(1.40, abs=0.01)


@pytest.mark.parametrize("record", audit.PUBLISHED)
def test_refits_recover_the_published_coefficients(record):
    stored = next(
        r
        for r in get_material_document("pyrite")["eos_records"]
        if r["identifier"] == record
    )
    outcome = audit.ledger_outcome(stored)
    assert outcome["status"] == "parity"
    for row in outcome["parameters"]:
        assert abs(row["difference"]) <= row["published_error"]


def test_report_is_current():
    saved = json.loads(audit.REPORT.read_text(encoding="utf-8"))
    assert audit._close(audit.reproduce(), saved)
