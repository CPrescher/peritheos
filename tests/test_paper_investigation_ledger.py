import json
import subprocess
import sys
from collections import Counter
from pathlib import Path

from tests.catalog_state import added_records

ROOT = Path(__file__).resolve().parents[1]
AUDIT_PATH = ROOT / "peritheos" / "data" / "primary-source-audit.json"
NONPRODUCTION_PATH = ROOT / "docs" / "data" / "nonproduction-paper-investigations.json"
LEDGER_PATH = ROOT / "docs" / "paper-investigation-ledger.md"


def test_paper_investigation_ledger_is_complete_and_current():
    audit = json.loads(AUDIT_PATH.read_text(encoding="utf-8"))["records"]
    nonproduction = json.loads(NONPRODUCTION_PATH.read_text(encoding="utf-8"))["papers"]

    def key(row):
        if row.get("doi"):
            return ("doi", row["doi"].lower())
        return ("url", row["primary_source_check"]["access_url"])

    paper_keys = {key(row) for row in audit}

    # Papers of the records curated before the catalog revision ledger.
    added = added_records()
    assert len({key(row) for row in audit if row["record"] not in added}) == 273
    assert len(nonproduction) >= 41
    assert {row["outcome"] for row in nonproduction} == {
        "withheld_unreproduced",
        "deferred_incomplete_model",
        "direct_refit_unavailable",
    }
    subprocess.run(
        [sys.executable, "scripts/generate_paper_investigation_ledger.py", "--check"],
        cwd=ROOT,
        check=True,
    )
    ledger = LEDGER_PATH.read_text(encoding="utf-8")
    assert f"**{len(paper_keys) + len(nonproduction)} primary papers**" in ledger
    assert "| Reproduced |" in ledger
    assert "| Coefficient parity not achieved |" in ledger
    assert "| Direct refit unavailable |" in ledger
    assert "| Source reconstruction | 2 |" in ledger
    assert "Two published B2 FeSi candidates withheld" in ledger
    assert "two independent Peritheos refits added" in ledger
    assert "Katsura et al. (2004)" in ledger
    assert "Wang et al. (2026)" in ledger
    wang = next(line for line in ledger.splitlines() if "[Wang et al. (1996)]" in line)
    assert "| Partly reproduced | 5 |" in wang
    assert "independent thermal refit reproduced" in wang
    assert "5 parity" not in wang
    assert (
        "Zhang et al. (2025)</a>" not in ledger
        and "3 final-input parity, upstream reduction partial" in ledger
    )


def test_source_reconstruction_does_not_count_as_an_independent_paper_refit():
    from scripts.generate_paper_investigation_ledger import classify

    assert classify(Counter(source_reconstruction=2)) == "source_reconstruction"
    assert (
        classify(Counter(parity=1, source_reconstruction=2)) == "partial_reproduction"
    )
    assert classify(Counter(not_refittable=1)) == "direct_refit_unavailable"


def test_brucite_thermal_nonparity_is_not_hidden_by_isotherm_agreement():
    from scripts.generate_paper_investigation_ledger import build_papers

    papers, _ = build_papers()
    paper = next(
        p
        for p in papers
        if str(p.get("doi", "")).lower() == "10.1007/s00269-003-0353-z"
    )
    assert paper["outcome"] == "partial_reproduction"
    assert "not reproduced and not recommended" in paper["reproduction_summary"]
    assert len(paper["records"]) == 3
    assert all("refit" not in r["record_identifier"] for r in paper["records"])
