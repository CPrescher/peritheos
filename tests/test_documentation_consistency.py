import csv
import json
import re
import subprocess
import sys
from pathlib import Path

from peritheos import recalculate_eos_pressure_scale
from peritheos.eos import rt, thermal

ROOT = Path(__file__).resolve().parents[1]


def test_catalog_landing_summary_links_generated_status_counts():
    """The README names the statuses and links the generated counts."""
    manifest = json.loads(
        (ROOT / "peritheos/data/materials/manifest.json").read_text(encoding="utf-8")
    )
    counts = manifest["scientific_validation"]["counts"]
    text = " ".join((ROOT / "README.md").read_text(encoding="utf-8").split())
    assert "primary-source-validated records and qualified explicit-selection" in text
    assert "docs/reconstruction-reports/index.md" in text
    words = set(text.replace("(", " ").split())
    assert not {str(n) for n in counts.values() if n > 50} & words


def test_hand_written_guides_link_generated_counts_instead_of_repeating_them():
    """Catalog totals are generated (report index, ledger); prose links to them."""
    summary = json.loads(
        (ROOT / "docs/data/primary-eos-refits.json").read_text(encoding="utf-8")
    )["summary"]
    manifest = json.loads(
        (ROOT / "peritheos/data/materials/manifest.json").read_text(encoding="utf-8")
    )
    totals = {
        summary["total"],
        summary["parity"],
        summary["similar"],
        *manifest["scientific_validation"]["counts"].values(),
    }
    for name in (
        "validation.md",
        "catalog.md",
        "index.md",
        "api.md",
        "dioptas-integration.md",
    ):
        text = (ROOT / "docs" / name).read_text(encoding="utf-8")
        assert "reconstruction-reports/index.md" in text, name
        words = set(text.replace("*", " ").replace(",", " ").split())
        assert not {str(t) for t in totals if t > 50} & words, name


def test_material_readme_does_not_repeat_catalog_totals():
    """The installed README links the generated coverage counts instead."""
    data_root = ROOT / "peritheos/data"
    datasets: dict[str, int] = {}
    material_links = 0
    record_identifiers: set[str] = set()
    documents = 0
    eos_records = 0

    for path in sorted((data_root / "materials").glob("*.eosmat")):
        document = json.loads(path.read_text(encoding="utf-8"))
        documents += 1
        eos_records += len(document.get("eos_records", []))
        for dataset in document.get("datasets", []):
            material_links += 1
            record_identifiers.update(dataset.get("used_by_eos_records", []))
            identifier = dataset["identifier"]
            if identifier in datasets:
                continue
            if "rows" in dataset:
                row_count = len(dataset["rows"])
            else:
                resource = data_root / dataset["resource"]["path"]
                with resource.open(encoding="utf-8", newline="") as handle:
                    row_count = sum(1 for _ in csv.reader(handle)) - 1
            datasets[identifier] = row_count

    readme = (data_root / "materials/README.md").read_text(encoding="utf-8")
    assert "docs/catalog-coverage.md" in readme
    totals = {
        documents,
        eos_records,
        len(datasets),
        sum(datasets.values()),
        material_links,
        len(record_identifiers),
    }
    words = set(re.findall(r"\d[\d,]*\d|\d", readme))
    assert not {f"{t}" for t in totals} & words
    assert not {f"{t:,}" for t in totals} & words


def test_source_audit_index_is_complete_and_current():
    subprocess.run(
        [sys.executable, "scripts/generate_source_audit_index.py", "--check"],
        cwd=ROOT,
        check=True,
    )


def test_hugoniot_material_inventory_is_current():
    subprocess.run(
        [
            sys.executable,
            "-m",
            "scripts.generate_hugoniot_material_inventory",
            "--check",
        ],
        cwd=ROOT,
        check=True,
    )


def test_reference_dois_are_clickable():
    references = (ROOT / "docs/references.md").read_text(encoding="utf-8")
    for line in references.splitlines():
        if "doi:" in line.casefold():
            assert "https://doi.org/" in line.casefold()


def test_api_reference_lists_all_public_equation_classes():
    api_reference = (ROOT / "docs/api.md").read_text(encoding="utf-8")
    for name in (*rt.__all__, *thermal.__all__):
        assert f"    {name}," in api_reference or f"`{name}`" in api_reference


def test_strict_pressure_normalization_example_executes():
    normalized = recalculate_eos_pressure_scale(
        source_eos_record="tungsten_dewaele_2004_vinet_2",
        sample_volume=[31.0, 29.0, 27.0],
        target_standard_eos_record="gold_sokolova_2013_holzapfel_4",
        sample_temperature_k=298.0,
        standard_temperature_k=298.0,
        check_validity=True,
    )

    assert normalized.source_node == "tungsten_dewaele_2004_vinet_2"
    assert normalized.target_node == "gold_sokolova_2013_holzapfel_4"
    assert len(normalized.target_pressure_gpa) == 3
