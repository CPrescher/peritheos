"""Regenerate the repository-wide material/Hugoniot inventory CSV.

Run as ``python -m scripts.generate_hugoniot_material_inventory`` (repository
only); ``--check`` is read-only and exits non-zero when the file is stale.
"""

from __future__ import annotations

import argparse
import csv
import io
from pathlib import Path

from scripts.eosmat_io import read_material

ROOT = Path(__file__).resolve().parents[1]
MATERIALS = ROOT / "peritheos" / "data" / "materials"
OUTPUT = ROOT / "docs" / "data" / "hugoniot-material-inventory.csv"
FIELDS = (
    "material_identifier",
    "material_name",
    "formula",
    "represented_phase_or_polymorph",
    "phase_identity_source",
    "symmetry",
    "space_group",
    "formula_units_per_cell",
    "equation_kinds",
    "eos_record_count",
    "input_file",
)


def equation_kind(record: dict) -> str:
    """Return the explicit or structurally implied equation category."""
    if "equation_kind" in record:
        return str(record["equation_kind"])
    if record["eos"]["type"] == "LinearUsUpHugoniot":
        return "hugoniot"
    return "thermal" if record.get("thermal") is not None else "isothermal"


def render() -> str:
    """The inventory CSV for the material files in the checkout."""
    rows = []
    for input_path in sorted(MATERIALS.glob("*.eosmat")):
        document = read_material(input_path)
        phase = document.get("phase")
        kinds = tuple(dict.fromkeys(equation_kind(r) for r in document["eos_records"]))
        rows.append(
            {
                "material_identifier": document["identifier"],
                "material_name": document["name"],
                "formula": document["formula"],
                "represented_phase_or_polymorph": phase or document["name"],
                "phase_identity_source": (
                    "top-level phase field"
                    if phase
                    else "material name plus crystal structure"
                ),
                "symmetry": document.get("symmetry", ""),
                "space_group": document.get("space_group", ""),
                "formula_units_per_cell": document.get("formula_units_per_cell", ""),
                "equation_kinds": ";".join(kinds),
                "eos_record_count": len(document["eos_records"]),
                "input_file": input_path.relative_to(ROOT).as_posix(),
            }
        )

    stream = io.StringIO(newline="")
    writer = csv.DictWriter(stream, fieldnames=FIELDS, lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return stream.getvalue()


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--check",
        action="store_true",
        help="exit non-zero if the CSV on disk is stale; write nothing",
    )
    args = parser.parse_args()
    expected = render().encode("utf-8")
    if args.check:
        if not OUTPUT.exists() or OUTPUT.read_bytes() != expected:
            raise SystemExit(
                f"{OUTPUT.relative_to(ROOT).as_posix()} is stale; regenerate it with "
                "python -m scripts.generate_hugoniot_material_inventory"
            )
    else:
        OUTPUT.write_bytes(expected)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
