"""Repository maintenance: whole materials added after the audit split.

``docs/data/catalog-material-additions.json`` records each reviewed addition
of new materials: who reviewed it, the rights statement, the fingerprint of
every new material in the scientific snapshot and the headline facts of its
records. ``scripts/catalog_revisions.py`` covers changes of materials the
catalog already had; a new material later revised there is first walked back
to the state recorded here. The historical checks remove an added material
only where its fingerprint matches. ``content_sha256`` of an addition is the
digest of its other fields; ``--verify`` also compares the recorded headline
facts with the files of every material that no revision has changed since.

Adding materials (after ``scripts/split_eosmat_audits.py --add`` and the
refit-ledger rows)::

    python scripts/catalog_additions.py REQUEST.json
    python scripts/catalog_additions.py --verify

    {"id": "<date>-<what>", "date": "YYYY-MM-DD", "reason": "<why>",
     "materials": ["<material>", ...],
     "rights": {"reviewed_by": "<name>", "date": "YYYY-MM-DD",
                "statement": "<what was reviewed>"}}

The command pins the new materials in the EOS/structure rights policy and
regenerates the rights review. It refuses when the rest of the catalog is not
the reviewed one. The rights statement is the reviewer's and is never written
by the tool. Not an installed-package tool.
"""

from __future__ import annotations

import argparse
import copy
import datetime
import hashlib
import json
import sys
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from scripts.catalog_revisions import (  # noqa: E402
    content_sha256,
    fingerprint,
    prior_revision_snapshot,
)

RECEIPT = "docs/data/catalog-material-additions.json"
SCHEMA = "peritheos.catalog-material-additions.v1"
REQUEST_KEYS = {"id", "date", "reason", "materials", "rights"}
RIGHTS_KEYS = {"reviewed_by", "date", "statement"}


def read_additions(root: Path = ROOT) -> list[dict[str, Any]]:
    """The recorded additions, oldest first (none without a receipt)."""
    path = root / RECEIPT
    if not path.exists():
        return []
    data = json.loads(path.read_bytes())
    if data.get("schema") != SCHEMA:
        raise ValueError(f"{RECEIPT}: unknown schema {data.get('schema')!r}")
    return data["additions"]


def _bound(root: Path) -> dict[str, dict[str, Any]]:
    result: dict[str, dict[str, Any]] = {}
    for addition in read_additions(root):
        for material, binding in addition["materials"].items():
            if material in result:
                raise ValueError(f"{material} is added twice in {RECEIPT}")
            result[material] = binding
    return result


def prior_additions_snapshot(snapshot: dict, root: Path = ROOT) -> dict | None:
    """Remove every added material from a scientific snapshot, verifying each.

    The snapshot must already be walked back over the catalog revisions.
    Returns ``None`` when it holds no added material.
    """
    bound = _bound(root)
    present = {d["identifier"] for d in snapshot["documents"]} & set(bound)
    if not present:
        return None
    if present != set(bound):
        raise ValueError(f"Added materials are missing: {sorted(set(bound) - present)}")
    kept = []
    for document in snapshot["documents"]:
        material = document["identifier"]
        if material not in bound:
            kept.append(document)
        elif fingerprint(document) != bound[material]["scientific_sha256"]:
            raise ValueError(f"Added material changed: {material}")
    return {**snapshot, "documents": copy.deepcopy(kept)}


def headline(material: str, root: Path) -> dict[str, dict[str, Any]]:
    """The counted facts of each record, as the files state them now."""
    record_file = json.loads(
        (root / f"peritheos/data/materials/{material}.eosmat").read_bytes()
    )
    sidecar = json.loads(
        (root / f"peritheos/data/audits/{material}.audit.json").read_bytes()
    )["records"]
    refits = {
        r["record_identifier"]: r
        for r in json.loads((root / "docs/data/primary-eos-refits.json").read_bytes())[
            "records"
        ]
    }
    result = {}
    for record in record_file["eos_records"]:
        name = record["identifier"]
        calibration = sidecar[name]["pressure_calibration"]
        result[name] = {
            "validation": sidecar[name]["evidence"]["scientific_validation"]["status"],
            "reproduction": record["check"]["reproduction"],
            "compared": record["check"]["compared"],
            "with_warning": record["check"].get("warning") is not None,
            "refit_status": refits[name]["status"],
            "calibration_status": calibration["status"],
            "recalculation": calibration["recalculation"]["status"],
            "source_doi": (record.get("reference") or {}).get("doi"),
        }
    return result


def _json_bytes(value: Any) -> bytes:
    return (json.dumps(value, indent=2, ensure_ascii=False) + "\n").encode("utf-8")


def _check_request(request: dict) -> None:
    if not isinstance(request, dict) or set(request) != REQUEST_KEYS:
        raise ValueError(f"a request has exactly the keys {sorted(REQUEST_KEYS)}")
    _check_statement(request)
    materials = request["materials"]
    if not isinstance(materials, list) or not materials:
        raise ValueError("materials must be a non-empty list")
    if len(set(materials)) != len(materials):
        raise ValueError("materials must be distinct")


def _check_statement(request: dict) -> None:
    """Identifier, dates, reason and the reviewer's rights statement."""
    rights = request["rights"]
    if not isinstance(rights, dict) or set(rights) != RIGHTS_KEYS:
        raise ValueError(f"rights has exactly the keys {sorted(RIGHTS_KEYS)}")
    texts = [request["id"], request["reason"], rights["reviewed_by"]]
    if not all(isinstance(t, str) and t.strip() for t in [*texts, rights["statement"]]):
        raise ValueError("id, reason, reviewed_by and statement must be text")
    for date in (request["date"], rights["date"]):
        datetime.date.fromisoformat(date)


def add(request: dict, root: Path = ROOT) -> None:
    """Record reviewed new materials and pin them in the rights policy."""
    from scripts.review_eos_structure_rights import POLICY, build_review
    from scripts.scientific_source_snapshot import scientific_snapshot
    from scripts.split_eosmat_audits import pre_split_bytes

    _check_request(request)
    materials = sorted(request["materials"])
    additions = read_additions(root)
    if request["id"] in {a["id"] for a in additions}:
        raise ValueError(f"{request['id']} is already in {RECEIPT}")
    policy = json.loads((root / POLICY).read_bytes())
    snapshot = scientific_snapshot(root)
    new = {d["identifier"]: d for d in snapshot["documents"]}
    if missing := sorted(set(materials) - set(new)):
        raise ValueError(f"not in the catalog: {missing}")
    pins = policy["material_sha256"]
    path = "peritheos/data/materials/{}.eosmat".format
    if known := [m for m in materials if path(m) in pins]:
        raise ValueError(f"already reviewed: {known}")
    before = {
        **snapshot,
        "documents": [
            d for d in snapshot["documents"] if d["identifier"] not in materials
        ],
    }
    if fingerprint(before) != policy["catalog_scientific_sha256"]:
        raise ValueError("the rest of the catalog is not the reviewed one")
    for material in materials:
        pins[path(material)] = hashlib.sha256(
            pre_split_bytes(material, root=root)
        ).hexdigest()
    policy["material_sha256"] = dict(sorted(pins.items()))
    policy["catalog_scientific_sha256"] = fingerprint(snapshot)
    policy["material_additions"] = RECEIPT
    addition = {
        "id": request["id"],
        "date": request["date"],
        "reason": request["reason"],
        "rights": request["rights"],
        "catalog_scientific_sha256": {
            "before": fingerprint(before),
            "after": fingerprint(snapshot),
        },
        "materials": {
            m: {
                "scientific_sha256": fingerprint(new[m]),
                "records": headline(m, root),
            }
            for m in materials
        },
    }
    additions.append({**addition, "content_sha256": content_sha256(addition)})
    receipt = {
        "schema": SCHEMA,
        "scope": (
            "New materials added after the audit split. scientific_sha256 is the "
            "material's fingerprint in the scientific snapshot when it was added; "
            "records holds the headline facts of its records at that time."
        ),
        "additions": additions,
    }
    saved = {
        name: (root / name).read_bytes() if (root / name).exists() else None
        for name in (POLICY, RECEIPT)
    }
    try:
        (root / POLICY).write_bytes(_json_bytes(policy))
        (root / RECEIPT).write_bytes(_json_bytes(receipt))
        outputs = build_review(root)
    except Exception:
        for name, data in saved.items():
            if data is None:
                (root / name).unlink(missing_ok=True)
            else:
                (root / name).write_bytes(data)
        raise
    for name, content in outputs.items():
        (root / name).write_bytes(content)


def verify(root: Path = ROOT) -> list[str]:
    """Check the recorded additions against the catalog; return the failures."""
    from scripts.review_eos_structure_rights import POLICY
    from scripts.scientific_source_snapshot import scientific_snapshot

    policy = json.loads((root / POLICY).read_bytes())
    additions = read_additions(root)
    if (policy.get("material_additions") is not None) != bool(additions):
        return [f"{POLICY} and {RECEIPT} disagree on whether materials were added"]
    snapshot = scientific_snapshot(root)
    present = {d["identifier"] for d in snapshot["documents"]}
    ledger = root / "docs/data/catalog-revisions.json"
    revisions = json.loads(ledger.read_bytes())["revisions"] if ledger.exists() else []
    for addition in additions:
        where = f"addition {addition.get('id')}"
        if content_sha256(addition) != addition.get("content_sha256"):
            return [f"{where}: the content differs from its content_sha256"]
        try:
            _check_statement(addition)
        except (KeyError, ValueError) as error:
            return [f"{where}: {error}"]
        for material, binding in addition["materials"].items():
            if material not in present:
                return [f"{where}: {material} is not in the catalog"]
            if any(r["material"] == material for r in revisions):
                continue  # Its facts changed since; the ledger accounts for that.
            if headline(material, root) != binding["records"]:
                return [f"{where}: the recorded facts of {material} differ"]
    try:
        prior_additions_snapshot(
            prior_revision_snapshot(snapshot, root) or snapshot, root
        )
    except ValueError as error:
        return [str(error)]
    return []


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("request", nargs="?", type=Path)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args(argv)
    if args.verify == (args.request is not None):
        parser.error("give a request file or --verify")
    if args.verify:
        failures = verify()
        for failure in failures:
            print(failure)
        print(f"Material additions: {'failed' if failures else 'verified'}")
        return bool(failures)
    add(json.loads(args.request.read_text(encoding="utf-8")))
    print(f"Recorded {args.request.name}; run the generators and checks next.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
