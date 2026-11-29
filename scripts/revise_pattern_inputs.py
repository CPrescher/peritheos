"""Repository maintenance: correct the text of the calculated-pattern inputs.

``peritheos/data/calculated-pattern-inputs.json`` describes the input model of
each calculated reference pattern; its ``qualification`` sentences are copied
into each material's ``source.pattern_qualification``. The replacement receipt
``docs/data/calculated-pattern-replacement.json`` pins the manifest by
``inputs_sha256``, the rights policy pins the receipt
(``calculated_pattern_replacement.sha256``) and the generated rights review
copies that pin. The CIF review ``peritheos/data/datasets/cif-license-review.json``
repeats the sentence for its COD file.

This tool rewrites only those ``qualification`` texts, never a lattice, site,
checksum or license field, and re-issues every pin in one run:

- the manifest's ``qualification`` of each named material;
- the receipt's ``inputs_sha256``, with a dated entry in ``inputs_revisions``
  holding the previous hash, the reason and each replaced text, so restoring
  the stored texts gives back the previous manifest byte for byte;
- the policy pin of the receipt and the regenerated rights review
  (``scripts/review_eos_structure_rights.py``);
- the ``qualification`` of each named file in the CIF review, with a dated
  entry in its ``text_corrections`` (that review hashes only the CIF files;
  its license statements are unchanged).

Request file (JSON)::

    {"date": "YYYY-MM-DD", "decided_by": "<name>", "reason": "<why>",
     "inputs": {"<material>": {"before": str, "after": str}},
     "cif_review": {"<CIF file name>": {"before": str, "after": str}}}

A change is refused when ``before`` differs from the file, when the manifest is
not the one the receipt pins, or when a guard fails:

``numbers``
    a number in an ``after`` text (decimals and integers of two or more
    digits) that is not in the ``before`` text, the manifest entry, the
    material's record file or one of its bundled dataset resources (for a CIF
    review row: the same files of the material whose input is that CIF).
    A statement must be provable from a bundled file;
``forbidden_text``
    a repository path in an ``after`` text.

``--allow MATERIAL:GUARD`` (or ``FILE:GUARD``) overrides one guard.

Then rewrite each material's ``source.pattern_qualification`` with
``scripts/apply_record_text.py`` (``"(material)"`` entry); it must equal the
manifest. ``--verify`` walks ``inputs_revisions`` back to the first pinned
manifest, checks every pin, the CIF review's correction chain and that every
record's ``source.pattern_qualification`` equals the manifest.

Usage::

    python scripts/revise_pattern_inputs.py REQUEST.json --check
    python scripts/revise_pattern_inputs.py REQUEST.json
    python scripts/revise_pattern_inputs.py --verify

This is not an installed-package tool.
"""

from __future__ import annotations

import argparse
import copy
import hashlib
import json
import sys
from collections.abc import Mapping
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from scripts.apply_record_text import (  # noqa: E402
    FORBIDDEN_TEXT,
    _values,
    known_number,
    pattern_input_text,
    text_numbers,
)

INPUTS = "peritheos/data/calculated-pattern-inputs.json"
RECEIPT = "docs/data/calculated-pattern-replacement.json"
POLICY = "docs/data/eos-structure-rights-policy.json"
CIF_REVIEW = "peritheos/data/datasets/cif-license-review.json"
GUARDS = ("numbers", "forbidden_text")
REVISIONS_KEY = "inputs_revisions"
CORRECTIONS_KEY = "text_corrections"


def _sha(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _dump(value: Any) -> bytes:
    return (json.dumps(value, indent=2, ensure_ascii=False) + "\n").encode("utf-8")


def _load(root: Path, relative: str) -> Any:
    return json.loads((root / relative).read_bytes())


def material_numbers(root: Path, material: str, entry: Mapping[str, Any]) -> set:
    """Numbers a bundled file proves for ``material``: its manifest entry, its
    record file and the bytes of its bundled dataset resources."""
    allowed = set(_values(entry))
    path = root / f"peritheos/data/materials/{material}.eosmat"
    if path.exists():
        document = json.loads(path.read_bytes())
        allowed |= set(_values({k: v for k, v in document.items() if k != "peaks"}))
        for dataset in document.get("datasets", []):
            resource = (dataset.get("resource") or {}).get("path")
            if resource and (root / "peritheos/data" / resource).is_file():
                text = (root / "peritheos/data" / resource).read_text(encoding="utf-8")
                allowed |= set(_values(text.replace(",", " ")))
    return allowed


def _guards(after: str, allowed: set) -> list[tuple[str, str]]:
    failed = []
    unknown = sorted(
        {t for t in text_numbers(after) if not known_number(t, allowed, rounding=False)}
    )
    if unknown:
        failed.append(("numbers", f"not in a bundled file: {', '.join(unknown)}"))
    found = [w for w in FORBIDDEN_TEXT if w in after]
    if found:
        failed.append(("forbidden_text", ", ".join(repr(w) for w in found)))
    return failed


def plan(
    request: Mapping[str, Any], *, allow: set[str] = frozenset(), root: Path = ROOT
) -> tuple[dict[str, bytes], list[str], list[str]]:
    """New file bytes by path, refusals and overrides; nothing is written.

    The rights review is regenerated by :func:`apply`, after the policy pin.
    """
    refusals: list[str] = []
    allowed_overrides: list[str] = []
    for key in ("date", "decided_by", "reason"):
        if not isinstance(request.get(key), str) or not request[key].strip():
            refusals.append(f"request: {key} must be non-empty text")
    inputs_bytes = (root / INPUTS).read_bytes()
    receipt_bytes = (root / RECEIPT).read_bytes()
    inputs = json.loads(inputs_bytes)
    receipt = json.loads(receipt_bytes)
    if _sha(inputs_bytes) != receipt["inputs_sha256"]:
        refusals.append(f"{INPUTS} is not the manifest {RECEIPT} pins; run --verify")
    if _dump(inputs) != inputs_bytes:
        refusals.append(f"{INPUTS} is not in its canonical layout")
    changes = []
    proved: dict[str, set] = {}
    for material, entry in sorted((request.get("inputs") or {}).items()):
        model = inputs["materials"].get(material)
        if model is None:
            refusals.append(f"{material}: not in {INPUTS}")
            continue
        before, after = entry.get("before"), entry.get("after")
        if before != model.get("qualification"):
            refusals.append(f"{material}: before differs from the manifest")
            continue
        if not isinstance(after, str) or not after.strip() or after == before:
            refusals.append(f"{material}: after must be new non-empty text")
            continue
        allowed = material_numbers(root, material, model) | set(_values(before))
        proved[model.get("resource", "")] = allowed
        for guard, detail in _guards(after, allowed):
            if f"{material}:{guard}" in allow:
                allowed_overrides.append(f"{material}:{guard} ({detail})")
            else:
                refusals.append(f"{material}: guard {guard}: {detail}")
        changes.append(
            {
                "material": material,
                "field": "qualification",
                "before": before,
                "after": after,
            }
        )
    review_bytes = (root / CIF_REVIEW).read_bytes()
    review = json.loads(review_bytes)
    corrections = []
    for name, entry in sorted((request.get("cif_review") or {}).items()):
        row = next((r for r in review["files"] if r.get("file") == name), None)
        if row is None:
            refusals.append(f"{name}: not in {CIF_REVIEW}")
            continue
        before, after = entry.get("before"), entry.get("after")
        if before != row.get("qualification"):
            refusals.append(f"{name}: before differs from the CIF review")
            continue
        if not isinstance(after, str) or not after.strip() or after == before:
            refusals.append(f"{name}: after must be new non-empty text")
            continue
        allowed = (
            set(_values(row))
            | set(_values(before))
            | proved.get(f"datasets/{name}", set())
        )
        for guard, detail in _guards(after, allowed):
            if f"{name}:{guard}" in allow:
                allowed_overrides.append(f"{name}:{guard} ({detail})")
            else:
                refusals.append(f"{name}: guard {guard}: {detail}")
        corrections.append(
            {
                "date": request.get("date"),
                "file": name,
                "field": "qualification",
                "before": before,
                "after": after,
                "reason": request.get("reason"),
            }
        )
    if not changes and not corrections:
        refusals.append("request: nothing to change")
    if refusals:
        return {}, refusals, allowed_overrides
    files: dict[str, bytes] = {}
    if changes:
        new_inputs = copy.deepcopy(inputs)
        for change in changes:
            new_inputs["materials"][change["material"]]["qualification"] = change[
                "after"
            ]
        files[INPUTS] = _dump(new_inputs)
        new_receipt = {}
        revision = {
            "date": request["date"],
            "decided_by": request["decided_by"],
            "reason": request["reason"],
            "previous_inputs_sha256": receipt["inputs_sha256"],
            "inputs_sha256": _sha(files[INPUTS]),
            "changes": changes,
        }
        for key, value in receipt.items():
            if key == REVISIONS_KEY:
                continue
            new_receipt[key] = value
            if key == "inputs_sha256":
                new_receipt[key] = revision["inputs_sha256"]
                new_receipt[REVISIONS_KEY] = [*receipt.get(REVISIONS_KEY, []), revision]
        files[RECEIPT] = _dump(new_receipt)
        policy = _load(root, POLICY)
        policy["calculated_pattern_replacement"]["sha256"] = _sha(files[RECEIPT])
        files[POLICY] = _dump(policy)
    if corrections:
        new_review = copy.deepcopy(review)
        for correction in corrections:
            row = next(
                r for r in new_review["files"] if r["file"] == correction["file"]
            )
            row["qualification"] = correction["after"]
        new_review[CORRECTIONS_KEY] = [*review.get(CORRECTIONS_KEY, []), *corrections]
        files[CIF_REVIEW] = _dump(new_review)
    return files, [], allowed_overrides


def apply(files: Mapping[str, bytes], root: Path = ROOT) -> list[str]:
    """Write ``files``, regenerate the rights review and verify; roll back on error."""
    from scripts.review_eos_structure_rights import build_review

    touched: dict[str, bytes] = {}
    try:
        for relative, data in files.items():
            touched[relative] = (root / relative).read_bytes()
            (root / relative).write_bytes(data)
        for relative, data in build_review(root).items():
            path = root / relative
            if path.read_bytes() != data:
                touched.setdefault(relative, path.read_bytes())
                path.write_bytes(data)
        # The records are rewritten next, with scripts/apply_record_text.py.
        failures = verify(root, records=False)
        if failures:
            raise ValueError("; ".join(failures))
    except Exception:
        for relative, data in touched.items():
            (root / relative).write_bytes(data)
        raise
    return sorted(touched)


def walk_back(root: Path = ROOT) -> tuple[bytes, list[str]]:
    """The first pinned manifest, recovered from the current one, and failures."""
    failures = []
    data = (root / INPUTS).read_bytes()
    receipt = _load(root, RECEIPT)
    if _sha(data) != receipt["inputs_sha256"]:
        failures.append(f"{INPUTS} differs from inputs_sha256 in {RECEIPT}")
    for revision in reversed(receipt.get(REVISIONS_KEY, [])):
        if _sha(data) != revision["inputs_sha256"]:
            failures.append(f"inputs revision {revision['date']}: hash chain broken")
            break
        manifest = json.loads(data)
        for change in revision["changes"]:
            entry = manifest["materials"][change["material"]]
            if entry.get(change["field"]) != change["after"]:
                failures.append(
                    f"inputs revision {revision['date']}: {change['material']} "
                    f"{change['field']} is not the revised text"
                )
            entry[change["field"]] = change["before"]
        data = _dump(manifest)
        if _sha(data) != revision["previous_inputs_sha256"]:
            failures.append(
                f"inputs revision {revision['date']}: restoring the replaced texts "
                "does not give previous_inputs_sha256"
            )
            break
    return data, failures


def verify(root: Path = ROOT, *, records: bool = True) -> list[str]:
    """Every pin, the revision chains and (``records``) record/manifest agreement."""
    from scripts.review_eos_structure_rights import build_review

    _, failures = walk_back(root)
    policy = _load(root, POLICY)
    if policy["calculated_pattern_replacement"]["sha256"] != _sha(
        (root / RECEIPT).read_bytes()
    ):
        failures.append(f"{POLICY} does not pin the current {RECEIPT}")
    for relative, data in build_review(root).items():
        if (root / relative).read_bytes() != data:
            failures.append(f"{relative} is stale; regenerate the rights review")
    review = _load(root, CIF_REVIEW)
    latest: dict[tuple[str, str], str] = {}
    for correction in review.get(CORRECTIONS_KEY, []):
        key = (correction["file"], correction["field"])
        if key in latest and latest[key] != correction["before"]:
            failures.append(f"{CIF_REVIEW}: correction chain of {key} is broken")
        latest[key] = correction["after"]
    for (name, field), text in latest.items():
        row = next((r for r in review["files"] if r.get("file") == name), {})
        if row.get(field) != text:
            failures.append(
                f"{CIF_REVIEW}: {name} {field} is not its latest correction"
            )
    if records:
        failures.extend(f"{m}: {d}" for m, d in record_mismatches(root))
    return failures


def record_mismatches(root: Path = ROOT) -> list[tuple[str, str]]:
    """Materials whose ``source.pattern_qualification`` differs from the manifest."""
    inputs = _load(root, INPUTS)["materials"]
    result = []
    for material in sorted(inputs):
        document = _load(root, f"peritheos/data/materials/{material}.eosmat")
        source = document.get("source") or {}
        if source.get("pattern_input_model") != material:
            result.append((material, "source.pattern_input_model does not name it"))
        elif source.get("pattern_qualification") != pattern_input_text(document, root):
            result.append(
                (material, "source.pattern_qualification differs from the manifest")
            )
    return result


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("request", nargs="?", type=Path)
    parser.add_argument("--check", action="store_true", help="dry run")
    parser.add_argument("--verify", action="store_true")
    parser.add_argument("--allow", action="append", default=[], metavar="NAME:GUARD")
    arguments = parser.parse_args(argv)
    if arguments.verify:
        failures = verify()
        for failure in failures:
            print(f"FAILED {failure}")
        print(
            "Verified the calculated-pattern inputs, receipt, policy pin, rights "
            f"review and CIF review: {'ok' if not failures else f'{len(failures)} failures'}."
        )
        return 1 if failures else 0
    if arguments.request is None:
        parser.error("a request file is required unless --verify is given")
    for item in arguments.allow:
        name, _, guard = item.partition(":")
        if not name or guard not in GUARDS:
            parser.error(f"--allow {item!r}: expected NAME:GUARD, GUARD in {GUARDS}")
    request = json.loads(arguments.request.read_text(encoding="utf-8"))
    files, refusals, overrides = plan(request, allow=set(arguments.allow))
    for line in overrides:
        print(f"ALLOWED {line}")
    for line in refusals:
        print(f"REFUSED {line}")
    if refusals:
        return 1
    if arguments.check:
        for relative, data in files.items():
            old = (ROOT / relative).read_bytes()
            print(f"WOULD-CHANGE {relative}: sha256 {_sha(old)} -> {_sha(data)}")
        print(
            "WOULD-CHANGE peritheos/data/eos-structure-rights-review.json "
            "(regenerated: policy_sha256 and calculated_pattern_replacement.sha256)"
        )
        return 0
    for relative in apply(files):
        print(f"CHANGED {relative}")
    for material, detail in record_mismatches():
        print(
            f"PENDING {material}: {detail}; rewrite it with scripts/apply_record_text.py"
        )
    return 0


if __name__ == "__main__":
    sys.exit(main())
