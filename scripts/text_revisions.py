"""Repository maintenance: the text ledger binding the current curated wording.

Curated text reworded after the audit split keeps its original in the audit
sidecar (``superseded_record_text``, ``superseded_material_text``) or, for
the check texts, in the audit-split receipt (``check_text`` entries). Every
recovery check puts that stored original back, so on its own it says nothing
about the wording a reader sees now: the receipt's ``after_record_sha256``
and ``after_audit_sha256`` change with every edit and anyone can recompute
them.

``docs/data/text-revisions.json`` binds the current wording instead. The
rewording tools append one entry per material and run
(``scripts/apply_record_text.py``, ``scripts/apply_check_text.py``); each
entry names the tool and the date and, for every field the run changed, the
sha256 of its new value (canonical JSON, absent text as ``null``)::

    {"material": "<material>", "date": "YYYY-MM-DD",
     "tool": "scripts/apply_record_text.py",
     "fields": [{"target": "record", "identifier": "<record>",
                 "field": "notes", "sha256": "<hex>"}, ...],
     "previous_sha256": "<hex>"|null, "content_sha256": "<hex>"}

``target`` is ``record`` (``label``, ``notes``, ``validity_notes``,
``thermal_notes``), ``material`` (``notes``, ``pattern_qualification``:
``identifier`` is ``null``), ``dataset`` (``description``, ``notes``) or
``check`` (the record's ``check_text`` binding fields: ``record_note``,
``warning_reason``, ``usage_recommendation``, ``recommendation_reason``,
``assessment_qualifications``). As in ``docs/data/catalog-revisions.json``,
``content_sha256`` is the digest of every other key of the entry and
``previous_sha256`` the digest of the material's previous entry, so the
entries of a material form a chain.

:func:`verify` checks, for every field that holds a stored original, that its
current value is the latest wording the ledger binds for it (the stored
original itself when the ledger has no entry for the field). A field without
a stored original must equal its pre-split text, which the recovery checks
already enforce. A hand edit of current text therefore fails with the
material, record or dataset and the field named, whatever hashes are
recomputed in the receipt, the rights review or the dataset bindings.

What this does not achieve: the ledger holds no secret. Someone who edits a
text and appends a matching entry (digest and chain recomputed) passes
:func:`verify`, just as a hand-written catalog revision passes the revision
checks. The trust anchor is the repository history: the ledger is append-only,
and :func:`base_failures` (``--verify --base REV``) checks that the ledger at
``REV`` (for a pull request: its merge base) is an unchanged prefix of the
current one, so every text change since ``REV`` shows up as an appended,
reviewable entry naming the tool. ``--backfill`` bound the wording of the
catalog as it stood when the ledger was introduced, once; it refuses to run
over an existing ledger.

Usage::

    python scripts/text_revisions.py --verify [--base REV]
    python scripts/text_revisions.py --backfill [--date YYYY-MM-DD]

This is not an installed-package tool.
"""

from __future__ import annotations

import argparse
import copy
import datetime
import json
import subprocess
import sys
from collections.abc import Callable, Iterable, Mapping
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from peritheos._eosmat_audit import (  # noqa: E402
    MATERIAL_AUDIT_KEY,
    SUPERSEDED_DATASET_TEXT_FIELDS,
    SUPERSEDED_SOURCE_TEXT_FIELDS,
    SUPERSEDED_TEXT_FIELDS,
)
from scripts.catalog_revisions import fingerprint  # noqa: E402
from scripts.split_eosmat_audits import (  # noqa: E402
    CHECK_TEXT_BINDING_FIELDS,
    RECEIPT,
    check_text,
    dataset_text,
    record_text,
    source_text,
)

LEDGER = "docs/data/text-revisions.json"
SCHEMA = "peritheos.text-revisions.v1"
SCOPE = (
    "The current wording of curated text reworded after the audit split, one "
    "entry per material and tool run, in the order applied. Each entry names "
    "the tool and the date and holds, for every field the run changed, the "
    "sha256 of the field's new value (canonical JSON; null: absent). "
    "content_sha256 digests the other keys and previous_sha256 chains the "
    "entries of one material. A field holding a stored original "
    "(superseded_record_text, superseded_material_text or a check_text "
    "binding) must have the latest value bound here, or its original when "
    "no entry names it. Append-only; written by scripts/apply_record_text.py "
    "and scripts/apply_check_text.py (scripts/text_revisions.py --backfill "
    "bound the wording when the ledger was introduced)."
)
ENTRY_KEYS = (
    "material",
    "date",
    "tool",
    "fields",
    "previous_sha256",
    "content_sha256",
)
FIELD_KEYS = ("target", "identifier", "field", "sha256")
TARGETS = ("record", "material", "dataset", "check")
#: Key of one curated field: (target, identifier or None, field).
Key = tuple[str, Any, str]
RECORD_TOOL = "scripts/apply_record_text.py"
CHECK_TOOL = "scripts/apply_check_text.py"
BACKFILL_TOOL = "scripts/text_revisions.py --backfill"


def _normal(value: Any) -> Any:
    """Absent text (``None``, ``""`` or ``[]``) is bound as ``null``."""
    return None if value is None or value == "" or value == [] else value


def text_sha256(value: Any) -> str:
    """The digest bound for one field value."""
    return fingerprint(_normal(value))


def empty_ledger() -> dict:
    return {"schema": SCHEMA, "scope": SCOPE, "revisions": []}


def ledger_text(ledger: Mapping[str, Any]) -> str:
    """The ledger file's text."""
    return json.dumps(ledger, indent=2, ensure_ascii=False) + "\n"


def parse_ledger(data: bytes) -> dict:
    try:
        ledger = json.loads(data)
    except ValueError as error:
        raise ValueError(f"{LEDGER} is not valid JSON: {error}") from None
    if (
        not isinstance(ledger, dict)
        or ledger.get("schema") != SCHEMA
        or not isinstance(ledger.get("revisions"), list)
        or not all(isinstance(r, dict) for r in ledger["revisions"])
    ):
        raise ValueError(f"{LEDGER} is not a {SCHEMA} ledger")
    return ledger


def read_ledger(root: Path = ROOT) -> dict:
    """The ledger at ``root``; an empty ledger when the file is absent.

    An absent ledger binds nothing, so every reworded field fails
    :func:`verify`.
    """
    path = root / LEDGER
    return parse_ledger(path.read_bytes()) if path.exists() else empty_ledger()


def content_sha256(entry: Mapping[str, Any]) -> str:
    """Digest of every key of an entry except the digest itself."""
    return fingerprint({key: entry.get(key) for key in ENTRY_KEYS[:-1]})


# Current text and stored originals ------------------------------------------


def current_texts(document: Mapping[str, Any], sidecar: Mapping[str, Any]) -> dict:
    """Every curated text field of a material, by key, as the files hold it.

    ``document`` is the record file and ``sidecar`` its audit sidecar; check
    texts are read from the sidecar's evidence, which ``check`` copies.
    """
    texts: dict[Key, Any] = {("material", None, "notes"): document.get("notes")}
    for name in SUPERSEDED_SOURCE_TEXT_FIELDS:
        texts["material", None, name] = source_text(dict(document), name)
    for dataset in document.get("datasets", []):
        identifier = dataset.get("identifier")
        for name in SUPERSEDED_DATASET_TEXT_FIELDS:
            texts["dataset", identifier, name] = dataset_text(dataset, name)
    entries = sidecar.get("records", {})
    for record in document.get("eos_records", []):
        identifier = record["identifier"]
        for name in SUPERSEDED_TEXT_FIELDS:
            texts["record", identifier, name] = record_text(record, name)
        entry = entries.get(identifier)
        for name in CHECK_TEXT_BINDING_FIELDS:
            texts["check", identifier, name] = (
                None if entry is None else check_text(copy.deepcopy(entry), name)
            )
    return {key: _normal(value) for key, value in texts.items()}


def stored_originals(
    document: Mapping[str, Any],
    sidecar: Mapping[str, Any],
    binding: Mapping[str, Any] | None,
) -> dict:
    """The stored original of every field that holds one, by key."""
    originals: dict[Key, Any] = {}
    block = sidecar.get(MATERIAL_AUDIT_KEY) or {}
    if "notes" in block:
        originals["material", None, "notes"] = block["notes"]
    for name, value in block.get("source", {}).items():
        if name in SUPERSEDED_SOURCE_TEXT_FIELDS:
            originals["material", None, name] = value
    for identifier, fields in block.get("datasets", {}).items():
        for name, value in fields.items():
            if name in SUPERSEDED_DATASET_TEXT_FIELDS:
                originals["dataset", identifier, name] = value
    for identifier, entry in sidecar.get("records", {}).items():
        for name, value in (entry.get("superseded_record_text") or {}).items():
            if name in SUPERSEDED_TEXT_FIELDS:
                originals["record", identifier, name] = value
    order = [r["identifier"] for r in document.get("eos_records", [])]
    for index, fields in (binding or {}).get("check_text", []):
        if 0 <= index < len(order):
            for name, value in fields.items():
                originals["check", order[index], name] = value
    return {key: _normal(value) for key, value in originals.items()}


def describe(material: str, key: Key) -> str:
    """``material[/identifier]: <field>`` for a failure message."""
    target, identifier, name = key
    where = material if identifier is None else f"{material}/{identifier}"
    what = {
        "record": name,
        "material": "material notes" if name == "notes" else f"source.{name}",
        "dataset": f"dataset {name}",
        "check": f"check text {name}",
    }[target]
    return f"{where}: {what}"


# Ledger entries --------------------------------------------------------------


def bound_digests(entries: Iterable[Mapping[str, Any]]) -> dict:
    """The latest digest the ledger binds for each field of one material."""
    latest: dict[Key, str] = {}
    for entry in entries:
        for item in entry.get("fields", []):
            key = (item.get("target"), item.get("identifier"), item.get("field"))
            latest[key] = item.get("sha256")
    return latest


def material_entries(ledger: Mapping[str, Any], material: str) -> list[dict]:
    return [r for r in ledger["revisions"] if r.get("material") == material]


def new_entry(
    ledger: Mapping[str, Any],
    material: str,
    date: str,
    tool: str,
    before: Mapping[Key, Any],
    after: Mapping[Key, Any],
) -> dict | None:
    """The entry binding every field whose value differs between two states.

    ``before`` and ``after`` are :func:`current_texts` of the material before
    and after a run; ``None`` when nothing changed.
    """
    changed = [
        key
        for key in after
        if key in before and _normal(before[key]) != _normal(after[key])
    ]
    added = [key for key in after if key not in before and after[key] is not None]
    keys = changed + added
    if not keys:
        return None
    rank = {target: index for index, target in enumerate(TARGETS)}
    keys.sort(key=lambda k: (rank[k[0]], str(k[1] or ""), k[2]))
    previous = material_entries(ledger, material)
    entry: dict[str, Any] = {
        "material": material,
        "date": date,
        "tool": tool,
        "fields": [
            {
                "target": target,
                "identifier": identifier,
                "field": name,
                "sha256": text_sha256(after[(target, identifier, name)]),
            }
            for target, identifier, name in keys
        ],
        "previous_sha256": fingerprint(previous[-1]) if previous else None,
    }
    entry["content_sha256"] = content_sha256(entry)
    return entry


def appended(ledger: Mapping[str, Any], entries: Iterable[dict | None]) -> dict:
    """A copy of ``ledger`` with ``entries`` (``None`` skipped) appended."""
    result = copy.deepcopy(dict(ledger))
    for entry in entries:
        if entry is not None:
            result["revisions"].append(entry)
    return result


# Verification ----------------------------------------------------------------


def _files(root: Path, material: str) -> tuple[dict, dict]:
    document = json.loads(
        (root / f"peritheos/data/materials/{material}.eosmat").read_bytes()
    )
    audit = root / f"peritheos/data/audits/{material}.audit.json"
    sidecar = json.loads(audit.read_bytes()) if audit.exists() else {"records": {}}
    return document, sidecar


def _bindings(root: Path) -> dict:
    path = root / RECEIPT.relative_to(ROOT)
    return json.loads(path.read_bytes())["materials"] if path.exists() else {}


def material_failures(
    material: str,
    document: Mapping[str, Any],
    sidecar: Mapping[str, Any],
    binding: Mapping[str, Any] | None,
    entries: Iterable[Mapping[str, Any]],
) -> list[str]:
    """Fields whose current wording is not the one the ledger binds."""
    failures = []
    bound = bound_digests(entries)
    current = current_texts(document, sidecar)
    for key, original in stored_originals(document, sidecar, binding).items():
        expected = bound.get(key, text_sha256(original))
        if text_sha256(current.get(key)) != expected:
            how = (
                "is not the wording bound in"
                if key in bound
                else "differs from its stored original and has no entry in"
            )
            failures.append(
                f"{describe(material, key)} {how} {LEDGER}; reword it with "
                f"{CHECK_TOOL if key[0] == 'check' else RECORD_TOOL}"
            )
    return failures


def ledger_failures(ledger: Mapping[str, Any]) -> list[str]:
    """Entry layout, content digests and the per-material chains."""
    failures = []
    previous: dict[str, dict] = {}
    for number, entry in enumerate(ledger["revisions"]):
        name = f"{LEDGER} entry {number} ({entry.get('material')})"
        if tuple(entry) != ENTRY_KEYS:
            failures.append(f"{name}: keys differ from {ENTRY_KEYS}")
            continue
        fields = entry["fields"]
        if not isinstance(fields, list) or not fields:
            failures.append(f"{name}: fields must be a non-empty list")
        else:
            for item in fields:
                if (
                    not isinstance(item, dict)
                    or tuple(item) != FIELD_KEYS
                    or item["target"] not in TARGETS
                ):
                    failures.append(f"{name}: a field is not {FIELD_KEYS}")
        if content_sha256(entry) != entry["content_sha256"]:
            failures.append(f"{name}: a stored key differs from content_sha256")
        before = previous.get(entry["material"])
        expected = None if before is None else fingerprint(before)
        if entry["previous_sha256"] != expected:
            failures.append(f"{name}: previous_sha256 breaks the chain")
        previous[entry["material"]] = entry
    return failures


def verify(root: Path = ROOT, materials: Iterable[str] | None = None) -> list[str]:
    """Failures of the ledger and of the current wording it binds.

    ``materials`` limits the wording check to those materials (default: every
    bundled material); the ledger itself is always checked whole.
    """
    try:
        ledger = read_ledger(root)
    except ValueError as error:
        return [str(error)]
    failures = ledger_failures(ledger)
    bindings = _bindings(root)
    by_material: dict[str, list[dict]] = {}
    for entry in ledger["revisions"]:
        by_material.setdefault(entry.get("material"), []).append(entry)
    if materials is None:
        names = sorted(
            p.stem for p in (root / "peritheos/data/materials").glob("*.eosmat")
        )
    else:
        names = sorted(materials)
    for material in names:
        document, sidecar = _files(root, material)
        failures.extend(
            material_failures(
                material,
                document,
                sidecar,
                bindings.get(material),
                by_material.get(material, []),
            )
        )
    return failures


def base_failures(root: Path, read: Callable[[str], bytes | None]) -> list[str]:
    """The ledger at a base revision must be an unchanged prefix of this one.

    ``read`` returns the ledger file at the base revision (``None``: absent
    there, so nothing is required).
    """
    data = read(LEDGER)
    if data is None:
        return []
    try:
        base = parse_ledger(data)["revisions"]
        current = read_ledger(root)["revisions"]
    except ValueError as error:
        return [str(error)]
    if current[: len(base)] == base:
        return []
    for number, entry in enumerate(base):
        if number >= len(current) or current[number] != entry:
            return [
                f"{LEDGER} entry {number} ({entry.get('material')}) of the base "
                "revision was changed or removed; the ledger is append-only"
            ]
    return [f"{LEDGER} differs from its base revision"]


def _git_file(revision: str, relative: str, root: Path) -> bytes | None:
    result = subprocess.run(
        ["git", "show", f"{revision}:{relative}"],
        cwd=root,
        capture_output=True,
        check=False,
    )
    return result.stdout if result.returncode == 0 else None


# Backfill --------------------------------------------------------------------


def backfill(root: Path = ROOT, date: str | None = None) -> dict:
    """The first ledger: one entry per material binding its reworded fields.

    Binds the current value of every field that holds a stored original and
    differs from it. Refused over an existing ledger: afterwards only the
    rewording tools append. Nothing is written.
    """
    if (root / LEDGER).exists():
        raise ValueError(f"{LEDGER} exists; the backfill runs once")
    date = date or datetime.date.today().isoformat()
    ledger = empty_ledger()
    bindings = _bindings(root)
    for path in sorted((root / "peritheos/data/materials").glob("*.eosmat")):
        material = path.stem
        document, sidecar = _files(root, material)
        originals = stored_originals(document, sidecar, bindings.get(material))
        current = current_texts(document, sidecar)
        before = dict(current)
        before.update(originals)
        entry = new_entry(ledger, material, date, BACKFILL_TOOL, before, current)
        ledger = appended(ledger, [entry])
    return ledger


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    action = parser.add_mutually_exclusive_group(required=True)
    action.add_argument("--verify", action="store_true")
    action.add_argument("--backfill", action="store_true")
    parser.add_argument(
        "--base",
        metavar="REV",
        help="with --verify: the ledger at REV must be a prefix of this one",
    )
    parser.add_argument("--date", default=datetime.date.today().isoformat())
    arguments = parser.parse_args(argv)
    if arguments.backfill:
        try:
            ledger = backfill(ROOT, arguments.date)
        except ValueError as error:
            print(f"FAILED {error}; nothing was written.")
            return 1
        (ROOT / LEDGER).write_text(ledger_text(ledger), encoding="utf-8")
        fields = sum(len(entry["fields"]) for entry in ledger["revisions"])
        print(
            f"Bound {fields} reworded fields of {len(ledger['revisions'])} "
            f"materials in {LEDGER}."
        )
        failures = verify(ROOT)
    else:
        failures = verify(ROOT)
        if arguments.base:
            known = subprocess.run(
                ["git", "rev-parse", "--verify", f"{arguments.base}^{{commit}}"],
                cwd=ROOT,
                capture_output=True,
                check=False,
            )
            if known.returncode != 0:
                failures.append(f"--base {arguments.base}: no such revision")
            else:
                failures += base_failures(
                    ROOT, lambda relative: _git_file(arguments.base, relative, ROOT)
                )
    for failure in failures:
        print(f"FAILED {failure}")
    entries = len(read_ledger(ROOT)["revisions"])
    print(
        f"Verified the current curated wording against {entries} entries of "
        f"{LEDGER}"
        + (f" (append-only since {arguments.base})" if arguments.base else "")
        + f": {'ok' if not failures else f'{len(failures)} failures'}."
    )
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
