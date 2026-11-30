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
(``scripts/apply_record_text.py``, ``scripts/apply_check_text.py``), and so
does ``scripts/apply_catalog_revision.py`` when a revision or its undo
changes a field the ledger binds (a derived ``assessment_qualifications``);
each entry names the tool and the date and, for every field the run changed,
the sha256 of its new value (canonical JSON of the value as stored; an absent
field is ``null``, which differs from an empty ``""`` or ``[]``)::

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

:func:`verify` checks every field that holds a stored original or that the
ledger names: its current value must be the latest value the ledger binds for
it (the stored original itself when the ledger has never named the field). A
field neither holds must equal its pre-split text, which the recovery checks
already enforce. A tool that returns a field to its stored original removes
the original and appends an entry binding that value, so a revert by hand
(original removed, the ledger's latest entry still naming the reworded text)
fails too. A hand edit of current text therefore fails with the material,
record or dataset and the field named, whatever hashes are recomputed in the
receipt, the rights review or the dataset bindings. A field of a record that
is no longer in the file (a catalog revision's undo removed it) is not
checked.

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

What plain ``--verify`` cannot see and only ``--base`` catches:

- dropping a material's last entries while putting back the wording an
  earlier entry binds (a consistent, older-looking state);
- reordering entries of different materials (each material's chain is
  intact);
- an earlier entry rewritten with its digests and every later chain link
  recomputed.

Two branches that both append entries for the same material conflict: after
a rebase the second branch's ``previous_sha256`` no longer names the other
branch's entry and ``--verify`` reports the broken chain. Do not edit the
ledger; drop the branch's ledger and text changes and run the tool again on
the rebased tree.

If ``--verify`` reports a field, restore the bound wording and the ledger
from version control (``git checkout <base> -- <files>``), then make the
change through the tool. ``--refresh-scope`` rewrites only the ledger's
``scope`` statement after this module changes it; no entry changes.

Usage::

    python scripts/text_revisions.py --verify [--base REV]
    python scripts/text_revisions.py --backfill [--date YYYY-MM-DD]
    python scripts/text_revisions.py --refresh-scope

This is not an installed-package tool.
"""

from __future__ import annotations

import argparse
import copy
import datetime
import json
import re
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
    "sha256 of the field's new value (canonical JSON of the stored value; "
    "null: absent, which differs from an empty text or list). content_sha256 "
    "digests the other keys and previous_sha256 chains the entries of one "
    "material. A field holding a stored original (superseded_record_text, "
    "superseded_material_text or a check_text binding) or named here must "
    "hold the latest value bound here, or its original when no entry names "
    "it. Append-only; written by scripts/apply_record_text.py, "
    "scripts/apply_check_text.py and, for derived values of bound fields, "
    "scripts/apply_catalog_revision.py (scripts/text_revisions.py --backfill "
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
REVISION_TOOL = "scripts/apply_catalog_revision.py"
BACKFILL_TOOL = "scripts/text_revisions.py --backfill"
#: The only tools that write entries.
TOOLS = (RECORD_TOOL, CHECK_TOOL, REVISION_TOOL, BACKFILL_TOOL)
_DATE = re.compile(r"[0-9]{4}-[0-9]{2}-[0-9]{2}\Z")


def text_sha256(value: Any) -> str:
    """The digest bound for one field value, as stored (``None``: absent)."""
    return fingerprint(value)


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
    return texts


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
    return originals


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
    only: Iterable[Key] | None = None,
) -> dict | None:
    """The entry binding every field whose value differs between two states.

    ``before`` and ``after`` are :func:`current_texts` of the material before
    and after a run; a field missing from ``after`` (its record is gone) is
    absent (``None``). Without ``only``, every field whose value changed is
    bound. With ``only``, exactly those fields are considered, and each is
    bound when its value after the run differs from the latest value the
    ledger binds for it (or, when the ledger has never named it, from its
    value before): a removed record's named fields are bound as absent, and a
    re-added record's fields are bound again. ``None`` when nothing changed.
    """
    if tool not in TOOLS:
        raise ValueError(f"{tool!r} is not a tool that writes {LEDGER}")
    if only is None:
        changed = [k for k in after if k in before and before[k] != after[k]]
        added = [k for k in after if k not in before and after[k] is not None]
        keys = changed + added
    else:
        latest = bound_digests(material_entries(ledger, material))
        keys = [
            key
            for key in set(only)
            if (
                text_sha256(after.get(key)) != latest[key]
                if key in latest
                else before.get(key) != after.get(key)
            )
        ]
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
                "sha256": text_sha256(after.get((target, identifier, name))),
            }
            for target, identifier, name in keys
        ],
        "previous_sha256": fingerprint(previous[-1]) if previous else None,
    }
    entry["content_sha256"] = content_sha256(entry)
    return entry


def revision_entry(
    ledger: Mapping[str, Any],
    material: str,
    date: str,
    before: tuple[Mapping[str, Any], Mapping[str, Any]],
    after: tuple[Mapping[str, Any], Mapping[str, Any]],
    binding: Mapping[str, Any] | None,
) -> dict | None:
    """The catalog revision tool's entry for bound fields it changed.

    ``before`` and ``after`` are the record file and sidecar around a
    revision or its undo. Only fields holding a stored original (before or
    after) or named in the ledger are bound: a derived value of a bound check
    field (``assessment_qualifications``); the fields of a record the undo of
    its addition removes, bound as absent, so the ledger never names wording
    of a record that is gone; and the text of a record re-added under an
    identifier the ledger names. Other text a revision adds is checked by
    recovery, as for any field without an original.
    """
    keys = (
        set(stored_originals(*before, binding))
        | set(stored_originals(*after, binding))
        | set(bound_digests(material_entries(ledger, material)))
    )
    return new_entry(
        ledger,
        material,
        date,
        REVISION_TOOL,
        current_texts(*before),
        current_texts(*after),
        keys,
    )


def appended(ledger: Mapping[str, Any], entries: Iterable[dict | None]) -> dict:
    """A copy of ``ledger`` with ``entries`` (``None`` skipped) appended.

    The copy carries the current ``scope`` statement.
    """
    result = copy.deepcopy(dict(ledger))
    result["scope"] = SCOPE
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
    """Fields whose current wording is not the one the ledger binds.

    Checked: every field holding a stored original and every field of the
    current files the ledger names.
    """
    failures = []
    bound = bound_digests(entries)
    current = current_texts(document, sidecar)
    originals = stored_originals(document, sidecar, binding)
    keys = sorted(
        set(originals) | (set(bound) & set(current)),
        key=lambda k: (k[0], str(k[1] or ""), k[2]),
    )
    for key in keys:
        expected = bound[key] if key in bound else text_sha256(originals[key])
        if text_sha256(current.get(key)) == expected:
            continue
        if key not in bound:
            how = "differs from its stored original and has no entry in"
        elif key in originals:
            how = "is not the value bound in"
        else:
            how = "has no stored original but is not the value bound in"
        tool = CHECK_TOOL if key[0] == "check" else RECORD_TOOL
        failures.append(
            f"{describe(material, key)} {how} {LEDGER}; restore the bound "
            "wording (record file, sidecar and receipt) and the ledger from "
            f"version control, then change it with {tool}"
        )
    return failures


def ledger_failures(ledger: Mapping[str, Any]) -> list[str]:
    """Entry layout, content digests and the per-material chains."""
    failures = []
    if ledger.get("scope") != SCOPE:
        failures.append(
            f"{LEDGER}: scope is not the current statement; run "
            "python scripts/text_revisions.py --refresh-scope"
        )
    previous: dict[str, dict] = {}
    for number, entry in enumerate(ledger["revisions"]):
        name = f"{LEDGER} entry {number} ({entry.get('material')})"
        if tuple(entry) != ENTRY_KEYS:
            failures.append(f"{name}: keys differ from {ENTRY_KEYS}")
            continue
        if entry["tool"] not in TOOLS:
            failures.append(f"{name}: tool {entry['tool']!r} is not one of {TOOLS}")
        if not (isinstance(entry["date"], str) and _DATE.match(entry["date"])):
            failures.append(f"{name}: date {entry['date']!r} is not YYYY-MM-DD")
        else:
            try:
                datetime.date.fromisoformat(entry["date"])
            except ValueError:
                failures.append(f"{name}: date {entry['date']!r} is not a date")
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
    missing = not (root / LEDGER).exists()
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
        if missing:
            if stored_originals(document, sidecar, bindings.get(material)):
                return [
                    f"{LEDGER} is missing, so nothing binds the current wording "
                    "of reworded text; restore it from version control"
                ]
            continue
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

    ``read`` returns the ledger file at the base revision, ``None`` when the
    revision has no ledger (nothing is compared), and raises ``ValueError``
    when the revision cannot be read (a failure).
    """
    return base_comparison(root, read)[0]


def base_comparison(
    root: Path, read: Callable[[str], bytes | None]
) -> tuple[list[str], str]:
    """:func:`base_failures` and what was compared, for the summary line."""
    try:
        data = read(LEDGER)
    except ValueError as error:
        return [str(error)], "the base revision could not be read"
    if data is None:
        return [], "the base revision has no ledger; nothing compared"
    try:
        base = parse_ledger(data)["revisions"]
        current = read_ledger(root)["revisions"]
    except ValueError as error:
        return [str(error)], "the base ledger could not be read"
    compared = f"its {len(base)} entries compared"
    if current[: len(base)] == base:
        return [], compared
    for number, entry in enumerate(base):
        if number >= len(current) or current[number] != entry:
            return [
                f"{LEDGER} entry {number} ({entry.get('material')}) of the base "
                "revision was changed or removed; the ledger is append-only"
            ], compared
    return [f"{LEDGER} differs from its base revision"], compared


def _git(root: Path, *arguments: str) -> subprocess.CompletedProcess:
    return subprocess.run(
        ["git", *arguments], cwd=root, capture_output=True, check=False
    )


def git_reader(revision: str, root: Path = ROOT) -> Callable[[str], bytes | None]:
    """A ``read`` for :func:`base_comparison` from a git revision.

    Raises ``ValueError`` for an unknown revision; the reader raises it for an
    unreadable file and returns ``None`` only when the revision exists and
    has no such file.
    """
    commit = f"{revision}^{{commit}}"
    if _git(root, "rev-parse", "--verify", "--quiet", commit).returncode:
        raise ValueError(f"--base {revision}: unknown revision (fetch it first)")

    def read(relative: str) -> bytes | None:
        listed = _git(root, "ls-tree", "--name-only", revision, "--", relative)
        if listed.returncode:
            raise ValueError(
                f"--base {revision}: cannot list {relative}: "
                + listed.stderr.decode("utf-8", "replace").strip()
            )
        if not listed.stdout.strip():
            return None
        shown = _git(root, "show", f"{revision}:{relative}")
        if shown.returncode:
            raise ValueError(
                f"--base {revision}: cannot read {relative}: "
                + shown.stderr.decode("utf-8", "replace").strip()
            )
        return shown.stdout

    return read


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
    action.add_argument("--refresh-scope", action="store_true")
    parser.add_argument(
        "--base",
        metavar="REV",
        help="with --verify: the ledger at REV must be a prefix of this one",
    )
    parser.add_argument("--date", default=datetime.date.today().isoformat())
    arguments = parser.parse_args(argv)
    if arguments.base and not arguments.verify:
        parser.error("--base goes with --verify")
    note = ""
    if arguments.refresh_scope:
        if not (ROOT / LEDGER).exists():
            print(f"FAILED {LEDGER} is missing; nothing was written.")
            return 1
        ledger = read_ledger(ROOT)
        if ledger["scope"] != SCOPE:
            ledger["scope"] = SCOPE
            (ROOT / LEDGER).write_text(ledger_text(ledger), encoding="utf-8")
            print(f"Rewrote the scope of {LEDGER}; no entry changed.")
        failures = verify(ROOT)
    elif arguments.backfill:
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
            try:
                read = git_reader(arguments.base, ROOT)
            except ValueError as error:
                failures.append(str(error))
                note = f"; base {arguments.base} not compared"
            else:
                more, compared = base_comparison(ROOT, read)
                failures += more
                note = f"; base {arguments.base}: {compared}"
    for failure in failures:
        print(f"FAILED {failure}")
    entries = len(read_ledger(ROOT)["revisions"])
    print(
        f"Verified the current curated wording against {entries} entries of "
        f"{LEDGER}{note}: "
        + ("ok" if not failures else f"{len(failures)} failures")
        + "."
    )
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
