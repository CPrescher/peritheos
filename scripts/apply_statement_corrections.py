"""Repository maintenance: correct an audit statement a later revision made false.

Fields of a record's audit trail such as
``scientific_validation.primary_source_check.finding`` are never edited, so a
sentence that a later catalog revision made false (for example "catalog
parameter errors remain unset" after a revision stored the errors) stays in
place. This tool adds a dated entry to the record's ``statement_corrections``
block in ``peritheos/data/audits/<material>.audit.json`` instead: it quotes the
superseded statement verbatim, names every audit field it appears in, gives
the correction and the identifier of the revision in
``docs/data/catalog-revisions.json`` that made it false. The record file is
not changed; a Rust test fixture copy of the sidecar stays a copy. The
audit-split receipt binds the block
(``statement_corrections``: record indices) and recovery of the pre-split
file removes it, so ``scripts/split_eosmat_audits.py --verify`` still recovers
every pre-split file byte for byte.

Request file (JSON)::

    {"<material>": {"<record>": [
        {"superseded_statement": str, "fields": [str, ...],
         "correction": str, "revision": "<catalog revision id>",
         "contradicted_by": [str, ...]}]}}

``fields`` are dotted paths from the record's sidecar entry, list positions as
integers (``evidence.reproduction.assessment.qualifications.1``); stored
originals (``superseded_record_text``) are history and never named.
``contradicted_by`` are dotted paths of the record's fields
(``thermal.parameters.q.error``) that the revision set and that contradict
the statement. An entry is refused when:

``not_found``
    a named field is missing or does not contain the statement verbatim;
``not_sentence``
    the statement is not the whole field value or a run of whole sentences of
    it (it starts the text or follows a full stop, and ends with one);
``unnamed_field``
    the statement also appears in an audit field the entry does not name;
``not_set_by_revision``, ``no_longer_holds``
    a ``contradicted_by`` field was not set by a forward operation of the
    revision for this record, or the record no longer holds the value the
    revision set (or holds ``null``), as after a later reverting revision;
``unknown_revision``, ``revision_scope``, ``revision_date``
    the revision is not in the ledger, does not change this record, or is
    dated after the correction;
``duplicate``
    the record already corrects the statement;
``shown_in_source_note``
    the statement is part of the record's ``check.source_note``, so a reader
    would still see it: write a ``record_note`` that states the correction
    with ``scripts/apply_check_text.py`` first;
``numbers`` (a guard)
    the correction contains a number (decimals and integers of two or more
    digits) that is not in the record, its sidecar entry or the cited
    revision, or a correct rounding of one (at least two significant
    digits). ``--allow MATERIAL/RECORD:numbers`` overrides it.

Nothing is written unless the whole request is valid. Afterwards regenerate
the material summaries (``python -m scripts.generate_material_summaries``),
which show the correction in place of the superseded statement.

Usage::

    python scripts/apply_statement_corrections.py REQUEST.json --check
    python scripts/apply_statement_corrections.py REQUEST.json [--date YYYY-MM-DD]
    python scripts/apply_statement_corrections.py --remove MATERIAL/RECORD:REVISION
    python scripts/apply_statement_corrections.py --verify

``--remove`` deletes a record's entries that cite a revision (and the binding
when none is left); ``scripts/apply_catalog_revision.py --undo`` refuses to
undo a revision that an entry cites.

``--verify`` checks, for every record holding the block, that each statement
is still a whole sentence of exactly its named fields, that each revision
exists and changes the record, that every ``contradicted_by`` field still
holds the value the revision set, that no ``check.source_note`` shows a
corrected
statement, and that the receipt binds exactly these records and still
recovers each pre-split file. This is not an installed-package tool.
"""

from __future__ import annotations

import argparse
import copy
import datetime
import json
import re
import sys
from collections.abc import Iterable, Mapping
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from peritheos._eosmat_audit import (  # noqa: E402
    STATEMENT_CORRECTION_KEYS,
    UNCORRECTED_AUDIT_BLOCKS,
    merge_audit,
    source_note,
    validate_statement_corrections,
)
from peritheos._eosmat_format import format_audit  # noqa: E402
from peritheos.eosmat import validate_eosmat_document  # noqa: E402
from scripts.apply_record_text import (  # noqa: E402
    _read,
    _receipt,
    _values,
    known_number,
    text_numbers,
)
from scripts.split_eosmat_audits import (  # noqa: E402
    RECEIPT,
    STATEMENT_CORRECTIONS,
    pre_split_bytes,
    receipt_text,
    statement_corrections_receipt,
)

LEDGER = "docs/data/catalog-revisions.json"
#: Rust test fixtures; a sidecar there that equals the bundled one is kept equal.
FIXTURE_AUDITS = "crates/peritheos/tests/audits"
GUARDS = ("numbers",)
REQUEST_KEYS = (
    "superseded_statement",
    "fields",
    "correction",
    "revision",
    "contradicted_by",
)
#: Text before a sentence: a full stop (with any closing quote or bracket)
#: and white space.
_SENTENCE_BEFORE = re.compile(r"[.!?][\"')\]]*\s+$")


@dataclass
class Plan:
    """Entries to add by material and record, refusals and overrides."""

    entries: dict[str, dict[str, list[dict]]] = field(default_factory=dict)
    refusals: list[str] = field(default_factory=list)
    allowed: list[str] = field(default_factory=list)


def resolve(entry: Any, path: str) -> Any:
    """The value at a dotted ``path`` of a sidecar entry (``None``: absent)."""
    node = entry
    for segment in path.split("."):
        if isinstance(node, Mapping) and not segment.isdigit():
            node = node.get(segment)
        elif isinstance(node, list) and segment.isdigit() and int(segment) < len(node):
            node = node[int(segment)]
        else:
            return None
    return node


def text_fields(entry: Any, prefix: str = "") -> Iterable[tuple[str, str]]:
    """Every text value of a sidecar entry with its dotted path."""
    if isinstance(entry, Mapping):
        for key, value in entry.items():
            if not prefix and key in UNCORRECTED_AUDIT_BLOCKS:
                continue
            yield from text_fields(value, f"{prefix}{key}.")
    elif isinstance(entry, list):
        for index, value in enumerate(entry):
            yield from text_fields(value, f"{prefix}{index}.")
    elif isinstance(entry, str):
        yield prefix.rstrip("."), entry


def holding_fields(entry: Mapping[str, Any], statement: str) -> list[str]:
    """Paths of every text field of ``entry`` that contains ``statement``."""
    return sorted(path for path, text in text_fields(entry) if statement in text)


def whole_sentences(text: str, statement: str) -> bool:
    """Whether ``statement`` is ``text`` or a run of whole sentences of it."""
    if text.strip() == statement.strip():
        return True
    if not re.search(r"[.!?][\"')\]]*$", statement):
        return False
    start = text.find(statement)
    while start >= 0:
        end = start + len(statement)
        before_ok = start == 0 or _SENTENCE_BEFORE.search(text[:start]) is not None
        after_ok = end == len(text) or text[end].isspace()
        if before_ok and after_ok:
            return True
        start = text.find(statement, start + 1)
    return False


#: Marks a value the revision does not give at a path.
_ABSENT = object()


def revision_value(revision: Mapping[str, Any], record: str, path: str) -> Any:
    """The value a revision's forward operations set at a record field path.

    ``_ABSENT`` when no ``set`` operation on ``record`` covers ``path`` (the
    operation's path is ``path`` or a prefix of it).
    """
    segments = path.split(".")
    found: Any = _ABSENT
    for operation in revision.get("forward", []):
        target = operation.get("path") or []
        if operation.get("record") != record or not operation.get("after_present"):
            continue
        if [str(s) for s in target] != segments[: len(target)]:
            continue
        value = resolve(operation.get("after"), ".".join(segments[len(target) :]))
        if len(target) == len(segments):
            value = operation.get("after")
        if value is not None:
            found = value
    return found


def read_ledger(root: Path = ROOT) -> dict[str, dict]:
    path = root / LEDGER
    if not path.exists():
        return {}
    return {r["id"]: r for r in json.loads(path.read_bytes())["revisions"]}


def changes_record(revision: Mapping[str, Any], record: str) -> bool:
    """Whether a catalog revision changes (or adds) ``record``."""
    for operation in revision.get("forward", []):
        if operation.get("record") == record:
            return True
        added = operation.get("record")
        if isinstance(added, Mapping) and added.get("identifier") == record:
            return True
    return False


def entry_failures(
    material: str,
    identifier: str,
    entry: Mapping[str, Any],
    correction: Mapping[str, Any],
    merged_record: Mapping[str, Any],
    ledger: Mapping[str, dict],
    date: str,
) -> list[tuple[str, str]]:
    """Reasons (code, detail) a correction does not hold for a sidecar entry."""
    failures = []
    statement = correction["superseded_statement"]
    for path in correction["fields"]:
        value = resolve(entry, path)
        if not isinstance(value, str) or statement not in value:
            failures.append(("not_found", f"{path} does not contain the statement"))
        elif not whole_sentences(value, statement):
            failures.append(
                ("not_sentence", f"in {path} the statement is not whole sentences")
            )
    unnamed = sorted(set(holding_fields(entry, statement)) - set(correction["fields"]))
    if unnamed:
        failures.append(("unnamed_field", f"also in {', '.join(unnamed)}"))
    revision = ledger.get(correction["revision"])
    if revision is None:
        failures.append(
            ("unknown_revision", f"{correction['revision']} not in {LEDGER}")
        )
    else:
        if revision.get("material") != material or not changes_record(
            revision, identifier
        ):
            failures.append(
                (
                    "revision_scope",
                    f"{correction['revision']} does not change the record",
                )
            )
        if str(revision.get("date")) > date:
            failures.append(
                ("revision_date", f"{correction['revision']} is dated after {date}")
            )
        for path in correction["contradicted_by"]:
            value = revision_value(revision, identifier, path)
            if value is _ABSENT:
                failures.append(
                    (
                        "not_set_by_revision",
                        f"{correction['revision']} does not set {path}",
                    )
                )
            elif resolve(merged_record, path) != value:
                failures.append(
                    (
                        "no_longer_holds",
                        f"{path} no longer holds the value "
                        f"{correction['revision']} set",
                    )
                )
    shown = source_note(merged_record)
    if shown and statement in shown:
        failures.append(
            (
                "shown_in_source_note",
                "check.source_note shows the statement; write a record_note stating "
                "the correction with scripts/apply_check_text.py first",
            )
        )
    return failures


def _number_failures(
    correction: Mapping[str, Any],
    record: Mapping[str, Any],
    entry: Mapping[str, Any],
    revision: Mapping[str, Any] | None,
) -> list[tuple[str, str]]:
    allowed = (
        set(_values(dict(record)))
        | set(_values(dict(entry)))
        | set(_values(dict(revision or {})))
    )
    unknown = sorted(
        {
            token
            for token in text_numbers(correction["correction"])
            if not known_number(token, allowed, rounding=True)
        }
    )
    if unknown:
        return [("numbers", f"not in the record or revision: {', '.join(unknown)}")]
    return []


def read_request(path: Path) -> dict[str, dict[str, list[dict]]]:
    data = json.loads(Path(path).read_text(encoding="utf-8"))
    if not isinstance(data, dict):
        raise ValueError(f"{path}: top level must be an object of materials")
    for material, records in data.items():
        if not isinstance(records, dict):
            raise ValueError(f"{path}: {material} must map record identifiers")
        for record, entries in records.items():
            if not isinstance(entries, list) or not entries:
                raise ValueError(f"{path}: {material}/{record} needs a list of entries")
            for entry in entries:
                if not isinstance(entry, dict) or set(entry) != set(REQUEST_KEYS):
                    raise ValueError(
                        f"{path}: {material}/{record}: each entry has exactly "
                        f"{', '.join(REQUEST_KEYS)}"
                    )
    return data


def plan(
    request: Mapping[str, Mapping[str, list[dict]]],
    date: str,
    *,
    allow: Iterable[str] = (),
    root: Path = ROOT,
) -> Plan:
    """Check every requested correction; nothing is written."""
    result = Plan()
    overrides = set(allow)
    ledger = read_ledger(root)
    for material in sorted(request):
        if not (root / f"peritheos/data/materials/{material}.eosmat").exists():
            result.refusals.append(f"{material}: unknown_material")
            continue
        try:
            document, sidecar = _read(root, material)
        except ValueError as error:
            result.refusals.append(f"{material}: not_canonical: {error}")
            continue
        merged = merge_audit(document, sidecar)
        records = {r["identifier"]: r for r in document["eos_records"]}
        complete = {r["identifier"]: r for r in merged["eos_records"]}
        for identifier, corrections in sorted(request[material].items()):
            name = f"{material}/{identifier}"
            entry = sidecar["records"].get(identifier)
            if identifier not in records or entry is None:
                result.refusals.append(f"{name}: unknown_record")
                continue
            existing = {
                c["superseded_statement"] for c in entry.get(STATEMENT_CORRECTIONS, [])
            }
            accepted = []
            for request_entry in corrections:
                correction = {
                    "corrected_on": date,
                    **{k: copy.deepcopy(request_entry[k]) for k in REQUEST_KEYS},
                }
                correction = {k: correction[k] for k in STATEMENT_CORRECTION_KEYS}
                try:
                    validate_statement_corrections([correction], name)
                except Exception as error:  # EosmatError: report, do not stop
                    result.refusals.append(f"{name}: invalid: {error}")
                    continue
                reasons = entry_failures(
                    material,
                    identifier,
                    entry,
                    correction,
                    complete[identifier],
                    ledger,
                    date,
                )
                if correction["superseded_statement"] in existing:
                    reasons.append(("duplicate", "the statement is already corrected"))
                for reason, detail in reasons:
                    result.refusals.append(f"{name}: {reason}: {detail}")
                guards = _number_failures(
                    correction,
                    records[identifier],
                    entry,
                    ledger.get(correction["revision"]),
                )
                refused = bool(reasons)
                for guard, detail in guards:
                    if f"{name}:{guard}" in overrides:
                        result.allowed.append(f"{name}:{guard} ({detail})")
                    else:
                        result.refusals.append(f"{name}: guard {guard}: {detail}")
                        refused = True
                if not refused:
                    accepted.append(correction)
                    existing.add(correction["superseded_statement"])
            if accepted:
                result.entries.setdefault(material, {})[identifier] = accepted
    return result


def apply(result: Plan, root: Path = ROOT) -> list[str]:
    """Write the sidecars and the receipt binding; verified in memory first."""
    changed = {}
    for material, records in result.entries.items():
        document, sidecar = _read(root, material)
        for identifier, corrections in records.items():
            entry = sidecar["records"][identifier]
            entry[STATEMENT_CORRECTIONS] = [
                *entry.get(STATEMENT_CORRECTIONS, []),
                *corrections,
            ]
        changed[material] = (document, sidecar)
    return _write(root, changed)


def _write(root: Path, changed: Mapping[str, tuple[dict, dict]]) -> list[str]:
    """Write revised sidecars and their receipt binding, checked in memory first."""
    files: dict[str, tuple[bytes, bytes]] = {}
    revised: dict[str, list[int]] = {}
    for material, (document, sidecar) in changed.items():
        audit_text = format_audit(sidecar)
        record_bytes = (
            root / f"peritheos/data/materials/{material}.eosmat"
        ).read_bytes()
        merged = merge_audit(json.loads(record_bytes), json.loads(audit_text))
        validate_eosmat_document(merged)
        files[material] = (record_bytes, audit_text.encode("utf-8"))
        order = [r["identifier"] for r in document["eos_records"]]
        revised[material] = [
            order.index(i)
            for i, entry in sidecar["records"].items()
            if STATEMENT_CORRECTIONS in entry
        ]
    receipt = _receipt(root)
    # Raises before anything is written if a pre-split file would be lost.
    new_receipt = statement_corrections_receipt(receipt, revised, files)
    written = []
    for material, (_, audit_bytes) in files.items():
        path = f"peritheos/data/audits/{material}.audit.json"
        # A Rust test fixture that copies the bundled sidecar stays a copy.
        fixture = root / f"{FIXTURE_AUDITS}/{material}.audit.json"
        if fixture.is_file() and fixture.read_bytes() == (root / path).read_bytes():
            fixture.write_bytes(audit_bytes)
            written.append(fixture.relative_to(root).as_posix())
        (root / path).write_bytes(audit_bytes)
        written.append(path)
    if new_receipt is not None:
        (root / RECEIPT.relative_to(ROOT)).write_text(
            receipt_text(new_receipt), encoding="utf-8"
        )
        written.append(RECEIPT.relative_to(ROOT).as_posix())
    return written


# Showing corrections in generated pages -----------------------------------


def shown_correction(correction: Mapping[str, Any]) -> str:
    """The correction with a short marker naming what superseded the statement."""
    return (
        f"{correction['correction']} [Corrected {correction['corrected_on']}: "
        "replaces an earlier statement made false by catalog revision "
        f"{correction['revision']}; the original is kept in the audit sidecar.]"
    )


def corrected_text(text: str, corrections: Iterable[Mapping[str, Any]]) -> str:
    """``text`` with each corrected statement replaced by its correction."""
    for correction in corrections:
        text = text.replace(
            correction["superseded_statement"], shown_correction(correction)
        )
    return text


def corrected_record(record: Mapping[str, Any]) -> dict[str, Any]:
    """A merged record copy whose named fields show their corrections.

    For generated pages: the record itself keeps every statement verbatim.
    """
    result = copy.deepcopy(dict(record))
    for correction in record.get(STATEMENT_CORRECTIONS, []):
        for path in correction["fields"]:
            *parents, last = path.split(".")
            node: Any = result
            for segment in parents:
                node = node[int(segment)] if isinstance(node, list) else node[segment]
            key: Any = int(last) if isinstance(node, list) else last
            node[key] = corrected_text(node[key], [correction])
    return result


def corrections_by_record(root: Path = ROOT) -> dict[str, list[dict]]:
    """Every bundled record's statement corrections, by record identifier."""
    result: dict[str, list[dict]] = {}
    for path in sorted((root / "peritheos/data/audits").glob("*.audit.json")):
        for identifier, entry in json.loads(path.read_bytes())["records"].items():
            if STATEMENT_CORRECTIONS in entry:
                result[identifier] = entry[STATEMENT_CORRECTIONS]
    return result


def remove(material: str, record: str, revision: str, root: Path = ROOT) -> list[str]:
    """Delete a record's entries that cite ``revision``; rebind the receipt."""
    document, sidecar = _read(root, material)
    entry = sidecar["records"].get(record, {})
    kept = [
        c for c in entry.get(STATEMENT_CORRECTIONS, []) if c["revision"] != revision
    ]
    if len(kept) == len(entry.get(STATEMENT_CORRECTIONS, [])):
        raise ValueError(f"{material}/{record} has no correction citing {revision}")
    if kept:
        entry[STATEMENT_CORRECTIONS] = kept
    else:
        del entry[STATEMENT_CORRECTIONS]
    return _write(root, {material: (document, sidecar)})


def verify(root: Path = ROOT) -> tuple[int, list[str]]:
    """Check every stored correction and its binding; return count and failures."""
    failures: list[str] = []
    checked = 0
    ledger = read_ledger(root)
    bindings = _receipt(root).get("materials", {})
    for path in sorted((root / "peritheos/data/audits").glob("*.audit.json")):
        material = path.name.removesuffix(".audit.json")
        sidecar = json.loads(path.read_bytes())
        document = json.loads(
            (root / f"peritheos/data/materials/{material}.eosmat").read_bytes()
        )
        order = [r["identifier"] for r in document["eos_records"]]
        holding = sorted(
            order.index(i)
            for i, entry in sidecar["records"].items()
            if STATEMENT_CORRECTIONS in entry
        )
        if material in bindings and bindings[material].get(
            STATEMENT_CORRECTIONS, []
        ) != (holding):
            failures.append(
                f"{material}: the receipt binds {STATEMENT_CORRECTIONS} "
                f"{bindings[material].get(STATEMENT_CORRECTIONS, [])}, the sidecar "
                f"holds {holding}"
            )
        if not holding:
            continue
        merged = {
            r["identifier"]: r for r in merge_audit(document, sidecar)["eos_records"]
        }
        for identifier, entry in sidecar["records"].items():
            for correction in entry.get(STATEMENT_CORRECTIONS, []):
                checked += 1
                for reason, detail in entry_failures(
                    material,
                    identifier,
                    entry,
                    correction,
                    merged[identifier],
                    ledger,
                    correction["corrected_on"],
                ):
                    failures.append(f"{material}/{identifier}: {reason}: {detail}")
        if material in bindings:
            try:
                pre_split_bytes(material, root=root)
            except ValueError as error:
                failures.append(f"{material}: {error}")
    return checked, failures


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("request", nargs="?", type=Path)
    parser.add_argument("--check", action="store_true", help="dry run")
    parser.add_argument("--verify", action="store_true")
    parser.add_argument("--remove", metavar="MATERIAL/RECORD:REVISION")
    parser.add_argument("--date", default=datetime.date.today().isoformat())
    parser.add_argument(
        "--allow", action="append", default=[], metavar="MATERIAL/RECORD:GUARD"
    )
    arguments = parser.parse_args(argv)
    if arguments.verify:
        checked, failures = verify()
        for failure in failures:
            print(f"FAILED {failure}")
        print(
            f"Verified {checked} statement corrections: "
            f"{'ok' if not failures else f'{len(failures)} failures'}."
        )
        return 1 if failures else 0
    if arguments.remove:
        name, _, revision = arguments.remove.partition(":")
        material, _, record = name.partition("/")
        try:
            written = remove(material, record, revision)
        except ValueError as error:
            print(f"REFUSED {error}; nothing written.")
            return 1
        for path in written:
            print(f"CHANGED {path}")
        return 0
    if arguments.request is None:
        parser.error("a request file is required unless --verify is given")
    for item in arguments.allow:
        name, _, guard = item.partition(":")
        if "/" not in name or guard not in GUARDS:
            parser.error(
                f"--allow {item!r}: expected MATERIAL/RECORD:GUARD in {GUARDS}"
            )
    result = plan(
        read_request(arguments.request), arguments.date, allow=arguments.allow
    )
    tag = "WOULD-ADD" if arguments.check else "ADDED"
    for material, records in result.entries.items():
        for identifier, corrections in records.items():
            for correction in corrections:
                print(
                    f"{tag} {material}/{identifier}: corrects "
                    f"{correction['superseded_statement']!r} in "
                    f"{', '.join(correction['fields'])} (revision "
                    f"{correction['revision']}, {correction['corrected_on']})"
                )
    for line in result.allowed:
        print(f"ALLOWED {line}")
    for line in result.refusals:
        print(f"REFUSED {line}")
    if result.refusals:
        print(f"{len(result.refusals)} refusals; nothing written.")
        return 1
    if not arguments.check and result.entries:
        for path in apply(result):
            print(f"CHANGED {path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
