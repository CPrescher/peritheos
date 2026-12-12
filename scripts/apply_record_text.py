"""Repository maintenance: apply a reviewed rewrite of bundled record text.

Free text in bundled records (``label``, ``notes``, ``validity.notes`` and
``thermal.notes``) and a material's top-level ``notes`` follow
``docs/record-text-standard.md``. This tool writes a reviewed rewrite into
``peritheos/data/materials/<id>.eosmat`` and keeps the complete original of
every replaced field verbatim in ``peritheos/data/audits/<id>.audit.json``: in
the record's ``superseded_record_text`` block, or for material notes in the
sidecar's top-level ``superseded_material_text`` block, so no wording is lost.
A later rewrite of the same field keeps the first original; rewriting a field
back to its stored original removes that original. Nothing else in either
file changes; both are written through the
repository formatter, and the audit-split receipt binds the revised files
(``scripts/split_eosmat_audits.py --verify`` still recovers every pre-split
file byte for byte). Each run appends one entry per material to the text
ledger ``docs/data/text-revisions.json`` (``scripts/text_revisions.py``)
holding the digest of every changed field's new wording: the stored
originals say nothing about the current wording, the ledger binds it.
Returning a field to its stored original removes the original and appends an
entry too. A material that already holds wording the ledger does not bind is
refused (``text_binding``, below; ``apply_plan`` raises ``ValueError`` and
writes nothing). The registered refit ledger
(``docs/data/primary-eos-refits.json``) copies each record's label and notes;
those two copies are updated and ``docs/primary-eos-refits.md`` is re-rendered
from the saved ledger, without recomputing anything.

Input files (JSON), any number::

    {"<material>": {"<record>": {
        "before": {"notes": str|null, "validity_notes": [str]|null,
                   "thermal_notes": str|null},
        "after": {same keys},
        ...other keys are ignored}}}

The reserved key ``"(material)"`` in place of a record identifier rewrites the
material's top-level notes and, for a material with a calculated reference
pattern, its ``source.pattern_qualification``::

    {"<material>": {"(material)": {
        "before": {"notes": str|null, "pattern_qualification": str},
        "after": {same keys}}}}

``pattern_qualification`` is a copy of the material's ``qualification`` in
``peritheos/data/calculated-pattern-inputs.json`` (revise that first with
``scripts/revise_pattern_inputs.py``); a rewrite must equal it
(``pattern_inputs``, not overridable). Only a present field is rewritten, never
added or removed (``source_field``). Its original is kept under ``source`` in
the ``superseded_material_text`` block with its own ``superseded_on``.

The reserved key ``"(datasets)"`` rewrites the ``description`` and ``notes``
of the material's datasets, addressed by dataset identifier; the originals
are kept under ``datasets`` in the same ``superseded_material_text`` block,
each dataset with its own ``superseded_on``::

    {"<material>": {"(datasets)": {"<dataset>": {
        "before": {"description": str|null, "notes": str|null},
        "after": {same keys}}}}}

``null`` (or an empty list) in ``after`` removes the field; a ``validity``
object left empty is removed. A dataset field that is present may be
rewritten but not removed (``dataset_removal``: dataset keys have no fixed
order, so the original could not be put back in place); a field added by a
rewrite (``notes`` after ``description``, ``description`` after ``kind``) may
be removed again. A dataset's whole declaration, text included, is bound by
hash in the redistribution review, its follow-up proofs, the optional-dataset
policy and the observation-view registry; a rewrite rebinds those hashes and
the pins that chain them (``scripts/dataset_bindings.py``, by the maintainer
decision recorded in the review) and stores the hash of the declaration
before the first rewrite as ``declaration_sha256``. A hash in a file the tool
does not know how to rebind is refused (``unknown_binding``, not
overridable). Labels come only from ``--labels`` (CSV columns
``material, record, current_label, proposed_label, flag``); only rows flagged
``mechanical`` are applied.

A record is refused, and reported, when its material's files are not in
canonical layout (``not_canonical``; the dry run reports this too), when the
material holds text the text ledger does not bind (``text_binding``, not
overridable; restore the bound wording and the ledger from version control
first), when a
``before`` text or the CSV's current label differs from the file, when a
validity note would create or remove the
record's ``validity`` object (``validity_scope``: a ``validity`` object replaces
the experimental ranges as the enforced envelope, so this would change the
record's behaviour; returning to a stored original is accepted), or when one
of these guards fails:

``numbers``
    an after text contains a number (decimals, numbers with an exponent, or
    integers of two or more digits; sign, mantissa and exponent read as one
    number) that does not equal, sign included, a number in the record's
    current text fields or its structured fields (a rewrite rounds nothing);
    for material notes: a number in the record file (material fields and its
    records) or the current or stored original notes; for dataset text: a
    number in the dataset's own fields except its inline ``rows`` and any
    checksum (its text, columns, citation and source location included) or
    its stored original text;
``notes_length``
    notes over 400 characters or 3 sentences;
``validity_length``
    a validity note over 160 characters, or more than 2 notes;
``thermal_length``
    thermal notes over 250 characters;
``source_field`` and ``pattern_inputs`` (``source.pattern_qualification``,
not overridable)
    adding or removing the field, or a text that differs from the material's
    ``qualification`` in the calculated-pattern input manifest;
``no_records`` (material notes and dataset text, not overridable)
    the material has no EOS records, so a file loader could not find the
    sidecar that would hold the original;
``material_notes_length``
    material notes over 600 characters;
``dataset_length``
    a dataset description over 300 characters or dataset notes over 600
    characters, unless no longer than the current text (an over-long text may
    be reworded without growing); a dataset field rewritten back to its stored
    original is exempt from every guard;
``label_length``
    a label over 80 characters;
``label_unique``
    two records of one material would share a label;
``forbidden_text``
    a repository path (``docs/``, ``.json``, ``scripts/``) or the words
    ``LitCurate`` or ``Audit 20`` in an after text.

``--allow RECORD:GUARD`` overrides one guard for one named record
(``MATERIAL/(material):GUARD`` for material notes, ``MATERIAL/DATASET:GUARD``
for a dataset); every override is listed in the output. A refused record is
left unchanged; the others are applied and the exit status is 1. Every file,
the receipt binding and the ledger are computed and verified before anything is written, so an
error leaves the tree untouched.

Usage::

    python scripts/apply_record_text.py BATCH.json ... [--labels CSV] [--check]
    python scripts/apply_record_text.py --verify [--revision c26e8d81]

``--check`` reports what would change and every refusal without writing.
``--verify`` confirms that every reworded field holds the wording the text
ledger binds (``scripts/text_revisions.py``) and, for every record holding a
``superseded_record_text`` block, that restoring the stored originals gives
the record's text at the
revision (for a record added later by ``scripts/apply_catalog_revision.py``:
the text it was added with), that no other record's text differs from that
revision, the same for every material's notes and
``source.pattern_qualification`` and every dataset's description and notes
with the material's ``superseded_material_text`` block (bound in the
audit-split receipt), that every ``source.pattern_qualification`` equals its
input's ``qualification``, that each rewritten dataset with its
original text restored reproduces its stored ``declaration_sha256``, that
every rebound declaration hash and chained pin agrees with the current files,
and that the ledger's copies equal the catalog. This is not an
installed-package tool.
"""

from __future__ import annotations

import argparse
import copy
import csv
import datetime
import json
import math
import re
import subprocess
import sys
from collections.abc import Callable, Iterable, Mapping
from dataclasses import dataclass, field
from decimal import Decimal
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
    merge_audit,
    validate_superseded_material_text,
    validate_superseded_record_text,
)
from peritheos._eosmat_format import format_audit, format_eosmat  # noqa: E402
from peritheos.eosmat import validate_eosmat_document  # noqa: E402
from scripts import dataset_bindings, text_revisions  # noqa: E402
from scripts.split_eosmat_audits import (  # noqa: E402
    RECEIPT,
    dataset_by_identifier,
    dataset_text,
    receipt_text,
    record_text,
    record_text_receipt,
    restore_record_text,
    set_dataset_text,
    set_material_notes,
    set_record_text,
    set_source_text,
    source_text,
)

DEFAULT_REVISION = "c26e8d81"
#: The registered refit ledger copies each record's label and notes.
LEDGER = "docs/data/primary-eos-refits.json"
LEDGER_MARKDOWN = "docs/primary-eos-refits.md"
#: Fields an input file may rewrite; labels come only from the label CSV.
JSON_FIELDS = ("notes", "validity_notes", "thermal_notes")
NOTES_MAX_CHARACTERS = 400
NOTES_MAX_SENTENCES = 3
VALIDITY_NOTE_MAX_CHARACTERS = 160
VALIDITY_MAX_NOTES = 2
THERMAL_NOTES_MAX_CHARACTERS = 250
LABEL_MAX_CHARACTERS = 80
#: Material notes limit of docs/record-text-standard.md (section 2).
MATERIAL_NOTES_MAX_CHARACTERS = 600
#: Reserved input key, in place of a record identifier, for material notes.
MATERIAL_KEY = "(material)"
#: Fields the material key rewrites: the notes and the source text fields.
MATERIAL_FIELDS = ("notes", *SUPERSEDED_SOURCE_TEXT_FIELDS)
#: The calculated-pattern input manifest a ``pattern_qualification`` copies.
PATTERN_INPUTS = "peritheos/data/calculated-pattern-inputs.json"
#: Reserved input key, in place of a record identifier, for dataset text.
DATASETS_KEY = "(datasets)"
#: Dataset text limits (docs/record-text-standard.md, section 2); a text over
#: its limit may be reworded as long as it does not grow.
DATASET_TEXT_MAX_CHARACTERS = {"description": 300, "notes": 600}
FORBIDDEN_TEXT = ("docs/", ".json", "scripts/", "LitCurate", "Audit 20")
GUARDS = (
    "numbers",
    "notes_length",
    "validity_length",
    "thermal_length",
    "material_notes_length",
    "dataset_length",
    "label_length",
    "label_unique",
    "forbidden_text",
)
#: Abbreviations whose full stop does not end a sentence.
ABBREVIATIONS = (
    "et al.",
    "e.g.",
    "i.e.",
    "cf.",
    "vs.",
    "approx.",
    "ca.",
    "Fig.",
    "Figs.",
    "Eq.",
    "Eqs.",
    "Ref.",
    "Refs.",
    "No.",
    "Tab.",
    "Suppl.",
)
#: One printed number: optional minus (``-`` or Unicode ``−``) or plus, the
#: mantissa and an optional exponent, read as one token ("-1.5e-3").
_NUMBER = re.compile(
    r"(?<![0-9])(?P<sign>[-+−]?)(?P<mantissa>[0-9]+(?:\.[0-9]+)?)"
    r"(?:[eE](?P<exponent>[-+−]?[0-9]+))?(?![0-9])"
)
#: A sign counts only at the start of a number, never in "0-80", "B2-12" or
#: "+/-0.45".
_SIGN_AFTER = frozenset(" \t\n\u00a0([{=,;:<>~≈≤≥")
#: Locators whose full stop is followed directly by a number ("p.750").
_LOCATORS = ("p.", "pp.", "Eq.", "Eqs.", "Fig.", "Figs.", "Table.", "Tab.", "ca.")


def _numbers(text: str) -> Iterable[tuple[str, bool]]:
    """Each number in ``text`` as a normalized token and whether it is checked.

    A token joins sign, mantissa and exponent (``"-1.5e-3"``; a Unicode minus
    reads as ``-``). A number directly after a full stop is part of a decimal
    or a code and skipped, except after a locator such as ``p.`` or ``Eq.``
    ("p.750"). The digits of a printed error directly after a number
    (``58.868(2)``) belong to the printed form and are not a number of their
    own; an error with a decimal point (``195.0(2.5)``) is. Checked are
    numbers with a decimal point or an exponent and integers of 2+ digits.
    """
    for match in _NUMBER.finditer(text):
        start = match.start()
        sign = match["sign"]
        if sign and start > 0 and text[start - 1] not in _SIGN_AFTER:
            # A hyphen inside a range or a name, not a sign.
            sign = ""
            start += 1
        before = text[:start]
        if before.endswith("."):
            word = re.search(r"(?:^|[^A-Za-z])([A-Za-z]+\.)$", before)
            if word is None or word.group(1) not in _LOCATORS:
                continue
        mantissa = match["mantissa"]
        exponent = match["exponent"]
        if (
            before.endswith("(")
            and re.search(r"[0-9]\($", before)
            and "." not in mantissa
            and exponent is None
            and text[match.end() : match.end() + 1] == ")"
        ):
            continue
        token = ("-" if sign in ("-", "−") else "") + mantissa
        if exponent is not None:
            token += "e" + exponent.replace("−", "-")
        checked = "." in mantissa or exponent is not None or len(mantissa) >= 2
        yield token, checked


def significant_digits(token: str) -> int:
    """Significant digits written in a number token's mantissa."""
    mantissa = re.split("[eE]", token.lstrip("-+"))[0]
    return len(mantissa.replace(".", "").lstrip("0")) or 1


def known_number(
    token: str, allowed: Iterable[float], *, rounding: bool = False
) -> bool:
    """Whether a number token equals an allowed number (signs compared).

    With ``rounding``, a token of at least two significant digits also
    matches a number it is a correct rounding of at the precision written
    (``6.9`` for ``6.880``, ``23.89`` for ``23.89043``).
    """
    value = Decimal(token)
    numbers = [
        Decimal(repr(float(number))) for number in allowed if math.isfinite(number)
    ]
    if any(value == number for number in numbers):
        return True
    if not rounding or significant_digits(token) < 2:
        return False
    half = Decimal(1).scaleb(value.as_tuple().exponent) / 2
    return any(
        abs(number - value) <= half and (number < 0) == (value < 0)
        for number in numbers
    )


def _absent(value: Any) -> bool:
    return value is None or value == "" or value == []


def _normal(value: Any) -> Any:
    """Absent text (``None``, ``""`` or ``[]``) compares as ``None``."""
    return None if _absent(value) else value


def sentence_count(text: str) -> int:
    """Sentences in ``text``; abbreviations and decimals do not end one."""
    masked = text
    for abbreviation in ABBREVIATIONS:
        masked = masked.replace(abbreviation, abbreviation.replace(".", "\0"))
    # A single capital initial ("A. B. Smith") does not end a sentence.
    masked = re.sub(r"(?<![A-Za-z])([A-Z])\.(?=\s+[A-Z][a-z]*\.?)", "\\1\0", masked)
    ends = re.findall(r"[.!?]+[\"')\]]*(?=\s|$)", masked)
    tail = re.split(r"[.!?]+[\"')\]]*(?=\s|$)", masked)[-1].strip()
    return len(ends) + (1 if tail else 0)


def text_numbers(text: str) -> list[str]:
    """Number tokens the guard checks (signed, with exponent; see ``_numbers``)."""
    return [token for token, checked in _numbers(text) if checked]


def _values(value: Any) -> Iterable[float]:
    """Every number in a value, signed: JSON numbers and numbers in text."""
    if isinstance(value, bool):
        return
    if isinstance(value, (int, float)):
        if math.isfinite(value):
            yield float(value)
    elif isinstance(value, str):
        for token, _ in _numbers(value):
            yield float(token)
    elif isinstance(value, Mapping):
        for key, item in value.items():
            yield from _values(key)
            yield from _values(item)
    elif isinstance(value, list):
        for item in value:
            yield from _values(item)


def structured_fields(record: Mapping[str, Any]) -> dict[str, Any]:
    """The record without its four free-text fields and its ``check`` block."""
    result = copy.deepcopy(dict(record))
    for key in ("label", "notes", "check", "superseded_record_text"):
        result.pop(key, None)
    for key in ("validity", "thermal"):
        if isinstance(result.get(key), dict):
            result[key].pop("notes", None)
    return result


def allowed_numbers(
    record: Mapping[str, Any], stored: Mapping[str, Any] | None = None
) -> set[float]:
    """Numbers in the record's current text, structured fields and stored originals."""
    texts = [record_text(dict(record), name) for name in SUPERSEDED_TEXT_FIELDS]
    originals = [v for k, v in (stored or {}).items() if k in SUPERSEDED_TEXT_FIELDS]
    return (
        set(_values(texts))
        | set(_values(originals))
        | set(_values(structured_fields(record)))
    )


@dataclass
class Refusal:
    material: str
    record: str
    reason: str
    detail: str
    guard: bool = False

    def line(self) -> str:
        kind = "guard " if self.guard else ""
        return (
            f"REFUSED {self.material}/{self.record}: {kind}{self.reason}: {self.detail}"
        )


@dataclass
class Plan:
    """What a run would change, refuse and override."""

    changes: dict[str, dict[str, dict[str, Any]]] = field(default_factory=dict)
    refusals: list[Refusal] = field(default_factory=list)
    allowed: list[str] = field(default_factory=list)
    notices: list[str] = field(default_factory=list)


def read_batches(paths: Iterable[Path], plan: Plan) -> dict[str, dict[str, dict]]:
    """Merge input files; a record named twice with different content is refused."""
    merged: dict[str, dict[str, dict]] = {}
    conflicts: set[tuple[str, str]] = set()
    dataset_conflicts: set[tuple[str, str]] = set()
    for path in paths:
        data = json.loads(Path(path).read_text(encoding="utf-8"))
        if not isinstance(data, dict):
            raise ValueError(f"{path}: top level must be an object of materials")
        for material, records in data.items():
            if not isinstance(records, dict):
                raise ValueError(f"{path}: {material} must map record identifiers")
            for record, entry in records.items():
                if record == DATASETS_KEY:
                    _read_datasets(path, material, entry, merged, dataset_conflicts)
                    continue
                if not isinstance(entry, dict) or not isinstance(
                    entry.get("before"), dict
                ):
                    raise ValueError(f"{path}: {material}/{record} needs before/after")
                if not isinstance(entry.get("after"), dict):
                    raise ValueError(f"{path}: {material}/{record} needs before/after")
                if record == MATERIAL_KEY:
                    if (set(entry["before"]) | set(entry["after"])) - set(
                        MATERIAL_FIELDS
                    ):
                        raise ValueError(
                            f"{path}: {material}/{MATERIAL_KEY} rewrites notes "
                            "only (and source.pattern_qualification)"
                        )
                    item = {
                        "before": dict(entry["before"]),
                        "after": dict(entry["after"]),
                    }
                    previous = merged.setdefault(material, {}).get(record)
                    if previous is not None and previous != item:
                        conflicts.add((material, record))
                    merged[material][record] = item
                    continue
                if "label" in entry["after"] or "label" in entry["before"]:
                    plan.notices.append(
                        f"{material}/{record}: label in {path.name} ignored; labels "
                        "come only from --labels"
                    )
                item = {
                    "before": {
                        k: entry["before"][k]
                        for k in JSON_FIELDS
                        if k in entry["before"]
                    },
                    "after": {
                        k: entry["after"][k] for k in JSON_FIELDS if k in entry["after"]
                    },
                }
                previous = merged.setdefault(material, {}).get(record)
                if previous is not None and previous != item:
                    conflicts.add((material, record))
                merged[material][record] = item
    for material, record in sorted(conflicts):
        plan.refusals.append(
            Refusal(material, record, "conflict", "named twice with different text")
        )
        del merged[material][record]
    for material, dataset in sorted(dataset_conflicts):
        plan.refusals.append(
            Refusal(material, dataset, "conflict", "named twice with different text")
        )
        datasets = merged[material][DATASETS_KEY]
        del datasets[dataset]
        if not datasets:
            del merged[material][DATASETS_KEY]
    return merged


def _read_datasets(
    path: Path,
    material: str,
    entries: Any,
    merged: dict[str, dict[str, dict]],
    conflicts: set[tuple[str, str]],
) -> None:
    """Merge one file's ``"(datasets)"`` entries; conflicts are per dataset."""
    if not isinstance(entries, dict):
        raise ValueError(f"{path}: {material}/{DATASETS_KEY} must map datasets")
    for dataset, entry in entries.items():
        where = f"{path}: {material}/{DATASETS_KEY}/{dataset}"
        if not (
            isinstance(entry, dict)
            and isinstance(entry.get("before"), dict)
            and isinstance(entry.get("after"), dict)
        ):
            raise ValueError(f"{where} needs before/after")
        if (set(entry["before"]) | set(entry["after"])) - set(
            SUPERSEDED_DATASET_TEXT_FIELDS
        ):
            raise ValueError(f"{where} rewrites description and notes only")
        item = {"before": dict(entry["before"]), "after": dict(entry["after"])}
        datasets = merged.setdefault(material, {}).setdefault(DATASETS_KEY, {})
        previous = datasets.get(dataset)
        if previous is not None and previous != item:
            conflicts.add((material, dataset))
        datasets[dataset] = item


def read_labels(
    path: Path | None,
) -> tuple[dict[str, dict[str, tuple[str, str]]], dict]:
    """Mechanical label rows by material and record, and a flag count."""
    labels: dict[str, dict[str, tuple[str, str]]] = {}
    counts: dict[str, int] = {}
    if path is None:
        return labels, counts
    with open(path, newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            flag = row["flag"].strip()
            counts[flag] = counts.get(flag, 0) + 1
            if flag != "mechanical":
                continue
            if row["proposed_label"] == row["current_label"]:
                continue
            labels.setdefault(row["material"], {})[row["record"]] = (
                row["current_label"],
                row["proposed_label"],
            )
    return labels, counts


def _receipt(root: Path) -> dict:
    path = root / RECEIPT.relative_to(ROOT)
    return json.loads(path.read_bytes()) if path.exists() else {"materials": {}}


def _read(root: Path, material: str) -> tuple[dict, dict]:
    """A material's record file and sidecar; both must be in canonical layout."""
    record_text_before = (
        root / f"peritheos/data/materials/{material}.eosmat"
    ).read_text(encoding="utf-8")
    audit_text_before = (
        root / f"peritheos/data/audits/{material}.audit.json"
    ).read_text(encoding="utf-8")
    document = json.loads(record_text_before)
    sidecar = json.loads(audit_text_before)
    if (
        format_eosmat(document) != record_text_before
        or format_audit(sidecar) != audit_text_before
    ):
        raise ValueError(f"{material}: files are not in canonical layout")
    return document, sidecar


def _guards(
    record: Mapping[str, Any],
    new: Mapping[str, Any],
    stored: Mapping[str, Any] | None = None,
) -> list[tuple[str, str]]:
    """Failed guards (name, detail) for the changed fields ``new``."""
    failed: list[tuple[str, str]] = []
    allowed = allowed_numbers(record, stored)
    texts: list[tuple[str, str]] = []
    for name, value in new.items():
        if _absent(value):
            continue
        for text in value if isinstance(value, list) else [value]:
            texts.append((name, text))
    unknown = sorted(
        {
            token
            for _, text in texts
            for token in text_numbers(text)
            if not known_number(token, allowed)
        }
    )
    if unknown:
        failed.append(("numbers", f"not in the record: {', '.join(unknown)}"))
    notes = new.get("notes")
    if not _absent(notes):
        if len(notes) > NOTES_MAX_CHARACTERS:
            failed.append(("notes_length", f"{len(notes)} characters"))
        elif sentence_count(notes) > NOTES_MAX_SENTENCES:
            failed.append(("notes_length", f"{sentence_count(notes)} sentences"))
    validity = new.get("validity_notes")
    if not _absent(validity):
        if len(validity) > VALIDITY_MAX_NOTES:
            failed.append(("validity_length", f"{len(validity)} notes"))
        longest = max(len(note) for note in validity)
        if longest > VALIDITY_NOTE_MAX_CHARACTERS:
            failed.append(("validity_length", f"a note of {longest} characters"))
    thermal = new.get("thermal_notes")
    if not _absent(thermal) and len(thermal) > THERMAL_NOTES_MAX_CHARACTERS:
        failed.append(("thermal_length", f"{len(thermal)} characters"))
    label = new.get("label")
    if not _absent(label) and len(label) > LABEL_MAX_CHARACTERS:
        failed.append(("label_length", f"{len(label)} characters"))
    found = sorted(
        {word for _, text in texts for word in FORBIDDEN_TEXT if word in text}
    )
    if found:
        failed.append(("forbidden_text", ", ".join(repr(word) for word in found)))
    return failed


def material_numbers(
    document: Mapping[str, Any], stored: Mapping[str, Any] | None = None
) -> set[float]:
    """Numbers in a record file (material fields, records) and stored notes."""
    fields = {k: v for k, v in document.items() if k != MATERIAL_AUDIT_KEY}
    return set(_values(fields)) | set(_values((stored or {}).get("notes")))


def _material_guards(
    document: Mapping[str, Any], notes: Any, stored: Mapping[str, Any] | None
) -> list[tuple[str, str]]:
    """Failed guards (name, detail) for new material notes."""
    if _absent(notes):
        return []
    failed: list[tuple[str, str]] = []
    allowed = material_numbers(document, stored)
    unknown = sorted({t for t in text_numbers(notes) if not known_number(t, allowed)})
    if unknown:
        failed.append(("numbers", f"not in the material: {', '.join(unknown)}"))
    if len(notes) > MATERIAL_NOTES_MAX_CHARACTERS:
        failed.append(("material_notes_length", f"{len(notes)} characters"))
    found = sorted(word for word in FORBIDDEN_TEXT if word in notes)
    if found:
        failed.append(("forbidden_text", ", ".join(repr(word) for word in found)))
    return failed


def _plan_material(
    material: str,
    document: dict,
    sidecar: dict,
    entry: Mapping[str, dict],
    binding: Mapping[str, Any] | None,
    overrides: set[str],
    plan: Plan,
    root: Path = ROOT,
) -> dict[str, Any] | None:
    """The checked material text change, or ``None`` (refused or no change).

    The change maps ``notes`` and/or a source text field to its new value.
    """
    reasons = []
    changes: dict[str, Any] = {}
    for name in MATERIAL_FIELDS:
        if name not in entry["after"]:
            continue
        current = (
            document.get("notes") if name == "notes" else source_text(document, name)
        )
        if name not in entry["before"]:
            reasons.append(("before_missing", f"no before value for {name}"))
            continue
        if _normal(entry["before"][name]) != _normal(current):
            reasons.append(("before_mismatch", f"{name} differs from the file"))
            continue
        new = _normal(entry["after"][name])
        if new == _normal(current):
            continue
        if name != "notes":
            if current is None or new is None:
                # Source keys have no fixed order; only a present field is
                # rewritten, so restoring it gives the file back exactly.
                reasons.append(
                    (
                        "source_field",
                        f"source.{name} can be rewritten, not added or removed",
                    )
                )
                continue
            expected = pattern_input_text(document, root)
            if new != expected:
                reasons.append(
                    (
                        "pattern_inputs",
                        f"source.{name} must equal the material's qualification in "
                        f"{PATTERN_INPUTS} ({expected!r}); revise that first",
                    )
                )
                continue
        changes[name] = new
    if (changes or reasons) and not document.get("eos_records"):
        # ``load_eosmat`` finds a sidecar through its records' ``check.audit``;
        # without records the stored original would not be merged on load.
        reasons.append(
            ("no_records", "a material without EOS records cannot keep an original")
        )
    if reasons or not changes:
        for reason, detail in reasons:
            plan.refusals.append(Refusal(material, MATERIAL_KEY, reason, detail))
        return None
    stored = sidecar.get(MATERIAL_AUDIT_KEY)
    if (
        stored is not None
        and binding is not None
        and not binding.get(MATERIAL_AUDIT_KEY)
    ):
        plan.refusals.append(
            Refusal(
                material,
                MATERIAL_KEY,
                "predates_split",
                "the stored original is not bound in the audit-split receipt",
            )
        )
        return None
    refused = False
    failed = _material_guards(document, changes.get("notes"), stored)
    for name in SUPERSEDED_SOURCE_TEXT_FIELDS:
        found = [w for w in FORBIDDEN_TEXT if w in (changes.get(name) or "")]
        if found:
            failed.append(("forbidden_text", ", ".join(repr(w) for w in found)))
    for guard, detail in failed:
        if f"{material}/{MATERIAL_KEY}:{guard}" in overrides:
            plan.allowed.append(f"{material}/{MATERIAL_KEY}:{guard} ({detail})")
            continue
        plan.refusals.append(Refusal(material, MATERIAL_KEY, guard, detail, True))
        refused = True
    return None if refused else changes


def pattern_input_text(document: Mapping[str, Any], root: Path = ROOT) -> str | None:
    """The ``qualification`` a material's ``source.pattern_qualification`` copies.

    ``None`` when the material does not name a calculated-pattern input model.
    """
    source = document.get("source")
    if not isinstance(source, Mapping) or "pattern_input_model" not in source:
        return None
    inputs = json.loads((root / PATTERN_INPUTS).read_bytes())
    model = inputs["materials"].get(source["pattern_input_model"], {})
    return model.get("qualification")


#: A hexadecimal digest; its digits are never numbers a text may use.
_DIGEST = re.compile(r"[0-9a-fA-F]{32,}")
_DIGEST_KEYS = ("sha256", "sha1", "md5", "digest")


def _without_digests(value: Any) -> Any:
    """``value`` without checksums: keys naming a digest and digest strings."""
    if isinstance(value, Mapping):
        return {
            k: _without_digests(v)
            for k, v in value.items()
            if not any(name in str(k).lower() for name in _DIGEST_KEYS)
        }
    if isinstance(value, list):
        return [_without_digests(v) for v in value]
    if isinstance(value, str) and _DIGEST.fullmatch(value):
        return None
    return value


def dataset_numbers(
    dataset: Mapping[str, Any], stored: Mapping[str, Any] | None = None
) -> set[float]:
    """Numbers a dataset text may use: the dataset's own fields except its
    inline ``rows`` and any checksum (its text, columns, citation and source
    location included) and its stored original text."""
    fields = {k: v for k, v in dataset.items() if k != "rows"}
    originals = [
        v for k, v in (stored or {}).items() if k in SUPERSEDED_DATASET_TEXT_FIELDS
    ]
    return set(_values(_without_digests(fields))) | set(_values(originals))


def _dataset_guards(
    dataset: Mapping[str, Any],
    new: Mapping[str, Any],
    stored: Mapping[str, Any],
) -> list[tuple[str, str]]:
    """Failed guards (name, detail) for new dataset text ``new``.

    A field rewritten back to its stored original is exempt from every guard:
    the original passes through unchanged, whatever its length or content.
    """
    failed: list[tuple[str, str]] = []
    allowed = dataset_numbers(dataset, stored)
    new = {
        name: text
        for name, text in new.items()
        if not (name in stored and _normal(stored[name]) == _normal(text))
    }
    texts = [text for text in new.values() if not _absent(text)]
    unknown = sorted(
        {
            t
            for text in texts
            for t in text_numbers(text)
            if not known_number(t, allowed)
        }
    )
    if unknown:
        failed.append(("numbers", f"not in the dataset: {', '.join(unknown)}"))
    for name, text in new.items():
        if _absent(text):
            continue
        limit = max(
            DATASET_TEXT_MAX_CHARACTERS[name],
            len(dataset_text(dict(dataset), name) or ""),
        )
        if len(text) > limit:
            failed.append(
                ("dataset_length", f"{name} {len(text)} characters (limit {limit})")
            )
    found = sorted({word for text in texts for word in FORBIDDEN_TEXT if word in text})
    if found:
        failed.append(("forbidden_text", ", ".join(repr(word) for word in found)))
    return failed


def _plan_datasets(
    material: str,
    document: dict,
    sidecar: dict,
    entries: Mapping[str, dict],
    binding: Mapping[str, Any] | None,
    overrides: set[str],
    plan: Plan,
    texts: Mapping[str, str],
) -> dict[str, dict[str, Any]]:
    """The checked dataset text changes by dataset identifier (may be empty).

    ``texts`` holds the searched binding files
    (:func:`scripts.dataset_bindings.scan_texts`).
    """
    block = sidecar.get(MATERIAL_AUDIT_KEY)
    stored_all = (block or {}).get("datasets", {})
    order = [d.get("identifier") for d in document.get("datasets", [])]
    changes: dict[str, dict[str, Any]] = {}
    for identifier in sorted(entries):
        entry = entries[identifier]
        dataset = dataset_by_identifier(document, identifier)
        if dataset is None:
            plan.refusals.append(
                Refusal(material, identifier, "unknown_dataset", "not in the file")
            )
            continue
        stored = stored_all.get(identifier, {})
        reasons = []
        new: dict[str, Any] = {}
        for name in SUPERSEDED_DATASET_TEXT_FIELDS:
            if name not in entry["after"]:
                continue
            current = dataset_text(dataset, name)
            if name not in entry["before"]:
                reasons.append(("before_missing", f"no before value for {name}"))
            elif _normal(entry["before"][name]) != _normal(current):
                reasons.append(("before_mismatch", f"{name} differs from the file"))
            elif _normal(entry["after"][name]) != _normal(current):
                value = _normal(entry["after"][name])
                if value is None and not (name in stored and stored[name] is None):
                    # Only a field the tool added may go again: dataset keys
                    # have no fixed order, so a removed one would come back
                    # in a different place.
                    reasons.append(
                        (
                            "dataset_removal",
                            f"{name} was present originally; rewrite it instead",
                        )
                    )
                    continue
                new[name] = value
        if new and not document.get("eos_records"):
            reasons.append(
                ("no_records", "a material without EOS records cannot keep an original")
            )
        unknown = dataset_bindings.unknown_bindings(dataset, texts) if new else []
        if unknown:
            reasons.append(
                (
                    "unknown_binding",
                    "a hash of the declaration is bound in "
                    + ", ".join(unknown)
                    + ", which the tool does not know how to rebind",
                )
            )
        if (
            new
            and block is not None
            and binding is not None
            and not binding.get(MATERIAL_AUDIT_KEY)
        ):
            reasons.append(
                (
                    "predates_split",
                    "the stored original is not bound in the audit-split receipt",
                )
            )
        for reason, detail in reasons:
            plan.refusals.append(Refusal(material, identifier, reason, detail))
        if reasons or not new:
            continue
        refused = False
        for guard, detail in _dataset_guards(dataset, new, stored):
            if f"{material}/{identifier}:{guard}" in overrides:
                plan.allowed.append(f"{material}/{identifier}:{guard} ({detail})")
                continue
            plan.refusals.append(Refusal(material, identifier, guard, detail, True))
            refused = True
        if not refused:
            changes[identifier] = new
    return {i: changes[i] for i in order if i in changes}


def plan_changes(
    batches: Mapping[str, Mapping[str, dict]],
    labels: Mapping[str, Mapping[str, tuple[str, str]]],
    *,
    allow: Iterable[str] = (),
    root: Path = ROOT,
    plan: Plan | None = None,
) -> Plan:
    """Check every requested change against the files and the guards."""
    plan = Plan() if plan is None else plan
    overrides = set(allow)
    bindings = _receipt(root).get("materials", {})
    binding_texts: dict[str, str] | None = None
    for material in sorted(set(batches) | set(labels)):
        requested = {
            **dict.fromkeys(labels.get(material, {})),
            **batches.get(material, {}),
        }
        record_path = root / f"peritheos/data/materials/{material}.eosmat"
        if not record_path.exists():
            for record in sorted(requested):
                plan.refusals.append(
                    Refusal(material, record, "unknown_material", "no file")
                )
            continue
        try:
            document, sidecar = _read(root, material)
        except ValueError as error:
            # The real run would rewrite the whole layout; refuse instead.
            for record in sorted(requested):
                plan.refusals.append(
                    Refusal(material, record, "not_canonical", str(error))
                )
            continue
        # A rewrite builds on the wording the text ledger binds, never on a
        # hand edit (apply_plan refuses it too). The other checks still run,
        # so every reason is reported; nothing of the material is planned.
        unbound = text_revisions.verify(root, [material])
        for record in sorted(requested) if unbound else []:
            plan.refusals.append(
                Refusal(material, record, "text_binding", "; ".join(unbound))
            )
        records = {r["identifier"]: r for r in document["eos_records"]}
        order = [r["identifier"] for r in document["eos_records"]]
        bound = set(bindings.get(material, {}).get("superseded_record_text", []))
        proposals: dict[str, dict[str, Any]] = {}
        if MATERIAL_KEY in requested:
            change = _plan_material(
                material,
                document,
                sidecar,
                batches[material][MATERIAL_KEY],
                bindings.get(material),
                overrides,
                plan,
                root,
            )
            if change is not None:
                proposals[MATERIAL_KEY] = change
        if DATASETS_KEY in requested:
            if binding_texts is None:
                binding_texts = dataset_bindings.scan_texts(root)
            datasets = _plan_datasets(
                material,
                document,
                sidecar,
                batches[material][DATASETS_KEY],
                bindings.get(material),
                overrides,
                plan,
                binding_texts,
            )
            if datasets:
                proposals[DATASETS_KEY] = datasets
        for identifier in sorted(requested):
            if identifier in (MATERIAL_KEY, DATASETS_KEY):
                continue
            record = records.get(identifier)
            if record is None:
                plan.refusals.append(
                    Refusal(material, identifier, "unknown_record", "not in the file")
                )
                continue
            reasons = []
            new: dict[str, Any] = {}
            entry = batches.get(material, {}).get(identifier)
            if entry is not None:
                for name in JSON_FIELDS:
                    if name not in entry["after"]:
                        continue
                    if name not in entry["before"]:
                        reasons.append(
                            ("before_missing", f"no before value for {name}")
                        )
                        continue
                    current = record_text(record, name)
                    if _normal(entry["before"][name]) != _normal(current):
                        reasons.append(
                            ("before_mismatch", f"{name} differs from the file")
                        )
                        continue
                    if _normal(entry["after"][name]) != _normal(current):
                        new[name] = _normal(entry["after"][name])
            label = labels.get(material, {}).get(identifier)
            if label is not None:
                if label[0] != record.get("label"):
                    reasons.append(
                        ("label_mismatch", "CSV current_label differs from the file")
                    )
                elif label[1] != record.get("label"):
                    new["label"] = label[1]
            stored = (
                sidecar["records"].get(identifier, {}).get("superseded_record_text")
            )
            if (
                new
                and stored is not None
                and material in bindings
                and order.index(identifier) not in bound
            ):
                reasons.append(
                    (
                        "predates_split",
                        "the stored originals predate the audit split; re-split first",
                    )
                )
            if (
                new
                and "thermal_notes" in new
                and not isinstance(record.get("thermal"), dict)
            ):
                reasons.append(("no_thermal", "the record has no thermal object"))
            if new and "validity_notes" in new:
                trial = copy.deepcopy(record)
                set_record_text(trial, "validity_notes", new["validity_notes"])
                restores = stored is not None and "validity_notes" in stored
                restores = (
                    restores
                    and _normal(stored["validity_notes"]) == (new["validity_notes"])
                )
                if ("validity" in trial) != ("validity" in record) and not restores:
                    reasons.append(
                        (
                            "validity_scope",
                            "adding or removing the validity object changes the "
                            "range check_validity enforces; use notes instead",
                        )
                    )
            for reason, detail in reasons:
                plan.refusals.append(Refusal(material, identifier, reason, detail))
            if reasons or not new:
                continue
            refused = False
            for guard, detail in _guards(record, new, stored):
                if f"{identifier}:{guard}" in overrides:
                    plan.allowed.append(f"{material}/{identifier}:{guard} ({detail})")
                    continue
                plan.refusals.append(Refusal(material, identifier, guard, detail, True))
                refused = True
            if not refused:
                proposals[identifier] = new
        # Labels must stay unique within the material once the changes apply.
        while True:
            final = {
                identifier: proposals.get(identifier, {}).get(
                    "label", record.get("label")
                )
                for identifier, record in records.items()
            }
            clashes = [
                identifier
                for identifier, change in proposals.items()
                if "label" in change
                and list(final.values()).count(change["label"]) > 1
                and f"{identifier}:label_unique" not in overrides
            ]
            if not clashes:
                break
            for identifier in clashes:
                plan.refusals.append(
                    Refusal(
                        material,
                        identifier,
                        "label_unique",
                        f"label {proposals[identifier]['label']!r} is not unique",
                        True,
                    )
                )
                del proposals[identifier]
        for identifier, change in proposals.items():
            if "label" in change and list(final.values()).count(change["label"]) > 1:
                plan.allowed.append(f"{material}/{identifier}:label_unique")
        if proposals and not unbound:
            plan.changes[material] = {
                i: proposals[i]
                for i in (MATERIAL_KEY, DATASETS_KEY, *order)
                if i in proposals
            }
    return plan


def revise_record(record: dict, entry: dict, new: Mapping[str, Any], date: str) -> None:
    """Write ``new`` text into ``record``; keep each replaced original in ``entry``.

    An original already stored is never overwritten. A field rewritten back
    to its stored original drops that original; an emptied block is removed.
    ``superseded_on`` is the date of the latest rewrite that stored an
    original.
    """
    block = dict(entry.get("superseded_record_text", {}))
    added = False
    for name, value in new.items():
        if name not in block:
            block[name] = record_text(record, name)
            added = True
        elif _normal(block[name]) == _normal(value):
            del block[name]
        set_record_text(record, name, value)
    if added or "superseded_on" not in block:
        block["superseded_on"] = date
    ordered = {
        k: block[k] for k in (*SUPERSEDED_TEXT_FIELDS, "superseded_on") if k in block
    }
    entry.pop("superseded_record_text", None)
    if any(k in ordered for k in SUPERSEDED_TEXT_FIELDS):
        validate_superseded_record_text(ordered, str(record.get("identifier")))
        entry["superseded_record_text"] = ordered


def revise_material(
    document: dict, sidecar: dict, changes: Mapping[str, Any], date: str
) -> None:
    """Write new material ``notes`` and source text; keep originals in ``sidecar``.

    The same rules as :func:`revise_record`: a stored original is never
    overwritten, and a field rewritten back to it drops it. The block-level
    ``superseded_on`` dates the notes only; a source text original is kept
    under ``source`` with its own ``superseded_on``.
    """
    block = copy.deepcopy(sidecar.get(MATERIAL_AUDIT_KEY, {}))
    if "notes" in changes:
        notes = changes["notes"]
        if "notes" not in block:
            block["notes"] = document.get("notes")
            block["superseded_on"] = date
        elif _normal(block["notes"]) == _normal(notes):
            del block["notes"]
            block.pop("superseded_on", None)
        set_material_notes(document, notes)
    for name in SUPERSEDED_SOURCE_TEXT_FIELDS:
        if name not in changes:
            continue
        stored = dict(block.pop("source", {}))
        if name not in stored:
            stored[name] = source_text(document, name)
            stored["superseded_on"] = date
        elif stored[name] == changes[name]:
            del stored[name]
        set_source_text(document, name, changes[name])
        if any(k in stored for k in SUPERSEDED_SOURCE_TEXT_FIELDS):
            block["source"] = {
                k: stored[k]
                for k in (*SUPERSEDED_SOURCE_TEXT_FIELDS, "superseded_on")
                if k in stored
            }
    _store_material_block(document, sidecar, block)


def revise_datasets(
    document: dict, sidecar: dict, changes: Mapping[str, Mapping[str, Any]], date: str
) -> None:
    """Write new dataset text; keep each replaced original in ``sidecar``.

    ``changes`` maps a dataset identifier to its new ``description`` and/or
    ``notes``. The originals go under ``datasets.<identifier>`` in the
    material's ``superseded_material_text`` block, by the same rules as
    :func:`revise_record`, each dataset with its own ``superseded_on``.
    """
    block = copy.deepcopy(sidecar.get(MATERIAL_AUDIT_KEY, {}))
    stored = block.pop("datasets", {})
    for identifier, new in changes.items():
        dataset = dataset_by_identifier(document, identifier)
        if dataset is None:
            raise ValueError(f"{document.get('identifier')}: no dataset {identifier}")
        entry = dict(stored.get(identifier, {}))
        if "declaration_sha256" not in entry:
            # The declaration as bound before the first rewrite; --verify
            # restores the original text and must reproduce this hash.
            entry["declaration_sha256"] = dataset_bindings.declaration_hashes(dataset)[
                0
            ]
        added = False
        for name, value in new.items():
            if name not in entry:
                entry[name] = dataset_text(dataset, name)
                added = True
            elif _normal(entry[name]) == _normal(value):
                del entry[name]
            set_dataset_text(dataset, name, value)
        if added or "superseded_on" not in entry:
            entry["superseded_on"] = date
        fields = (
            *SUPERSEDED_DATASET_TEXT_FIELDS,
            "declaration_sha256",
            "superseded_on",
        )
        stored[identifier] = {k: entry[k] for k in fields if k in entry}
        if not any(k in entry for k in SUPERSEDED_DATASET_TEXT_FIELDS):
            del stored[identifier]
    order = [d.get("identifier") for d in document.get("datasets", [])]
    stored = {i: stored[i] for i in order if i in stored} | {
        i: fields for i, fields in stored.items() if i not in order
    }
    if stored:
        block["datasets"] = stored
    _store_material_block(document, sidecar, block)


def _store_material_block(document: dict, sidecar: dict, block: dict) -> None:
    """Put a revised ``superseded_material_text`` block in ``sidecar``.

    A block without originals is removed.
    """
    sidecar.pop(MATERIAL_AUDIT_KEY, None)
    if "notes" in block or "source" in block or "datasets" in block:
        ordered = {
            k: block[k]
            for k in ("notes", "superseded_on", "source", "datasets")
            if k in block
        }
        validate_superseded_material_text(ordered, str(document.get("identifier")))
        sidecar[MATERIAL_AUDIT_KEY] = ordered


def apply_plan(plan: Plan, date: str, root: Path = ROOT) -> None:
    """Write the planned changes, bind them in the receipt and verify.

    Every material's new files, the receipt binding and the ledger copies are
    computed and verified in memory first; files are written only when the
    whole plan is valid, so a failure leaves the tree untouched.
    """
    revised: dict[str, list[int]] = {}
    material_text: dict[str, bool] = {}
    copies: dict[str, dict[str, Any]] = {}
    files: dict[str, tuple[bytes, bytes]] = {}
    declarations: list[dataset_bindings.Change] = []
    receipt = _receipt(root)
    bindings = receipt.get("materials", {})
    # A rewrite builds on the wording the text ledger binds, never on a hand
    # edit; each run appends one entry per material binding its new wording.
    failures = text_revisions.verify(root, plan.changes)
    if failures:
        raise ValueError("; ".join(failures))
    text_ledger = text_revisions.read_ledger(root)
    bound_entries = len(text_ledger["revisions"])
    for material, changes in plan.changes.items():
        document, sidecar = _read(root, material)
        texts_before = text_revisions.current_texts(document, sidecar)
        order = [r["identifier"] for r in document["eos_records"]]
        entries = sidecar["records"]
        if MATERIAL_KEY in changes:
            revise_material(document, sidecar, changes[MATERIAL_KEY], date)
        if DATASETS_KEY in changes:
            before = {
                i: copy.deepcopy(dataset_by_identifier(document, i))
                for i in changes[DATASETS_KEY]
            }
            revise_datasets(document, sidecar, changes[DATASETS_KEY], date)
            declarations.extend(
                dataset_bindings.Change(
                    material, i, before[i], dataset_by_identifier(document, i)
                )
                for i in changes[DATASETS_KEY]
            )
        if MATERIAL_KEY in changes or DATASETS_KEY in changes:
            material_text[material] = MATERIAL_AUDIT_KEY in sidecar
        for record in document["eos_records"]:
            identifier = record["identifier"]
            if identifier not in changes:
                continue
            entry = entries.setdefault(identifier, {})
            revise_record(record, entry, changes[identifier], date)
            if not entry:
                del entries[identifier]
        sidecar["records"] = {i: entries[i] for i in order if i in entries}
        text_ledger = text_revisions.appended(
            text_ledger,
            [
                text_revisions.new_entry(
                    text_ledger,
                    material,
                    date,
                    text_revisions.RECORD_TOOL,
                    texts_before,
                    text_revisions.current_texts(document, sidecar),
                )
            ],
        )
        record_bytes = format_eosmat(document)
        audit_bytes = format_audit(sidecar)
        merged = merge_audit(json.loads(record_bytes), json.loads(audit_bytes))
        validate_eosmat_document(json.loads(record_bytes))
        validate_eosmat_document(merged)
        files[material] = (record_bytes.encode("utf-8"), audit_bytes.encode("utf-8"))
        bound = set(bindings.get(material, {}).get("superseded_record_text", []))
        for identifier in changes:
            if identifier in (MATERIAL_KEY, DATASETS_KEY):
                continue
            index = order.index(identifier)
            if "superseded_record_text" in sidecar["records"].get(identifier, {}):
                bound.add(index)
            else:
                bound.discard(index)
        revised[material] = sorted(bound)
        for record in document["eos_records"]:
            if record["identifier"] in changes:
                copies[record["identifier"]] = {
                    "label": record.get("label"),
                    "source_notes": record.get("notes"),
                }
    # Raises before anything is written if a pre-split file would be lost.
    new_receipt = (
        record_text_receipt(receipt, revised, files, material_text)
        if bindings
        else None
    )
    ledger = ledger_files(copies, root)
    # Raises before anything is written if a bound hash is not the one of the
    # declaration being revised.
    rebound = dataset_bindings.rebind(root, declarations) if declarations else {}
    for material, (record_bytes, audit_bytes) in files.items():
        (root / f"peritheos/data/materials/{material}.eosmat").write_bytes(record_bytes)
        (root / f"peritheos/data/audits/{material}.audit.json").write_bytes(audit_bytes)
    if new_receipt is not None:
        (root / RECEIPT.relative_to(ROOT)).write_bytes(
            receipt_text(new_receipt).encode("utf-8")
        )
    for path, text in ledger.items():
        path.write_bytes(text.encode("utf-8"))
    for relative, data in rebound.items():
        (root / relative).write_bytes(data)
    if len(text_ledger["revisions"]) != bound_entries:
        (root / text_revisions.LEDGER).write_bytes(
            text_revisions.ledger_text(text_ledger).encode("utf-8")
        )


def ledger_files(
    copies: Mapping[str, Mapping[str, Any]], root: Path = ROOT
) -> dict[Path, str]:
    """The registered refit ledger with revised labels and notes, as file texts.

    ``docs/data/primary-eos-refits.json`` keeps each record's ``label`` and
    ``notes`` (as ``source_notes``), and ``validate_primary_eos_refits.py``
    requires them to equal the catalog. Only these two fields of the revised
    records change; ``docs/primary-eos-refits.md`` is re-rendered from the
    updated ledger by that script's own renderer. Nothing is recomputed or
    written here.
    """
    path = root / LEDGER
    if not copies or not path.exists():
        return {}
    ledger = json.loads(path.read_text(encoding="utf-8"))
    for entry in ledger["records"]:
        if entry["record_identifier"] in copies:
            entry.update(copies[entry["record_identifier"]])
    from scripts.validate_primary_eos_refits import render_markdown

    return {
        path: json.dumps(ledger, indent=2, ensure_ascii=False) + "\n",
        root / LEDGER_MARKDOWN: render_markdown(ledger, root=root),
    }


def sync_ledger(copies: Mapping[str, Mapping[str, Any]], root: Path = ROOT) -> None:
    """Copy revised labels and notes into the registered refit ledger."""
    for path, text in ledger_files(copies, root).items():
        path.write_bytes(text.encode("utf-8"))


def _git_file(revision: str, relative: str, root: Path) -> bytes | None:
    result = subprocess.run(
        ["git", "show", f"{revision}:{relative}"],
        cwd=root,
        capture_output=True,
        check=False,
    )
    return result.stdout if result.returncode == 0 else None


def verify(
    revision: str = DEFAULT_REVISION,
    root: Path = ROOT,
    read: Callable[[str], bytes | None] | None = None,
) -> tuple[int, list[str]]:
    """Restore stored originals and compare the text with ``revision``.

    Returns the number of records with a ``superseded_record_text`` block plus
    materials with a ``superseded_material_text`` block, and the failures. A
    record or material present at the revision without a block must have
    unchanged text; a material's block must be bound in the audit-split
    receipt. ``read`` returns a repository file at the revision (default:
    ``git show``).
    """
    if read is None:

        def read(relative: str) -> bytes | None:
            return _git_file(revision, relative, root)

    from scripts.catalog_revisions import check_bindings

    failures: list[str] = check_bindings(root)
    # The current wording of every reworded field is the one the text ledger
    # binds; the checks below restore the stored originals.
    failures.extend(text_revisions.verify(root))
    revised_declarations: dict[tuple[str, str], dict] = {}
    checked = 0
    bindings = _receipt(root).get("materials", {})
    ledger_path = root / LEDGER
    ledger = (
        {
            entry["record_identifier"]: entry
            for entry in json.loads(ledger_path.read_bytes())["records"]
        }
        if ledger_path.exists()
        else {}
    )
    for path in sorted((root / "peritheos/data/materials").glob("*.eosmat")):
        material = path.stem
        current = json.loads(path.read_bytes())
        sidecar = json.loads(
            (root / f"peritheos/data/audits/{material}.audit.json").read_bytes()
        )
        old_bytes = read(f"peritheos/data/materials/{material}.eosmat")
        old = (
            {}
            if old_bytes is None
            else {r["identifier"]: r for r in json.loads(old_bytes)["eos_records"]}
        )
        material_block = sidecar.get(MATERIAL_AUDIT_KEY)
        notes = current.get("notes")
        sources = {
            name: source_text(current, name) for name in SUPERSEDED_SOURCE_TEXT_FIELDS
        }
        if material_block is not None:
            checked += 1
            validate_superseded_material_text(material_block, material)
            notes = material_block.get("notes", notes)
            sources.update(
                {
                    k: v
                    for k, v in material_block.get("source", {}).items()
                    if k in SUPERSEDED_SOURCE_TEXT_FIELDS
                }
            )
            if material in bindings and not bindings[material].get(MATERIAL_AUDIT_KEY):
                failures.append(f"{material}: {MATERIAL_AUDIT_KEY} is not bound")
        if old_bytes is None:
            if material_block is not None:
                failures.append(f"{material}: not in {revision}")
        elif notes != json.loads(old_bytes).get("notes"):
            what = "restored" if material_block is not None else "unrecorded change of"
            failures.append(f"{material}: {what} material notes differ from {revision}")
        if old_bytes is not None:
            for name, value in sources.items():
                if value != source_text(json.loads(old_bytes), name):
                    kept = name in (material_block or {}).get("source", {})
                    what = "restored" if kept else "unrecorded change of"
                    failures.append(
                        f"{material}: {what} source.{name} differs from {revision}"
                    )
        expected = pattern_input_text(current, root)
        if expected is not None and source_text(current, "pattern_qualification") != (
            expected
        ):
            failures.append(
                f"{material}: source.pattern_qualification differs from its "
                f"qualification in {PATTERN_INPUTS}"
            )
        failures.extend(
            _dataset_text_failures(
                material,
                current,
                (material_block or {}).get("datasets", {}),
                None if old_bytes is None else json.loads(old_bytes),
                revision,
            )
        )
        for identifier in (material_block or {}).get("datasets", {}):
            dataset = dataset_by_identifier(current, identifier)
            if dataset is not None:
                revised_declarations[(material, identifier)] = dataset
        for record in current["eos_records"]:
            identifier = record["identifier"]
            block = sidecar["records"].get(identifier, {}).get("superseded_record_text")
            restored = copy.deepcopy(record)
            if block is not None:
                checked += 1
                validate_superseded_record_text(block, identifier)
                copy_in_ledger = ledger.get(identifier)
                if copy_in_ledger is None and ledger:
                    # Every bundled record has a ledger row; its copies of
                    # label and notes are the stored rewrite.
                    failures.append(f"{material}/{identifier}: no row in {LEDGER}")
                if copy_in_ledger is not None and (
                    copy_in_ledger.get("label") != record.get("label")
                    or copy_in_ledger.get("source_notes") != record.get("notes")
                ):
                    failures.append(
                        f"{material}/{identifier}: label or notes differ in {LEDGER}"
                    )
                restored["superseded_record_text"] = block
                restore_record_text(restored)
            reference = old.get(identifier)
            if reference is None:
                # A record added later by a catalog revision is compared with
                # the text it was added with.
                from scripts.catalog_revisions import added_record

                reference = added_record(material, identifier, root)
            if reference is None:
                if block is not None:
                    failures.append(f"{material}/{identifier}: not in {revision}")
                continue
            for name in SUPERSEDED_TEXT_FIELDS:
                if record_text(restored, name) != record_text(reference, name):
                    what = "restored" if block is not None else "unrecorded change of"
                    failures.append(
                        f"{material}/{identifier}: {what} {name} differs from {revision}"
                    )
    # Every rebound hash of a revised declaration, the review's pins of the
    # rebound proofs, their installed copies and the policy's pin of the
    # review agree with the current files.
    failures.extend(dataset_bindings.binding_failures(root, revised_declarations))
    return checked, failures


def _dataset_text_failures(
    material: str,
    current: Mapping[str, Any],
    stored: Mapping[str, Mapping[str, Any]],
    old: Mapping[str, Any] | None,
    revision: str,
) -> list[str]:
    """Dataset text, with stored originals restored, compared with ``revision``.

    A dataset not in the revision is compared only when the block names it
    (a failure); one without stored originals must be unchanged.
    """
    failures = []
    reference = {d.get("identifier"): d for d in (old or {}).get("datasets", [])}
    present = {d.get("identifier") for d in current.get("datasets", [])}
    for identifier in stored:
        if identifier not in present:
            failures.append(f"{material}/{identifier}: stored originals of no dataset")
    for dataset in current.get("datasets", []):
        identifier = dataset.get("identifier")
        restored = copy.deepcopy(dataset)
        for name, value in stored.get(identifier, {}).items():
            if name in SUPERSEDED_DATASET_TEXT_FIELDS:
                set_dataset_text(restored, name, value)
        if identifier in stored:
            # Restoring the original text must give back the declaration that
            # was bound before the first rewrite: nothing else changed.
            bound = stored[identifier].get("declaration_sha256")
            if bound is None:
                failures.append(f"{material}/{identifier}: no declaration_sha256")
            elif dataset_bindings.declaration_hashes(restored)[0] != bound:
                failures.append(
                    f"{material}/{identifier}: the declaration with its original "
                    "text restored does not reproduce declaration_sha256"
                )
        if identifier not in reference:
            if identifier in stored:
                failures.append(f"{material}/{identifier}: not in {revision}")
            continue
        old_dataset = reference[identifier]
        for name in SUPERSEDED_DATASET_TEXT_FIELDS:
            if dataset_text(restored, name) != dataset_text(old_dataset, name):
                kept = name in stored.get(identifier, {})
                what = "restored" if kept else "unrecorded change of"
                failures.append(
                    f"{material}/{identifier}: {what} dataset {name} differs from "
                    f"{revision}"
                )
    return failures


def _size(value: Any) -> int:
    if _absent(value):
        return 0
    return len(value) if isinstance(value, str) else sum(map(len, value))


def _describe(
    material: str, identifier: str, new: Mapping[str, Any], record: dict
) -> str:
    def current(name: str) -> Any:
        if identifier != MATERIAL_KEY:
            return record_text(record, name)
        return record.get("notes") if name == "notes" else source_text(record, name)

    parts = [
        f"{name} {_size(current(name))}->{_size(value)} characters"
        for name, value in new.items()
    ]
    return f"{material}/{identifier}: " + ", ".join(parts)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("batches", nargs="*", type=Path, help="input JSON files")
    parser.add_argument("--labels", type=Path, help="label CSV (mechanical rows apply)")
    parser.add_argument("--check", action="store_true", help="dry run")
    parser.add_argument(
        "--allow",
        action="append",
        default=[],
        metavar="RECORD:GUARD",
        help=f"override one guard for one record ({', '.join(GUARDS)})",
    )
    parser.add_argument("--date", default=datetime.date.today().isoformat())
    parser.add_argument("--verify", action="store_true")
    parser.add_argument("--revision", default=DEFAULT_REVISION)
    parser.add_argument("--report", type=Path, help="write a JSON report")
    arguments = parser.parse_args(argv)
    if arguments.verify:
        checked, failures = verify(arguments.revision)
        for failure in failures:
            print(f"FAILED {failure}")
        print(
            f"Verified {checked} records and materials with stored originals "
            f"(superseded_record_text, superseded_material_text) against "
            f"{arguments.revision}: {'ok' if not failures else f'{len(failures)} failures'}."
        )
        return 1 if failures else 0
    for item in arguments.allow:
        record, _, guard = item.partition(":")
        if not record or guard not in GUARDS:
            parser.error(f"--allow {item!r}: expected RECORD:GUARD, GUARD in {GUARDS}")
    plan = Plan()
    batches = read_batches(arguments.batches, plan)
    labels, counts = read_labels(arguments.labels)
    plan_changes(batches, labels, allow=arguments.allow, plan=plan)
    for notice in plan.notices:
        print(f"NOTE {notice}")
    verb, tag = (
        ("Would change", "WOULD-CHANGE") if arguments.check else ("Changed", "CHANGED")
    )
    lines = []
    for material, changes in plan.changes.items():
        document = json.loads(
            (ROOT / f"peritheos/data/materials/{material}.eosmat").read_bytes()
        )
        records = {r["identifier"]: r for r in document["eos_records"]}
        records[MATERIAL_KEY] = document
        for identifier, new in changes.items():
            if identifier == DATASETS_KEY:
                for dataset, text in new.items():
                    current = dataset_by_identifier(document, dataset) or {}
                    parts = [
                        f"{name} {_size(current.get(name))}->{_size(value)} characters"
                        for name, value in text.items()
                    ]
                    lines.append(f"{material}/{dataset} (dataset): " + ", ".join(parts))
                continue
            lines.append(_describe(material, identifier, new, records[identifier]))
    if not arguments.check:
        try:
            apply_plan(plan, arguments.date)
        except ValueError as error:
            print(f"FAILED {error}; nothing was written.")
            return 1
    for line in lines:
        print(f"{tag} {line}")
    for allowed in plan.allowed:
        print(f"ALLOWED {allowed}")
    for refusal in plan.refusals:
        print(refusal.line())
    datasets = [
        text for m in plan.changes.values() for text in m.get(DATASETS_KEY, {}).values()
    ]
    fields = sum(
        len(c) for m in plan.changes.values() for k, c in m.items() if k != DATASETS_KEY
    ) + sum(len(text) for text in datasets)
    notes = sum(MATERIAL_KEY in m for m in plan.changes.values())
    records = sum(
        len(m) - (MATERIAL_KEY in m) - (DATASETS_KEY in m)
        for m in plan.changes.values()
    )
    print(
        f"{verb} {records} records, {notes} material notes and "
        f"{len(datasets)} datasets ({fields} fields) "
        f"in {len(plan.changes)} materials; {len(plan.refusals)} refusals; "
        f"{len(plan.allowed)} overrides."
        + (f" Label CSV flags: {counts}." if counts else "")
    )
    if arguments.report:
        arguments.report.write_bytes(
            (
                json.dumps(
                    {
                        "changes": plan.changes,
                        "refusals": [r.__dict__ for r in plan.refusals],
                        "allowed": plan.allowed,
                        "notices": plan.notices,
                        "label_flags": counts,
                    },
                    indent=2,
                    ensure_ascii=False,
                )
                + "\n"
            ).encode("utf-8")
        )
    return 1 if plan.refusals else 0


if __name__ == "__main__":
    sys.exit(main())
