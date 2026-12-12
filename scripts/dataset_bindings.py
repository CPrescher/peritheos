"""Repository maintenance: rebind dataset declaration hashes after a text rewrite.

A bundled dataset's whole declaration, including its ``description`` and
``notes``, is bound by hash in several repository files. By the maintainer
decision recorded in the numerical redistribution review
(``text_revision_decision``, 2026-11-29), rewording that contributor text
does not change the rights assessment, so ``scripts/apply_record_text.py``
rebinds the hashes of the current declaration when it rewrites dataset text:

``docs/data/numerical-redistribution-review.json``
    ``entries[].declaration_sha256``; the installed copies of the follow-up
    proofs below (named by ``followup_evidence.installed_receipt``) and each
    entry's ``followup_evidence.sha256`` pin of a rebound proof file.
``packages/peritheos-datasets/datasets.json``
    ``datasets[].declaration_sha256`` and ``redistribution_review.sha256``,
    the pin of the review file.
``peritheos/data/observation-views.json``
    ``datasets[].declaration_sha256`` (the declaration without
    ``observation_views``).
``docs/data/shen-historical-redistribution-review.json``
    ``declaration_bindings`` (checked against the current declaration).
``docs/data/independent-lineage-buffers.json``
    ``added_dataset_declarations`` (checked against the current declaration).

Three follow-up proofs bind the declaration as it was when they were written
and are read through the restored history (pre-split recovery puts the
original dataset text back), so they are never rebound
(:data:`HISTORICAL_BINDINGS`). A hash found in any other file of
:data:`SCAN_GLOBS` is not known to the tool, and the dataset is refused.

The hashes are computed by the maintained functions:
``peritheos_build.digest`` (whole declaration) and
``peritheos.observations.observation_source_fingerprint``. This is not an
installed-package tool.
"""

from __future__ import annotations

import copy
import hashlib
import json
from collections.abc import Iterable, Mapping
from dataclasses import dataclass
from pathlib import Path
from typing import Any

REVIEW = "docs/data/numerical-redistribution-review.json"
POLICY = "packages/peritheos-datasets/datasets.json"
OBSERVATION_VIEWS = "peritheos/data/observation-views.json"
SHEN = "docs/data/shen-historical-redistribution-review.json"
LINEAGE = "docs/data/independent-lineage-buffers.json"
#: Follow-up proofs whose declaration binding is rebound, and its key.
REBOUND_PROOFS = {SHEN: "declaration_bindings", LINEAGE: "added_dataset_declarations"}
REBOUND = (REVIEW, POLICY, OBSERVATION_VIEWS, *REBOUND_PROOFS)
#: Proofs binding the declaration as it was; read through restored history.
HISTORICAL_BINDINGS = {
    "docs/data/restricted-source-numerical-review.json": (
        "checked against the restored prior material bytes"
    ),
    "docs/data/morard-campbell-redistribution-followup.json": (
        "records the declarations it added; no current-declaration check"
    ),
    "docs/data/garnet-angel-2022/dataset-integration-2026-11-15.json": (
        "checked on the pre-split predecessor bytes"
    ),
}
#: Files searched for a dataset's hashes.
SCAN_GLOBS = ("peritheos/data/*.json", "packages/*/*.json", "docs/data/**/*.json")
#: The maintainer decision, stated once in the review next to its scope.
DECISION_KEY = "text_revision_decision"


def declaration_hashes(dataset: Mapping[str, Any]) -> tuple[str, str]:
    """The whole-declaration digest and the observation-view fingerprint."""
    from peritheos.observations import observation_source_fingerprint
    from peritheos_build import digest

    return digest(dataset), observation_source_fingerprint(dataset)


def file_sha256(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def scan_texts(root: Path) -> dict[str, str]:
    """Each searched file's text by repository path."""
    paths = sorted({p for pattern in SCAN_GLOBS for p in root.glob(pattern)})
    return {
        p.relative_to(root).as_posix(): p.read_text(encoding="utf-8")
        for p in paths
        if p.is_file()
    }


def unknown_bindings(dataset: Mapping[str, Any], texts: Mapping[str, str]) -> list[str]:
    """Files holding a hash of ``dataset`` that the tool cannot rebind."""
    hashes = declaration_hashes(dataset)
    known = {*REBOUND, *HISTORICAL_BINDINGS}
    return [
        path
        for path, text in texts.items()
        if path not in known and any(h in text for h in hashes)
    ]


def _dump(value: Any, raw: str) -> str:
    """Serialize ``value`` in the layout ``raw`` was written in."""
    for ascii_only in (False, True):
        layout = json.dumps(json.loads(raw), indent=2, ensure_ascii=ascii_only) + "\n"
        if layout == raw:
            return json.dumps(value, indent=2, ensure_ascii=ascii_only) + "\n"
    raise ValueError("binding file is not in a known JSON layout")


@dataclass(frozen=True)
class Change:
    """One dataset declaration before and after a text rewrite."""

    material: str
    dataset: str
    before: Mapping[str, Any]
    after: Mapping[str, Any]


def rebind(root: Path, changes: Iterable[Change]) -> dict[str, bytes]:
    """New bytes of every binding file the changes touch (nothing is written).

    Each bound hash of a changed declaration must equal the hash of its
    ``before`` declaration; it becomes the hash of ``after``. Proof files are
    rebound first, then their installed copies and pins in the review, then
    the policy's pin of the review.
    """
    changes = list(changes)
    raws = {
        path: (root / path).read_text(encoding="utf-8")
        for path in REBOUND
        if (root / path).exists()
    }
    data = {path: json.loads(raw) for path, raw in raws.items()}

    def swap(holder: dict, key: str, old: str, new: str, where: str) -> None:
        if holder.get(key) != old:
            raise ValueError(f"{where} does not bind the declaration being revised")
        holder[key] = new

    for change in changes:
        old_whole, old_views = declaration_hashes(change.before)
        new_whole, new_views = declaration_hashes(change.after)
        name = f"{change.material}/{change.dataset}"
        if REVIEW in data:
            for entry in data[REVIEW]["entries"]:
                if (entry.get("material"), entry.get("dataset")) == (
                    change.material,
                    change.dataset,
                ):
                    swap(entry, "declaration_sha256", old_whole, new_whole, REVIEW)
        if POLICY in data:
            for entry in data[POLICY]["datasets"]:
                if (entry.get("material"), entry.get("dataset")) == (
                    change.material,
                    change.dataset,
                ):
                    swap(entry, "declaration_sha256", old_whole, new_whole, POLICY)
        if OBSERVATION_VIEWS in data:
            for entry in data[OBSERVATION_VIEWS]["datasets"]:
                if (entry.get("material_id"), entry.get("dataset_id")) == (
                    change.material,
                    change.dataset,
                ):
                    swap(
                        entry,
                        "declaration_sha256",
                        old_views,
                        new_views,
                        OBSERVATION_VIEWS,
                    )
        for path, key in REBOUND_PROOFS.items():
            if path in data and name in data[path].get(key, {}):
                swap(data[path][key], name, old_whole, new_whole, path)

    result: dict[str, str] = {}
    for path in REBOUND_PROOFS:
        if path in data:
            result[path] = _dump(data[path], raws[path])
    if REVIEW in data:
        review = data[REVIEW]
        for entry in [*review["entries"], *review.get("supporting_studies", [])]:
            evidence = entry.get("followup_evidence")
            if isinstance(evidence, dict) and evidence.get("path") in REBOUND_PROOFS:
                evidence["sha256"] = file_sha256(
                    result[evidence["path"]].encode("utf-8")
                )
                receipt = evidence.get("installed_receipt")
                if receipt in review:
                    review[receipt] = copy.deepcopy(data[evidence["path"]])
        result[REVIEW] = _dump(review, raws[REVIEW])
        if POLICY in data:
            data[POLICY]["redistribution_review"]["sha256"] = file_sha256(
                result[REVIEW].encode("utf-8")
            )
    for path in (POLICY, OBSERVATION_VIEWS):
        if path in data:
            result[path] = _dump(data[path], raws[path])
    return {
        path: text.encode("utf-8")
        for path, text in result.items()
        if text != raws[path]
    }


def binding_failures(
    root: Path, declarations: Mapping[tuple[str, str], Mapping[str, Any]]
) -> list[str]:
    """Bound hashes and pins that disagree with the current declarations.

    ``declarations`` maps ``(material, dataset)`` to the current declaration
    of each dataset to check (those with stored text originals).
    """
    failures = []
    data = {
        path: json.loads((root / path).read_bytes())
        for path in REBOUND
        if (root / path).exists()
    }
    for (material, dataset), declaration in declarations.items():
        whole, views = declaration_hashes(declaration)
        name = f"{material}/{dataset}"
        bound = []
        if REVIEW in data:
            bound += [
                (REVIEW, e["declaration_sha256"], whole)
                for e in data[REVIEW]["entries"]
                if (e.get("material"), e.get("dataset")) == (material, dataset)
            ]
        if POLICY in data:
            bound += [
                (POLICY, e["declaration_sha256"], whole)
                for e in data[POLICY]["datasets"]
                if (e.get("material"), e.get("dataset")) == (material, dataset)
            ]
        if OBSERVATION_VIEWS in data:
            bound += [
                (OBSERVATION_VIEWS, e["declaration_sha256"], views)
                for e in data[OBSERVATION_VIEWS]["datasets"]
                if (e.get("material_id"), e.get("dataset_id")) == (material, dataset)
            ]
        for path, key in REBOUND_PROOFS.items():
            if path in data and name in data[path].get(key, {}):
                bound.append((path, data[path][key][name], whole))
        for path, value, expected in bound:
            if value != expected:
                failures.append(f"{name}: {path} binds another declaration")
    if REVIEW in data:
        review = data[REVIEW]
        for entry in [*review["entries"], *review.get("supporting_studies", [])]:
            evidence = entry.get("followup_evidence")
            if isinstance(evidence, dict) and evidence.get("path") in REBOUND_PROOFS:
                path = evidence["path"]
                if evidence["sha256"] != file_sha256((root / path).read_bytes()):
                    failures.append(f"{REVIEW}: stale followup_evidence pin of {path}")
                receipt = evidence.get("installed_receipt")
                if receipt in review and review[receipt] != data.get(path):
                    failures.append(f"{REVIEW}: {receipt} differs from {path}")
        if POLICY in data and data[POLICY]["redistribution_review"][
            "sha256"
        ] != file_sha256((root / REVIEW).read_bytes()):
            failures.append(f"{POLICY}: stale pin of {REVIEW}")
    return sorted(set(failures))
