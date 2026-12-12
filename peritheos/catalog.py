"""Canonical executable material catalog.

The bundled ``.eosmat`` resources are the only source used to construct the
canonical catalog. The smaller, pre-0.7 pressure-standard collection remains
available only as an isolated compatibility lookup in :mod:`peritheos.materials`.
Search implementation lives in :mod:`peritheos.catalog_search` so loading,
indexing, and discovery can evolve independently.
"""

from __future__ import annotations

import os as _os
import threading as _threading
from collections.abc import Callable as _Callable
from collections.abc import Iterable, Iterator, Mapping
from dataclasses import dataclass
from difflib import SequenceMatcher, get_close_matches
from functools import cache
from functools import wraps as _wraps
from os import PathLike
from pathlib import Path
from types import MappingProxyType
from typing import Any, TypeVar

from peritheos import eosmat as _eosmat
from peritheos.catalog_families import (
    MaterialFamily,
    MaterialGroup,
    get_material_family,
    group_materials,
    list_material_families,
)
from peritheos.eosmat import (  # noqa: F401  (convert_eosmat stays importable here)
    convert_eosmat,
    get_material_document,
    list_material_documents,
)
from peritheos.errors import MaterialError, MaterialLookupError
from peritheos.materials import (
    EOSRecord,
    Material,
    _material_from_eosmat,
    _not_executable_message,
)

_CatalogObject = TypeVar("_CatalogObject", Material, EOSRecord)
_Built = TypeVar("_Built")


@dataclass(frozen=True)
class _CatalogIndex:
    materials: Mapping[str, Material]
    records: Mapping[str, EOSRecord]
    material_aliases: Mapping[str, Material]
    record_aliases: Mapping[str, EOSRecord]
    ambiguous_material_aliases: Mapping[str, tuple[str, ...]]
    ambiguous_record_aliases: Mapping[str, tuple[str, ...]]
    material_by_record: Mapping[str, Material]
    #: Records of bundled documents that are not executable: identifier to
    #: (material identifier, stored scientific_validation status).
    document_only_records: Mapping[str, tuple[str, str]]


def _index_aliases(
    *,
    kind: str,
    objects: Mapping[str, _CatalogObject],
) -> tuple[
    Mapping[str, _CatalogObject],
    Mapping[str, tuple[str, ...]],
]:
    alias_targets: dict[str, list[_CatalogObject]] = {}
    for item in objects.values():
        for alias in item.aliases:
            if alias in objects:
                raise MaterialError(
                    f"Bundled {kind} alias {alias!r} collides with an identifier"
                )
            alias_targets.setdefault(alias, []).append(item)
    aliases = {
        alias: targets[0]
        for alias, targets in alias_targets.items()
        if len(targets) == 1
    }
    ambiguous = {
        alias: tuple(sorted(item.identifier for item in targets))
        for alias, targets in alias_targets.items()
        if len(targets) > 1
    }
    return MappingProxyType(aliases), MappingProxyType(ambiguous)


_BUNDLED_LOADER = (list_material_documents, get_material_document)


def _uses_bundled_loader() -> bool:
    """Whether neither this module's nor eosmat's document loader is replaced."""
    here = (list_material_documents, get_material_document)
    there = (_eosmat.list_material_documents, _eosmat.get_material_document)
    return here == there == _BUNDLED_LOADER


# Build locks held across ``os.fork``, by builder name. Kept through
# ``importlib.reload``, which re-runs this file in the same namespace.
# Unannotated, so the module namespace keeps the names it had before.
_fork_locks = globals().get("_fork_locks", {})  # type: dict[str, Any]
_held_across_fork = []  # type: list[Any]


def _before_fork() -> None:
    held = list(_fork_locks.values())
    for lock in held:
        lock.acquire()
    _held_across_fork[:] = held


def _after_fork() -> None:
    for lock in reversed(_held_across_fork):
        lock.release()
    _held_across_fork.clear()


if hasattr(_os, "register_at_fork") and not globals().get("_fork_hooks_registered"):
    # A child forked while another thread was building would find the build
    # lock held by a thread that does not exist there and wait forever.
    # Holding the locks across the fork means no build is in progress when it
    # happens. The hooks look the locks up when they run, so a reloaded module
    # keeps this one registration.
    _os.register_at_fork(
        before=_before_fork,
        after_in_parent=_after_fork,
        after_in_child=_after_fork,
    )
    _fork_hooks_registered = True


def _build_once(build: _Callable[[], _Built]) -> _Callable[[], _Built]:
    """Cache ``build()`` like :func:`functools.cache`, building it only once.

    ``functools.cache`` calls the function in every thread that misses the
    cache, so threads asking at the same time each build an object and keep
    one the cache does not hold. Here they wait for the first build and all
    get its result. ``__wrapped__`` is ``build``, called fresh each time; a
    failed build is not cached; ``cache_clear()`` drops the result.

    ``os.fork`` waits for a build in progress, so a forked child never finds
    the lock held by a thread that does not exist there.
    """
    lock = _threading.RLock()
    built: list[_Built] = []
    _fork_locks[f"{build.__module__}.{build.__qualname__}"] = lock

    @_wraps(build)
    def cached() -> _Built:
        if built:
            return built[0]
        with lock:
            if not built:
                built.append(build())
            return built[0]

    def cache_clear() -> None:
        with lock:
            built.clear()

    cached.cache_clear = cache_clear
    return cached


@_build_once
def _catalog_index() -> _CatalogIndex:
    materials: dict[str, Material] = {}
    records: dict[str, EOSRecord] = {}
    material_by_record: dict[str, Material] = {}
    document_only_records: dict[str, tuple[str, str]] = {}
    families = {family.identifier for family in list_material_families()}
    # The bundled loader validates each document it returns, and the
    # conversion and Material steps below take it unchanged, so they skip
    # their own copy of that check. A replaced loader (a test patching this
    # module's or eosmat's functions) is called as before and fully checked.
    bundled = _uses_bundled_loader()
    for document_identifier in list_material_documents():
        # The record file alone: audit sidecars load lazily per material.
        if bundled:
            # The identifier was just listed, so the directory is not re-listed.
            source_document = _eosmat._listed_material_document(
                document_identifier, format_version=None, include_audit=False
            )
        else:
            source_document = get_material_document(
                document_identifier, format_version=None, include_audit=False
            )
        if (
            source_document.get("family_id") is not None
            and source_document["family_id"] not in families
        ):
            raise MaterialError(
                f"Bundled material {document_identifier!r} references unknown "
                f"family {source_document['family_id']!r}"
            )
        document = _eosmat._convert_eosmat(
            source_document,
            version=3,
            compact=False,
            inline=False,
            legacy_uncertainty_units=False,
            input_is_validated=bundled,
        )
        # Deferred records remain document-only. An explicitly marked, nondefault
        # not-reproduced implementation can be selected for exploration; its
        # validation status is preserved. It cannot replace the default EOS.
        executable_ids = [
            record["identifier"]
            for record in document["eos_records"]
            if record["scientific_validation"]["status"] == "primary_source_validated"
            or (
                record["scientific_validation"]["status"] == "not_reproduced"
                and record.get("catalog_access") == "explicit_selection"
                and record.get("default") is not True
                and record.get("default_for") is None
            )
        ]
        document_only_records.update(
            (
                str(record["identifier"]),
                (document_identifier, str(record["scientific_validation"]["status"])),
            )
            for record in document["eos_records"]
            if record["identifier"] not in executable_ids
        )
        if not executable_ids:
            continue
        material = _material_from_eosmat(
            source_document,
            record_identifiers=executable_ids,
            require_primary_validation=False,
            bundled_audit=True,
            document_is_validated=bundled,
        )
        if material.identifier != document_identifier:
            raise MaterialError(
                f"Bundled material file {document_identifier!r} contains identifier "
                f"{material.identifier!r}"
            )
        if material.identifier in materials:
            raise MaterialError(
                f"Duplicate bundled material identifier {material.identifier!r}"
            )
        materials[material.identifier] = material
        for record in material.eos_records:
            if record.identifier in records:
                raise MaterialError(
                    f"Duplicate bundled EOS record identifier {record.identifier!r}"
                )
            records[record.identifier] = record
            material_by_record[record.identifier] = material

    material_mapping = MappingProxyType(materials)
    record_mapping = MappingProxyType(records)
    material_aliases, ambiguous_material_aliases = _index_aliases(
        kind="material", objects=material_mapping
    )
    record_aliases, ambiguous_record_aliases = _index_aliases(
        kind="EOS record", objects=record_mapping
    )
    return _CatalogIndex(
        materials=material_mapping,
        records=record_mapping,
        material_aliases=material_aliases,
        record_aliases=record_aliases,
        ambiguous_material_aliases=ambiguous_material_aliases,
        ambiguous_record_aliases=ambiguous_record_aliases,
        material_by_record=MappingProxyType(material_by_record),
        document_only_records=MappingProxyType(document_only_records),
    )


def _compatibility_materials() -> Mapping[str, Material]:
    # Imported lazily to keep canonical construction independent from the
    # historical convenience-record objects.
    from peritheos.materials import _MATERIAL_CATALOG

    return _MATERIAL_CATALOG


def _compatibility_records() -> Mapping[str, EOSRecord]:
    from peritheos.catalog_compat import LEGACY_RECORD_AUDIT
    from peritheos.materials import _EOS_RECORD_CATALOG

    if _EOS_RECORD_CATALOG.keys() != LEGACY_RECORD_AUDIT.keys():
        raise MaterialError("Historical EOS record audit manifest is out of sync")
    return _EOS_RECORD_CATALOG


def _suggestion(identifier: str, choices: Iterable[str]) -> str:
    matches = get_close_matches(identifier, sorted(set(choices)), n=3, cutoff=0.5)
    return f" Did you mean: {', '.join(matches)}?" if matches else ""


_MAX_LISTED_CANDIDATES = 8

_MAX_SUGGESTIONS = 5


@cache
def _document_only_materials() -> frozenset[str]:
    """Bundled material cards without an executable EOS record."""
    return frozenset(list_material_documents()) - set(_catalog_index().materials)


def _material_label(material: Material) -> str:
    from peritheos._overview import phase_text

    phase = phase_text(material.phase)
    if len(phase) > 40:
        phase = phase[:37].rstrip() + "..."
    return f"{material.identifier} ({phase})"


def _ambiguous_material(
    query: str, candidates: Iterable[Material], reason: str, subject: str = "material"
) -> MaterialLookupError:
    unique = {item.identifier: item for item in candidates}
    ordered = [unique[key] for key in sorted(unique)]
    listed = ", ".join(
        _material_label(item) for item in ordered[:_MAX_LISTED_CANDIDATES]
    )
    more = len(ordered) - _MAX_LISTED_CANDIDATES
    if more > 0:
        listed += f", and {more} more"
    return MaterialLookupError(
        f"Ambiguous {subject} {query!r}: {reason} {len(ordered)} materials: "
        f"{listed}. Use one of the identifiers.",
        operation="lookup_material",
        field="identifier",
        context={
            "identifier": query,
            "matches": tuple(item.identifier for item in ordered),
        },
    )


def _unique_or_ambiguous(
    query: str, candidates: list[Material], reason: str
) -> Material | None:
    unique = {item.identifier: item for item in candidates}
    if len(unique) == 1:
        return next(iter(unique.values()))
    if unique:
        raise _ambiguous_material(query, unique.values(), reason)
    return None


def _material_names(material: Material) -> tuple[str, ...]:
    return (*material.aliases, *((material.name,) if material.name else ()))


def _material_suggestions(query: str, index: _CatalogIndex) -> list[str]:
    """Rank identifier/name/alias/formula keys by prefix, containment, spelling."""
    folded = query.casefold()
    keys: dict[str, list[Material]] = {}
    for material in index.materials.values():
        for key in (material.identifier, *_material_names(material), material.formula):
            keys.setdefault(key.casefold(), []).append(material)
    scored: list[tuple[float, str]] = []
    for key in keys:
        ratio = SequenceMatcher(None, folded, key).ratio()
        contained = len(folded) >= 3 and folded in key
        if ratio < 0.6 and not contained:
            continue
        bonus = 0.5 if contained and key.startswith(folded) else 0.25 * contained
        scored.append((ratio + bonus, key))
    ranked = [
        material
        for _, key in sorted(scored, key=lambda item: (-item[0], item[1]))
        for material in keys[key]
    ]
    labels = dict.fromkeys(
        f"{item.identifier} ({item.name})" if item.name else item.identifier
        for item in ranked
    )
    return list(labels)[:_MAX_SUGGESTIONS]


def get_material(identifier: str) -> Material:
    """Return a bundled executable material by identifier, alias, name or formula.

    Resolution is ordered and never guesses between candidates:

    1. exact identifier or exact alias (an alias shared by several materials
       raises); then pre-0.7 compatibility identifiers;
    2. case-insensitive identifier, together with a case-sensitive formula
       (``"Au"``, ``"CO"`` versus ``"Co"``);
    3. case-insensitive alias or name (``"periclase"``, ``"GOLD"``);
    4. case-insensitive formula, only for an all-lowercase query (``"au"``).

    A step matching exactly one material returns it; a step matching several
    raises :class:`~peritheos.errors.MaterialLookupError` listing the candidate
    identifiers and phases. The identifier of a bundled card without an
    executable record is never redirected to another material. Unknown input
    raises with ranked suggestions.
    """
    index = _catalog_index()
    material = index.materials.get(identifier) or index.material_aliases.get(identifier)
    if material is not None:
        return material
    if identifier in index.ambiguous_material_aliases:
        matches = index.ambiguous_material_aliases[identifier]
        raise _ambiguous_material(
            identifier,
            (index.materials[item] for item in matches),
            "shared by",
            subject="material alias",
        )
    compatibility = _compatibility_materials()
    if identifier in compatibility:
        return compatibility[identifier]
    if not isinstance(identifier, str):
        raise MaterialLookupError(
            f"Material identifier must be a string, not {type(identifier).__name__}",
            operation="lookup_material",
            field="identifier",
            context={"identifier": repr(identifier)},
        )
    query = identifier.strip()
    folded = query.casefold()
    if folded in _document_only_materials():
        # Never redirect a material card's own identifier to another material.
        raise MaterialLookupError(
            f"Unknown material {identifier!r}: the bundled card {folded!r} has no "
            f"executable EOS record; get_material_document({folded!r}) returns it.",
            operation="lookup_material",
            field="identifier",
            context={"identifier": identifier},
        )
    materials = tuple(index.materials.values())
    for candidates, reason in (
        (
            [
                item
                for item in materials
                if item.identifier == folded or item.formula == query
            ],
            "the identifier or formula matches",
        ),
        (
            [
                item
                for item in materials
                if any(name.casefold() == folded for name in _material_names(item))
            ],
            "the name or alias matches",
        ),
        (
            [item for item in materials if item.formula.casefold() == folded]
            if query and query == query.lower()
            else [],
            "the formula matches",
        ),
    ):
        material = _unique_or_ambiguous(identifier, candidates, reason)
        if material is not None:
            return material
    suggestions = _material_suggestions(query, index)
    hint = f" Did you mean: {', '.join(suggestions)}?" if suggestions else ""
    raise MaterialLookupError(
        f"Unknown material {identifier!r}.{hint} Browse with list_materials() "
        "or search_materials(text).",
        operation="lookup_material",
        field="identifier",
        context={"identifier": identifier},
    )


def get_eos_record(identifier: str) -> EOSRecord:
    """Return a bundled executable EOS record by identifier or exact alias."""
    index = _catalog_index()
    record = index.records.get(identifier) or index.record_aliases.get(identifier)
    if record is not None:
        return record
    if identifier in index.ambiguous_record_aliases:
        matches = index.ambiguous_record_aliases[identifier]
        raise MaterialLookupError(
            f"Ambiguous EOS record alias {identifier!r}; matches: "
            f"{', '.join(matches)}.",
            operation="lookup_eos_record",
            field="identifier",
            context={"identifier": identifier, "matches": matches},
        )
    compatibility = _compatibility_records()
    if identifier in compatibility:
        return compatibility[identifier]
    if identifier in index.document_only_records:
        material, status = index.document_only_records[identifier]
        raise MaterialLookupError(
            _not_executable_message(identifier, material, status),
            operation="lookup_eos_record",
            field="identifier",
            context={"identifier": identifier, "material": material},
        )
    choices = (*index.records, *index.record_aliases, *compatibility)
    raise MaterialLookupError(
        f"Unknown EOS record {identifier!r}." + _suggestion(identifier, choices),
        operation="lookup_eos_record",
        field="identifier",
        context={"identifier": identifier},
    )


def list_materials(
    *, formula: str | None = None, family_id: str | None = None
) -> tuple[Material, ...]:
    """List executable materials in identifier order, optionally within a family.

    Unknown family filters raise MaterialLookupError. None leaves membership
    unrestricted and retains the historical flat listing.
    """
    if family_id is not None:
        get_material_family(family_id)
    materials = tuple(
        _catalog_index().materials[key] for key in sorted(_catalog_index().materials)
    )
    if family_id is not None:
        materials = tuple(item for item in materials if item.family_id == family_id)
    if formula is None:
        return materials
    formula_key = formula.strip().casefold()
    return tuple(item for item in materials if item.formula.casefold() == formula_key)


def list_eos_records(
    *, formula: str | None = None, include_reference_variants: bool = False
) -> tuple[EOSRecord, ...]:
    """List source EOS choices; optionally include published scale variants.

    Reference variants remain executable by their original identifiers.
    """
    if not isinstance(include_reference_variants, bool):
        raise MaterialError("include_reference_variants must be a boolean")
    records = tuple(
        record
        for key in sorted(_catalog_index().records)
        if not (record := _catalog_index().records[key]).is_reference_variant
        or include_reference_variants
    )
    if formula is None:
        return records
    formula_key = formula.strip().casefold()
    return tuple(item for item in records if item.material.casefold() == formula_key)


def list_reference_variants(source_eos_record: str) -> tuple[EOSRecord, ...]:
    """List the original published pressure-scale alternatives of a source EOS."""
    source = get_eos_record(source_eos_record)
    return tuple(
        record
        for record in list_eos_records(include_reference_variants=True)
        if record.pressure_scale_variant_of == source.identifier
    )


def material_overviews() -> Iterator[dict[str, Any]]:
    """Yield :meth:`Material.overview` of every bundled material, in identifier order.

    No audit sidecar is read, so ``pressure_scale`` is ``None`` in every record.
    Each dictionary carries ``overview_version``.
    """
    for material in list_materials():
        yield material.overview()


def write_material_overviews(path: str | PathLike[str]) -> Path:
    """Write the overview of the whole bundled catalog as one JSON index.

    The file holds ``{"overview_version": ..., "peritheos_version": ...,
    "materials": [...]}`` with :func:`material_overviews` in order, valid
    against ``peritheos/data/overview-v1.schema.json``. An existing file is
    replaced. Returns the path written.
    """
    import json

    from peritheos import __version__
    from peritheos._overview import OVERVIEW_VERSION

    target = Path(path)
    index = {
        "overview_version": OVERVIEW_VERSION,
        "peritheos_version": __version__,
        "materials": list(material_overviews()),
    }
    text = json.dumps(index, ensure_ascii=False, indent=1, allow_nan=False)
    target.write_bytes((text + "\n").encode("utf-8"))
    return target


# Re-export discovery here for users who naturally look for it beside lookup.
# The import is deliberately last: catalog_search imports the listing functions.
from peritheos.catalog_search import (  # noqa: E402, I001
    DeterminationMethod,
    RangeQuery,
    RangeSemantics,
    ValidationStatus,
    search_eos_records,
    search_materials,
)


__all__ = [
    "DeterminationMethod",
    "MaterialFamily",
    "MaterialGroup",
    "RangeQuery",
    "RangeSemantics",
    "ValidationStatus",
    "get_eos_record",
    "get_material",
    "get_material_family",
    "group_materials",
    "list_eos_records",
    "list_reference_variants",
    "list_material_families",
    "list_materials",
    "material_overviews",
    "search_eos_records",
    "search_materials",
    "write_material_overviews",
]
