#!/usr/bin/env python3
"""Find Python 3.10+ API use in repository code that runs on Python 3.9.

Repository-only maintenance check. The package declares Python 3.9 support,
and the tests import the scripts, but the typing job checks only the package
(``mypy`` with ``python_version = "3.9"``) and Ruff checks only syntax for the
target version. A call such as ``zip(..., strict=True)`` is valid syntax and
fails only when executed on 3.9.

This runs mypy over ``scripts``, ``tests`` and ``benchmarks`` twice, for
Python 3.9 and for Python 3.13, and reports the errors that only the 3.9 run
finds: typeshed's version guards then name every standard-library call,
keyword or name that 3.9 lacks. The other errors of this unannotated code are
the same in both runs and are not reported.

Usage::

    uv run --python 3.9 python scripts/check_minimum_python_api.py
"""

from __future__ import annotations

import argparse
import re
import subprocess
import sys
import tempfile
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MINIMUM = "3.9"
CURRENT = "3.13"
PACKAGES = ("scripts", "tests", "benchmarks")
#: 3.9-only findings that are not defects, with the reason: (file, message).
#: importlib.resources.files() returns a pathlib.Path for an installed package
#: directory on 3.9, whose joinpath takes several parts; typeshed types it as
#: the 3.11 Traversable protocol.
_TRAVERSABLE = re.compile(
    r'Too many arguments for "joinpath" of "Traversable"'
    r'|Argument 1 to "Path" has incompatible type "Traversable"'
)
ACCEPTED = (
    ("scripts/reproduce_aip_handbook_cu_vinet_refit.py", _TRAVERSABLE),
    ("scripts/reproduce_sun_2010_morse_eos.py", _TRAVERSABLE),
    ("scripts/smoke_test_datasets.py", _TRAVERSABLE),
    ("scripts/smoke_test_wheel.py", _TRAVERSABLE),
    ("tests/test_experimental_metal_eos_batch_47.py", _TRAVERSABLE),
    ("tests/test_sun_2010_morse_records.py", _TRAVERSABLE),
    ("tests/test_zhang_2025_hcp_iron.py", _TRAVERSABLE),
)
_ERROR = re.compile(r"^(?P<path>[^:]+):(?P<line>\d+): error: (?P<message>.*)$")
_CODE = re.compile(r"\s+\[(?P<code>[a-z-]+)\]$")


def _errors(version: str, cache: Path) -> list[tuple[str, int, str, str]]:
    """(path, line, code, message) of every mypy error for one version."""
    command = [
        sys.executable,
        "-X",
        "utf8",
        "-m",
        "mypy",
        # Not the package configuration: it disables attr-defined, the code
        # of "module has no attribute" for names added after 3.9.
        "--config-file=",
        f"--python-version={version}",
        f"--cache-dir={cache / version}",
        "--ignore-missing-imports",
        "--explicit-package-bases",
        "--check-untyped-defs",
        "--no-error-summary",
        "--hide-error-context",
        "--no-pretty",
        "--show-error-codes",
    ]
    for package in PACKAGES:
        command += ["-p", package]
    result = subprocess.run(
        command, cwd=ROOT, capture_output=True, text=True, encoding="utf-8"
    )
    errors = []
    for line in result.stdout.splitlines():
        match = _ERROR.match(line)
        if match is None:
            continue
        message = match["message"]
        code = _CODE.search(message)
        errors.append(
            (
                match["path"],
                int(match["line"]),
                code["code"] if code else "",
                message,
            )
        )
    # Exit status 1 means "errors found" only when there are errors to read:
    # a missing mypy also exits with 1, and blocking errors exit with 2 and
    # are printed on stdout.
    if result.returncode not in (0, 1) or (result.returncode == 1 and not errors):
        raise SystemExit(
            f"mypy failed for Python {version} (exit status {result.returncode}):\n"
            f"{result.stdout}{result.stderr}"
        )
    return errors


_QUOTED = re.compile(r'"([^"]*)"')
_NAME = re.compile(r"[\w.]+")
_GENERIC = re.compile(r"[\w.]+\[")


def _without_generics(text: str) -> str:
    """``text`` with each subscripted type (``List[dict[str, Any]]``) as ``<type>``."""
    result, position = [], 0
    while (match := _GENERIC.search(text, position)) is not None:
        depth, index = 1, match.end()
        while index < len(text) and depth:
            depth += {"[": 1, "]": -1}.get(text[index], 0)
            index += 1
        result.append(text[position : match.start()] + "<type>")
        position = index
    return "".join(result) + text[position:]


def _skeleton(message: str) -> str:
    """The message with each type expression replaced by ``<type>``.

    Quoted names (``"zip"``, ``"Decimal"``, ``"int"``) are kept; compound type
    expressions are not compared, since typeshed and mypy spell them
    differently per target version (``Optional[X]`` or ``X | None``,
    ``List[...]`` or ``list[...]``, an added ``Buffer``, another member order).
    """
    message = _QUOTED.sub(
        lambda m: m[0] if _NAME.fullmatch(m[1]) else '"<type>"', message
    )
    return _without_generics(message)


def minimum_only(
    minimum: list[tuple[str, int, str, str]],
    current: list[tuple[str, int, str, str]],
) -> list[tuple[str, int, str, str]]:
    """Errors of the minimum-version run that the current run does not have.

    Errors are matched by path, line, code and message skeleton (see
    :func:`_skeleton`), counted per location, so an error only 3.9 reports is
    not hidden by another error with the same code on the same line.
    """
    remaining = Counter(
        (path, line, code, _skeleton(message)) for path, line, code, message in current
    )
    found = []
    for path, line, code, message in minimum:
        key = (path, line, code, _skeleton(message))
        if remaining[key]:
            remaining[key] -= 1
        elif not any(
            path == accepted and pattern.search(message)
            for accepted, pattern in ACCEPTED
        ):
            found.append((path, line, code, message))
    return found


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.parse_args(argv)
    with tempfile.TemporaryDirectory(prefix="minimum-python-api-") as name:
        cache = Path(name)
        found = minimum_only(_errors(MINIMUM, cache), _errors(CURRENT, cache))
    for path, line, _, message in found:
        print(f"{path}:{line}: {message}")
    if found:
        print(
            f"{len(found)} use(s) of an API that Python {MINIMUM} lacks "
            f"(compared with Python {CURRENT})."
        )
        return 1
    print(f"No Python {MINIMUM}-only API errors in {', '.join(PACKAGES)}.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
