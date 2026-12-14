"""Research commands must round-trip UTF-8 evidence on an ANSI Windows locale."""

import ast
import copy
import hashlib
import importlib
import json
import re
import sys
from pathlib import Path

import pytest

from peritheos import load_eosmat


@pytest.fixture
def ansi_path_defaults(monkeypatch):
    read_text, write_text = Path.read_text, Path.write_text

    def read(path, encoding=None, errors=None, **kwargs):
        return read_text(path, encoding=encoding or "cp1252", errors=errors, **kwargs)

    def write(path, data, encoding=None, errors=None, **kwargs):
        return write_text(
            path, data, encoding=encoding or "cp1252", errors=errors, **kwargs
        )

    monkeypatch.setattr(Path, "read_text", read)
    monkeypatch.setattr(Path, "write_text", write)


def test_integration_preserves_utf8_catalog_and_source_values(
    tmp_path, monkeypatch, ansi_path_defaults
):
    from scripts import review_similar_parameter_scope as audit

    original_root = audit.ROOT
    material = "argon_fcc"
    identifier = "argon_fcc_chen_2010_bm3_digitized_refit"
    source = original_root / f"peritheos/data/materials/{material}.eosmat"
    before_bytes = source.read_bytes()
    assert "–" in before_bytes.decode("utf-8")
    destination = tmp_path / source.relative_to(original_root)
    destination.parent.mkdir(parents=True)
    destination.write_bytes(before_bytes)
    audits = destination.parent.parent / "audits"
    audits.mkdir()
    sidecar = original_root / f"peritheos/data/audits/{material}.audit.json"
    sidecar_bytes = sidecar.read_bytes()
    (audits / sidecar.name).write_bytes(sidecar_bytes)
    before = load_eosmat(destination)
    ledger = json.loads(
        (original_root / "docs/data/primary-eos-refits.json").read_text(
            encoding="utf-8"
        )
    )
    ledger["records"] = [
        r for r in ledger["records"] if r["record_identifier"] == identifier
    ]
    ledger_path = tmp_path / "docs/data/primary-eos-refits.json"
    ledger_path.parent.mkdir(parents=True)
    ledger_path.write_bytes(json.dumps(ledger).encode("utf-8"))
    monkeypatch.setattr(audit, "ROOT", tmp_path)
    monkeypatch.setattr(
        audit, "saved_review", lambda: {identifier: {"status": "parity"}}
    )
    # Isolate the I/O path: calculations and source verification have their own
    # independent tests; use the real native document and assessment formatter.
    monkeypatch.setattr(
        audit, "augment_outcome", lambda record, row: copy.deepcopy(row)
    )
    monkeypatch.setattr(audit, "verify_sources", lambda: None)
    audit.integrate()
    after = load_eosmat(destination)
    for document in (before, after):
        for record in document["eos_records"]:
            record["evidence"]["reproduction"].pop("assessment", None)
    assert before == after
    assert "–" in (
        destination.read_bytes() + (audits / sidecar.name).read_bytes()
    ).decode("utf-8")
    json.loads(ledger_path.read_bytes().decode("utf-8"))
    (tmp_path / "docs/primary-eos-refits.md").read_bytes().decode("utf-8")
    assert source.read_bytes() == before_bytes
    assert sidecar.read_bytes() == sidecar_bytes


def test_scope_report_write_then_check_uses_utf8(
    tmp_path, monkeypatch, ansi_path_defaults, capsys
):
    from scripts import review_similar_parameter_scope as audit

    report = {"records": [], "note": "Measured α — source unchanged"}
    rendered = "# Source review\n\nMeasured α — source unchanged.\n"
    monkeypatch.setattr(audit, "OUTPUT", tmp_path / "report.json")
    monkeypatch.setattr(audit, "REPORT", tmp_path / "report.md")
    monkeypatch.setattr(audit, "calculate", lambda: report)
    monkeypatch.setattr(audit, "render_report", lambda result: rendered)

    def check_report(left, right):
        assert left == right

    monkeypatch.setattr(audit, "check_report", check_report)
    monkeypatch.setattr(sys, "argv", ["review"])
    audit.main()
    assert audit.REPORT.read_bytes() == rendered.encode("utf-8")
    assert json.loads(audit.OUTPUT.read_bytes().decode("utf-8")) == report
    monkeypatch.setattr(sys, "argv", ["review", "--check"])
    audit.main()
    capsys.readouterr()


@pytest.mark.parametrize(
    "module_name, outputs",
    [
        ("scripts.plot_sata_2010_confidence", ("REPORT", "ELLIPSES", "BANDS")),
        (
            "scripts.refit_sata_2010_recalculated_pressure",
            ("REPORT", "INPUTS", "RESIDUALS"),
        ),
    ],
)
def test_diagnostic_write_then_check_uses_utf8(
    module_name, outputs, tmp_path, monkeypatch, ansi_path_defaults, capsys
):
    audit = importlib.import_module(module_name)
    report = {"inputs": [{"label": "α —"}], "residuals": [{"label": "β —"}]}
    for name in outputs:
        monkeypatch.setattr(audit, name, tmp_path / (name.lower() + ".txt"))
    if outputs[1] == "ELLIPSES":
        monkeypatch.setattr(
            audit, "build", lambda: (report, report["inputs"], report["residuals"])
        )
    else:
        monkeypatch.setattr(audit, "reproduce", lambda: report)
    monkeypatch.setattr(sys, "argv", ["audit", "--write"])
    audit.main()
    for name in outputs[1:]:
        text = getattr(audit, name).read_bytes().decode("utf-8")
        assert "—" in text and "\r\n" not in text
    monkeypatch.setattr(sys, "argv", ["audit", "--check"])
    audit.main()
    capsys.readouterr()


# Module-level ``X.open(...)`` that is not a text file: images, archives, PDFs.
_NOT_TEXT_FILES = {"Image", "fitz", "os", "pdfplumber", "tarfile", "webbrowser"}
# ``X.open(path, mode)`` like the builtin; the compressed ones are binary
# unless the mode says "t".
_OPEN_LIKE_BUILTIN = {"io", "codecs"}
_COMPRESSED = {"gzip", "bz2", "lzma"}
_TEMPORARY = {"NamedTemporaryFile", "TemporaryFile", "SpooledTemporaryFile"}
_MODE = re.compile(r"[rwaxbt+]+")
_SUBPROCESS = {"run", "Popen", "check_output", "check_call", "call"}


def _has(call, name):
    return any(k.arg in (name, None) for k in call.keywords)


def _text_mode(call, position, default="r"):
    """The literal text mode of an ``open`` call, or None for a binary mode or
    an argument that is not a literal mode (``Image.open(path)``, and also
    ``open(path, mode)`` with a variable mode, which this check cannot see)."""
    mode = call.args[position] if len(call.args) > position else None
    for keyword in call.keywords:
        if keyword.arg == "mode":
            mode = keyword.value
    if mode is None:
        mode = ast.Constant(default)
    if not (isinstance(mode, ast.Constant) and isinstance(mode.value, str)):
        return None
    if not _MODE.fullmatch(mode.value) or "b" in mode.value:
        return None
    return mode.value


def _subprocess_names(tree):
    """Names bound to the subprocess module and to its process functions."""
    modules, functions = {"subprocess"}, set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            modules |= {a.asname for a in node.names if a.name == "subprocess"} - {None}
        elif isinstance(node, ast.ImportFrom) and node.module == "subprocess":
            functions |= {
                a.asname or a.name for a in node.names if a.name in _SUBPROCESS
            }
    return modules, functions


def _is_relative_path(node):
    return (
        isinstance(node, ast.Call)
        and isinstance(node.func, ast.Attribute)
        and node.func.attr == "relative_to"
    )


_SCOPES = (ast.Module, ast.FunctionDef, ast.AsyncFunctionDef)


def _scope_bindings(scope):
    """name -> expressions assigned to it in ``scope``, not in nested functions.

    A loop or comprehension variable is bound to its iterable, a ``with``
    target to its context expression."""
    bindings = {}

    def bind(target, value):
        for name in ast.walk(target):
            if isinstance(name, ast.Name):
                bindings.setdefault(name.id, []).append(value)

    pending = list(ast.iter_child_nodes(scope))
    while pending:
        node = pending.pop()
        if isinstance(node, (*_SCOPES, ast.ClassDef, ast.Lambda)):
            continue
        if isinstance(node, ast.Assign):
            for target in node.targets:
                bind(target, node.value)
        elif isinstance(node, (ast.AnnAssign, ast.AugAssign, ast.NamedExpr)):
            if node.value is not None:
                bind(node.target, node.value)
        elif isinstance(node, (ast.For, ast.AsyncFor, ast.comprehension)):
            bind(node.target, node.iter)
        elif isinstance(node, ast.withitem) and node.optional_vars is not None:
            bind(node.optional_vars, node.context_expr)
        pending.extend(ast.iter_child_nodes(node))
    return bindings


def _reachable(node, scopes, seen=None):
    """The nodes of ``node`` and of the expressions its names are bound to."""
    seen = set() if seen is None else seen
    for child in ast.walk(node):
        yield child
        if isinstance(child, ast.Name) and child.id not in seen:
            seen.add(child.id)
            for bindings in scopes:
                for value in bindings.get(child.id, ()):
                    yield from _reachable(value, scopes, seen)


def _svg_savefig_findings(tree):
    """``savefig`` calls that write an SVG file: Matplotlib opens it in text
    mode, which writes ``\\r\\n`` on Windows. A target counts when it names
    "svg" in its own expression or in what its names are bound to (in the same
    function or at module level), or when ``format="svg"`` is passed; an
    in-memory ``BytesIO`` target does not."""
    findings = []
    module = _scope_bindings(tree)
    for scope in ast.walk(tree):
        if not isinstance(scope, _SCOPES):
            continue
        scopes = [module] if scope is tree else [_scope_bindings(scope), module]
        pending = list(ast.iter_child_nodes(scope))
        while pending:
            node = pending.pop()
            if isinstance(node, _SCOPES):
                continue
            pending.extend(ast.iter_child_nodes(node))
            if not (
                isinstance(node, ast.Call)
                and isinstance(node.func, ast.Attribute)
                and node.func.attr == "savefig"
                and (node.args or _has(node, "fname"))
            ):
                continue
            target = node.args[0] if node.args else None
            for keyword in node.keywords:
                if keyword.arg == "fname":
                    target = keyword.value
            reached = list(_reachable(target, scopes))
            if any(
                getattr(n, "attr", getattr(n, "id", None)) == "BytesIO" for n in reached
            ):
                continue
            named_svg = any(
                isinstance(n, ast.Constant)
                and isinstance(n.value, str)
                and "svg" in n.value.casefold()
                for n in reached
            )
            format_svg = any(
                k.arg == "format"
                and isinstance(k.value, ast.Constant)
                and k.value.value == "svg"
                for k in node.keywords
            )
            if named_svg or format_svg:
                findings.append(
                    (node.lineno, "savefig() of an SVG file translates line ends")
                )
    return findings


def text_io_findings(source: str) -> list[tuple[int, str]]:
    """(line, problem) of every text read, write or pipe in Python ``source``
    that takes the platform's encoding, line ends or path separator.

    On Windows the default encoding is the ANSI code page and a text-mode
    write turns ``\\n`` into ``\\r\\n``; both change bytes this repository pins.
    A relative path written into a report or compared with a repository path
    is ``as_posix()``. Matplotlib writes an SVG file in text mode, so a figure
    is saved with ``scripts.report_plot_themes.save_figure``.

    Not seen: ``open(path, mode)`` with a mode that is not a literal, an SVG
    path that comes from an argument or another module, and other files a
    library opens itself (``np.savetxt``).
    """
    findings = []
    tree = ast.parse(source)
    subprocess_modules, subprocess_functions = _subprocess_names(tree)
    for node in ast.walk(tree):
        if isinstance(node, ast.JoinedStr):
            for part in node.values:
                if isinstance(part, ast.FormattedValue) and _is_relative_path(
                    part.value
                ):
                    findings.append(
                        (
                            node.lineno,
                            "f-string of path.relative_to() has backslashes on Windows",
                        )
                    )
            continue
        if not isinstance(node, ast.Call):
            continue
        function = node.func
        method = isinstance(function, ast.Attribute)
        name = function.attr if method else getattr(function, "id", None)
        owner = getattr(getattr(function, "value", None), "id", None)
        problem = mode = None
        opened = False
        if name == "read_text" and method:
            if not _has(node, "encoding") and not node.args:
                problem = "read_text() without encoding"
        elif name == "write_text" and method:
            # Path.write_text takes newline only from Python 3.10.
            problem = "write_text() translates line ends; write encoded bytes"
        elif name == "open" and owner in _COMPRESSED:
            mode, opened = _text_mode(node, 1, default="rb"), True
        elif name == "open" and owner not in _NOT_TEXT_FILES:
            like_builtin = not method or owner in _OPEN_LIKE_BUILTIN
            mode, opened = _text_mode(node, 1 if like_builtin else 0), True
        elif name == "fdopen" and owner == "os":
            mode, opened = _text_mode(node, 1), True
        elif name in _TEMPORARY:
            mode, opened = _text_mode(node, 0, default="w+b"), True
        elif (method and owner in subprocess_modules and name in _SUBPROCESS) or (
            not method and name in subprocess_functions
        ):
            text = _has(node, "text") or _has(node, "universal_newlines")
            if text and not _has(node, "encoding"):
                problem = "subprocess text pipe without encoding"
        elif name == "str" and not method and len(node.args) == 1:
            if _is_relative_path(node.args[0]):
                problem = "str(path.relative_to()) has backslashes on Windows"
        if opened and mode is not None:
            if not _has(node, "encoding"):
                problem = "text open() without encoding"
            elif set(mode) & set("wax+") and not _has(node, "newline"):
                problem = "text open() for writing without newline"
        if problem:
            findings.append((node.lineno, problem))
    findings.extend(_svg_savefig_findings(tree))
    return sorted(findings)


def test_the_text_io_guard_sees_each_platform_dependent_call():
    source = """
p.read_text()
p.read_text(encoding="utf-8")
p.write_text(s, encoding="utf-8")
p.write_bytes(s.encode("utf-8"))
p.open()
p.open("w", encoding="utf-8")
p.open("w", encoding="utf-8", newline="")
open(p, "rb")
open(p)
Image.open(p)
archive.open(member)
subprocess.run(c, text=True)
subprocess.run(c, text=True, encoding="utf-8")
subprocess.run(c, capture_output=True)
str(p.relative_to(root))
p.relative_to(root).as_posix()
import subprocess as sp
from subprocess import check_output as output
sp.run(c, text=True)
output(c, universal_newlines=True)
io.open(p, "w", encoding="utf-8")
io.open(p, "rb")
os.fdopen(fd, "w")
os.fdopen(fd, "wb")
gzip.open(p, "rt")
gzip.open(p)
tempfile.NamedTemporaryFile("w", encoding="utf-8")
tempfile.NamedTemporaryFile()
NamedTemporaryFile(mode="w", encoding="utf-8", newline="")
f"wrote {p.relative_to(root)}"
f"wrote {p.relative_to(root).as_posix()}"
open(p, mode)
"""
    assert text_io_findings(source) == [
        (2, "read_text() without encoding"),
        (4, "write_text() translates line ends; write encoded bytes"),
        (6, "text open() without encoding"),
        (7, "text open() for writing without newline"),
        (10, "text open() without encoding"),
        (13, "subprocess text pipe without encoding"),
        (16, "str(path.relative_to()) has backslashes on Windows"),
        (20, "subprocess text pipe without encoding"),
        (21, "subprocess text pipe without encoding"),
        (22, "text open() for writing without newline"),
        (24, "text open() without encoding"),
        (26, "text open() without encoding"),
        (28, "text open() for writing without newline"),
        (31, "f-string of path.relative_to() has backslashes on Windows"),
    ]


def test_the_text_io_guard_sees_svg_files_saved_by_matplotlib():
    source = """
PLOT = ROOT / "figure.svg"
fig.savefig(PLOT)
fig.savefig(ROOT / "figure.png", dpi=150)
def light(fig, dark):
    path = DATA / ("a-dark.svg" if dark else "a.svg")
    fig.savefig(path, metadata={"Date": None})
    buffer = io.BytesIO()
    fig.savefig(buffer, format="svg")
    fig.savefig(io.BytesIO(), format="svg")
    for extension in ("png", "svg"):
        fig.savefig(out / f"figure.{extension}", dpi=180)
    fig.savefig(target, format="svg")
    fig.savefig(fname=out / "b.svg")
    save_figure(fig, PLOT)
def other(fig, path):
    fig.savefig(path)
    fig.savefig(path.with_suffix(".png"))
"""
    problem = "savefig() of an SVG file translates line ends"
    assert text_io_findings(source) == [
        (3, problem),
        (7, problem),
        (12, problem),
        (13, problem),
        (14, problem),
    ]


# Python files a receipt fingerprints byte for byte, with one such receipt:
# they stay as archived until that receipt is regenerated with its inputs.
_FINGERPRINTED_SOURCES = {
    "scripts/audit_gold_speziale_reduction.py": "docs/data/gold-speziale-reduction-audit.json",
    "scripts/audit_speziale_2001_trapezoidal.py": "docs/data/speziale-2001-trapezoidal-integration.json",
    "scripts/brown_nacl_1999_recover.py": "output/material-candidates/brown-nacl-1999/verification.json",
    "scripts/diagnose_campbell_2009_mismatch.py": "docs/data/campbell-2009-source-manifest.json",
    "scripts/ferrous_ringwoodite_brown_hypotheses.py": "output/material-candidates/ferrous-ringwoodite/ferrous-ringwoodite-validation.json",
    "scripts/ferrous_ringwoodite_brown_replay.py": "output/material-candidates/ferrous-ringwoodite/ferrous-ringwoodite-validation.json",
    "scripts/ferrous_ringwoodite_recover.py": "output/material-candidates/ferrous-ringwoodite/ferrous-ringwoodite-validation.json",
    "scripts/reconstruct_dewaele_2008_ruby_construction.py": "output/dewaele-2008-ruby-construction/bundle-manifest.json",
    "scripts/reconstruct_miozzi_2020_iron.py": "docs/data/miozzi-2020-cell-basis/report.json",
    "scripts/refit_miozzi_2020_cell_basis.py": "docs/data/miozzi-2020-cell-basis/report.json",
    "scripts/refit_miozzi_2020_speziale.py": "docs/data/miozzi-2020-speziale-refit.json",
    "scripts/refit_miozzi_2020_tange.py": "docs/data/miozzi-2020-cell-basis/report.json",
    "scripts/reproduce_dorfman_2012_cocompression.py": "docs/data/dorfman-2012-au-k0-constraint-check-2026-10-12.json",
    "scripts/reproduce_fei_2007_gold.py": "docs/data/gold-speziale-reduction-audit.json",
    "scripts/reproduce_hirose_2008_gold.py": "docs/data/gold-speziale-reduction-audit.json",
    "scripts/reproduce_sakai_2025_gold.py": "peritheos/data/datasets/sakai-2025-au-source.json",
    "scripts/reproduce_speziale_2001_mgo.py": "docs/data/gold-speziale-reduction-audit.json",
    "tests/test_brown_nacl_1999_independent_eos.py": "output/material-candidates/brown-nacl-1999/verification.json",
}


def test_python_text_io_names_utf8_and_does_not_translate_line_ends():
    """Tools, tests and the library read and write the same bytes on every
    platform: the full Windows job otherwise fails on cp1252 and CRLF."""
    root = Path(__file__).resolve().parents[1]
    findings = [
        f"{name}:{line}: {problem}"
        for folder in ("peritheos", "scripts", "tests", "benchmarks")
        # The build backend stages the files of every wheel and sdist.
        for path in [
            *sorted((root / folder).rglob("*.py")),
            root / "peritheos_build.py",
        ]
        for name in [path.relative_to(root).as_posix()]
        if name not in _FINGERPRINTED_SOURCES
        for line, problem in text_io_findings(path.read_bytes().decode("utf-8"))
    ]
    assert findings == []
    # An exemption lasts only while the receipt still names the file's bytes.
    for name, receipt in _FINGERPRINTED_SOURCES.items():
        fingerprint = hashlib.sha256((root / name).read_bytes()).hexdigest()
        assert fingerprint in (root / receipt).read_bytes().decode("utf-8"), name
