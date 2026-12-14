# Contributing to Peritheos

Contributions are welcome, particularly independently reproducible validation
cases, numerical robustness improvements, and documentation clarifications.

The enduring project goals, human-readable EOSMAT principles and shared-checkout
guidance are collected in [AGENTS.md](AGENTS.md).

## Development setup

Install [uv](https://docs.astral.sh/uv/) and create the locked development
environment:

```bash
uv sync --all-groups
```

Run the same checks used by continuous integration:

```bash
uv run ruff check .
uv run ruff format --check .
uv run --python 3.9 mypy
uv run --python 3.9 python scripts/check_minimum_python_api.py
uv run pytest -q -W error --cov --cov-report=term-missing
uv run --group docs mkdocs build --strict
```

Routine GitHub Actions runs four jobs: the core Python 3.13 compatibility
suite, stable Rust tests/formatting/Clippy, Python lint/format checks, and
the minimum-Python typing check. That job also runs
`scripts/check_minimum_python_api.py` (repository only), which reports
standard-library calls in `scripts`, `tests` and `benchmarks` that Python 3.9
lacks, such as `zip(..., strict=True)`: the package supports 3.9, but those
files otherwise run on 3.9 only in the full matrix.
The complete suite, Python/Rust coverage, documentation, dependency policy,
packaging and broader compatibility matrix run weekly or on manual request.
Before a release,
manually run the **CI** workflow on the intended commit with **Run the full
compatibility matrix** enabled and require it to pass. See
[Development](docs/development.md) for the complete CI policy.

The suite can run in parallel: add `-n auto --dist worksteal` to the pytest
command, as the routine CI job does. Tests must therefore not depend on running
in one process or in a fixed order, and parameter lists must have a stable order
(sort a `set` before passing it to `parametrize`).

Python in `peritheos`, `scripts`, `tests` and `benchmarks` reads and writes the
same bytes on every platform. Name `encoding="utf-8"` in every `read_text`,
text `open` and `subprocess` text pipe, and write text as
`path.write_bytes(text.encode("utf-8"))` (or `open(..., "w", encoding="utf-8",
newline="\n")`; `newline=""` for `csv`): on Windows the default encoding is the
ANSI code page and a text-mode write turns `\n` into `\r\n`. Matplotlib
writes an SVG file in text mode, so save a figure with
`scripts.report_plot_themes.save_figure(figure, path, ...)` rather than
`figure.savefig(path)`. Write a repository path into a report, or compare it
with one, as `path.relative_to(root).as_posix()`.
`tests/test_audit_utf8_writes.py` checks this statically in the routine job.
`.gitattributes` keeps project-written and generated text files at LF in every
checkout; a new third-party file stored with CRLF needs its own `-text` rule.

Profile test time with `uv run pytest --durations=30`. Unchanged numerical audit
reports can use the `reproduce_once` fixture to compute once per test session;
each request receives an isolated copy. Input-mutation, solver-patching, and
repeatability tests must continue to execute fresh calculations. When adding a
library interface, update the explicit compatibility selection in
[.github/pytest-compatibility.ini](.github/pytest-compatibility.ini).

The development group includes Matplotlib because the reconstruction-report
tests render figures. Matplotlib remains optional for installed library users.
The minimum-dependency job runs on both Linux and macOS with Python 3.9,
NumPy 1.22.0 and SciPy 1.9.3. To reproduce that environment:

```bash
uv venv --python 3.9 /tmp/peritheos-minimum
uv pip install --python /tmp/peritheos-minimum/bin/python \
  --resolution lowest-direct --constraint .github/minimum-test-constraints.txt \
  --editable . 'pytest>=7.4.4' 'Pillow>=9.2,<13' \
  'jsonschema>=4.18,<5' 'matplotlib>=3.7,<4'
OPENBLAS_NUM_THREADS=1 /tmp/peritheos-minimum/bin/python -m pytest -q -W error
```

The minimum job uses one OpenBLAS thread to avoid oversubscribing the old
NumPy/SciPy thread pools during reconstruction audits. This test resource
setting does not change the equations or fitting methods.

The constraint file pins the declared runtime floors so plotting dependencies
cannot silently select a newer NumPy. It also bounds the old plotting parser,
which otherwise emits third-party deprecation warnings. The development and docs
groups carry the same bound for Python 3.9, whose last compatible Matplotlib
still uses those parser APIs. The parser bound does not constrain library users
or suppress warnings from Peritheos. See
[dependency support](docs/api-stability.md#dependency-support) for the NumPy floor.

Free-threaded Python CI also renders the diagnostic PDFs. It builds the locked
FontTools dependency in its supported pure-Python mode because the optional
compiled font extension enables the GIL. To reproduce this setup separately:

```bash
UV_PROJECT_ENVIRONMENT=.venv-free-threaded FONTTOOLS_WITH_CYTHON=0 \
  uv sync --python 3.14t --frozen --no-binary-package fonttools
UV_PROJECT_ENVIRONMENT=.venv-free-threaded \
  uv run --python 3.14t --frozen --no-sync pytest -q -W error
```

CI checks that the PDF backend imports with the GIL disabled. PDF tests and
warnings-as-errors remain enabled; installed Peritheos does not require FontTools.

## Scientific changes

Changes to an equation, constant, unit convention, fitting statistic, or
uncertainty calculation should include:

- the primary literature reference and DOI where one exists;
- an independently calculated numerical case, not only a value generated by
  the implementation under test;
- reference-state, derivative, array, invalid-domain, and inversion tests when
  applicable;
- the model order, units, parameter convention, and valid state range in the
  documentation; and
- an entry under `Unreleased` in `CHANGELOG.md`.

New materials, literature parameterizations, refits, and equation families
must also follow the
[material and EOS contribution guide](https://peritheos.readthedocs.io/en/latest/adding-materials-and-eos/).
It defines the primary-data, crystallographic, provenance, numerical
reproduction, interchange, and testing requirements for acceptance into the
bundled library.

Do not silently change an existing scientific convention. Follow the
[API stability policy](https://peritheos.readthedocs.io/en/latest/api-stability/)
and document any migration path.

## Pull requests

Keep each pull request focused. Explain the physical or statistical motivation,
identify the validation source, and call out any API or numerical-compatibility
impact. All checks must pass before merging.
