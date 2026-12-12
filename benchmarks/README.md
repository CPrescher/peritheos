# Peritheos benchmarks

`python_baseline.py` records representative end-to-end performance through the
public Python API. The committed `backend: python` file captures Python 0.5.x
before the Rust migration; new runs identify the active native backend and
include conversion and FFI overhead. The script intentionally uses only
runtime dependencies and writes machine-readable JSON:

```bash
uv run python benchmarks/python_baseline.py \
  --output /tmp/peritheos-native-macos-arm64.json
```

Use `--quick` for a smoke run. Full results are machine-specific evidence, not
release performance guarantees. Compare backends on the same machine, Python
environment, workload sizes, and power state. The benchmark covers analytical
array evaluation, scalar calls, volume inversion, costly thermal quadrature,
ordinary and errors-in-variables fitting, and linear and Monte Carlo
uncertainty propagation.

Performance comparisons must use an optimized release wheel in an isolated
environment. `maturin develop` builds an unoptimized Rust extension by default,
and quick mode changes workload sizes; neither output is comparable with the
committed full release baseline. The JSON `quick`, environment, workload
description, and native-extension fields must be checked before calculating
ratios.

Future Rust Criterion benchmarks should use the same physical parameters and
state ranges. Python-binding benchmarks must continue to measure public Python
calls so data conversion and FFI overhead are included.

`native_fit_boundary.py` isolates the cost removed by the end-to-end built-in
fitting path. It runs the same Rust solver through the retained custom-model
Python callback and through the typed native EOS evaluator:

```bash
uv run python benchmarks/native_fit_boundary.py
```

This is an architectural regression benchmark, not a public-API performance
comparison. The callback remains necessary for custom Python EOS classes.

`user_paths.py` times what a user or an interactive application waits for:
`import peritheos`, the first catalog listing, lookups, searches, summaries,
document exports and the command-line `list`, each in a fresh interpreter
because these are first-use costs, plus warm evaluation and fitting. Every
figure is a median, and the samples are kept so a noisy run shows:

```bash
uv run python benchmarks/user_paths.py --output /tmp/peritheos-user-paths.json
```

Compare two versions with release wheels installed in separate environments
on the same machine; `--steps` limits the run to named fresh-interpreter steps.
