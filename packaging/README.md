# PyPI and Bioconda Packaging Artifacts

This directory contains packaging verification tooling and Bioconda recipe files for `unclassified-meta`, kept consistent with [`pyproject.toml`](../pyproject.toml), [`environment.yml`](../environment.yml), [`environment-r.yml`](../environment-r.yml), [`containers/unclassified-meta.def`](../containers/unclassified-meta.def), and [`native/Cargo.toml`](../native/Cargo.toml).

## Contents

- `verify_packaging.py`: Audits `pyproject.toml`, builds a clean sdist and wheel into a temporary directory (`setuptools.build_meta.build_sdist` and `pip wheel --no-deps --no-build-isolation`), verifies sdist-to-wheel round-trip, checks isolated `venv` and `--target` installations (`unclassified-meta --version`, `--help`, `config --full`, bundled `r/*.R` scripts), and validates the Bioconda recipe schema and dependency alignment.
- `bioconda/meta.yaml`: Bioconda recipe pinning Python runtime dependencies from `pyproject.toml`, core Stage 3–4 bioinformatics dependencies from `environment.yml`, Rust >= 1.86 build requirements for `native/`, and optional Stage 1–2 / R differential abundance constraints (`run_constrained`).
- `bioconda/build.sh`: Installs the Python package cleanly via `pip install . --no-deps --no-build-isolation` and compiles/installs the optional native Rust helpers (`um-em`, `um-fragments`, `um-paf`) via `cargo build --release --locked --manifest-path native/Cargo.toml` when Cargo is present.

## Packaging Audit Notes

1. **Pure-Python wheel & sdist completeness**: Both `unclassified_meta-0.1.0-py3-none-any.whl` and `unclassified_meta-0.1.0.tar.gz` bundle all 38 modules under `src/unclassified_meta/`, the `unclassified-meta` console entry point (`unclassified_meta.cli:main`), `LICENSE`, `README.md`, and all five R scripts (`r/aldex2.R`, `r/ancombc2.R`, `r/batch.R`, `r/linda.R`, `r/maaslin3.R`).
2. **Native Rust helpers boundary**: Because there is no `MANIFEST.in` at the repository root, the PyPI sdist (`unclassified_meta-0.1.0.tar.gz`) does not include `native/`. Pure-Python `pip install unclassified-meta` runs cleanly without Rust (`--engine python` is the default); Bioconda builds from the GitHub release tarball (which includes `native/`) and installs compiled `um-em`, `um-fragments`, and `um-paf` into `$PREFIX/bin/`.
3. **Optional R differential abundance stack**: Following `environment-r.yml`, `bioconda/meta.yaml` keeps the heavy Bioconductor/R stack (`r-base >=4.5`, `bioconductor-ancombc >=2.14.0`, `bioconductor-aldex2 >=1.42.0`, `r-microbiomestat >=1.4`) in `run_constrained` rather than mandatory `run` dependencies so Stage 1–4 users avoid resolving Bioconductor unless running `da` or `da-robustness`.
4. **Upstream metadata note**: `setuptools >= 77` logs a deprecation warning on `pyproject.toml`'s `[project]` `license = { text = "MIT" }` table (PEP 639 prefers `license = "MIT"` and `license-files = ["LICENSE"]`), and `bioconda/meta.yaml` `source.sha256` carries a zero placeholder until the `v0.1.0` GitHub release tag is cut.

## Running Verification Locally

```bash
PYTHONPATH=src:. PATH=/path/to/micromamba/envs/unclassified_meta/bin:$PATH \
  python packaging/verify_packaging.py
```
