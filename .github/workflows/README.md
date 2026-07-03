# PyMaSC CI/CD Workflows

This directory contains the GitHub Actions workflows used for build checks,
source-build testing, prebuilt C source generation, and release artifacts.

## Workflow Inventory

### `build-check.yml` - Build Check

Trigger:

- Push to any branch.
- Pull request targeting `master`.

Purpose:

- Run a quick build-environment sanity check on Ubuntu with Python 3.8.
- Verify basic dependency imports for `numpy`, `pysam`, and `pyBigWig`.
- Build `external/BitArray/libbitarr.a`.
- Exercise basic `setup.py` metadata commands.

This workflow does not run the pytest suite.

### `test-matrix.yml` - Source-Build Matrix Tests

Trigger:

- Push to `master` or `modernize-python-support`.
- Pull request targeting `master`.

Purpose:

- Build PyMaSC from `.pyx` sources on Ubuntu and macOS.
- Test Python 3.8, 3.9, 3.10, 3.11, 3.12, 3.13, and 3.14.
- Run import tests, unit tests, integration tests, and CLI smoke checks.

Build notes:

- Linux builds use `gcc -fPIC` for BitArray.
- macOS builds use universal `x86_64` + `arm64` flags for BitArray and Cython
  extension builds.
- Python 3.9 installs `numpy<2.0` before Cython/package installation.
- Python 3.12+ explicitly installs `setuptools` and `wheel`.

Artifacts:

- This workflow does not upload artifacts.

### `test-prebuild.yml` - Pre-build C Sources

Trigger:

- Push to `master` or `modernize-python-support`.
- Pull request targeting `master`.
- Manual `workflow_dispatch`.
- Reusable `workflow_call` from another workflow.

Purpose:

- Generate version-specific C sources for Python 3.8 through 3.14.
- Build each Python version in a matrix on Ubuntu.
- Upload per-version C source artifacts.
- Merge all generated C sources into a single `prebuilt-c-sources` artifact.
- Upload a generated build summary artifact.

Generated artifact names:

- `prebuilt-c-sources-py3.8`
- `prebuilt-c-sources-py3.9`
- `prebuilt-c-sources-py3.10`
- `prebuilt-c-sources-py3.11`
- `prebuilt-c-sources-py3.12`
- `prebuilt-c-sources-py3.13`
- `prebuilt-c-sources-py3.14`
- `prebuilt-c-sources`
- `build-summary`

### `build-wheels.yml` - Wheels And Source Distribution

Trigger:

- Push of tags matching `v*`.
- Push to `master` or `modernize-python-support`.
- Published GitHub release.
- Manual `workflow_dispatch`.

Purpose:

- Build source distributions.
- Build Linux and macOS wheels with `cibuildwheel` when the workflow's build
  condition permits wheel builds.
- Use `test-prebuild.yml` as a reusable workflow to generate C sources before
  wheel builds.

Wheel build condition:

- Always build wheels for published releases.
- Always build wheels for `v*` tag pushes.
- Always build wheels for manual `workflow_dispatch`.
- On branch pushes, build wheels only when the latest commit message contains
  `[wheel build]`.

Build matrix:

- `ubuntu-latest`
- `macos-13`
- `macos-latest`

Wheel target:

- CPython 3.8 through 3.14.
- 32-bit Linux, 32-bit Windows, and PyPy are skipped.
- The workflow matrix does not include a Windows runner.

Artifacts:

- `cibw-wheels-${{ matrix.os }}-${{ strategy.job-index }}`
- `cibw-sdist`

## Local Command Equivalents

Use these commands for local checks that map to CI behavior:

```bash
# Build BitArray and Cython extensions in-place.
make build

# Force a complete extension rebuild.
make build-force

# Unit tests.
make test-quick

# Integration tests.
make test-integration

# Full suite with coverage.
make test

# Parallel pytest-xdist run.
make test-parallel

# Type checking.
make typecheck

# Generate all versioned C sources with Docker.
make -f Makefile.sources parallel

# Inspect C source generation dependencies.
make -f Makefile.sources check
```

## Caching And Cleanup

- Matrix workflows cache the pip cache directory using `actions/cache`.
- Prebuild workflows upload generated C sources as short-retention artifacts.
- Local build output can be removed with `make clean`.
- C-source-generation output can be removed with `make -f Makefile.sources clean`
  or the narrower cleanup targets in `Makefile.sources`.

## Maintenance Notes

- Keep this README aligned with the workflow files in this directory.
- If Python version support changes, update:
  - `pyproject.toml`
  - `Makefile.sources`
  - `docker-compose.build.yml`
  - `.github/workflows/test-matrix.yml`
  - `.github/workflows/test-prebuild.yml`
  - `.github/workflows/build-wheels.yml`
- If wheel platform support changes, update both `pyproject.toml` cibuildwheel
  settings and `build-wheels.yml`.
