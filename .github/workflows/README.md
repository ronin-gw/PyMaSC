# PyMaSC CI/CD Workflows

This directory contains the GitHub Actions workflows used for build checks,
source-build testing, prebuilt C source generation, distribution builds, and
PyPI/TestPyPI publishing.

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

- Matrix: `ubuntu-latest` and `macos-latest`.
- Linux builds use `gcc -fPIC` for BitArray.
- macOS builds use universal `x86_64` + `arm64` flags for BitArray and Cython
  extension builds.
- Python 3.9 installs `numpy<2.0` for Cython compatibility.
- Python 3.12+ explicitly installs `setuptools` and `wheel`.

Artifacts:

- This workflow does not upload artifacts.

### `test-prebuild.yml` - Pre-built C Sources

Trigger:

- Push to `master` or `modernize-python-support`.
- Pull request targeting `master`.
- Manual `workflow_dispatch`.
- Reusable `workflow_call`.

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

### `build-dist.yml` - Reusable Distribution Build

Trigger:

- Reusable `workflow_call` only.

Callers:

- `build-wheels.yml`
- `publish-testpypi.yml`
- `publish-pypi.yml`

Inputs:

- `run_version_check`: fail unless `PyMaSC.VERSION` equals `expected_version`.
- `expected_version`: expected package version, for example `1.0.1`.
- `run_twine_check`: run `twine check` on collected distributions.

Purpose:

- Generate version-specific C sources for Python 3.8 through 3.14.
- Merge generated C sources into a reusable `prebuilt-c-sources` artifact.
- Optionally verify `PyMaSC.VERSION` against the caller-provided expected
  version.
- Build Linux and macOS wheels with `cibuildwheel`.
- Build the source distribution.
- Verify the source distribution contains pre-built C sources for all supported
  Python versions.
- Optionally run `twine check` before publishing.

Build matrix:

- `ubuntu-latest`
- `macos-latest`

Wheel target:

- CPython 3.8 through 3.14.
- 32-bit Linux, Windows, musllinux, and PyPy are skipped.
- macOS builds produce universal2 wheels.

Artifacts:

- `prebuilt-c-sources-py3.8`
- `prebuilt-c-sources-py3.9`
- `prebuilt-c-sources-py3.10`
- `prebuilt-c-sources-py3.11`
- `prebuilt-c-sources-py3.12`
- `prebuilt-c-sources-py3.13`
- `prebuilt-c-sources-py3.14`
- `prebuilt-c-sources`
- `cibw-wheels-${{ matrix.os }}-${{ strategy.job-index }}`
- `cibw-sdist`

### `build-wheels.yml` - Wheels And Source Distribution Validation

Trigger:

- Push of tags matching `v*`.
- Push to `master` or `modernize-python-support`.
- Manual `workflow_dispatch`.

Purpose:

- Validate the release distribution build without publishing.
- Delegate wheel and source distribution builds to `build-dist.yml`.
- Run `twine check` through `build-dist.yml`.

Build condition:

- Always builds for `v*` tag pushes.
- Always builds for manual `workflow_dispatch`.
- On branch pushes, builds only when the latest commit message contains
  `[wheel build]`.

Version check:

- Enabled for `v*` tag pushes.
- The expected version is the tag name with a leading `v` stripped.
- Disabled for manual runs and `[wheel build]` branch pushes.

Artifacts:

- Distribution artifacts are uploaded by `build-dist.yml` as `cibw-*`
  artifacts.

### `publish-testpypi.yml` - Publish To TestPyPI

Trigger:

- Manual `workflow_dispatch`.

Purpose:

- Build distributions using `build-dist.yml`.
- Run `twine check`.
- Publish all collected wheel and source distribution artifacts to TestPyPI
  using Trusted Publishing.

Publishing notes:

- This workflow intentionally skips the version-match check because manual
  TestPyPI publishes are used for rc/dev verification.
- No PyPI API token is required.
- No GitHub Environment is configured in this workflow.
- Only the publish job has `id-token: write`.
- The publish step must remain in this caller workflow because Trusted
  Publishing cannot run from inside a reusable workflow.
- The filename `publish-testpypi.yml` is part of the TestPyPI Trusted Publisher
  registration. Do not rename it without updating TestPyPI.

### `publish-pypi.yml` - Publish To PyPI

Trigger:

- Published GitHub Release.

Purpose:

- Publish production distributions to PyPI using Trusted Publishing.
- Build distributions using `build-dist.yml`.
- Run a version-match gate before building and publishing.
- Run `twine check`.

Publishing notes:

- Published prerelease events are ignored by job-level conditions; production
  publishing runs only for non-prerelease GitHub Releases.
- The expected version is derived from the GitHub Release tag with a leading
  `v` stripped.
- `PyMaSC.VERSION` must match that expected version exactly.
- No PyPI API token is required.
- No GitHub Environment is configured in this workflow.
- Only the publish job has `id-token: write`.
- The publish step must remain in this caller workflow because Trusted
  Publishing cannot run from inside a reusable workflow.
- The filename `publish-pypi.yml` is part of the PyPI Trusted Publisher
  registration. Do not rename it without updating PyPI.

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

# Build release distributions locally.
make -f Makefile.release sdist
make -f Makefile.release wheels-linux
make -f Makefile.release wheels-macos
```

## Caching And Cleanup

- Matrix and prebuild workflows cache the pip cache directory using
  `actions/cache`.
- Prebuild and distribution workflows upload generated C sources as
  short-retention artifacts.
- Distribution workflows upload `cibw-*` artifacts for wheels and sdist.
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
  - `.github/workflows/build-dist.yml`
  - `.github/workflows/build-wheels.yml`
- If wheel platform support changes, update both `pyproject.toml` cibuildwheel
  settings and `.github/workflows/build-dist.yml`.
- If Trusted Publishing settings change, update the corresponding PyPI or
  TestPyPI publisher registration before renaming or moving publish workflow
  files.
