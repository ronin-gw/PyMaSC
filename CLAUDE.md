# Repository Guidelines

This file provides local guidance for Claude Code and other coding agents working
in this repository. `AGENTS.md` should point to this file.

## Repository Management

### Project Scope
- PyMaSC is a Python implementation of Mappability-Sensitive Cross-Correlation
  for ChIP-Seq analysis.
- Development work is expected to focus on maintenance, dependency updates,
  compatibility updates, packaging, tests, and refactoring.
- New features are not the default goal unless explicitly requested.

### Git Rules
- `CLAUDE.md` and `AGENTS.md` are local agent guidance files. Confirm intent
  before committing changes to them.
- `Makefile`, `Makefile.sources`, workflow files, tests, and source changes are
  normal repository changes when they are part of the requested work.
- Do not modify or add files under `external/` unless explicitly requested.

## Project Structure

- Source: `PyMaSC/`
  - CLI entry points: `pymasc`, `pymasc-precalc`, `pymasc-plot`
  - Core Cython/Python code: `core/`
  - I/O readers: `reader/`
  - Workflow handlers: `handler/`
  - Output writers: `output/`
  - Helpers: `utils/`
  - Typed interfaces and config models: `interfaces/`
- Tests: `tests/`
  - Unit tests: `tests/unit/`
  - Integration tests: `tests/integration/`
  - Fixtures and golden data: `tests/data/`, `tests/golden/`
- Native dependency: `external/BitArray/`
- Build artifacts and generated output commonly appear in `build/`, `htmlcov/`,
  `.pytest_cache/`, and ignored Cython extension outputs.

## Development Commands

### Setup

```bash
# Use a supported Python version, for example:
pyenv install 3.8.20
pyenv local 3.8.20

# Install with development dependencies.
pip install -e .[dev]

# Install runtime dependencies only.
pip install -e .

# Build BitArray and Cython extensions in-place.
make build

# Direct build command, if needed.
python setup.py build_ext --inplace
```

### Tests

```bash
# Full suite with coverage report and HTML output in htmlcov/.
make test

# Unit tests only.
make test-quick
make test-unit

# Integration tests.
make test-integration

# Full suite, verbose, with coverage.
make test-all

# Parallel pytest-xdist runs.
make test-parallel
make test-workers WORKERS=4

# Pattern and file helpers.
make test-match PATTERN=golden
make test-bacore_bitarray
```

### Build And Maintenance

```bash
# Build Cython extensions in-place.
make build

# Force rebuild all Cython extensions.
make build-force

# Complete rebuild.
make rebuild

# Install variants.
make install
make install-dev
make install-test

# Clean build artifacts and caches.
make clean

# Type checking.
make typecheck
```

### C Source Generation

Use `Makefile.sources` for versioned C sources generated from `.pyx` files.

```bash
# Dependency and platform checks.
make -f Makefile.sources check
make -f Makefile.sources platform-info

# Generate all supported Python-version C sources.
make -f Makefile.sources parallel
make -f Makefile.sources all

# Generate one Python-version set.
make -f Makefile.sources py38
make -f Makefile.sources py39
make -f Makefile.sources py310
make -f Makefile.sources py311
make -f Makefile.sources py312
make -f Makefile.sources py313
make -f Makefile.sources py314

# Cleanup helpers.
make -f Makefile.sources clean
make -f Makefile.sources clean-versioned
make -f Makefile.sources clean-shared-libs
make -f Makefile.sources clean-build-artifacts
```

When modifying Cython code:

1. Edit the `.pyx` / `.pxd` files.
2. Run `make build-force` for local extension validation.
3. Use `Makefile.sources` targets when versioned C files need regeneration.
4. On ARM64/macOS, prefer the Docker-based `Makefile.sources` flow for
   versioned source generation to reduce local toolchain drift.

## Architecture Notes

### Interface Layer (`PyMaSC/interfaces/`)
- `config.py`: `PyMaSCConfig` dataclass, configuration Protocols, and
  `Algorithm` / `CalculationTarget` / `EstimationType` enums.
- `calculator.py`: calculator interfaces.
- `output.py`: output interfaces.
- `result.py`: result model interfaces.
- `stats.py`: statistics interfaces.

### Handler Layer (`PyMaSC/handler/`)
- `calc.py`: `CalcHandler`, the main calculation controller.
- `factory.py`: calculator factory functions and `CompositeCalculator`.
- `worker.py`: multiprocessing worker implementation.
- `mappability.py`: BigWig and mappability handling.
- `read.py`: BAM read processing.

### Core Layer (`PyMaSC/core/`)
- `exceptions.py`: custom exceptions.
- `bitarray/`: BitArray-backed implementation.
- `successive/`: successive calculation implementation.
- `readlen.pyx`, `mappability.pyx`: Cython helpers.

### Configuration Example

```python
config = PyMaSCConfig(
    target=CalculationTarget.BOTH,
    implementation=Algorithm.BITARRAY,
    max_shift=args.max_shift,
    mapq_criteria=args.mapq,
    nproc=args.process,
    esttype=EstimationType.MEDIAN,
    chi2_pval=args.chi2_pval,
    mv_avr_filter_len=args.smooth_window,
    filter_mask_len=args.mask_size,
    min_calc_width=args.bg_avr_width,
    chromfilter=args.chromfilter,
    mappability_path=args.mappability,
    mappability_stats_path=args.mappability_stats,
    expected_library_length=args.library_length,
)
```

## Dependencies And File Requirements

- Runtime dependencies are declared in `pyproject.toml`.
- Build-time Cython and native compilation requirements are declared in
  `pyproject.toml`, `setup.py`, `Makefile`, and `Makefile.sources`.
- Input BAM files must be sorted.
- Parallel processing requires indexed BAM files.
- Mappability input must be BigWig.

## Coding Style

- Python 3.8+ syntax and compatibility constraints apply.
- Follow PEP 8 with 4-space indentation.
- Use type hints for public APIs and new code where practical.
- Names: modules/functions `snake_case`, classes `PascalCase`, constants
  `UPPER_SNAKE`.
- Organize imports as standard library, third-party, then local imports.
- Keep comments focused on why code exists or why a non-obvious choice is made.
- Do not add comments that restate obvious code behavior.
- `mypy`, `flake8`, and `autopep8` are available through optional development
  dependencies. This repository does not define Black or isort project
  configuration.

## Testing Guidelines

- Test framework: `pytest`.
- Markers are configured in `pyproject.toml`.
- Test discovery uses files named `test_*.py`.
- Place unit tests in `tests/unit/` and integration tests in
  `tests/integration/`.
- Golden data and fixtures belong in `tests/data/` and `tests/golden/`.
- Coverage generated by `make test` should focus on `PyMaSC/` paths.

## Commit And PR Guidelines

- Use a short imperative commit subject, ideally 72 characters or fewer.
- Group related changes in one commit.
- PR descriptions should cover purpose, key changes, tests run, and relevant
  compatibility, performance, or API impact.
- Include screenshots or plots when changes affect generated visual output.
- If touching Cython or BitArray-related behavior, verify BitArray builds and
  run `make build-force`; use `Makefile.sources` targets when cross-version C
  sources need regeneration.
