# AGENTS.md — Instructions for Coding Agents

This file describes the context, tech stack, and rules for working with the `satpass-gen` repository.

## Project Context

`satpass-gen` is a standalone training dataset generator for orbit determination.
Input: TLE file (2 lines per satellite, no names). Output: parquet chunks with Az/El
measurements, derivatives, forward targets, and optional track compression.

The repository is isolated: it does not depend on the training pipeline (`src/`, `tests/`
of the main project). External dependencies only via PyPI (`sgp4`, `numpy`, `pyarrow`,
`scipy`, `PyYAML`) and the local C-DLL (`ckernels.dll` via `ctypes`).

## Tech Stack

| Component | Technology |
|-----------|------------|
| Language | Python 3.10+, C99/OpenMP |
| C Build | MSYS2 ucrt64 gcc (`build_dll.ps1`) |
| C↔Python Interface | `ctypes` (`ckernels_loader.py`) |
| Packaging | `setuptools`, `pyproject.toml` (PEP 621) |
| Tests | `pytest` |
| CI | GitHub Actions (Windows) |

## Repository Structure

```
src/satpass_gen/        # main Python package
  __init__.py           # exports main()
  generate_dataset.py   # orchestrator: Pool, sharding, resume, parquet writing
  build_rows.py         # assemble 91 columns per pass: noise, fit-track, forward targets
  passes.py             # visible-pass search (port of skyfield, C-accelerated)
  geometry.py           # WGS84 station, elevation function (ECEF/ECI)
  orbit_filter.py       # LEO filter by Kepler elements
  state.py              # atomic worker checkpoints (resume)
  ckernels_loader.py    # ctypes wrapper over ckernels.dll
  validate_output.py    # fast validation of generated output
  c/                    # C sources (9 files + generator.h)
    kernels.c, rng.c, sampler.c, propagator.c, geometry.c,
    state_builder.c, pass_finder.c, features.c, generator.c, generator.h
configs/                # YAML generator configs
data/                   # test TLE files
tests/                  # pytest tests
docs/                   # documentation for humans
.github/workflows/      # CI/CD
```

## Important Rules

### 1. Column Order — Critical
The 91-column schema is defined in `src/satpass_gen/build_rows.py` (`COLUMN_NAMES`).
When changing the column order/list you must:
* update `COLUMN_NAMES` and the `assert len(...) == 91`;
* update `src/satpass_gen/validate_output.py`;
* update `docs/config_reference.md`;
* check backward compatibility with consumers (`src/data/dataset.py` in the main repository).

### 2. C Signatures — ABI Contracts
Signatures in `generator.h` and their binding in `ckernels_loader.py` are ABI contracts.
When changing C functions you must:
* update `generator.h`;
* update `ckernels_loader.py` (`argtypes`/`restype`);
* update `ABI_VERSION` / `SCHEMA_VERSION` constants on incompatible changes;
* rebuild `ckernels.dll`.

### 3. DLL Copies in Git
`ckernels.dll` is built by `build_dll.ps1`, which writes the repository-root copy
and copies it into `src/satpass_gen/`. Both copies are tracked for convenience so a
fresh clone runs without a compiler; rebuild after any C change (the script
overwrites both). Never hand-edit the DLL. Tagged releases also attach a freshly
built `ckernels.dll` (see `.github/workflows/release.yml`).

### 4. Determinism
Generation must be bit-for-bit reproducible with the same `seed` and same TLE file.
Any changes in traversal order, RNG, or floating-point arithmetic must be verified
by `test_determinism.py`.

### 5. Visibility Window
All observations must be strictly inside a visible pass (rise → set). No data beyond the horizon.

## Commands

| Command | Purpose |
|---------|---------|
| `pip install -e .` | install package in editable mode |
| `powershell -ExecutionPolicy Bypass -File build_dll.ps1` | build C DLL |
| `python -m satpass_gen.generate_dataset --config configs/generator_config.yaml --tle data/sample_tle.txt` | run generation |
| `python -m satpass_gen.validate_output outputs` | validate output |
| `pytest` | run all tests |
| `pytest -v` | verbose test output |

## Release Process

1. Create tag `vX.Y.Z` (SemVer).
2. GitHub Actions builds `ckernels.dll` and publishes a Release with artefacts.
3. Update `pyproject.toml` version before tagging.

## Limitations

* Windows-first (MSYS2 required for C build).
* TLE file format "without names": exactly 2 lines per satellite.
* LEO filter enabled by default; disable for all orbit classes.
