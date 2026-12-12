# Changelog

All notable changes to this project are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Fixed

- `validate_output` now accepts the output directory as an argument (it previously
  looked only in a hardcoded `generator/output/` path and executed on import).
- Passive-noise config block in the sample YAML is now properly nested under
  `observation_noise` (it was a flat dotted key silently ignored by the code),
  and the passive settings survive config normalization.
- `workers: 0` in config now means "auto (CPU count)" as documented, instead of
  raising a division-by-zero error; empty TLE files exit cleanly.
- `test_bad_tle` no longer depends on an absolute path outside the repository.
- C kernels: `asin` arguments clamped to [-1, 1]; robust-fit index array moved
  from stack to heap; misleading-indentation warning eliminated
  (`-Wall -Wextra` clean build).
- Worker resilience: a single bad TLE line, singular fit, or bad arc is now
  counted as `err_skip` (with the last error recorded in the checkpoint stats)
  instead of crashing the whole worker.
- Explicit guards: unknown `observation_arc.mode`, corrupt state files,
  zero mean motion, and `n_obs < 3` produce clear errors instead of silent
  fallbacks or crashes. Scalar JD/angle inputs are accepted by the loader
  and the altitude function.
- Documentation typos in EN/RU texts, wrong citation URL, and stale references
  to files not present in this repository.

### Added

- Release workflow (`.github/workflows/release.yml`) triggered by `v*` tags:
  builds `ckernels.dll`, runs tests, attaches the DLL to a GitHub Release.
- CI matrix for Python 3.10/3.11/3.12; `satpass-gen` console-script entry point.
- `CONTRIBUTING.md`, `SECURITY.md`, issue/PR templates, dependabot config.
- Determinism test variant with noise + track compression enabled.
- Ruff lint job in CI (pyflakes + syntax errors); CLI guard tests
  (`workers=0`, `max-satellites=0`, empty validation directory); unit tests
  for the config/state/passes guards. README Python API example.

### Changed

- `build_dll.ps1` now also copies the DLL into the package directory the loader
  searches, and no longer uses `-march=native` (portable prebuilt binaries).
- Resume test now verifies idempotent resume by content hash.

## [0.1.0] - 2026-12-12

Initial release: TLE-to-parquet dataset generator (91-column schema),
C kernels via ctypes DLL, multiprocessing with resume, observation noise and
track compression options, English/Russian documentation, GitHub Actions CI.
