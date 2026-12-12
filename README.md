# satpass-gen

[![CI](https://github.com/Bogdan996/satpass-dataset-generator/actions/workflows/ci.yml/badge.svg)](https://github.com/Bogdan996/satpass-dataset-generator/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![Python 3.10+](https://img.shields.io/badge/Python-3.10%2B-blue.svg)](pyproject.toml)
[![Release](https://img.shields.io/github/v/release/Bogdan996/satpass-dataset-generator)](https://github.com/Bogdan996/satpass-dataset-generator/releases)

**satpass-gen** generates training datasets from TLE (Two-Line Element) files:
it turns a list of satellite orbital elements into parquet chunks with azimuth/elevation (Az/El)
measurements, derivatives, forward targets, and optional track compression.
Designed for training neural networks on orbit determination and satellite tracking
from angles-only measurements.

## Features

* **TLE → parquet**: TLE parsing via `sgp4`, visible-pass search over a ground station,
  measurement assembly.
* **91 columns per pass**: sin/cos Az/El, first- and second-order derivatives, clean angles,
  ECI state vector, forward targets (+1h, +2h, +3h, +1min, +2min, +3min, +10min),
  observed-arc geometry.
* **Noise and track compression**: optional observation noise on anchor angles,
  robust Huber fit of the raw 10 Hz stream (fit_los/fit_dlos with covariances),
  passive mode for realistic radio noise.
* **Multiprocessing**: shard-based TLE processing with resume after interruption (SIGINT).
* **C acceleration**: GMST, Az/El, pass search, quadratic fit — in C (via ctypes + DLL), OpenMP.
* **Deterministic**: generation is bit-for-bit reproducible with the same seed.

## Quick Start

### 1. Install dependencies

```powershell
# Create and activate virtual environment
python -m venv .venv
.\.venv\Scripts\Activate.ps1

# Install package in editable mode
pip install -e .
```

### 2. Build the C DLL (requires MSYS2 ucrt64 gcc)

```powershell
powershell -ExecutionPolicy Bypass -File build_dll.ps1
```

After the build, `ckernels.dll` appears in the repository root.

### 3. Run generation

```powershell
python -m satpass_gen.generate_dataset `
    --config configs/generator_config.yaml `
    --tle   data/sample_tle.txt
```

Chunks are written to `outputs/sat_passes_chunk_{wid}_{seq:05d}.parquet`.
After `pip install -e .`, the `satpass-gen` console script is equivalent:
`satpass-gen --config configs/generator_config.yaml --tle data/sample_tle.txt`.
When `window_pilot.enabled` is set, denoiser windows are written alongside as
`*_windows_*.npz` files (see `docs/config_reference.md`).

### 4. Validate output

```powershell
python -m satpass_gen.validate_output outputs
```

## Python API

```python
from satpass_gen.generate_dataset import scan_tle_offsets
from satpass_gen.validate_output import main as validate_main

offsets = scan_tle_offsets("data/sample_tle.txt", limit=100)  # byte offsets of TLE pairs
print(len(offsets))
validate_main(["outputs"])  # returns 0 on success
```

## Output Structure

Each parquet file contains 91 columns:

| Group | Columns | Description |
|-------|---------|-------------|
| Keys | `tle_index`, `pass_index` | satellite index and pass number |
| Time features | `sin_time`, `cos_time`, `sidereal_seconds` | pass time |
| Observations | `sin_Az`, `cos_Az`, `sin_El`, `cos_El` | noisy angles (sin/cos) |
| Derivatives | `d_az_dt`, `d_el_dt`, `d2_az_dt2`, `d2_el_dt2` + sin/cos | angular rates and accelerations |
| Clean angles | `clean_Az_deg`, `clean_El_deg`, `clean_sin_*`, `clean_cos_*` | noise-free angles |
| Track compression | `fit_los_*`, `fit_dlos_*`, `fit_rms_rad`, `fit_*_sigma_*` | optional, when `track_compression.enabled` |
| Observed arc | `obs_dt_sec`, `obs_los_*`, `obs_sta_*` | pass geometry |
| State T0 | `x_km`, `y_km`, `z_km`, `vx_km_s`, `vy_km_s`, `vz_km_s` | target state |
| Forward | `x_1h`, `y_1h`, …, `vz_10min` | propagated state at horizons |

## Resume after Interruption

Each worker writes an atomic checkpoint `_state_{worker_id}.json` into the output directory.
On re-run, already processed satellites are skipped and new chunks are not duplicated.
To start from scratch, delete the `outputs/` directory.
Resume assumes the same sharding (`--workers` / `runtime.workers` and
`--max-satellites` / `runtime.max_satellites`): changing them between runs can
reprocess some satellites (identical chunks are overwritten) and may overwrite
`*_windows_*.npz` files, whose sequence counter is not checkpointed.

## Troubleshooting

* **`ckernels.dll not found`** — build it: `powershell -ExecutionPolicy Bypass -File build_dll.ps1`
  (requires MSYS2 ucrt64 gcc; see https://www.msys2.org). Or point `CKERNELS_DLL_PATH`
  at an existing DLL. The loader searches the package directory first, then the repository root.
* **`gcc not found`** — install MSYS2 (`pacman -S mingw-w64-ucrt-x86_64-gcc`) and make sure
  `C:\tools\msys64\ucrt64\bin` is on `PATH` or adjust the path in `build_dll.ps1`.
* **`ModuleNotFoundError: satpass_gen`** — install the package: `pip install -e .`
* **Validator says "NO OUTPUT FILES"** — pass the output directory:
  `python -m satpass_gen.validate_output outputs`
* **Generation produces 0 passes** — check the station coordinates, `threshold_deg`,
  and the LEO filter in your config; the sample TLE epochs are from 2004.

## Documentation

* [docs/architecture.md](docs/architecture.md) — single-satellite pipeline architecture.
* [docs/config_reference.md](docs/config_reference.md) — full description of all YAML parameters.
* [docs/ci_cd.md](docs/ci_cd.md) — CI/CD and release process.
* [AGENTS.md](AGENTS.md) — instructions for coding agents (context, commands, constraints).
* [CONTRIBUTING.md](CONTRIBUTING.md) — how to contribute; [SECURITY.md](SECURITY.md) — reporting vulnerabilities; [CHANGELOG.md](CHANGELOG.md) — release history.
* [README_RU.md](README_RU.md) — Russian version of this document.

## Requirements

* Python 3.10+
* Windows (MSYS2 ucrt64 gcc for C-DLL build)
* Dependencies: `numpy`, `PyYAML`, `pyarrow`, `scipy`, `sgp4`

## License

MIT — see [LICENSE](LICENSE).

## Author

Bog_Don

## Citation

If you use this generator in your research, please cite:

```
Bog_Don. satpass-gen: TLE to parquet dataset generator for satellite observation arcs.
https://github.com/Bogdan996/satpass-dataset-generator
```
