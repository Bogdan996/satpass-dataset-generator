# CI/CD and Releases

## Local Checks

```powershell
# 1. Install dependencies
pip install -e .

# 2. Build C DLL
powershell -ExecutionPolicy Bypass -File build_dll.ps1

# 3. Run tests
pytest

# 4. Smoke test generation
python -m satpass_gen.generate_dataset --config configs/generator_config.yaml --tle data/sample_tle.txt

# 5. Validate output
python -m satpass_gen.validate_output outputs
```

## GitHub Actions CI

File `.github/workflows/ci.yml` runs on every push and PR:

1. Install Python (3.10/3.11/3.12 matrix) on Windows.
2. Locate MSYS2 ucrt64 gcc (preinstalled on GitHub Windows runners; `build_dll.ps1` finds it).
3. Build `ckernels.dll` via `build_dll.ps1`.
4. Install Python dependencies.
5. Run `pytest`.
6. Smoke test generation on `data/sample_tle.txt`.

## Releases

When creating tag `vX.Y.Z`, the release workflow triggers:

1. Build `ckernels.dll`.
2. Create GitHub Release with artifacts:
   - `ckernels.dll` (prebuilt DLL for Windows).
   - Source code (zip/tar.gz).
3. Update version in `pyproject.toml` before tagging.

## CI Agent Requirements

* Windows (MSYS2 ucrt64)
* Python 3.10+
* gcc with OpenMP support (`-fopenmp`)

## Environment Variables

| Variable | Description |
|----------|-------------|
| `CKERNELS_DLL_PATH` | Path to `ckernels.dll` (default: next to `ckernels_loader.py`) |
