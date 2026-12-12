# Contributing to satpass-gen

Thanks for your interest in contributing! This document describes how to set up
a development environment and what we expect in pull requests.

## Development Setup (Windows)

```powershell
python -m venv .venv
.\.venv\Scripts\Activate.ps1
pip install -e .[dev]

# Build the C-DLL (requires MSYS2 ucrt64 gcc in PATH or at C:\tools\msys64\ucrt64\bin)
powershell -ExecutionPolicy Bypass -File build_dll.ps1

# Run the test suite
pytest
```

## Ground Rules

1. **Do not change the 91-column schema lightly.** Column order is defined in
   `src/satpass_gen/build_rows.py` (`COLUMN_NAMES`). Any change must update
   `validate_output.py`, the documentation (EN + RU), and this project's consumers.
2. **C signatures are ABI contracts.** Changing `src/satpass_gen/c/generator.h`
   requires matching updates in `ckernels_loader.py` and a DLL rebuild.
3. **Keep generation deterministic.** Same config + seed + TLE must reproduce
   bit-for-bit. Run `pytest tests/test_determinism.py` before submitting.
4. **No absolute paths in tests or code.** Use paths relative to the repository.
5. **Documentation in two languages.** English is the primary documentation;
   Russian versions (`*_RU.md`) must be updated in the same change.
6. **Never commit secrets.** `.env` and tokens stay local (`.env` is gitignored).
7. After changing C sources, rebuild both DLL copies with `build_dll.ps1`
   (it writes the repository-root copy and the package copy).

## Pull Request Checklist

- [ ] Tests pass (`pytest`)
- [ ] New behavior is covered by a test
- [ ] Documentation updated (EN and RU where both exist)
- [ ] `CHANGELOG.md` updated under *Unreleased*
- [ ] DLL rebuilt if C sources changed (both copies)

## Reporting Bugs

Use the **Bug report** issue template. Include: OS, Python version, exact command,
config used, and the full error output. Small reproductions (a few TLE pairs are
enough) help a lot.

## Russian

Кратко: окружение — как в English-блоке выше; сборка DLL — `build_dll.ps1`,
проверка — `pytest`. Не меняйте схему из 91 колонки и C-сигнатуры без обновления
документации на обоих языках; секреты в git не попадают (`.env` игнорируется).
