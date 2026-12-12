"""Общие фикстуры для тестов satpass-gen."""
from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import pytest

_REPO_ROOT = Path(__file__).resolve().parents[1]
_VENV_PYTHON = sys.executable  # текущий интерпретатор (должен быть из .venv)


@pytest.fixture
def run_generator():
    """Фабрика для запуска generate_dataset.py как отдельного процесса."""

    def _run(
        tle: Path,
        config: Path | None = None,
        output_dir: Path | None = None,
        max_satellites: int | None = None,
        workers: int | None = None,
        extra_args: list[str] | None = None,
    ) -> subprocess.CompletedProcess:
        """Запустить generate_dataset.py как отдельный процесс."""
        cmd = [
            _VENV_PYTHON, "-m", "satpass_gen.generate_dataset",
            "--tle", str(tle),
        ]
        if config is not None:
            cmd += ["--config", str(config)]
        if output_dir is not None:
            cmd += ["--output-dir", str(output_dir)]
        if max_satellites is not None:
            cmd += ["--max-satellites", str(max_satellites)]
        if workers is not None:
            cmd += ["--workers", str(workers)]
        if extra_args:
            cmd += extra_args
        return subprocess.run(
            cmd,
            cwd=_REPO_ROOT,
            capture_output=True,
            text=True,
            encoding="utf-8",
            errors="replace",
            timeout=300,
        )

    return _run


@pytest.fixture
def tmp_output(tmp_path: Path) -> Path:
    """Временная директория для вывода генератора."""
    out = tmp_path / "outputs"
    out.mkdir()
    return out


@pytest.fixture
def sample_tle() -> Path:
    """Путь к тестовому TLE-файлу (20 пар)."""
    return _REPO_ROOT / "data" / "sample_tle.txt"


@pytest.fixture
def default_config() -> Path:
    """Путь к конфигу по умолчанию."""
    return _REPO_ROOT / "configs" / "generator_config.yaml"
