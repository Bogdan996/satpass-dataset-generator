"""Resume: повторный запуск в ту же директорию не дублирует и не меняет вывод."""
from __future__ import annotations

import hashlib
from pathlib import Path


def _hash_files(directory: Path) -> dict[str, str]:
    return {
        f.name: hashlib.sha256(f.read_bytes()).hexdigest()
        for f in sorted(directory.glob("sat_passes_chunk_*.parquet"))
    }


def test_resume_no_duplicate_chunks(run_generator, sample_tle, default_config, tmp_path):
    """Полный прогон + повторный запуск (resume завершённой генерации) идемпотентны.

    Первый запуск доводит генерацию до конца (done=True в чекпоинтах).
    Второй запуск с теми же параметрами в ту же директорию обязан пропустить
    все спутники по чекпоинтам: набор файлов и их содержимое не меняются.
    """
    out = tmp_path / "outputs"
    out.mkdir()

    r1 = run_generator(
        tle=sample_tle,
        config=default_config,
        output_dir=out,
        max_satellites=20,
        workers=2,
    )
    assert r1.returncode == 0, f"Первый прогон упал:\n{r1.stderr}"
    before = _hash_files(out)
    assert before, "Первый прогон не создал parquet-файлов"

    r2 = run_generator(
        tle=sample_tle,
        config=default_config,
        output_dir=out,
        max_satellites=20,
        workers=2,
    )
    assert r2.returncode == 0, f"Повторный запуск (resume) упал:\n{r2.stderr}"
    after = _hash_files(out)

    assert after == before, (
        "Resume изменил вывод завершённой генерации: "
        f"было {sorted(before)}, стало {sorted(after)}"
    )
