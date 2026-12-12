"""Smoke-тест: генератор создаёт непустой вывод на тестовом TLE."""
from __future__ import annotations


def test_smoke_generates_parquet(run_generator, sample_tle, default_config, tmp_output):
    """Генератор отрабатывает с exit code 0 и создаёт parquet-файлы."""
    result = run_generator(
        tle=sample_tle,
        config=default_config,
        output_dir=tmp_output,
        max_satellites=30,
        workers=2,
    )
    assert result.returncode == 0, f"Генератор упал:\n{result.stderr}"

    files = list(tmp_output.glob("sat_passes_chunk_*.parquet"))
    assert len(files) > 0, "Не создано ни одного parquet-файла"

    total_rows = 0
    import pyarrow.parquet as pq

    for f in files:
        total_rows += pq.read_table(f).num_rows

    assert total_rows > 0, "Все parquet-файлы пустые"
    print(f"\nSmoke OK: {len(files)} файлов, {total_rows} строк")


def test_smoke_creates_state_checkpoints(run_generator, sample_tle, default_config, tmp_output):
    """Воркеры создают чекпоинты состояния."""
    run_generator(
        tle=sample_tle,
        config=default_config,
        output_dir=tmp_output,
        max_satellites=30,
        workers=2,
    )
    state_files = list(tmp_output.glob("_state_*.json"))
    assert len(state_files) == 2, f"Ожидалось 2 чекпоинта, найдено {len(state_files)}"
