"""Устойчивость к битым TLE: генерация не падает, битые строки пропускаются."""
from __future__ import annotations

from pathlib import Path


def test_bad_tle_skipped(run_generator, default_config, tmp_path):
    """TLE-файл с битыми строками не ломает генерацию, валидные строки обрабатываются."""
    # Берём валидные TLE из оригинального файла (известно, что дают проходы)
    valid_tle_path = Path(
        r"C:\Users\Bog_Don\Documents\learning\generator\tle2004_5of8.txt"
    )
    valid_lines = valid_tle_path.read_text(encoding="utf-8", errors="replace").splitlines(
        keepends=True
    )[:40]  # первые 20 пар

    bad_tle = tmp_path / "bad_tle.txt"
    bad_tle.write_text(
        "".join(valid_lines)
        + "BAD LINE THAT IS NOT A TLE\n"
        + "ANOTHER BAD LINE\n"
        + "NOT A TLE EITHER\n"
    )

    out = tmp_path / "outputs"
    out.mkdir()

    result = run_generator(
        tle=bad_tle,
        config=default_config,
        output_dir=out,
        max_satellites=20,
        workers=2,
    )
    # Генератор не должен падать даже с битыми строками
    assert result.returncode == 0, f"Генератор упал на битых TLE:\n{result.stderr}"

    # Должен быть хотя бы один валидный parquet из хороших TLE
    import pyarrow.parquet as pq

    files = list(out.glob("sat_passes_chunk_*.parquet"))
    assert len(files) > 0, "Не создано ни одного parquet-файла даже с хорошими TLE"

    total_rows = sum(pq.read_table(f).num_rows for f in files)
    assert total_rows > 0, "Все parquet-файлы пустые"
