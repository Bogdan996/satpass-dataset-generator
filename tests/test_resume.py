"""Resume: прерывание и возобновление не дублируют чанки."""
from __future__ import annotations


def test_resume_no_duplicate_chunks(run_generator, sample_tle, default_config, tmp_path):
    """Два прогона (полный и с прерыванием) дают одинаковое количество чанков."""
    out_full = tmp_path / "full"
    out_full.mkdir()

    # Полный прогон
    r1 = run_generator(
        tle=sample_tle,
        config=default_config,
        output_dir=out_full,
        max_satellites=50,
        workers=2,
    )
    assert r1.returncode == 0, f"Полный прогон упал:\n{r1.stderr}"

    files_full = sorted(out_full.glob("sat_passes_chunk_*.parquet"))
    n_full = len(files_full)

    # Прогон с прерыванием (меньше спутников) + возобновление
    out_partial = tmp_path / "partial"
    out_partial.mkdir()

    r2 = run_generator(
        tle=sample_tle,
        config=default_config,
        output_dir=out_partial,
        max_satellites=20,
        workers=2,
    )
    assert r2.returncode == 0, f"Первый этап прерванного прогона упал:\n{r2.stderr}"

    # Возобновление до тех же 50 спутников
    r3 = run_generator(
        tle=sample_tle,
        config=default_config,
        output_dir=out_partial,
        max_satellites=50,
        workers=2,
    )
    assert r3.returncode == 0, f"Второй этап (resume) упал:\n{r3.stderr}"

    files_partial = sorted(out_partial.glob("sat_passes_chunk_*.parquet"))
    n_partial = len(files_partial)

    # Количество чанков должно совпадать (не дублируются)
    assert n_partial == n_full, (
        f"Resume дублировал чанки: полный={n_full}, после resume={n_partial}"
    )
