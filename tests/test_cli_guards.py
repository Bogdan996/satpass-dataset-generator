"""Граничные случаи CLI и валидатора: workers=0, max-satellites=0, пустой вывод."""
from __future__ import annotations


def test_workers_zero_means_auto(run_generator, sample_tle, default_config, tmp_output):
    """workers=0 трактуется как «авто» (число ядер), а не падает делением на ноль."""
    result = run_generator(
        tle=sample_tle,
        config=default_config,
        output_dir=tmp_output,
        max_satellites=20,
        workers=0,
    )
    assert result.returncode == 0, f"Генератор упал при workers=0:\n{result.stderr}"
    assert list(tmp_output.glob("sat_passes_chunk_*.parquet"))


def test_max_satellites_zero_rejected(run_generator, sample_tle, default_config, tmp_path):
    """max-satellites=0 — явная ошибка argparse (код 2), а не молчаливый безлимит."""
    out = tmp_path / "outputs"
    out.mkdir()
    result = run_generator(
        tle=sample_tle,
        config=default_config,
        output_dir=out,
        max_satellites=0,
        workers=2,
    )
    assert result.returncode == 2
    assert "max_satellites" in result.stderr


def test_validate_empty_dir_fails(tmp_path):
    """validate_output на пустом каталоге возвращает 1, а не падает трейсбеком."""
    from satpass_gen.validate_output import main as validate_main

    assert validate_main([str(tmp_path)]) == 1
