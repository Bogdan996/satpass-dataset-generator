"""Детерминизм: два прогона с одинаковым seed дают бит-в-бит одинаковый вывод."""
from __future__ import annotations

import hashlib
from pathlib import Path


def _hash_files(directory: Path) -> str:
    """SHA-256 по содержимому всех parquet-файлов в директории."""
    h = hashlib.sha256()
    for f in sorted(directory.glob("sat_passes_chunk_*.parquet")):
        h.update(f.read_bytes())
    return h.hexdigest()


def test_determinism(run_generator, sample_tle, default_config, tmp_path):
    """Два идентичных прогона дают одинаковые parquet-файлы."""
    out1 = tmp_path / "run1"
    out2 = tmp_path / "run2"
    out1.mkdir()
    out2.mkdir()

    r1 = run_generator(
        tle=sample_tle,
        config=default_config,
        output_dir=out1,
        max_satellites=30,
        workers=2,
    )
    r2 = run_generator(
        tle=sample_tle,
        config=default_config,
        output_dir=out2,
        max_satellites=30,
        workers=2,
    )
    assert r1.returncode == 0, f"Первый прогон упал:\n{r1.stderr}"
    assert r2.returncode == 0, f"Второй прогон упал:\n{r2.stderr}"

    h1 = _hash_files(out1)
    h2 = _hash_files(out2)

    assert h1 == h2, (
        f"Детерминизм нарушен!\nRun1: {h1}\nRun2: {h2}"
    )


def test_determinism_with_noise(run_generator, sample_tle, default_config, tmp_path):
    """Детерминизм на конфиге со включёнными шумом и трек-компрессией (RNG-пути)."""
    import yaml

    with open(default_config, encoding="utf-8") as f:
        config = yaml.safe_load(f)
    config["observation_noise"]["enabled"] = True
    config["observation_noise"]["az_sigma_deg"] = 0.5
    config["observation_noise"]["el_sigma_deg"] = 0.5
    config["track_compression"]["enabled"] = True

    noisy_config = tmp_path / "noisy_config.yaml"
    with open(noisy_config, "w", encoding="utf-8") as f:
        yaml.dump(config, f)

    out1 = tmp_path / "noisy1"
    out2 = tmp_path / "noisy2"
    out1.mkdir()
    out2.mkdir()

    r1 = run_generator(
        tle=sample_tle,
        config=noisy_config,
        output_dir=out1,
        max_satellites=20,
        workers=2,
    )
    r2 = run_generator(
        tle=sample_tle,
        config=noisy_config,
        output_dir=out2,
        max_satellites=20,
        workers=2,
    )
    assert r1.returncode == 0, f"Первый шумной прогон упал:\n{r1.stderr}"
    assert r2.returncode == 0, f"Второй шумной прогон упал:\n{r2.stderr}"

    h1 = _hash_files(out1)
    h2 = _hash_files(out2)
    assert h1 == h2, f"Детерминизм с шумом нарушен!\nRun1: {h1}\nRun2: {h2}"
