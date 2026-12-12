"""Проверка схемы вывода: 91 колонка, порядок, dtypes."""
from __future__ import annotations

import numpy as np
import pyarrow.parquet as pq

from satpass_gen.build_rows import COLUMN_NAMES


def _col(table, name: str) -> np.ndarray:
    return table.column(name).to_numpy(zero_copy_only=False)


def test_column_count_and_names(run_generator, sample_tle, default_config, tmp_output):
    """Генерируем на малом образце и проверяем схему первого parquet."""
    result = run_generator(
        tle=sample_tle,
        config=default_config,
        output_dir=tmp_output,
        max_satellites=20,
        workers=2,
    )
    assert result.returncode == 0, f"Генератор упал:\n{result.stderr}"

    files = sorted(tmp_output.glob("sat_passes_chunk_*.parquet"))
    assert files, "Не создано ни одного parquet-файла"

    t = pq.read_table(files[0])
    assert t.column_names == list(COLUMN_NAMES), (
        f"Column mismatch!\nExpected: {list(COLUMN_NAMES[:5])}...\n"
        f"Got: {t.column_names[:5]}..."
    )
    assert len(COLUMN_NAMES) == 91, f"Ожидалось 91 колонка, получено {len(COLUMN_NAMES)}"

    for c in ("tle_index", "pass_index"):
        assert str(t.schema.field(c).type) == "int64", f"{c} type={t.schema.field(c).type}"

    # fit_* колонки могут быть целиком NaN при выключенной track_compression.
    for name in t.column_names:
        if name in ("tle_index", "pass_index") or name.startswith("fit_"):
            continue
        arr = np.asarray(_col(t, name), dtype=np.float64)
        assert np.isfinite(arr).all(), f"Колонка {name} содержит неконечные значения"

    # sin^2 + cos^2 ≈ 1 для углов
    for sin_name, cos_name in (("sin_Az", "cos_Az"), ("sin_El", "cos_El")):
        v = _col(t, sin_name) ** 2 + _col(t, cos_name) ** 2
        assert v.max() < 1 + 1e-10 and v.min() > 1 - 1e-10

    # 60 строк на проход
    keys = _col(t, "tle_index").astype(np.int64) * 1000003 + _col(t, "pass_index")
    _, counts = np.unique(keys, return_counts=True)
    assert counts.min() == 60 and counts.max() == 60, (
        f"Rows per pass: {counts.min()}-{counts.max()}"
    )
