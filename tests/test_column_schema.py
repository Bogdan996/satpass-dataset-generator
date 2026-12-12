"""Проверка схемы вывода: 91 колонка, порядок, dtypes."""
from __future__ import annotations

import numpy as np
import pyarrow.parquet as pq

from satpass_gen.build_rows import COLUMN_NAMES


def test_column_count_and_names(run_generator, sample_tle, default_config, tmp_output):
    """Генерируем на малом образце и проверяем схему первого parquet."""
    result = run_generator(
        tle=sample_tle,
        config=default_config,
        output_dir=tmp_output,
        max_satellites=50,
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

    df = t.to_pandas()
    for c in ("tle_index", "pass_index"):
        assert str(df[c].dtype) == "int64", f"{c} dtype={df[c].dtype}"

    fcols = [c for c in df.columns if c not in ("tle_index", "pass_index")]
    # fit_* колонки могут быть NaN при выключенной track_compression — это нормально.
    # Проверяем isfinite только для не-fit колонок.
    non_fit = [c for c in fcols if not c.startswith("fit_")]
    assert np.isfinite(df[non_fit].values).all(), "Не все non-fit float конечны"

    # sin^2 + cos^2 ≈ 1 для углов
    sa2ca2 = df["sin_Az"] ** 2 + df["cos_Az"] ** 2
    assert sa2ca2.max() < 1 + 1e-10 and sa2ca2.min() > 1 - 1e-10
    se2ce2 = df["sin_El"] ** 2 + df["cos_El"] ** 2
    assert se2ce2.max() < 1 + 1e-10 and se2ce2.min() > 1 - 1e-10

    # 60 строк на проход
    grp = df.groupby(["tle_index", "pass_index"]).size()
    assert grp.min() == 60 and grp.max() == 60, f"Rows per pass: {grp.min()}-{grp.max()}"
