"""satpass-gen — генератор датасета проходов спутников из TLE.

Превращает TLE-файл в parquet-чанки с 91 колонкой на проход:
Az/El, производные, forward-таргеты, опциональная трек-компрессия и шум.

Основной входнойポイント: :func:`generate_dataset.main`.
"""
from __future__ import annotations

from .generate_dataset import main

__all__ = ["main"]
