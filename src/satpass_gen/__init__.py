"""satpass-gen — генератор датасета проходов спутников из TLE.

Превращает TLE-файл в parquet-чанки с 91 колонкой на проход:
Az/El, производные, forward-таргеты, опциональная трек-компрессия и шум.

Основной входной модуль: :mod:`satpass_gen.generate_dataset` (:func:`main`).
"""
from __future__ import annotations

from .generate_dataset import main

__all__ = ["main"]
