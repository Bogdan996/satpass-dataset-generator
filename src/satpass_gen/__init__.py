"""satpass-gen — генератор датасета проходов спутников из TLE.

Превращает TLE-файл в parquet-чанки с 91 колонкой на проход:
Az/El, производные, forward-таргеты, опциональная трек-компрессия и шум.

Основной входной модуль: :mod:`satpass_gen.generate_dataset` (:func:`main`).
Импорт пакета намеренно ленивый: :func:`main` подгружается через
``__getattr__``, чтобы ``python -m satpass_gen.generate_dataset`` не вызывал
предупреждение о двойном импорте модуля.
"""
from __future__ import annotations

from typing import TYPE_CHECKING

if TYPE_CHECKING:  # pragma: no cover - только для статической типизации
    from .generate_dataset import main  # noqa: F401

__all__ = ["main"]


def __getattr__(name: str):
    if name == "main":
        from .generate_dataset import main

        return main
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
