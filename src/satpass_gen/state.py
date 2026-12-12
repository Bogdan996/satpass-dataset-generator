"""Атомарные чекпоинты воркеров для возобновляемой генерации.

Каждый воркер пишет свой state-файл `_state_<id>.json` в выходной каталог.
Поля:
    next_tle_index  — глобальный индекс следующего TLE для обработки
    chunk_seq       — номер следующего чанка для записи (next-to-write)
    done            — True если воркер дошёл до конца шарда
    stats           — кумулятивная статистика
"""
from __future__ import annotations

import json
import os
import tempfile


def path_for(output_dir: str, worker_id: int) -> str:
    return os.path.join(output_dir, f"_state_{worker_id}.json")


def load(output_dir: str, worker_id: int) -> dict:
    p = path_for(output_dir, worker_id)
    if os.path.exists(p):
        try:
            with open(p, "r") as f:
                return json.load(f)
        except (OSError, json.JSONDecodeError) as exc:
            raise RuntimeError(
                f"corrupt worker state file {p}: {exc}. "
                "Delete the output directory to restart generation from scratch."
            ) from exc
    return {}


def save(output_dir: str, worker_id: int, **fields) -> None:
    """Атомарная запись state (temp + os.replace)."""
    p = path_for(output_dir, worker_id)
    d = os.path.dirname(p) or "."
    os.makedirs(d, exist_ok=True)
    fd, tmp = tempfile.mkstemp(dir=d, suffix=".tmp")
    try:
        with os.fdopen(fd, "w") as f:
            json.dump(fields, f)
        os.replace(tmp, p)
    except BaseException:
        try:
            os.unlink(tmp)
        except OSError:
            pass
        raise
