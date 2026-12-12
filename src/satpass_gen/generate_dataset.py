#!/usr/bin/env python3
"""Генератор датасета проходов спутников из TLE-файла.

Сборка parquet-чанков в формате raw/-файла.
C-ускоренные ядра (gmst, azel), sgp4 из библиотеки, поиск проходов —
порт skyfield. Многопроцессность с возобновлением.

Запуск:
    python -m satpass_gen.generate_dataset \
        --config configs/generator_config.yaml \
        --tle   data/sample_tle.txt
"""
from __future__ import annotations

import argparse
import math
import os
import signal
import sys
import time

import numpy as np
import yaml
from multiprocessing import Pool

from sgp4.api import Satrec
from . import geometry
from . import orbit_filter
from . import passes
from . import build_rows as B
from . import state


# --------------------------------------------------------------------- #
#  TLE scanning                                                          #
# --------------------------------------------------------------------- #
def scan_tle_offsets(path: str, limit: int | None = None) -> list[int]:
    """Байтовые смещения начал TLE-пар (строки, начинающиеся с '1 ').

    Возвращает список byte-offset'ов. ТLE-пара = строка1 + строка2.
    Файл имеет формат «без имени» — только 2 строки на пару.
    """
    if limit is not None and limit <= 0:
        return []
    offsets = []
    with open(path, "rb") as f:
        while True:
            pos = f.tell()
            line = f.readline()
            if not line:
                break
            if line.startswith(b"1 "):
                offsets.append(pos)
                if limit and len(offsets) >= limit:
                    break
    return offsets


def read_pair(f, offset: int) -> tuple[str, str]:
    f.seek(offset)
    l1 = f.readline().decode("ascii").strip()
    l2 = f.readline().decode("ascii").strip()
    return l1, l2


# --------------------------------------------------------------------- #
#  Worker (выполняется в дочернем процессе)                              #
# --------------------------------------------------------------------- #
_W: dict = {}


def _worker_init(tle_path: str, config: dict, output_dir: str):
    _W["tle_path"] = tle_path
    _W["output_dir"] = output_dir
    _W["stop"] = False

    st = config["station"]
    _W["sta_ecef"] = geometry.station_ecef(st["lat_deg"], st["lon_deg"], st["alt_km"])
    _W["lat"] = st["lat_deg"]
    _W["lon"] = st["lon_deg"]
    _W["threshold"] = config["threshold_deg"]
    _W["n_obs"] = config["n_obs_per_pass"]
    _W["window"] = config["window_days"]
    _W["window_offset"] = float(config.get("window_center_offset_days", 0.0))
    _W["observation_noise"] = config.get("observation_noise", {})
    _W["observation_arc"] = config.get("observation_arc", {})
    _W["track_compression"] = config.get("track_compression", {})
    _W["column_names"] = B.column_names_for_config(config.get("track_compression", {}))
    # Пилот окон 60x5с (W-IN/W-OUT): при отсутствии блока — выключен,
    # legacy-поведение не меняется. Формат:
    # window_pilot: {enabled: true, mode: passive|white|clean, passes_per_file: 200}
    _W["window_pilot"] = config.get("window_pilot", {})

    lf = config.get("leo_filter", {})
    _W["leo_enabled"] = lf.get("enabled", True)
    _W["leo_kwargs"] = {k: v for k, v in lf.items() if k != "enabled"}

    out = config["output"]
    _W["prefix"] = out["prefix"]
    _W["max_chunk_rows"] = out["max_chunk_rows"]

    _W["save_every"] = config["runtime"].get("save_state_every", 500)

    def _on_sigint(signum, frame):
        _W["stop"] = True

    signal.signal(signal.SIGINT, _on_sigint)


def _flush_chunk(buf: list[dict], output_dir: str, prefix: str,
                 worker_id: int, chunk_seq: int) -> int:
    """Записать накопленный буфер проходов в parquet. Возвращает chunk_seq + 1."""
    if not buf:
        return chunk_seq
    merged = {}
    col_names = _W.get("column_names") or B.COLUMN_NAMES
    for col in col_names:
        merged[col] = np.concatenate([p[col] for p in buf])
    for c in ("tle_index", "pass_index"):
        merged[c] = merged[c].astype(np.int64)

    import pyarrow as pa
    import pyarrow.parquet as pq
    arrays = [pa.array(merged[c]) for c in col_names]
    table = pa.Table.from_arrays(arrays, names=col_names)
    path = os.path.join(
        output_dir, f"{prefix}_{worker_id}_{chunk_seq:05d}.parquet"
    )
    pq.write_table(table, path, compression="snappy", use_dictionary=False)
    return chunk_seq + 1


def _flush_windows(wbuf: list[dict], output_dir: str, prefix: str,
                   worker_id: int, chunk_seq: int) -> int:
    """Стек окон пилота 60x5с в .npz. Возвращает chunk_seq + 1."""
    if not wbuf:
        return chunk_seq
    keys = [k for k in wbuf[0].keys()]
    stacked = {}
    for k in keys:
        stacked[k] = np.stack([w[k] for w in wbuf])
    path = os.path.join(
        output_dir, f"{prefix}_windows_{worker_id}_{chunk_seq:05d}.npz"
    )
    np.savez(path, **stacked)
    return chunk_seq + 1


def _worker_run(worker_id: int, shard: list[tuple[int, int]]) -> dict:
    """Обработка непрерывного шарда TLE-пар.

    shard: список (tle_index, byte_offset) — contiguous по tle_index.
    """
    cfg = _W
    output_dir = cfg["output_dir"]
    tle_path = cfg["tle_path"]

    # --- resume ---
    ckpt = state.load(output_dir, worker_id)
    resume_tle = ckpt.get("next_tle_index", -1)
    chunk_seq = ckpt.get("chunk_seq", 0)

    buf: list[dict] = []
    buf_rows = 0
    # Буфер окон пилота 60x5с (только при window_pilot.enabled).
    wp = cfg.get("window_pilot", {}) or {}
    wp_enabled = bool(wp.get("enabled", False))
    wp_mode = str(wp.get("mode", "passive"))
    wp_ppf = int(wp.get("passes_per_file", 200))
    wbuf: list[dict] = []
    wseq = 0
    n_windows = 0
    stats = dict(ckpt.get("stats", {}))
    processed = 0
    n_passes = 0
    n_rows = 0
    n_leo_skip = 0
    n_err_skip = 0
    t0 = time.time()

    f = open(tle_path, "rb")
    try:
        for tle_index, off in shard:
            if cfg["stop"]:
                break

            # пропуск уже обработанных (resume)
            if tle_index <= resume_tle:
                continue

            try:
                l1, l2 = read_pair(f, off)
            except (UnicodeDecodeError, OSError) as exc:
                n_err_skip += 1
                stats["last_error"] = f"read_pair: {exc}"[:200]
                continue
            try:
                sat = Satrec.twoline2rv(l1, l2)
            except Exception as exc:
                n_err_skip += 1
                stats["last_error"] = f"tle_parse: {exc}"[:200]
                continue

            # LEO-фильтр
            if cfg["leo_enabled"] and not orbit_filter.is_leo(
                sat, **cfg["leo_kwargs"]
            ):
                n_leo_skip += 1
                continue

            # окно поиска вокруг эпохи (опционально со сдвигом центра)
            off = cfg.get("window_offset", 0.0)
            jd0 = sat.jdsatepoch - cfg["window"] / 2.0 + off
            jd1 = sat.jdsatepoch + cfg["window"] / 2.0 + off
            alt_fn = geometry.make_altitude_fn(
                sat, cfg["sta_ecef"], cfg["lat"], cfg["lon"]
            )

            try:
                found = passes.find_observation_arcs(
                    sat, jd0, jd1, cfg["threshold"], alt_fn,
                    arc_config=cfg["observation_arc"],
                )
            except Exception as exc:
                n_err_skip += 1
                stats["last_error"] = f"pass_search: {exc}"[:200]
                continue

            try:
                pass_rows_list = B.build_all_pass_rows(
                    sat, tle_index, found, cfg["n_obs"],
                    cfg["sta_ecef"], cfg["lat"], cfg["lon"],
                    observation_noise=cfg["observation_noise"],
                    track_compression=cfg["track_compression"],
                )
            except Exception as exc:
                # Одна битая дуга (вырожденный фит, неподдержанная опция шума и т.п.)
                # не должна ронять весь воркер.
                n_err_skip += 1
                stats["last_error"] = f"build_rows: {exc}"[:200]
                continue
            for rows in pass_rows_list:
                nr = len(rows["tle_index"])
                buf.append(rows)
                buf_rows += nr
                n_passes += 1
                n_rows += nr

            # окна пилота 60x5с: независимый пересчёт стрима на тот же проход
            # (свой SGP4-чек; редкие несовпадения со строками чистятся join'ом
            # по (tle_index, pass_index) на этапе обучения).
            if wp_enabled:
                _lat = math.radians(cfg["lat"])
                _lon = math.radians(cfg["lon"])
                _valid = [(r, s) for r, _, s, _ in found
                          if r is not None and s is not None and s > r]
                for _pi, (_r, _s) in enumerate(_valid):
                    _step = (_s - _r) / (cfg["n_obs"] - 1)
                    _jd = _r + np.arange(cfg["n_obs"], dtype=np.float64) * _step
                    try:
                        _w = B.build_denoiser_windows(
                            sat, _jd, _r, _s, cfg["sta_ecef"], _lat, _lon,
                            cfg["observation_noise"], cfg["track_compression"],
                            tle_index, _pi, mode=wp_mode)
                    except Exception:
                        continue
                    if _w is None:
                        continue
                    wbuf.append(_w)
                    n_windows += 1
                    if len(wbuf) >= wp_ppf:
                        wseq = _flush_windows(
                            wbuf, output_dir, cfg["prefix"], worker_id, wseq)
                        wbuf.clear()

            processed += 1

            # flush по размеру
            if buf_rows >= cfg["max_chunk_rows"]:
                chunk_seq = _flush_chunk(
                    buf, output_dir, cfg["prefix"], worker_id, chunk_seq
                )
                buf.clear()
                buf_rows = 0

            # периодический чекпоинт
            if processed % cfg["save_every"] == 0:
                state.save(
                    output_dir, worker_id,
                    next_tle_index=tle_index,
                    chunk_seq=chunk_seq,
                    done=False,
                    stats=stats,
                )

        # --- финальный flush ---
        if buf:
            chunk_seq = _flush_chunk(
                buf, output_dir, cfg["prefix"], worker_id, chunk_seq
            )
            buf.clear()
            buf_rows = 0
        if wbuf:
            wseq = _flush_windows(
                wbuf, output_dir, cfg["prefix"], worker_id, wseq)
            wbuf.clear()

    finally:
        f.close()


    last_tle = shard[-1][0] if shard else resume_tle
    stats.update(
        processed=stats.get("processed", 0) + processed,
        passes=stats.get("passes", 0) + n_passes,
        rows=stats.get("rows", 0) + n_rows,
        windows=stats.get("windows", 0) + n_windows,
        leo_skip=stats.get("leo_skip", 0) + n_leo_skip,
        err_skip=stats.get("err_skip", 0) + n_err_skip,
        elapsed=stats.get("elapsed", 0.0) + (time.time() - t0),
    )
    state.save(
        output_dir, worker_id,
        next_tle_index=last_tle,
        chunk_seq=chunk_seq,
        done=not cfg["stop"],
        stats=stats,
    )
    return dict(worker_id=worker_id, **stats)


# --------------------------------------------------------------------- #
#  Main                                                                  #
# --------------------------------------------------------------------- #
def main():
    ap = argparse.ArgumentParser(description="Generate satellite-pass dataset")
    ap.add_argument("--config", required=True)
    ap.add_argument("--tle", required=True)
    ap.add_argument("--output-dir", default=None, help="Переопределить output.dir из конфига")
    ap.add_argument("--workers", type=int, default=None)
    ap.add_argument("--max-satellites", type=int, default=None)
    args = ap.parse_args()

    with open(args.config, encoding="utf-8") as fh:
        config = yaml.safe_load(fh)

    if not isinstance(config, dict):
        ap.error(f"config must be a YAML mapping, got {type(config).__name__}")
    config.setdefault("runtime", {})
    config.setdefault("output", {})

    if args.workers is not None:
        config["runtime"]["workers"] = args.workers
    if args.max_satellites is not None:
        config["runtime"]["max_satellites"] = args.max_satellites

    for _key in ("station", "threshold_deg", "n_obs_per_pass", "window_days", "output", "runtime"):
        if _key not in config:
            ap.error(f"missing required config key: {_key}")

    # workers <= 0 означает «авто» (число ядер CPU), как обещает документация.
    _workers = int(config["runtime"].get("workers", 0) or 0)
    if _workers <= 0:
        _workers = os.cpu_count() or 1
    config["runtime"]["workers"] = _workers

    _max_n = config["runtime"].get("max_satellites")
    if _max_n is not None and int(_max_n) <= 0:
        ap.error("runtime.max_satellites must be positive or null (all)")

    output_dir = args.output_dir or config["output"]["dir"]
    os.makedirs(output_dir, exist_ok=True)

    # --- сканирование TLE ---
    max_n = config["runtime"]["max_satellites"]
    print(f"Scanning TLE file: {args.tle}")
    offsets = scan_tle_offsets(args.tle, limit=max_n)
    n_pairs = len(offsets)
    print(f"  found {n_pairs} TLE pairs (limit={max_n})")
    if n_pairs == 0:
        print("No TLE pairs found — nothing to do.")
        return

    # --- раздача шардов ---
    workers = min(config["runtime"]["workers"], n_pairs)
    shard_size = math.ceil(n_pairs / workers)
    shards: list[tuple[int, list]] = []
    for wid in range(workers):
        s = wid * shard_size
        e = min(s + shard_size, n_pairs)
        shard = [(s + i, offsets[s + i]) for i in range(e - s)]
        shards.append((wid, shard))

    print(f"  {workers} workers, {shard_size} pairs/shard (max)")
    print(f"  output: {output_dir}")

    # --- запуск ---
    t_start = time.time()
    try:
        with Pool(
            workers,
            initializer=_worker_init,
            initargs=(args.tle, config, output_dir),
        ) as pool:
            results = pool.starmap(_worker_run, shards)
    except KeyboardInterrupt:
        print("\nInterrupted — state saved. Re-run to resume.")
        sys.exit(1)

    elapsed = time.time() - t_start

    # --- сводка ---
    total_passes = sum(r.get("passes", 0) for r in results)
    total_rows = sum(r.get("rows", 0) for r in results)
    total_windows = sum(r.get("windows", 0) for r in results)
    total_proc = sum(r.get("processed", 0) for r in results)
    total_leo = sum(r.get("leo_skip", 0) for r in results)
    total_err = sum(r.get("err_skip", 0) for r in results)
    all_done = all(state.load(output_dir, wid).get("done") for wid in range(workers))

    print(f"\n{'='*60}")
    print(f"Satellites processed : {total_proc}")
    print(f"  LEO filtered out   : {total_leo}")
    print(f"  errors skipped     : {total_err}")
    print(f"Passes               : {total_passes}")
    print(f"Rows                 : {total_rows}")
    if total_windows:
        print(f"Windows (pilot 60x5с) : {total_windows}")
    print(f"Time                 : {elapsed:.1f}s")
    if total_proc > 0:
        print(f"Per-satellite        : {elapsed/total_proc*1000:.1f} ms")
    print(f"All done             : {all_done}")
    print(f"{'='*60}")

    if not all_done:
        print("\nWARNING: not all workers finished. Re-run to resume.")
        sys.exit(1)


if __name__ == "__main__":
    main()
