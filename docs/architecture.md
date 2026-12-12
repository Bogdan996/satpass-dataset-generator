# Архитектура конвейера одного спутника

Конвейер обрабатывает каждый спутник из TLE-файла независимо. Воркеры работают параллельно
по шардам TLE-пар.

## Этапы обработки одного спутника

```
TLE-пара
    │
    ▼
1. Satrec.twoline2rv(L1, L2)  — парсинг TLE (sgp4)
    │
    ▼
2. orbit_filter.is_leo(sat)   — LEO-фильтр (опционально, по kepler-элементам)
    │
    ▼
3. passes.find_events(...)    — поиск rise/culminate/set в окне ±window_days
                                (порт skyfield, C-ускорение скобок/экстремумов)
    │
    ▼
4. build_rows.build_all_pass_rows(...)  — сборка n_obs точек на проход:
      a) sgp4_array — состояния (r, v) на якорных эпохах
      b) compute_obs (C) — Az/El, sidereal_seconds, sin/cos
      c) конечные разности — производные 1-го и 2-го порядка
      d) sgp4_array — forward-таргеты (+1h…+10min)
      e) observed-arc геометрия (ECEF→ECI LOS)
      f) опционально: observation_noise (шум на якорях)
      g) опционально: track_compression (Huber-фит 10 Гц стрика)
    │
    ▼
5. Запись строк в parquet-чанк (max_chunk_rows строк на файл)
    │
    ▼
6. Чекпоинт состояния воркера (resume поддержка)
```

## Модули и их rôle

| Модуль | Ответственность |
|--------|-----------------|
| `generate_dataset.py` | Оркестратор: сканирование TLE, шардирование, multiprocessing Pool, запись чанков, resume, SIGINT |
| `build_rows.py` | Сборка 91 колонки прохода: шум, производные, fit-трек, forward-таргеты, observed-arc |
| `passes.py` | Поиск видимых проходов (rise/set), поддержка непрерывной видимости (GEO) |
| `geometry.py` | WGS84 станция → ECEF, функция высоты спутника над станцией |
| `orbit_filter.py` | LEO-фильтр по a/e/perigee/apogee из TLE |
| `state.py` | Атомарные JSON-чекпоинты воркеров (temp + os.replace) |
| `ckernels_loader.py` | ctypes-обёртка над `ckernels.dll` |
| `c/*.c` | C-ядра: GMST, Az/El, search, fit, RNG, sampler, J2 провагатор |

## C-ядра (через ctypes)

| Функция | Описание |
|---------|----------|
| `gmst1982` | Угол Гринвичского среднего сидерического времени |
| `azel_teme` | Азимут/угол места спутника (TEME) относительно станции (ECEF) |
| `compute_obs` | Комбинированный вызов: GMST + Az/El + sidereal + sin/cos за один ctypes-вызов |
| `alt_only` | Только угол места (для поиска проходов) |
| `find_brackets` / `find_threshold_crossings` / `identify_maxima` | Поиск скобок и экстремумов (порт skyfield searchlib) |
| `generate_batch_v2` | Пакетная генерация проходов (C генератор) |
| `propagate_j2` | J2 провагатор (RK4) |

## Производительность

Узкое место — `sgp4_array` (нативный C++, ~26% времени). Оптимизации:
* `compute_obs` — GMST + Az/El + sidereal в одном ctypes-вызове.
* Батчинг sgp4: 2 вызова на спутник вместо 2×n_passes.
* Ручные конечные разности вместо `np.gradient` (~8× быстрее на n=60).

## Формат чекпоинта

Файл `_state_{worker_id}.json`:
```json
{
  "next_tle_index": 1234,
  "chunk_seq": 5,
  "done": false,
  "stats": { "processed": 1234, "passes": 567, "rows": 34020, ... }
}
```

## Детерминизм

Все случайные величины (шум, fit-трек) детерминированы через `SeedSequence`
из `(seed, tle_index, pass_index)`. При одинаковых входных данных и seed
вывод бит-в-бит идентичен.
