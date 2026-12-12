# Генератор датасета проходов спутников (satpass-gen)

[![CI](https://github.com/Bogdan996/satpass-dataset-generator/actions/workflows/ci.yml/badge.svg)](https://github.com/Bogdan996/satpass-dataset-generator/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![Python 3.10+](https://img.shields.io/badge/Python-3.10%2B-blue.svg)](pyproject.toml)
[![Release](https://img.shields.io/github/v/release/Bogdan996/satpass-dataset-generator)](https://github.com/Bogdan996/satpass-dataset-generator/releases)

**satpass-gen** генерирует обучающие датасеты из TLE-файлов: превращает список
двухлинейных элементов (TLE) спутников в parquet-чанки с измерениями азимута/угла места (Az/El),
производными, forward-таргетами и опциональной трек-компрессией. Предназначен для обучения
нейросетей орбитальной детерминации и трекинга спутников по angles-only измерениям.

## Возможности

* **TLE → parquet**: парсинг TLE через `sgp4`, поиск видимых проходов над станцией, сборка измерений.
* **91 колонка на проход**: sin/cos Az/El, производные первого и второго порядка, clean-углы, ECI-состояние,
  forward-таргеты (+1h, +2h, +3h, +1min, +2min, +3min, +10min), observed-arc геометрия.
* **Шум и трек-компрессия**: опциональное добавление observation_noise к якорным углам, робастный
  Huber-фит сырого 10 Гц стрима (fit_los/fit_dlos с ковариациями), passive-режим реалистичного шума пассивной радиосистемы.
* **Многопроцессность**: генерация по шардам TLE с возобновлением (resume) после прерывания (SIGINT).
* **C-ускорение**: GMST, Az/El, поиск проходов, квадратичный фит — на C (через ctypes + DLL), OpenMP.
* **Детерминизм**: генерация бит-в-бит воспроизводима при одинаковом seed.

## Быстрый старт

### 1. Установка зависимостей

```powershell
# Создать и активировать виртуальное окружение
python -m venv .venv
.\.venv\Scripts\Activate.ps1

# Установить пакет в режиме разработки
pip install -e .
```

### 2. Собрать C-DLL (требуется MSYS2 ucrt64 gcc)

```powershell
powershell -ExecutionPolicy Bypass -File build_dll.ps1
```

После сборки появится `ckernels.dll` в корне репозитория.

### 3. Запустить генерацию

```powershell
python -m satpass_gen.generate_dataset `
    --config configs/generator_config.yaml `
    --tle   data/sample_tle.txt
```

Чанки пишутся в `outputs/sat_passes_chunk_{wid}_{seq:05d}.parquet`.
После `pip install -e .` доступна консольная команда `satpass-gen`:
`satpass-gen --config configs/generator_config.yaml --tle data/sample_tle.txt`.
При включённом `window_pilot.enabled` рядом пишутся окна денойзера `*_windows_*.npz`
(см. `docs/config_reference_RU.md`).

### 4. Проверить вывод

```powershell
python -m satpass_gen.validate_output outputs
```

## Python API

```python
from satpass_gen.generate_dataset import scan_tle_offsets
from satpass_gen.validate_output import main as validate_main

offsets = scan_tle_offsets("data/sample_tle.txt", limit=100)  # байтовые смещения TLE-пар
print(len(offsets))
validate_main(["outputs"])  # 0 при успешной проверке
```

## Структура вывода

Каждый parquet-файл содержит 91 колонку:

| Группа | Колонки | Описание |
|--------|---------|----------|
| Ключи | `tle_index`, `pass_index` | индекс спутника и номер прохода |
| Временные признаки | `sin_time`, `cos_time`, `sidereal_seconds` | время прохода |
| Наблюдательные | `sin_Az`, `cos_Az`, `sin_El`, `cos_El` | шумные углы (sin/cos) |
| Производные | `d_az_dt`, `d_el_dt`, `d2_az_dt2`, `d2_el_dt2` + sin/cos | угловые скорости и ускорения |
| Чистые углы | `clean_Az_deg`, `clean_El_deg`, `clean_sin_*`, `clean_cos_*` | без шума |
| Трек-компрессия | `fit_los_*`, `fit_dlos_*`, `fit_rms_rad`, `fit_*_sigma_*` | опционально, при `track_compression.enabled` |
| Observed arc | `obs_dt_sec`, `obs_los_*`, `obs_sta_*` | геометрия прохода |
| Состояние T0 | `x_km`, `y_km`, `z_km`, `vx_km_s`, `vy_km_s`, `vz_km_s` | целевое состояние |
| Forward | `x_1h`, `y_1h`, …, `vz_10min` | распространённое состояние на горизонты |

## Возобновление после прерывания

Каждый воркер пишет атомарный чекпоинт `_state_{worker_id}.json` в директорию вывода.
При повторном запуске уже обработанные спутники пропускаются, новые чанки не дублируются.
Для старта с нуля удалите директорию `outputs/`.
Возобновление предполагает ту же шардировку (`--workers` / `runtime.workers` и
`--max-satellites` / `runtime.max_satellites`): их смена между запусками может привести
к повторной обработке части спутников (идентичные чанки перезапишутся), а файлы
`*_windows_*.npz` могут перезаписаться, так как их счётчик не сохраняется в чекпоинте.

## Устранение неполадок

* **`ckernels.dll not found`** — соберите DLL: `powershell -ExecutionPolicy Bypass -File build_dll.ps1`
  (требуется MSYS2 ucrt64 gcc, см. https://www.msys2.org). Либо укажите существующую DLL
  переменной окружения `CKERNELS_DLL_PATH`. Загрузчик сначала ищет DLL в каталоге пакета,
  затем в корне репозитория.
* **`gcc not found`** — установите MSYS2 (`pacman -S mingw-w64-ucrt-x86_64-gcc`) и убедитесь,
  что `C:\tools\msys64\ucrt64\bin` в `PATH`, либо поправьте путь в `build_dll.ps1`.
* **`ModuleNotFoundError: satpass_gen`** — установите пакет: `pip install -e .`
* **Валидатор пишет "NO OUTPUT FILES"** — укажите каталог вывода:
  `python -m satpass_gen.validate_output outputs`
* **Генерация даёт 0 проходов** — проверьте координаты станции, `threshold_deg` и LEO-фильтр
  в конфиге; эпохи в образцовом TLE — 2004 год.

## Документация

* [docs/architecture_RU.md](docs/architecture_RU.md) — архитектура конвейера одного спутника.
* [docs/config_reference_RU.md](docs/config_reference_RU.md) — полное описание всех параметров YAML.
* [docs/ci_cd_RU.md](docs/ci_cd_RU.md) — запуск CI/CD и сборка релизов.
* [AGENTS_RU.md](AGENTS_RU.md) — инструкции для кодинг-агентов (контекст, команды, ограничения).
* [CONTRIBUTING.md](CONTRIBUTING.md) — как вносить вклад; [SECURITY.md](SECURITY.md) — сообщение об уязвимостях; [CHANGELOG.md](CHANGELOG.md) — история релизов.
* [README.md](README.md) — английская версия этого документа.

## Требования

* Python 3.10+
* Windows (MSYS2 ucrt64 gcc для сборки C-DLL)
* Зависимости: `numpy`, `PyYAML`, `pyarrow`, `scipy`, `sgp4`

## Лицензия

MIT — см. [LICENSE](LICENSE).

## Автор

Bog_Don
