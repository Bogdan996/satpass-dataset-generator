# Генератор датасета проходов спутников (satpass-gen)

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

### 4. Проверить вывод

```powershell
python -m satpass_gen.validate_output outputs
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

## Документация

* [docs/architecture_RU.md](docs/architecture_RU.md) — архитектура конвейера одного спутника.
* [docs/config_reference_RU.md](docs/config_reference_RU.md) — полное описание всех параметров YAML.
* [docs/ci_cd_RU.md](docs/ci_cd_RU.md) — запуск CI/CD и сборка релизов.
* [AGENTS.md](AGENTS.md) — инструкции для кодинг-агентов (контекст, команды, ограничения).
* [README.md](README.md) — английская версия этого документа.

## Требования

* Python 3.10+
* Windows (MSYS2 ucrt64 gcc для сборки C-DLL)
* Зависимости: `numpy`, `PyYAML`, `pyarrow`, `scipy`, `sgp4`

## Лицензия

MIT — см. [LICENSE](LICENSE).

## Автор

Bog_Don
