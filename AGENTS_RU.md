# AGENTS.md — инструкция для кодинг-агентов

Этот файл описывает контекст, стек и правила работы с репозиторием `satpass-gen`.

## Контекст проекта

`satpass-gen` — автономный генератор обучающих датасетов для орбитальной детерминации.
Вход: TLE-файл (2 строки на спутник, без имён). Выход: parquet-чанки с Az/El измерениями,
производными, forward-таргетами и опциональной трек-компрессией.

Репозиторий изолирован: не зависит от обучающего конвейера (`src/`, `tests/` основного
проекта). Внешние зависимости только через PyPI (`sgp4`, `numpy`, `pyarrow`, `scipy`,
`PyYAML`) и локальную C-DLL (`ckernels.dll` через `ctypes`).

## Стек

| Компонент | Технология |
|-----------|------------|
| Язык | Python 3.10+, C99/OpenMP |
| Сборка C | MSYS2 ucrt64 gcc (`build_dll.ps1`) |
| Интерфейс C↔Python | `ctypes` (`ckernels_loader.py`) |
| Упаковка | `setuptools`, `pyproject.toml` (PEP 621) |
| Тесты | `pytest` |
| CI | GitHub Actions (Windows) |

## Структура репозитория

```
src/satpass_gen/        # основной пакет Python
  __init__.py           # экспортирует main()
  generate_dataset.py   # оркестратор: Pool, шардирование, resume, запись parquet
  build_rows.py         # сборка 91 колонки прохода, шум, fit-трек, forward-таргеты
  passes.py             # поиск видимых проходов (порт skyfield, C-ускорение)
  geometry.py           # WGS84 станция, функция высоты (ECEF/ECI)
  orbit_filter.py       # LEO-фильтр по кеплеровым элементам
  state.py              # атомарные чекпоинты воркеров (resume)
  ckernels_loader.py    # ctypes-обёртка над ckernels.dll
  validate_output.py    # быстрая валидация сгенерированного вывода
  c/                    # C исходники (9 файлов + generator.h)
    kernels.c, rng.c, sampler.c, propagator.c, geometry.c,
    state_builder.c, pass_finder.c, features.c, generator.c, generator.h
configs/                # YAML конфиги генератора
data/                   # тестовые TLE-файлы
tests/                  # pytest-тесты
docs/                   # документация для людей
.github/workflows/      # CI/CD
```

## Важные правила

### 1. Порядок колонок — критично
Схема 91 колонок задаётся в `src/satpass_gen/build_rows.py` (`COLUMN_NAMES`).
При любом изменении порядка/списка колонок необходимо:
* обновить `COLUMN_NAMES` и `assert len(...) == 91`;
* обновить `src/satpass_gen/validate_output.py`;
* обновить `docs/config_reference.md`;
* проверить обратную совместимость с потребителями (`src/data/dataset.py` в основной репозитории).

### 2. C-сигнатуры — ABI контракты
Сигнатуры функций в `generator.h` и их привязка в `ckernels_loader.py` — ABI контракты.
При изменении C-функций необходимо:
* обновить `generator.h`;
* обновить `ckernels_loader.py` (`argtypes`/`restype`);
* обновить константы `ABI_VERSION` / `SCHEMA_VERSION` при несовместимых изменениях;
* пересобрать `ckernels.dll`.

### 3. Копии DLL в git
`ckernels.dll` собирается скриптом `build_dll.ps1`, который пишет копию в корень
репозитория и копирует её в `src/satpass_gen/`. Обе копии отслеживаются git для
удобства (свежий клон работает без компилятора); после любого изменения C-кода
DLL пересобирается (скрипт перезаписывает обе копии). DLL вручную не править.
Тегированные релизы дополнительно прикрепляют свежесобранную `ckernels.dll`
(см. `.github/workflows/release.yml`).

### 4. Детерминизм
Генерация должна быть бит-в-бит воспроизводима при одинаковом `seed` и том же TLE-файле.
Любые изменения в порядке обхода, RNG или плавающей арифметике должны проверяться
тестом `test_determinism.py`.

### 5. Окно видимости
Все наблюдения строго внутри видимого прохода (rise → set). Никаких данных за горизонтом.

## Команды

| Команда | Назначение |
|---------|------------|
| `pip install -e .` | установить пакет в режиме разработки |
| `powershell -ExecutionPolicy Bypass -File build_dll.ps1` | собрать C-DLL |
| `python -m satpass_gen.generate_dataset --config configs/generator_config.yaml --tle data/sample_tle.txt` | запуск генерации |
| `python -m satpass_gen.validate_output outputs` | валидация вывода |
| `pytest` | запуск всех тестов |
| `pytest -v` | подробный вывод тестов |

## Релизный процесс

1. Создать тег `vX.Y.Z` (SemVer).
2. GitHub Actions собирает `ckernels.dll` и публикует релиз с артефактами.
3. Обновить `pyproject.toml` версию перед тегом.

## Ограничения

* Windows-first (требуется MSYS2 для сборки C).
* TLE-файл формата «без имени»: ровно 2 строки на спутник.
* LEO-фильтр включен по умолчанию; отключите для всех классов орбит.
