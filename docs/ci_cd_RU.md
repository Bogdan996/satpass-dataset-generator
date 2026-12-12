# CI/CD и релизы

## Локальная проверка

```powershell
# 1. Установить зависимости
pip install -e .

# 2. Собрать C-DLL
powershell -ExecutionPolicy Bypass -File build_dll.ps1

# 3. Запустить тесты
pytest

# 4. Smoke-тест генерации
python -m satpass_gen.generate_dataset --config configs/generator_config.yaml --tle data/sample_tle.txt

# 5. Валидация вывода
python -m satpass_gen.validate_output outputs
```

## GitHub Actions CI

Файл `.github/workflows/ci.yml` запускается при каждом push и PR:

1. Установка Python (матрица 3.10/3.11/3.12) на Windows.
2. Поиск MSYS2 ucrt64 gcc (предустановлен на GitHub Windows runners; его находит `build_dll.ps1`).
3. Сборка `ckernels.dll` через `build_dll.ps1`.
4. Установка Python-зависимостей.
5. Запуск `pytest`.
6. Smoke-тест генерации на `data/sample_tle.txt`.

## Релизы

При создании тега `vX.Y.Z` срабатывает релизный workflow:

1. Сборка `ckernels.dll`.
2. Создание GitHub Release с артефактами:
   - `ckernels.dll` (предсборная DLL для Windows).
   - Исходный код (zip/tar.gz).
3. Обновление версии в `pyproject.toml` перед тегом.

## Переменные окружения

| Переменная | Описание |
|------------|----------|
| `CKERNELS_DLL_PATH` | Путь к `ckernels.dll` (по умолчанию рядом с `ckernels_loader.py`) |

## Требования к агенту CI

* Windows (MSYS2 ucrt64)
* Python 3.10+
* gcc с поддержкой OpenMP (`-fopenmp`)
