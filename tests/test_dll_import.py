"""Проверка что ckernels_loader загружает DLL и возвращает правильные версии."""
from __future__ import annotations

import os

import pytest

from satpass_gen.ckernels_loader import (
    ABI_VERSION,
    N_OBS,
    SCHEMA_VERSION,
    _DLL_PATH,
)


def test_dll_constants():
    """Константы обёртки соответствуют ожидаемым."""
    assert ABI_VERSION == 2
    assert SCHEMA_VERSION == 2
    assert N_OBS == 60


@pytest.mark.skipif(not os.path.exists(_DLL_PATH), reason="ckernels.dll не собран")
def test_dll_versions_match():
    """Версии в Python-обёртке совпадают с C DLL."""
    from satpass_gen.ckernels_loader import (
        generator_abi_version,
        generator_n_obs,
        generator_schema_version,
    )

    assert generator_abi_version() == ABI_VERSION
    assert generator_schema_version() == SCHEMA_VERSION
    assert generator_n_obs() == N_OBS
