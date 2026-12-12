"""Геометрия станции и функция высоты спутника на C-ядрах."""
from __future__ import annotations

import math
import numpy as np

from . import ckernels_loader as K

# WGS84
_WGS84_A = 6378.137          # км
_WGS84_F = 1.0 / 298.257223563


def station_ecef(lat_deg: float, lon_deg: float, alt_km: float) -> np.ndarray:
    """WGS84 геодезические -> ECEF (км)."""
    lat = math.radians(lat_deg)
    lon = math.radians(lon_deg)
    e2 = _WGS84_F * (2 - _WGS84_F)
    N = _WGS84_A / math.sqrt(1 - e2 * math.sin(lat) ** 2)
    return np.array([
        (N + alt_km) * math.cos(lat) * math.cos(lon),
        (N + alt_km) * math.cos(lat) * math.sin(lon),
        (N * (1 - e2) + alt_km) * math.sin(lat),
    ])


def make_altitude_fn(sat, sta_ecef, lat_deg, lon_deg):
    """Возвращает altitude_fn(jd_array) -> el_deg_array.

    Использует sgp4_array (TEME) + C-ядро alt_only (gmst+azel за один вызов).
    Ошибки sgp4 -> -1e9.
    """
    lat = math.radians(lat_deg)
    lon = math.radians(lon_deg)
    sta = np.ascontiguousarray(sta_ecef, dtype=np.float64)

    def altitude_fn(jd):
        # Принимаем и скаляр, и массив; форма результата повторяет форму входа.
        jd_in = np.asarray(jd, dtype=np.float64)
        jd_arr = np.atleast_1d(np.ascontiguousarray(jd_in, dtype=np.float64))
        fr = np.zeros_like(jd_arr)
        e, r, v = sat.sgp4_array(jd_arr, fr)
        el = K.alt_only(r, sta, jd_arr, lat, lon)
        el = el.copy()
        el[e != 0] = -1.0e9
        return el.reshape(jd_in.shape) if jd_in.ndim == 0 else el

    return altitude_fn
