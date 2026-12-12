"""LEO-фильтр по элементам TLE (без пропагации)."""
from __future__ import annotations

import math
import numpy as np

MU = 398600.4418      # км^3/с^2
RE = 6378.137         # км
TAU = 2.0 * math.pi


def orbit_geometry(sat):
    """Кеплеровы параметры из Satrec: (mean_motion_revday, ecc, a_km, perigee_km, apogee_km)."""
    # no_kozai — среднее движение, рад/мин
    n_rad_min = sat.no_kozai
    revday = n_rad_min / TAU * 60.0 * 24.0
    ecc = float(sat.ecco)
    # большая полуось: n = sqrt(mu/a^3) -> a = (mu/n^2)^(1/3), n в рад/с
    n_rad_s = n_rad_min / 60.0
    if not np.isfinite(n_rad_s) or n_rad_s <= 0:
        nan = float("nan")
        return revday, ecc, nan, nan, nan
    a = (MU / (n_rad_s ** 2)) ** (1.0 / 3.0)
    perigee = a * (1 - ecc) - RE
    apogee = a * (1 + ecc) - RE
    return revday, ecc, a, perigee, apogee


def is_leo(sat, min_mean_motion=11.25, max_ecc=0.30,
           min_perigee_km=160.0, max_apogee_km=2000.0):
    """Подходит ли спутник под LEO-критерии."""
    revday, ecc, a, perigee, apogee = orbit_geometry(sat)
    if not np.isfinite(a) or a <= 0:
        return False
    if not (np.isfinite(revday) and np.isfinite(ecc)):
        return False
    if revday < min_mean_motion:
        return False
    if ecc > max_ecc:
        return False
    if perigee < min_perigee_km:
        return False
    if apogee > max_apogee_km:
        return False
    return True
