"""Сборка строк датасета для проходов спутника.

Оптимизированная версия v2:
  * compute_obs возвращает sin/cos az/el напрямую из C (без trig в Python).
  * F-order forward block — нет 42 copy на проход.
  * Ручные конечные разности (y[1:]-y[:-1]) вместо np.diff/np.gradient.
  * Батчинг sgp4 по всем проходам спутника (2 вызова).
  * arange вместо linspace.
"""
from __future__ import annotations

import math
import numpy as np

from . import ckernels_loader as K

# ---- Схема колонок (порядок = как в raw-файле) ----
FEATURE_COLUMNS = [
    "sin_time", "cos_time", "sidereal_seconds",
    "sin_Az", "cos_Az", "sin_El", "cos_El",
    "d_az_dt", "d_el_dt", "sin_d_az_dt", "cos_d_az_dt",
    "sin_d_el_dt", "cos_d_el_dt",
    "d2_az_dt2", "d2_el_dt2", "sin_d2_az_dt2", "cos_d2_az_dt2",
    "sin_d2_el_dt2", "cos_d2_el_dt2",
]
CURRENT_COLUMNS = ["x_km", "y_km", "z_km", "vx_km_s", "vy_km_s", "vz_km_s"]
CLEAN_OBSERVATION_COLUMNS = [
    "clean_Az_deg", "clean_El_deg",
    "clean_sin_Az", "clean_cos_Az", "clean_sin_El", "clean_cos_El",
]
OBSERVED_ARC_AUX_COLUMNS = [
    "obs_dt_sec",
    "obs_los_x", "obs_los_y", "obs_los_z",
    "obs_sta_x_km", "obs_sta_y_km", "obs_sta_z_km",
]
# Компрессия трека (направление A): оконный робастный фит сырого 10 Гц стрима.
# fit_los_* — сглаженный ECI LOS (безразмерный, ~единичный), fit_dlos_* — его
# производная (рад/с эквивалент), fit_rms_rad / fit_*_sigma_* — качество фита.
FITTED_TRACK_COLUMNS = [
    "fit_los_x", "fit_los_y", "fit_los_z",
    "fit_dlos_x", "fit_dlos_y", "fit_dlos_z",
    "fit_rms_rad", "fit_rate_sigma_rad_s", "fit_dir_sigma_rad",
]
FORWARD_GROUPS = [
    ("1h", 3600.0, ["x_1h", "y_1h", "z_1h", "vx_1h", "vy_1h", "vz_1h"]),
    ("2h", 7200.0, ["x_2h", "y_2h", "z_2h", "vx_2h", "vy_2h", "vz_2h"]),
    ("3h", 10800.0, ["x_3h", "y_3h", "z_3h", "vx_3h", "vy_3h", "vz_3h"]),
    ("1min", 60.0, ["x_1min", "y_1min", "z_1min", "vx_1min", "vy_1min", "vz_1min"]),
    ("2min", 120.0, ["x_2min", "y_2min", "z_2min", "vx_2min", "vy_2min", "vz_2min"]),
    ("3min", 180.0, ["x_3min", "y_3min", "z_3min", "vx_3min", "vy_3min", "vz_3min"]),
    ("10min", 600.0, ["x_10min", "y_10min", "z_10min", "vx_10min", "vy_10min", "vz_10min"]),
]

COLUMN_NAMES = (
    ["tle_index", "pass_index"]
    + FEATURE_COLUMNS
    + CLEAN_OBSERVATION_COLUMNS
    + FITTED_TRACK_COLUMNS
    + OBSERVED_ARC_AUX_COLUMNS
    + CURRENT_COLUMNS
    + [c for _, _, cols in FORWARD_GROUPS for c in cols]
)
assert len(COLUMN_NAMES) == 91, len(COLUMN_NAMES)

FWD_SECONDS = np.array([h for _, h, _ in FORWARD_GROUPS])
FWD_COL_NAMES = [c for _, _, cols in FORWARD_GROUPS for c in cols]
_N_FWD = len(FWD_COL_NAMES)  # 42
_N_GROUPS = len(FORWARD_GROUPS)
_SECONDS_PER_DAY = 86400.0
_SIDEREAL_DAY_SECONDS = 86164.0905
_TAU = 2.0 * np.pi
_DERIVATIVE_EDGE_EPS_DAYS = 1e-12


# ---- Ручные конечные разности для равномерной сетки ----
def _grad1(y, h):
    d = np.empty_like(y)
    d[1:-1] = (y[2:] - y[:-2]) * (0.5 / h)
    d[0] = (y[1] - y[0]) / h
    d[-1] = (y[-1] - y[-2]) / h
    return d


def _grad2(y, h):
    d2 = np.empty_like(y)
    inv_h2 = 1.0 / (h * h)
    d2[1:-1] = (y[2:] - 2.0 * y[1:-1] + y[:-2]) * inv_h2
    d2[0] = (y[2] - 2.0 * y[1] + y[0]) * inv_h2
    d2[-1] = (y[-1] - 2.0 * y[-2] + y[-3]) * inv_h2
    return d2


def _grad1_unwrap_deg(y_deg, h):
    fd = y_deg[1:] - y_deg[:-1]
    fd = (fd + 180.0) % 360.0 - 180.0
    out = np.empty_like(y_deg)
    out[1:-1] = (fd[:-1] + fd[1:]) * (0.5 / h)
    out[0] = fd[0] / h
    out[-1] = fd[-1] / h
    return out


def _grad2_unwrap_deg(y_deg, h):
    fd = y_deg[1:] - y_deg[:-1]
    fd = (fd + 180.0) % 360.0 - 180.0
    out = np.empty_like(y_deg)
    inv_h2 = 1.0 / (h * h)
    out[1:-1] = (fd[1:] - fd[:-1]) * inv_h2
    out[0] = (fd[1] - fd[0]) * inv_h2
    out[-1] = (fd[-1] - fd[-2]) * inv_h2
    return out


def _signed_angle_delta_deg(next_deg, prev_deg):
    """Shortest signed angular difference in degrees, safe across 0/360."""
    return (np.asarray(next_deg) - np.asarray(prev_deg) + 180.0) % 360.0 - 180.0


def _rotate_ecef_to_eci(vec_ecef, sidereal_seconds):
    gmst = np.asarray(sidereal_seconds, dtype=np.float64) / _SIDEREAL_DAY_SECONDS * _TAU
    cos_g = np.cos(gmst)
    sin_g = np.sin(gmst)
    vec = np.asarray(vec_ecef, dtype=np.float64)
    x = vec[..., 0] * cos_g - vec[..., 1] * sin_g
    y = vec[..., 0] * sin_g + vec[..., 1] * cos_g
    z = np.broadcast_to(vec[..., 2], x.shape)
    return np.stack([x, y, z], axis=-1)


def _observed_arc_aux_geometry(jd_obs, r_eci, station_ecef, sidereal_seconds):
    station_eci = _rotate_ecef_to_eci(
        np.broadcast_to(station_ecef, np.asarray(r_eci).shape),
        sidereal_seconds,
    )
    los = np.asarray(r_eci, dtype=np.float64) - station_eci
    los_norm = np.linalg.norm(los, axis=1, keepdims=True)
    los = los / np.maximum(los_norm, 1e-12)
    dt_sec = (np.asarray(jd_obs, dtype=np.float64) - float(jd_obs[0])) * _SECONDS_PER_DAY
    dt_sec = np.maximum(dt_sec, 0.0)
    return dt_sec, los, station_eci


def _normalize_noise_config(observation_noise):
    cfg = dict(observation_noise or {})
    return {
        "enabled": bool(cfg.get("enabled", False)),
        "az_sigma_deg": float(cfg.get("az_sigma_deg", 0.0)),
        "el_sigma_deg": float(cfg.get("el_sigma_deg", 0.0)),
        "derivative_dt_sec": float(cfg.get("derivative_dt_sec", 0.1)),
        "distribution": str(cfg.get("distribution", "gaussian")).lower(),
        "seed": int(cfg.get("seed", 42)),
        # passive вкладывается сюда, чтобы _normalize_passive_config ниже
        # видел его и в fitted-track features, и в denoiser-окнах.
        "passive": cfg.get("passive") or {},
    }


def _rng_for_pass(noise_cfg, tle_index, pass_index):
    seed = np.random.SeedSequence([
        int(noise_cfg["seed"]),
        int(tle_index) & 0xFFFFFFFF,
        int(pass_index) & 0xFFFFFFFF,
    ])
    return np.random.default_rng(seed)


def _rng_for_pass_tagged(noise_cfg, tle_index, pass_index, tag):
    """Независимый RNG-стрим (tag добавляет энтропию): не меняет порядок
    выборок основного стрима, поэтому legacy-колонки воспроизводимы
    бит-в-бит при регенерации с тем же seed."""
    seed = np.random.SeedSequence([
        int(noise_cfg["seed"]),
        int(tle_index) & 0xFFFFFFFF,
        int(pass_index) & 0xFFFFFFFF,
        int(tag) & 0xFFFFFFFF,
    ])
    return np.random.default_rng(seed)


# TAG для passive-шума (окна 60x5с): отдельный стрим, legacy не затрагивается.
_PASSIVE_RNG_TAG = 0xF11E7


def _normalize_passive_config(passive):
    """Конфиг реалистичного шума пассивной радиосистемы (пилот W-IN/W-OUT).

    Все поля опциональны; при enabled=false поведение legacy бит-в-бит.
    Компоненты (все в градусах, применяются к Az/El сырого 10 Гц стрима):
      el_dependent — рост белого шума к горизонту ~ 1/sin(el);
      bias_sigma   — константный per-pass сдвиг (калибровка/часы);
      ou_*         — коррелированный OU-процесс (мультипат), точный AR(1);
      rfi_*        — импульсные выбросы (RFI), uniform +-scale;
      gap_*        — случайные пропуски (mask=False, из фита исключаются).
    """
    cfg = dict(passive or {})
    return {
        "enabled": bool(cfg.get("enabled", False)),
        "el_dependent": bool(cfg.get("el_dependent", True)),
        "el_dep_k": float(cfg.get("el_dep_k", 0.5)),
        "el_floor_deg": float(cfg.get("el_floor_deg", 5.0)),
        "bias_sigma_deg": float(cfg.get("bias_sigma_deg", 0.2)),
        "ou_sigma_deg": float(cfg.get("ou_sigma_deg", 0.2)),
        "ou_tau_s": float(cfg.get("ou_tau_s", 5.0)),
        "rfi_rate": float(cfg.get("rfi_rate", 0.015)),
        "rfi_scale_deg": float(cfg.get("rfi_scale_deg", 5.0)),
        "gap_mean_per_pass": float(cfg.get("gap_mean_per_pass", 1.0)),
        "gap_min_s": float(cfg.get("gap_min_s", 0.5)),
        "gap_max_s": float(cfg.get("gap_max_s", 3.0)),
    }


def _apply_passive_noise(az_clean, el_clean, sample_dt, rng,
                         base_az_sigma_deg, base_el_sigma_deg, pcfg):
    """Наложить passive-шум на чистые Az/El сырого стрима.

    Возвращает (az_noisy, el_noisy, valid, info). valid=False — пропуски
    (gaps) и нефинитные отсчёты; их исключают из оконных фитов и loss.
    Детерминировано порядком выборок rng — вызывающий передаёт tagged-RNG.
    """
    from scipy.signal import lfilter
    n = len(az_clean)
    az_clean = np.asarray(az_clean, dtype=np.float64)
    el_clean = np.asarray(el_clean, dtype=np.float64)

    # 1. Белый thermal-шум с El-зависимостью (к горизонту хуже).
    if pcfg["el_dependent"]:
        el_clip = np.clip(el_clean, pcfg["el_floor_deg"], 90.0)
        scale = 1.0 + pcfg["el_dep_k"] * (1.0 / np.sin(np.deg2rad(el_clip)) - 1.0)
    else:
        scale = np.ones(n)
    w_az = rng.normal(0.0, base_az_sigma_deg, n) * scale
    w_el = rng.normal(0.0, base_el_sigma_deg, n) * scale

    # 2. Per-pass калибровочный bias (константа на проход).
    b_az = rng.normal(0.0, pcfg["bias_sigma_deg"])
    b_el = rng.normal(0.0, pcfg["bias_sigma_deg"])

    # 3. OU-процесс (точный AR(1) через lfilter, C-скорость).
    tau = pcfg["ou_tau_s"]
    if tau > 0.0 and pcfg["ou_sigma_deg"] > 0.0:
        alpha = float(np.exp(-sample_dt / tau))
        step = pcfg["ou_sigma_deg"] * math.sqrt(max(1.0 - alpha * alpha, 0.0))
        ou_az = lfilter([step], [1.0, -alpha], rng.normal(0.0, 1.0, n))
        ou_el = lfilter([step], [1.0, -alpha], rng.normal(0.0, 1.0, n))
        # стационарный разогрев: первое значение тоже N(0, ou_sigma)
        ou_az[0] = rng.normal(0.0, pcfg["ou_sigma_deg"])
        ou_el[0] = rng.normal(0.0, pcfg["ou_sigma_deg"])
    else:
        ou_az = np.zeros(n)
        ou_el = np.zeros(n)

    az_n = az_clean + w_az + b_az + ou_az
    el_n = el_clean + w_el + b_el + ou_el

    # 4. RFI-выбросы (независимые uniform-джампы).
    rfi = rng.random(n) < pcfg["rfi_rate"]
    if np.any(rfi):
        az_n[rfi] += rng.uniform(-pcfg["rfi_scale_deg"], pcfg["rfi_scale_deg"],
                                 int(np.sum(rfi)))
        el_n[rfi] += rng.uniform(-pcfg["rfi_scale_deg"], pcfg["rfi_scale_deg"],
                                 int(np.sum(rfi)))
    az_n = az_n % 360.0

    # 5. Пропуски: пуассоновское число gaps, равномерные старт/длина.
    valid = np.ones(n, dtype=bool)
    n_gaps = int(rng.poisson(pcfg["gap_mean_per_pass"])) if pcfg["gap_mean_per_pass"] > 0 else 0
    for _ in range(n_gaps):
        gap_len = int(rng.uniform(pcfg["gap_min_s"], pcfg["gap_max_s"]) / sample_dt) + 1
        if gap_len >= n:
            continue
        start = int(rng.integers(0, n - gap_len))
        valid[start:start + gap_len] = False

    valid &= np.isfinite(az_n) & np.isfinite(el_n)
    info = {
        "bias_az_deg": float(b_az), "bias_el_deg": float(b_el),
        "rfi_frac": float(np.mean(rfi)) if n else 0.0,
        "gap_frac": float(1.0 - np.mean(valid)) if n else 0.0,
        "rfi_mask": rfi,
    }
    return az_n, el_n, valid, info


def _normalize_compression_config(track_compression):
    cfg = dict(track_compression or {})
    primary = float(cfg.get("window_sec", 5.0))
    raw_list = cfg.get("window_sec_list", []) or []
    extras = sorted({float(w) for w in raw_list
                     if float(w) > 0.0 and abs(float(w) - primary) > 1e-9})
    return {
        "enabled": bool(cfg.get("enabled", False)),
        "sample_dt": float(cfg.get("sample_dt", 0.1)),
        "window_sec": primary,
        "window_sec_list": extras,
        "poly_order": int(cfg.get("poly_order", 2)),
        "huber_iters": int(cfg.get("huber_iters", 3)),
        "huber_c": float(cfg.get("huber_c", 1.345)),
        "min_window_samples": int(cfg.get("min_window_samples", 8)),
    }


def fitted_window_prefix(window_sec):
    """Префикс колонок доп-окна: 15.0 -> 'fit15_'. Первичное окно (5.0)
    сохраняет legacy-имена 'fit_*' для бит-точной совместимости."""
    return f"fit{window_sec:g}_"


def extra_fitted_columns(comp_cfg):
    """Упорядоченные имена колонок доп-окон (по возрастанию ширины)."""
    cols = []
    for w in comp_cfg["window_sec_list"]:
        p = fitted_window_prefix(w)
        cols += [p + "los_x", p + "los_y", p + "los_z",
                 p + "dlos_x", p + "dlos_y", p + "dlos_z",
                 p + "rms_rad", p + "rate_sigma_rad_s", p + "dir_sigma_rad"]
    return cols


def column_names_for_config(track_compression):
    """Полная схема колонок под конфиг компрессии (legacy 91 + доп-окна)."""
    comp_cfg = _normalize_compression_config(track_compression)
    return (
        ["tle_index", "pass_index"]
        + FEATURE_COLUMNS
        + CLEAN_OBSERVATION_COLUMNS
        + FITTED_TRACK_COLUMNS
        + extra_fitted_columns(comp_cfg)
        + OBSERVED_ARC_AUX_COLUMNS
        + CURRENT_COLUMNS
        + [c for _, _, cols in FORWARD_GROUPS for c in cols]
    )


def _los_eci_from_az_el(az_deg, el_deg, lat, lon, sidereal_seconds):
    """Az/El (SEZ-конвенция observation.py) -> единичный LOS в ECI."""
    az = np.deg2rad(az_deg)
    el = np.deg2rad(el_deg)
    e = np.sin(az) * np.cos(el)
    n = np.cos(az) * np.cos(el)
    u = np.sin(el)
    sin_lat, cos_lat = math.sin(lat), math.cos(lat)
    sin_lon, cos_lon = math.sin(lon), math.cos(lon)
    x_ecef = (-sin_lon) * e + (-sin_lat * cos_lon) * n + (cos_lat * cos_lon) * u
    y_ecef = cos_lon * e + (-sin_lat * sin_lon) * n + (cos_lat * sin_lon) * u
    z_ecef = cos_lat * n + sin_lat * u
    return _rotate_ecef_to_eci(
        np.stack([x_ecef, y_ecef, z_ecef], axis=-1), sidereal_seconds)


def _huber_window_fit(tau, y, poly_order, huber_iters, huber_c):
    """Робастный WLS полинома по компонентам y [n,3]; тау — секунды от якоря.

    Возвращает (beta [order+1,3], cov0_sq [3], cov1_sq [3], rms, n_used):
    beta[0] — значение в якоре, beta[1] — производная; cov*_sq — диагонали
    ковариаций соответствующих коэффициентов (рад-эквивалент).
    """
    n = len(tau)
    X = np.stack([tau ** p for p in range(poly_order + 1)], axis=1)
    w = np.ones(n)
    XtW = X.T * w
    A = XtW @ X
    beta = np.linalg.solve(A, XtW @ y)
    for _ in range(huber_iters):
        r = y - X @ beta
        # робастная сигма по компонентам (MAD); общий масштаб — max по компонентам
        sigma = 1.4826 * np.median(np.abs(r), axis=0)
        sigma = np.maximum(sigma, 1e-9)
        scale = np.max(sigma)
        c = huber_c * scale
        r_norm = np.max(np.abs(r), axis=1)
        w = np.minimum(1.0, c / np.maximum(r_norm, 1e-12))
        XtW = X.T * w
        A = XtW @ X
        beta = np.linalg.solve(A, XtW @ y)
    r = y - X @ beta
    dof = max(n - (poly_order + 1), 1)
    s2 = float(np.sum(w * np.sum(r * r, axis=1)) / dof)
    Ainv = np.linalg.inv(A)
    cov0_sq = np.maximum(Ainv[0, 0] * s2, 0.0)
    cov1_sq = np.maximum(Ainv[1, 1] * s2, 0.0)
    rms = float(np.sqrt(np.mean(np.sum(r * r, axis=1))))
    return beta, cov0_sq, cov1_sq, rms, n


def _fill_fitted_nan(cols, n, extra_cols=()):
    for c in FITTED_TRACK_COLUMNS:
        cols[c] = np.full(n, np.nan)
    for c in extra_cols:
        cols[c] = np.full(n, np.nan)


def _fit_single_window(t_stream, los, jd_obs, t0_stream_sec, half_sec,
                       comp_cfg, n_obs, valid=None):
    """Один проход оконного Huber-фита по всем якорям при заданной полуширине.

    Возвращает (fit_los [n,3], fit_dlos [n,3], dir_sig [n], rate_sig [n], rms [n]).
    Выделено из _fitted_track_features без изменения математики: вызов с
    half_sec = window_sec/2 даёт бит-в-бит legacy-результат.
    valid (опционально): bool-маска годных отсчётов стрима (gaps/RFI-наны
    исключаются из каждого окна; при None поведение legacy бит-в-бит).
    """
    fit_los = np.empty((n_obs, 3))
    fit_dlos = np.empty((n_obs, 3))
    dir_sig = np.empty(n_obs)
    rate_sig = np.empty(n_obs)
    rms_arr = np.empty(n_obs)
    n_stream = len(t_stream)
    side_cap = max(60.0, half_sec * 2.0)
    for k in range(n_obs):
        tk = (jd_obs[k] - t0_stream_sec) * _SECONDS_PER_DAY
        mask = np.abs(t_stream - tk) <= half_sec + 1e-9
        if valid is not None:
            mask = mask & valid
        if mask.sum() < comp_cfg["min_window_samples"]:
            # короткая дуга — окно на всю доступную сторону
            side = t_stream <= tk if tk < t_stream[-1] - tk else t_stream >= tk
            side &= t_stream >= max(tk - side_cap, 0.0) if tk < t_stream[-1] - tk \
                else t_stream <= min(tk + side_cap, t_stream[-1])
            if valid is not None:
                side = side & valid
            mask = side
            if mask.sum() < comp_cfg["min_window_samples"]:
                mask = np.ones(n_stream, dtype=bool) if valid is None else valid.copy()
                if mask.sum() < comp_cfg["min_window_samples"]:
                    fit_los[k] = np.nan; fit_dlos[k] = np.nan
                    dir_sig[k] = np.nan; rate_sig[k] = np.nan; rms_arr[k] = np.nan
                    continue
        tau = t_stream[mask] - tk
        try:
            beta, cov0_sq, cov1_sq, rms, _n = _huber_window_fit(
                tau, los[mask], comp_cfg["poly_order"],
                comp_cfg["huber_iters"], comp_cfg["huber_c"])
        except np.linalg.LinAlgError:
            fit_los[k] = np.nan; fit_dlos[k] = np.nan
            dir_sig[k] = np.nan; rate_sig[k] = np.nan; rms_arr[k] = np.nan
            continue
        fit_los[k] = beta[0]
        fit_dlos[k] = beta[1]
        dir_sig[k] = math.sqrt(max(cov0_sq.max(), 1e-24))
        rate_sig[k] = math.sqrt(max(cov1_sq.max(), 1e-24))
        rms_arr[k] = rms
    return fit_los, fit_dlos, dir_sig, rate_sig, rms_arr


def _fitted_track_features(sat, jd_obs, t_rise, t_set,
                           sta, lat, lon,
                           noise_cfg, comp_cfg, tle_index, pass_index):
    """Компрессия сырого 10 Гц стрима в фит-признаки на якорных эпохах.

    Полный стрим строится ТОЛЬКО внутри видимой дуги [t_rise, t_set] (никаких
    наблюдений за горизонтом), шум — независимый tagged-RNG стрим, поэтому
    legacy якорные колонки не затрагиваются. Окна у краёв дуги односторонние.
    """
    dur_s = (t_set - t_rise) * _SECONDS_PER_DAY
    n_stream = int(dur_s / comp_cfg["sample_dt"]) + 1
    if n_stream < comp_cfg["min_window_samples"]:
        return None
    jd_stream = t_rise + np.arange(n_stream, dtype=np.float64) * (
        comp_cfg["sample_dt"] / _SECONDS_PER_DAY)
    e_flag, r_req, _ = sat.sgp4_array(jd_stream, np.zeros_like(jd_stream))
    if np.any(e_flag != 0) or not np.isfinite(r_req).all():
        return None
    az, el, sid, _st, _ct, _sa, _ca, _se, _ce = K.compute_obs(
        r_req, sta, jd_stream, lat, lon)
    pcfg = _normalize_passive_config((noise_cfg.get("passive") or {}))
    if pcfg["enabled"]:
        # Passive-режим: композитный реалистичный шум своим tagged-RNG
        # стримом; legacy white-ветка ниже не затрагивается.
        rng_p = _rng_for_pass_tagged(noise_cfg, tle_index, pass_index,
                                     tag=_PASSIVE_RNG_TAG)
        az_n, el_n, stream_valid, _pinfo = _apply_passive_noise(
            az, el, comp_cfg["sample_dt"], rng_p,
            noise_cfg["az_sigma_deg"], noise_cfg["el_sigma_deg"], pcfg)
        los_full = np.full((n_stream, 3), np.nan)
        los_full[stream_valid] = _los_eci_from_az_el(
            az_n[stream_valid], el_n[stream_valid], lat, lon,
            sid[stream_valid])
        valid = stream_valid
    else:
        rng = _rng_for_pass_tagged(noise_cfg, tle_index, pass_index, tag=0x71271)
        az_n = (az + rng.normal(0.0, noise_cfg["az_sigma_deg"], az.shape)) % 360.0
        el_n = el + rng.normal(0.0, noise_cfg["el_sigma_deg"], el.shape)
        los_full = _los_eci_from_az_el(az_n, el_n, lat, lon, sid)
        valid = None
    los = los_full

    t_stream = (jd_stream - jd_stream[0]) * _SECONDS_PER_DAY
    n_obs = len(jd_obs)
    out = {}
    widths = [comp_cfg["window_sec"]] + comp_cfg["window_sec_list"]
    prefixes = ["fit_"] + [fitted_window_prefix(w)
                           for w in comp_cfg["window_sec_list"]]
    for half, prefix in zip([w / 2.0 for w in widths], prefixes):
        fit_los, fit_dlos, dir_sig, rate_sig, rms_arr = _fit_single_window(
            t_stream, los, jd_obs, jd_stream[0], half, comp_cfg, n_obs,
            valid=valid)
        out[prefix + "los_x"] = fit_los[:, 0]
        out[prefix + "los_y"] = fit_los[:, 1]
        out[prefix + "los_z"] = fit_los[:, 2]
        out[prefix + "dlos_x"] = fit_dlos[:, 0]
        out[prefix + "dlos_y"] = fit_dlos[:, 1]
        out[prefix + "dlos_z"] = fit_dlos[:, 2]
        out[prefix + "rms_rad"] = rms_arr
        out[prefix + "rate_sigma_rad_s"] = rate_sig
        out[prefix + "dir_sigma_rad"] = dir_sig
    return out


def _window_mask_for_anchor(t_stream, tk, half_sec, comp_cfg, valid):
    """Маска окна якоря — та же логика, что в _fit_single_window (копия,
    чтобы baseline-фит оставался нетронутым): центрированное окно, у краёв
    одностороннее, при нехватке — вся доступная сторона."""
    n_stream = len(t_stream)
    side_cap = max(60.0, half_sec * 2.0)
    mask = np.abs(t_stream - tk) <= half_sec + 1e-9
    if valid is not None:
        mask = mask & valid
    if mask.sum() < comp_cfg["min_window_samples"]:
        side = t_stream <= tk if tk < t_stream[-1] - tk else t_stream >= tk
        side &= t_stream >= max(tk - side_cap, 0.0) if tk < t_stream[-1] - tk \
            else t_stream <= min(tk + side_cap, t_stream[-1])
        if valid is not None:
            side = side & valid
        mask = side
        if mask.sum() < comp_cfg["min_window_samples"]:
            mask = np.ones(n_stream, dtype=bool) if valid is None else valid.copy()
    return mask


def build_denoiser_windows(sat, jd_obs, t_rise, t_set,
                           sta, lat, lon,
                           noise_cfg, comp_cfg, tle_index, pass_index,
                           mode="passive"):
    """Окна 60 x 5с для фильтр-сети (пилот W-IN/W-OUT).

    mode: 'passive' — реалистичный шум (вход), 'white' — legacy белый шум
      (контроль), 'clean' — чистый стрим (sanity: вход == цель).
    Стрим строго внутри [t_rise, t_set]; RNG — tagged (legacy не трогаем).
    Возвращает dict float32-массивов ([60, Wmax, C], цели [60, ...], меты)
    или None (SGP4-сбой / слишком короткий стрим).
    Wmax = round(window_sec/sample_dt)+1; длинные side-окна ужимаются до
    Wmax ближайших к якорю отсчётов (n_full фиксирует исходный размер).
    """
    dur_s = (t_set - t_rise) * _SECONDS_PER_DAY
    n_stream = int(dur_s / comp_cfg["sample_dt"]) + 1
    if n_stream < comp_cfg["min_window_samples"]:
        return None
    jd_stream = t_rise + np.arange(n_stream, dtype=np.float64) * (
        comp_cfg["sample_dt"] / _SECONDS_PER_DAY)
    e_flag, r_req, _ = sat.sgp4_array(jd_stream, np.zeros_like(jd_stream))
    if np.any(e_flag != 0) or not np.isfinite(r_req).all():
        return None
    az_c, el_c, sid, _st, _ct, _sa, _ca, _se, _ce = K.compute_obs(
        r_req, sta, jd_stream, lat, lon)

    dt = comp_cfg["sample_dt"]
    if mode == "clean":
        az_n, el_n = az_c % 360.0, el_c
        valid = np.ones(n_stream, dtype=bool)
        rfi = np.zeros(n_stream, dtype=bool)
    elif mode == "white":
        rng = _rng_for_pass_tagged(noise_cfg, tle_index, pass_index, tag=0x71271)
        az_n = (az_c + rng.normal(0.0, noise_cfg["az_sigma_deg"], az_c.shape)) % 360.0
        el_n = el_c + rng.normal(0.0, noise_cfg["el_sigma_deg"], el_c.shape)
        valid = np.isfinite(az_n) & np.isfinite(el_n)
        rfi = np.zeros(n_stream, dtype=bool)
    elif mode == "passive":
        pcfg = _normalize_passive_config(noise_cfg.get("passive") or {})
        if not pcfg["enabled"]:
            raise ValueError("build_denoiser_windows(mode='passive') требует observation_noise.passive.enabled=true")
        rng_p = _rng_for_pass_tagged(noise_cfg, tle_index, pass_index,
                                     tag=_PASSIVE_RNG_TAG)
        az_n, el_n, valid, pinfo = _apply_passive_noise(
            az_c, el_c, dt, rng_p,
            noise_cfg["az_sigma_deg"], noise_cfg["el_sigma_deg"], pcfg)
        rfi = pinfo["rfi_mask"]
    else:
        raise ValueError(f"unknown denoiser window mode={mode!r}")

    los_n = np.full((n_stream, 3), np.nan)
    los_n[valid] = _los_eci_from_az_el(az_n[valid], el_n[valid], lat, lon, sid[valid])
    los_c = _los_eci_from_az_el(az_c, el_c, lat, lon, sid)
    # Чистая скорость LOS: центральные разности по чистому стриму.
    dlos_c = np.gradient(los_c, dt, axis=0, edge_order=1)

    az_rad = np.deg2rad(az_n)
    el_rad = np.deg2rad(el_n)
    sino_n = np.stack([np.sin(az_rad), np.cos(az_rad),
                       np.sin(el_rad), np.cos(el_rad)], axis=-1)

    t_stream = (jd_stream - jd_stream[0]) * _SECONDS_PER_DAY
    n_obs = len(jd_obs)
    half = comp_cfg["window_sec"] / 2.0
    wmax = int(round(comp_cfg["window_sec"] / dt)) + 1

    win_tau = np.zeros((n_obs, wmax), dtype=np.float32)
    win_los = np.zeros((n_obs, wmax, 3), dtype=np.float32)
    win_azel = np.zeros((n_obs, wmax, 4), dtype=np.float32)
    win_mask = np.zeros((n_obs, wmax), dtype=bool)
    win_rfi = np.zeros((n_obs, wmax), dtype=bool)
    n_valid = np.zeros(n_obs, dtype=np.int32)
    n_full = np.zeros(n_obs, dtype=np.int32)
    tgt_los = np.zeros((n_obs, 3), dtype=np.float32)
    tgt_dlos = np.zeros((n_obs, 3), dtype=np.float32)
    tgt_azel = np.zeros((n_obs, 2), dtype=np.float32)
    mean_el = np.zeros(n_obs, dtype=np.float32)

    for k in range(n_obs):
        tk = (jd_obs[k] - jd_stream[0]) * _SECONDS_PER_DAY
        mask = _window_mask_for_anchor(t_stream, tk, half, comp_cfg, valid)
        idx = np.where(mask)[0]
        n_full[k] = len(idx)
        if len(idx) == 0:
            continue
        # длинные side-окна — Wmax ближайших к якорю
        if len(idx) > wmax:
            order = np.argsort(np.abs(t_stream[idx] - tk))[:wmax]
            idx = idx[np.sort(order)]
        m = len(idx)
        win_tau[k, :m] = (t_stream[idx] - tk).astype(np.float32)
        win_los[k, :m] = los_n[idx].astype(np.float32)
        win_azel[k, :m] = sino_n[idx].astype(np.float32)
        win_mask[k, :m] = True
        win_rfi[k, :m] = rfi[idx]
        n_valid[k] = m
        mean_el[k] = float(np.mean(el_c[idx]))

    # цели на якорях: ближайшее чистое значение (якорь может не совпадать со стримом)
    for k in range(n_obs):
        tk = (jd_obs[k] - jd_stream[0]) * _SECONDS_PER_DAY
        j = int(np.argmin(np.abs(t_stream - tk)))
        tgt_los[k] = los_c[j].astype(np.float32)
        tgt_dlos[k] = dlos_c[j].astype(np.float32)
        tgt_azel[k] = np.array([az_c[j], el_c[j]], dtype=np.float32)

    return {
        "tle_index": np.int32(tle_index), "pass_index": np.int32(pass_index),
        "dur_s": np.float32(dur_s),
        "win_tau": win_tau, "win_los": win_los, "win_azel": win_azel,
        "win_mask": win_mask, "win_rfi": win_rfi,
        "n_valid": n_valid, "n_full": n_full,
        "tgt_los": tgt_los, "tgt_dlos": tgt_dlos, "tgt_azel": tgt_azel,
        "mean_el": mean_el,
    }


def _required_derivative_times(jd_obs, t_rise, t_set, derivative_dt_sec):
    """Return unique local derivative times and finite-difference stencils."""
    if derivative_dt_sec <= 0:
        raise ValueError("observation_noise.derivative_dt_sec must be positive")

    dt_days = derivative_dt_sec / _SECONDS_PER_DAY
    all_times = list(np.asarray(jd_obs, dtype=np.float64))
    fd1_pairs = []
    fd2_triples = []

    for t in np.asarray(jd_obs, dtype=np.float64):
        has_prev = (t - dt_days) >= (t_rise - _DERIVATIVE_EDGE_EPS_DAYS)
        has_next = (t + dt_days) <= (t_set + _DERIVATIVE_EDGE_EPS_DAYS)
        has_prev2 = (t - 2.0 * dt_days) >= (t_rise - _DERIVATIVE_EDGE_EPS_DAYS)
        has_next2 = (t + 2.0 * dt_days) <= (t_set + _DERIVATIVE_EDGE_EPS_DAYS)

        if has_next:
            fd1_pairs.append((t, t + dt_days))
            all_times.append(t + dt_days)
        elif has_prev:
            fd1_pairs.append((t - dt_days, t))
            all_times.append(t - dt_days)
        else:
            raise ValueError("Pass is too short for first derivative stencil")

        if has_prev and has_next:
            fd2_triples.append((t - dt_days, t, t + dt_days))
            all_times.extend((t - dt_days, t + dt_days))
        elif has_next2:
            fd2_triples.append((t, t + dt_days, t + 2.0 * dt_days))
            all_times.extend((t + dt_days, t + 2.0 * dt_days))
        elif has_prev2:
            fd2_triples.append((t - 2.0 * dt_days, t - dt_days, t))
            all_times.extend((t - dt_days, t - 2.0 * dt_days))
        else:
            raise ValueError("Pass is too short for second derivative stencil")

    unique_times = np.unique(np.asarray(all_times, dtype=np.float64))
    return unique_times, fd1_pairs, fd2_triples


def _index_by_time(unique_times):
    return {float(t): i for i, t in enumerate(unique_times)}


def _local_derivatives_from_angles(unique_times, az_deg, el_deg,
                                   fd1_pairs, fd2_triples,
                                   derivative_dt_sec):
    """Finite differences from noisy angle samples on a local dt grid."""
    idx = _index_by_time(unique_times)
    n = len(fd1_pairs)
    d_az = np.empty(n, dtype=np.float64)
    d_el = np.empty(n, dtype=np.float64)
    d2_az = np.empty(n, dtype=np.float64)
    d2_el = np.empty(n, dtype=np.float64)

    for i, (ta, tb) in enumerate(fd1_pairs):
        ia = idx[float(ta)]
        ib = idx[float(tb)]
        dt_ab = (tb - ta) * _SECONDS_PER_DAY
        d_az[i] = _signed_angle_delta_deg(az_deg[ib], az_deg[ia]) / dt_ab
        d_el[i] = (el_deg[ib] - el_deg[ia]) / dt_ab

    for i, (ta, tb, tc) in enumerate(fd2_triples):
        ia = idx[float(ta)]
        ib = idx[float(tb)]
        ic = idx[float(tc)]
        dt_ab = (tb - ta) * _SECONDS_PER_DAY
        dt_bc = (tc - tb) * _SECONDS_PER_DAY
        az_step_1 = _signed_angle_delta_deg(az_deg[ib], az_deg[ia])
        az_step_2 = _signed_angle_delta_deg(az_deg[ic], az_deg[ib])
        az_slope_1 = az_step_1 / dt_ab
        az_slope_2 = az_step_2 / dt_bc
        el_slope_1 = (el_deg[ib] - el_deg[ia]) / dt_ab
        el_slope_2 = (el_deg[ic] - el_deg[ib]) / dt_bc
        d2_az[i] = 2.0 * (az_slope_2 - az_slope_1) / (dt_ab + dt_bc)
        d2_el[i] = 2.0 * (el_slope_2 - el_slope_1) / (dt_ab + dt_bc)

    return d_az, d_el, d2_az, d2_el


def _noisy_observation_features(sat, jd_obs, t_rise, t_set,
                                sta, lat, lon,
                                noise_cfg, tle_index, pass_index):
    """Build Az/El features and local derivatives from noisy observations."""
    unique_jd, fd1_pairs, fd2_triples = _required_derivative_times(
        jd_obs, t_rise, t_set, noise_cfg["derivative_dt_sec"]
    )
    e, r_req, _ = sat.sgp4_array(unique_jd, np.zeros_like(unique_jd))
    if np.any(e != 0) or not np.isfinite(r_req).all():
        return None

    (az_clean, el_clean, sid_sec, sin_time, cos_time,
     _sin_Az, _cos_Az, _sin_El, _cos_El) = K.compute_obs(
        r_req, sta, unique_jd, lat, lon)

    if noise_cfg["enabled"]:
        if noise_cfg["distribution"] != "gaussian":
            raise ValueError(
                f"Unsupported observation_noise.distribution={noise_cfg['distribution']!r}"
            )
        rng = _rng_for_pass(noise_cfg, tle_index, pass_index)
        az_obs = (az_clean + rng.normal(0.0, noise_cfg["az_sigma_deg"], az_clean.shape)) % 360.0
        el_obs = el_clean + rng.normal(0.0, noise_cfg["el_sigma_deg"], el_clean.shape)
    else:
        az_obs = az_clean
        el_obs = el_clean

    d_az, d_el, d2_az, d2_el = _local_derivatives_from_angles(
        unique_jd, az_obs, el_obs, fd1_pairs, fd2_triples,
        noise_cfg["derivative_dt_sec"],
    )

    idx = _index_by_time(unique_jd)
    obs_idx = np.asarray([idx[float(t)] for t in jd_obs], dtype=np.int64)
    az0 = az_obs[obs_idx]
    el0 = el_obs[obs_idx]
    az_rad = np.deg2rad(az0)
    el_rad = np.deg2rad(el0)
    return {
        "sin_time": sin_time[obs_idx],
        "cos_time": cos_time[obs_idx],
        "sidereal_seconds": sid_sec[obs_idx],
        "clean_Az_deg": az_clean[obs_idx],
        "clean_El_deg": el_clean[obs_idx],
        "clean_sin_Az": _sin_Az[obs_idx],
        "clean_cos_Az": _cos_Az[obs_idx],
        "clean_sin_El": _sin_El[obs_idx],
        "clean_cos_El": _cos_El[obs_idx],
        "sin_Az": np.sin(az_rad),
        "cos_Az": np.cos(az_rad),
        "sin_El": np.sin(el_rad),
        "cos_El": np.cos(el_rad),
        "d_az_dt": d_az,
        "d_el_dt": d_el,
        "d2_az_dt2": d2_az,
        "d2_el_dt2": d2_el,
    }


def _fill_fwd_block(rf, vf, n_obs):
    """Создать F-order (n_obs, 42) блок forward-таргетов. Колонки contiguous."""
    fwd_flat = np.empty(_N_FWD)
    o = 0
    for gi in range(_N_GROUPS):
        fwd_flat[o:o+3] = rf[gi]; o += 3
        fwd_flat[o:o+3] = vf[gi]; o += 3
    fwd = np.empty((n_obs, _N_FWD), dtype=np.float64, order='F')
    fwd[:] = fwd_flat
    return fwd


def build_all_pass_rows(sat, tle_index, found_passes, n_obs,
                        sta_ecef, lat_deg, lon_deg,
                        observation_noise=None, track_compression=None):
    """Построить строки для всех проходов спутника за раз."""
    if n_obs < 3:
        raise ValueError(f"n_obs must be >= 3, got {n_obs}")
    valid = [(r, s) for r, _, s, _ in found_passes
             if r is not None and s is not None and s > r]
    if not valid:
        return []

    noise_cfg = _normalize_noise_config(observation_noise)
    comp_cfg = _normalize_compression_config(track_compression)

    n_pass = len(valid)
    lat = math.radians(lat_deg)
    lon = math.radians(lon_deg)
    sta = np.ascontiguousarray(sta_ecef, dtype=np.float64)

    jd_all = np.empty(n_pass * n_obs, dtype=np.float64)
    n_fwd = _N_GROUPS
    jd_fwd = np.empty(n_pass * n_fwd, dtype=np.float64)

    for pi, (t_rise, t_set) in enumerate(valid):
        off = pi * n_obs
        step = (t_set - t_rise) / (n_obs - 1)
        jd_all[off:off + n_obs] = t_rise + np.arange(n_obs, dtype=np.float64) * step
        t0 = jd_all[off]
        off_f = pi * n_fwd
        jd_fwd[off_f:off_f + n_fwd] = t0 + FWD_SECONDS / 86400.0

    fr = np.zeros_like(jd_all)
    e_obs, r_all, v_all = sat.sgp4_array(jd_all, fr)
    if np.any(e_obs != 0):
        return _build_passes_fallback(
            sat, tle_index, valid, n_obs, sta, lat_deg, lon_deg,
            observation_noise=observation_noise,
            track_compression=track_compression,
        )

    fr_f = np.zeros_like(jd_fwd)
    e_fwd, rf_all, vf_all = sat.sgp4_array(jd_fwd, fr_f)
    if np.any(e_fwd != 0):
        return _build_passes_fallback(
            sat, tle_index, valid, n_obs, sta, lat_deg, lon_deg,
            observation_noise=observation_noise,
            track_compression=track_compression,
        )

    if not noise_cfg["enabled"]:
        r_2d = r_all.reshape(n_pass * n_obs, 3)
        (az_deg, el_deg, sid_sec, sin_time, cos_time,
         sin_Az_all, cos_Az_all, sin_El_all, cos_El_all) = K.compute_obs(
            r_2d, sta, jd_all, lat, lon)

    results = []
    for pi in range(n_pass):
        sl = slice(pi * n_obs, (pi + 1) * n_obs)
        _r = r_all[sl]; _v = v_all[sl]

        if noise_cfg["enabled"]:
            obs = _noisy_observation_features(
                sat, jd_all[sl], valid[pi][0], valid[pi][1],
                sta, lat, lon, noise_cfg, tle_index, pi,
            )
            if obs is None:
                continue
            d_az = obs["d_az_dt"]; d_el = obs["d_el_dt"]
            d2_az = obs["d2_az_dt2"]; d2_el = obs["d2_el_dt2"]
            clean_az = obs["clean_Az_deg"]; clean_el = obs["clean_El_deg"]
            clean_sin_az = obs["clean_sin_Az"]; clean_cos_az = obs["clean_cos_Az"]
            clean_sin_el = obs["clean_sin_El"]; clean_cos_el = obs["clean_cos_El"]
            sid_for_aux = obs["sidereal_seconds"]
        else:
            _az = az_deg[sl]; _el = el_deg[sl]
            h = (jd_all[pi * n_obs + 1] - jd_all[pi * n_obs]) * _SECONDS_PER_DAY / 60.0
            d_az = _grad1_unwrap_deg(_az, h)
            d_el = _grad1(_el, h)
            d2_az = _grad2_unwrap_deg(_az, h)
            d2_el = _grad2(_el, h)
            clean_az = _az; clean_el = _el
            clean_sin_az = sin_Az_all[sl]; clean_cos_az = cos_Az_all[sl]
            clean_sin_el = sin_El_all[sl]; clean_cos_el = cos_El_all[sl]
            sid_for_aux = sid_sec[sl]

        off_f = pi * n_fwd
        rf = rf_all[off_f:off_f + n_fwd]
        vf = vf_all[off_f:off_f + n_fwd]
        fwd = _fill_fwd_block(rf, vf, n_obs)

        cols = {}
        cols["tle_index"] = np.full(n_obs, tle_index, dtype=np.int64)
        cols["pass_index"] = np.full(n_obs, pi, dtype=np.int64)
        if noise_cfg["enabled"]:
            cols["sin_time"] = obs["sin_time"]; cols["cos_time"] = obs["cos_time"]
            cols["sidereal_seconds"] = obs["sidereal_seconds"]
            cols["sin_Az"] = obs["sin_Az"]; cols["cos_Az"] = obs["cos_Az"]
            cols["sin_El"] = obs["sin_El"]; cols["cos_El"] = obs["cos_El"]
        else:
            cols["sin_time"] = sin_time[sl]; cols["cos_time"] = cos_time[sl]
            cols["sidereal_seconds"] = sid_sec[sl]
            cols["sin_Az"] = sin_Az_all[sl]; cols["cos_Az"] = cos_Az_all[sl]
            cols["sin_El"] = sin_El_all[sl]; cols["cos_El"] = cos_El_all[sl]
        cols["clean_Az_deg"] = clean_az; cols["clean_El_deg"] = clean_el
        cols["clean_sin_Az"] = clean_sin_az; cols["clean_cos_Az"] = clean_cos_az
        cols["clean_sin_El"] = clean_sin_el; cols["clean_cos_El"] = clean_cos_el
        cols["d_az_dt"] = d_az; cols["d_el_dt"] = d_el
        cols["sin_d_az_dt"] = np.sin(d_az); cols["cos_d_az_dt"] = np.cos(d_az)
        cols["sin_d_el_dt"] = np.sin(d_el); cols["cos_d_el_dt"] = np.cos(d_el)
        cols["d2_az_dt2"] = d2_az; cols["d2_el_dt2"] = d2_el
        cols["sin_d2_az_dt2"] = np.sin(d2_az); cols["cos_d2_az_dt2"] = np.cos(d2_az)
        cols["sin_d2_el_dt2"] = np.sin(d2_el); cols["cos_d2_el_dt2"] = np.cos(d2_el)
        cols["x_km"] = _r[:, 0]; cols["y_km"] = _r[:, 1]; cols["z_km"] = _r[:, 2]
        cols["vx_km_s"] = _v[:, 0]; cols["vy_km_s"] = _v[:, 1]; cols["vz_km_s"] = _v[:, 2]
        obs_dt, obs_los, obs_sta = _observed_arc_aux_geometry(
            jd_all[sl], _r, sta, sid_for_aux)
        cols["obs_dt_sec"] = obs_dt
        cols["obs_los_x"] = obs_los[:, 0]; cols["obs_los_y"] = obs_los[:, 1]; cols["obs_los_z"] = obs_los[:, 2]
        cols["obs_sta_x_km"] = obs_sta[:, 0]; cols["obs_sta_y_km"] = obs_sta[:, 1]; cols["obs_sta_z_km"] = obs_sta[:, 2]
        if comp_cfg["enabled"] and noise_cfg["enabled"]:
            fitf = _fitted_track_features(
                sat, jd_all[sl], valid[pi][0], valid[pi][1],
                sta, lat, lon, noise_cfg, comp_cfg, tle_index, pi)
            if fitf is None:
                continue
            cols.update(fitf)
        else:
            _fill_fitted_nan(cols, n_obs, extra_fitted_columns(comp_cfg))
        for ci, name in enumerate(FWD_COL_NAMES):
            cols[name] = fwd[:, ci]

        results.append(cols)

    return results


def _build_passes_fallback(sat, tle_index, valid_passes, n_obs,
                           sta, lat_deg, lon_deg,
                           observation_noise=None, track_compression=None):
    results = []
    for pi, (t_rise, t_set) in enumerate(valid_passes):
        rows = build_pass_rows(sat, tle_index, pi, t_rise, t_set, n_obs,
                               sta, lat_deg, lon_deg,
                               observation_noise=observation_noise,
                               track_compression=track_compression)
        if rows is not None:
            results.append(rows)
    return results


def build_pass_rows(sat, tle_index, pass_index, t_rise, t_set, n_obs,
                    sta_ecef, lat_deg, lon_deg,
                    observation_noise=None, track_compression=None):
    """Собрать n_obs строк одного прохода (fallback / одиночный вызов)."""
    if t_rise is None or t_set is None or t_set <= t_rise:
        return None
    if n_obs < 3:
        raise ValueError(f"n_obs must be >= 3, got {n_obs}")

    noise_cfg = _normalize_noise_config(observation_noise)
    comp_cfg = _normalize_compression_config(track_compression)

    step = (t_set - t_rise) / (n_obs - 1)
    jd_obs = t_rise + np.arange(n_obs, dtype=np.float64) * step
    fr = np.zeros_like(jd_obs)
    e, r, v = sat.sgp4_array(jd_obs, fr)
    if np.any(e != 0) or not (np.isfinite(r).all() and np.isfinite(v).all()):
        return None

    n = n_obs
    lat = math.radians(lat_deg)
    lon = math.radians(lon_deg)
    sta = np.ascontiguousarray(sta_ecef, dtype=np.float64)

    if noise_cfg["enabled"]:
        obs = _noisy_observation_features(
            sat, jd_obs, t_rise, t_set, sta, lat, lon,
            noise_cfg, tle_index, pass_index,
        )
        if obs is None:
            return None
        d_az = obs["d_az_dt"]; d_el = obs["d_el_dt"]
        d2_az = obs["d2_az_dt2"]; d2_el = obs["d2_el_dt2"]
        clean_az = obs["clean_Az_deg"]; clean_el = obs["clean_El_deg"]
        clean_sin_az = obs["clean_sin_Az"]; clean_cos_az = obs["clean_cos_Az"]
        clean_sin_el = obs["clean_sin_El"]; clean_cos_el = obs["clean_cos_El"]
        sid_for_aux = obs["sidereal_seconds"]
    else:
        (az_deg, el_deg, sid_sec, sin_time, cos_time,
         sin_Az, cos_Az, sin_El, cos_El) = K.compute_obs(r, sta, jd_obs, lat, lon)

        h = step * _SECONDS_PER_DAY / 60.0
        d_az = _grad1_unwrap_deg(az_deg, h)
        d_el = _grad1(el_deg, h)
        d2_az = _grad2_unwrap_deg(az_deg, h)
        d2_el = _grad2(el_deg, h)
        clean_az = az_deg; clean_el = el_deg
        clean_sin_az = sin_Az; clean_cos_az = cos_Az
        clean_sin_el = sin_El; clean_cos_el = cos_El
        sid_for_aux = sid_sec

    jd_fwd = jd_obs[0] + FWD_SECONDS / 86400.0
    ef, rf, vf = sat.sgp4_array(jd_fwd, np.zeros_like(jd_fwd))
    if np.any(ef != 0) or not (np.isfinite(rf).all() and np.isfinite(vf).all()):
        return None

    fwd = _fill_fwd_block(rf, vf, n)

    cols = {}
    cols["tle_index"] = np.full(n, tle_index, dtype=np.int64)
    cols["pass_index"] = np.full(n, pass_index, dtype=np.int64)
    if noise_cfg["enabled"]:
        cols["sin_time"] = obs["sin_time"]; cols["cos_time"] = obs["cos_time"]
        cols["sidereal_seconds"] = obs["sidereal_seconds"]
        cols["sin_Az"] = obs["sin_Az"]; cols["cos_Az"] = obs["cos_Az"]
        cols["sin_El"] = obs["sin_El"]; cols["cos_El"] = obs["cos_El"]
    else:
        cols["sin_time"] = sin_time; cols["cos_time"] = cos_time
        cols["sidereal_seconds"] = sid_sec
        cols["sin_Az"] = sin_Az; cols["cos_Az"] = cos_Az
        cols["sin_El"] = sin_El; cols["cos_El"] = cos_El
    cols["clean_Az_deg"] = clean_az; cols["clean_El_deg"] = clean_el
    cols["clean_sin_Az"] = clean_sin_az; cols["clean_cos_Az"] = clean_cos_az
    cols["clean_sin_El"] = clean_sin_el; cols["clean_cos_El"] = clean_cos_el
    cols["d_az_dt"] = d_az; cols["d_el_dt"] = d_el
    cols["sin_d_az_dt"] = np.sin(d_az); cols["cos_d_az_dt"] = np.cos(d_az)
    cols["sin_d_el_dt"] = np.sin(d_el); cols["cos_d_el_dt"] = np.cos(d_el)
    cols["d2_az_dt2"] = d2_az; cols["d2_el_dt2"] = d2_el
    cols["sin_d2_az_dt2"] = np.sin(d2_az); cols["cos_d2_az_dt2"] = np.cos(d2_az)
    cols["sin_d2_el_dt2"] = np.sin(d2_el); cols["cos_d2_el_dt2"] = np.cos(d2_el)
    cols["x_km"] = r[:, 0]; cols["y_km"] = r[:, 1]; cols["z_km"] = r[:, 2]
    cols["vx_km_s"] = v[:, 0]; cols["vy_km_s"] = v[:, 1]; cols["vz_km_s"] = v[:, 2]
    obs_dt, obs_los, obs_sta = _observed_arc_aux_geometry(
        jd_obs, r, sta, sid_for_aux)
    cols["obs_dt_sec"] = obs_dt
    cols["obs_los_x"] = obs_los[:, 0]; cols["obs_los_y"] = obs_los[:, 1]; cols["obs_los_z"] = obs_los[:, 2]
    cols["obs_sta_x_km"] = obs_sta[:, 0]; cols["obs_sta_y_km"] = obs_sta[:, 1]; cols["obs_sta_z_km"] = obs_sta[:, 2]
    if comp_cfg["enabled"] and noise_cfg["enabled"]:
        fitf = _fitted_track_features(
            sat, jd_obs, t_rise, t_set,
            sta, lat, lon, noise_cfg, comp_cfg, tle_index, pass_index)
        if fitf is None:
            return None
        cols.update(fitf)
    else:
        _fill_fitted_nan(cols, n_obs, extra_fitted_columns(comp_cfg))
    for ci, name in enumerate(FWD_COL_NAMES):
        cols[name] = fwd[:, ci]

    return cols


def col_dtypes():
    dt = {}
    for c in COLUMN_NAMES:
        dt[c] = "int64" if c in ("tle_index", "pass_index") else "float64"
    return dt
