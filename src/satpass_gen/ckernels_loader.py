"""ctypes-обёртка над ckernels.dll.

Предоставляет:
- Старые функции (gmst, azel, sidereal_phase, compute_obs, alt_only и т.д.)
- Новый батч-генератор (generate_batch, batch_free)
- SamplerCfg, BatchResult, PassResult

Если DLL отсутствует или не грузится — поднимает RuntimeError.
"""
from __future__ import annotations

import ctypes
import os
import shutil
import sys

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))


def _resolve_dll_path() -> str:
    """Найти ckernels.dll: $CKERNELS_DLL_PATH → каталог пакета → корень репозитория.

    Корень репозитория нужен, потому что build_dll.ps1 исторически писал DLL
    туда; после установки wheel DLL лежит только в пакете.
    """
    env = os.environ.get("CKERNELS_DLL_PATH")
    candidates: list[str] = []
    if env:
        candidates.append(env if os.path.isabs(env) else os.path.join(_HERE, env))
    candidates.append(os.path.join(_HERE, "ckernels.dll"))
    # src/satpass_gen -> корень репозитория (два уровня вверх от каталога пакета)
    candidates.append(
        os.path.join(os.path.dirname(os.path.dirname(_HERE)), "ckernels.dll")
    )
    for cand in candidates:
        if os.path.exists(cand):
            return cand
    return candidates[-2] if len(candidates) > 1 else candidates[0]


_DLL_PATH = _resolve_dll_path()

_c_double_p = ctypes.POINTER(ctypes.c_double)
_c_int_p = ctypes.POINTER(ctypes.c_int)
_c_void_p = ctypes.c_void_p
_c_int = ctypes.c_int
_c_uint64 = ctypes.c_uint64
_c_double = ctypes.c_double

# Константы из generator.h
N_OBS = int(os.environ.get("CKERNELS_N_OBS", "60"))
N_COLS = 90
N_FORWARD = 7
ABI_VERSION = 2
SCHEMA_VERSION = 2

DERIVATIVE_FINITE_DIFFERENCE = 0
DERIVATIVE_QUADRATIC_FIT = 1
DERIVATIVE_ANCHOR_GRID = 2


class Sample6D(ctypes.Structure):
    _fields_ = [
        ("az_rad", ctypes.c_double),
        ("el_rad", ctypes.c_double),
        ("rho_km", ctypes.c_double),
        ("rho_dot_km_s", ctypes.c_double),
        ("omega_rad_s", ctypes.c_double),
        ("psi_rad", ctypes.c_double),
        ("gmst_rad", ctypes.c_double),
    ]


class SamplerCfg(ctypes.Structure):
    _fields_ = [
        ("az_min_rad", ctypes.c_double),
        ("az_max_rad", ctypes.c_double),
        ("el_min_rad", ctypes.c_double),
        ("el_max_rad", ctypes.c_double),
        ("rho_min_km", ctypes.c_double),
        ("rho_max_km", ctypes.c_double),
        ("rho_dot_max_km_s", ctypes.c_double),
        ("omega_min_rad_s", ctypes.c_double),
        ("omega_max_rad_s", ctypes.c_double),
        ("psi_min_rad", ctypes.c_double),
        ("psi_max_rad", ctypes.c_double),
        ("v_trans_min_km_s", ctypes.c_double),
        ("v_trans_max_km_s", ctypes.c_double),
    ]


class GeneratorCfg(ctypes.Structure):
    _fields_ = [
        ("master_seed", ctypes.c_uint64),
        ("start_sample_id", ctypes.c_int64),
        ("station_lat_deg", ctypes.c_double),
        ("station_lon_deg", ctypes.c_double),
        ("station_alt_km", ctypes.c_double),
        ("el_min_deg", ctypes.c_double),
        ("max_scan_s", ctypes.c_double),
        ("scan_step_s", ctypes.c_double),
        ("max_arc_s", ctypes.c_double),
        ("raw_cadence_s", ctypes.c_double),
        ("fit_window_s", ctypes.c_double),
        ("bias_sigma_deg", ctypes.c_double),
        ("ou_sigma_deg", ctypes.c_double),
        ("ou_tau_s", ctypes.c_double),
        ("white_sigma_deg", ctypes.c_double),
        ("derivative_method", ctypes.c_int),
        ("noise_enabled", ctypes.c_int),
    ]


class PassResult(ctypes.Structure):
    _fields_ = [
        ("valid", ctypes.c_int),
        ("status", ctypes.c_int),
        ("arc_type", ctypes.c_int),
        ("reserved", ctypes.c_int),
        ("tle_index", ctypes.c_int64),
        ("arc_start_s", ctypes.c_double),
        ("arc_end_s", ctypes.c_double),
        ("sample", Sample6D),
        ("rows", ctypes.c_double * (N_OBS * N_COLS)),
    ]


class BatchResult(ctypes.Structure):
    _fields_ = [
        ("n_total", ctypes.c_int),
        ("n_valid", ctypes.c_int),
        ("results", ctypes.POINTER(PassResult)),
    ]


def _load():
    if not os.path.exists(_DLL_PATH):
        raise RuntimeError(
            f"ckernels.dll not found: {_DLL_PATH}. "
            "Build: powershell -ExecutionPolicy Bypass -File build_dll.ps1"
        )
    # Add DLL search directories for the OpenMP runtime (libgomp-1.dll).
    # Priority: bundled copies next to ckernels.dll (package/root), then
    # $CKERNELS_MSYS2_BIN, known MSYS2 locations, then the directory of
    # whatever gcc is on PATH (GitHub Windows runners put MSYS2 there,
    # which is neither C:\tools\... nor C:\msys64\... by default).
    if sys.platform == "win32":
        _dirs: list[str] = [_HERE, os.path.dirname(os.path.dirname(_HERE))]
        _env_bin = os.environ.get("CKERNELS_MSYS2_BIN")
        if _env_bin:
            _dirs.append(_env_bin)
        _dirs += [
            r"C:\tools\msys64\ucrt64\bin",
            r"C:\msys64\ucrt64\bin",
            r"C:\msys64\mingw64\bin",
        ]
        _gcc = shutil.which("gcc") or shutil.which("gcc.exe")
        if _gcc:
            _dirs.append(os.path.dirname(_gcc))
        for _d in _dirs:
            if _d and os.path.isdir(_d):
                os.add_dll_directory(_d)
    lib = ctypes.CDLL(_DLL_PATH)

    # --- Old kernels.c functions ---
    lib.gmst1982.argtypes = [_c_double_p, _c_int, _c_double_p]
    lib.gmst1982.restype = None

    lib.azel_teme.argtypes = [
        _c_double_p, _c_double_p, _c_double_p, _c_double, _c_double,
        _c_int, _c_double_p, _c_double_p,
    ]
    lib.azel_teme.restype = None

    lib.sidereal_phase.argtypes = [_c_double_p, _c_int, _c_double_p, _c_double_p, _c_double_p]
    lib.sidereal_phase.restype = None

    lib.compute_obs.argtypes = [
        _c_double_p, _c_double_p, _c_double_p, _c_double, _c_double,
        _c_int,
        _c_double_p, _c_double_p, _c_double_p, _c_double_p, _c_double_p,
        _c_double_p, _c_double_p, _c_double_p, _c_double_p,
    ]
    lib.compute_obs.restype = None

    lib.alt_only.argtypes = [
        _c_double_p, _c_double_p, _c_double_p, _c_double, _c_double,
        _c_int, _c_double_p,
    ]
    lib.alt_only.restype = None

    lib.find_brackets.argtypes = [_c_double_p, _c_int, _c_int_p, _c_int_p]
    lib.find_brackets.restype = _c_int

    lib.find_threshold_crossings.argtypes = [_c_double_p, _c_int, _c_double, _c_int_p]
    lib.find_threshold_crossings.restype = _c_int

    lib.identify_maxima.argtypes = [_c_double_p, _c_double_p, _c_int, _c_double_p, _c_double_p]
    lib.identify_maxima.restype = _c_int

    lib.remove_adj_dup.argtypes = [_c_int_p, _c_int, _c_int_p]
    lib.remove_adj_dup.restype = _c_int

    # --- rng.c ---
    lib.rng_seed.argtypes = [ctypes.POINTER(RngState), _c_uint64]
    lib.rng_seed.restype = None

    lib.rng_uniform.argtypes = [ctypes.POINTER(RngState)]
    lib.rng_uniform.restype = _c_double

    # --- sampler.c ---
    lib.sampler_generate.argtypes = [
        ctypes.POINTER(Sample6D), _c_int, ctypes.POINTER(SamplerCfg), _c_uint64,
    ]
    lib.sampler_generate.restype = None

    # --- propagator.c ---
    lib.propagate_j2.argtypes = [_c_double_p, _c_double_p, _c_double,
                                  _c_double_p, _c_double_p]
    lib.propagate_j2.restype = None

    # --- state_builder.c ---
    lib.build_state_topocentric.argtypes = [
        _c_double, _c_double, _c_double, _c_double, _c_double, _c_double,
        _c_double_p, _c_double_p, _c_double, ctypes.POINTER(StationCfg),
        _c_double_p, _c_double_p,
    ]
    lib.build_state_topocentric.restype = None

    # --- generator.c ---
    lib.generator_abi_version.argtypes = []
    lib.generator_abi_version.restype = _c_int
    lib.generator_schema_version.argtypes = []
    lib.generator_schema_version.restype = _c_int
    lib.generator_n_obs.argtypes = []
    lib.generator_n_obs.restype = _c_int
    lib.generator_default_config.argtypes = [ctypes.POINTER(GeneratorCfg)]
    lib.generator_default_config.restype = None
    lib.generator_fit_quadratic.argtypes = [
        _c_double_p, _c_double_p, _c_int, _c_double, _c_double_p,
    ]
    lib.generator_fit_quadratic.restype = _c_int
    lib.generate_batch_v2.argtypes = [
        ctypes.POINTER(BatchResult), _c_int,
        ctypes.POINTER(SamplerCfg), ctypes.POINTER(GeneratorCfg),
    ]
    lib.generate_batch_v2.restype = None
    lib.generate_batch.argtypes = [
        ctypes.POINTER(BatchResult), _c_int,
        ctypes.POINTER(SamplerCfg), _c_uint64,
        _c_double, _c_double, _c_double,
    ]
    lib.generate_batch.restype = None

    lib.batch_free.argtypes = [ctypes.POINTER(BatchResult)]
    lib.batch_free.restype = None

    if lib.generator_abi_version() != ABI_VERSION:
        raise RuntimeError("ckernels.dll ABI version does not match Python wrapper")
    if lib.generator_schema_version() != SCHEMA_VERSION:
        raise RuntimeError("ckernels.dll schema version does not match Python wrapper")
    if lib.generator_n_obs() != N_OBS:
        raise RuntimeError(
            f"ckernels.dll observation count {lib.generator_n_obs()} does not match "
            f"Python wrapper CKERNELS_N_OBS={N_OBS}"
        )

    return lib


class StationCfg(ctypes.Structure):
    _fields_ = [
        ("lat_deg", ctypes.c_double),
        ("lon_deg", ctypes.c_double),
        ("alt_km", ctypes.c_double),
        ("lat_rad", ctypes.c_double),
        ("lon_rad", ctypes.c_double),
        ("ecef", ctypes.c_double * 3),
    ]


class RngState(ctypes.Structure):
    _fields_ = [("s", ctypes.c_uint64 * 2)]


_LIB = None


def _lib():
    global _LIB
    if _LIB is None:
        _LIB = _load()
    return _LIB


def _as_cdouble(arr) -> np.ndarray:
    # atleast_1d: скалярный JD/угол тоже становится валидным входом длины 1.
    return np.atleast_1d(np.ascontiguousarray(arr, dtype=np.float64))


# ========== Old functions (compatibility) ==========

def gmst(jd) -> np.ndarray:
    """GMST angle (rad) for array of julian dates."""
    jd = _as_cdouble(jd)
    out = np.empty(jd.shape[0], dtype=np.float64)
    _lib().gmst1982(jd.ctypes.data_as(_c_double_p), jd.shape[0],
                    out.ctypes.data_as(_c_double_p))
    return out


def azel(sat_xyz, sta_ecef, gmst_arr, lat_rad: float, lon_rad: float) -> tuple[np.ndarray, np.ndarray]:
    """Azimuth (0..360) and elevation (deg) of TEME satellite over ECEF station."""
    sat = _as_cdouble(sat_xyz).reshape(-1, 3)
    sta = _as_cdouble(sta_ecef).reshape(3)
    g = _as_cdouble(gmst_arr)
    n = sat.shape[0]
    az = np.empty(n, dtype=np.float64)
    el = np.empty(n, dtype=np.float64)
    _lib().azel_teme(
        sat.ctypes.data_as(_c_double_p), sta.ctypes.data_as(_c_double_p),
        g.ctypes.data_as(_c_double_p), lat_rad, lon_rad, n,
        az.ctypes.data_as(_c_double_p), el.ctypes.data_as(_c_double_p),
    )
    return az, el


def sidereal_phase(gmst_arr) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """(sidereal_seconds, sin_time, cos_time) from GMST angle array (rad)."""
    g = _as_cdouble(gmst_arr)
    n = g.shape[0]
    sid = np.empty(n, dtype=np.float64)
    st = np.empty(n, dtype=np.float64)
    ct = np.empty(n, dtype=np.float64)
    _lib().sidereal_phase(g.ctypes.data_as(_c_double_p), n,
                          sid.ctypes.data_as(_c_double_p),
                          st.ctypes.data_as(_c_double_p),
                          ct.ctypes.data_as(_c_double_p))
    return sid, st, ct


def compute_obs(sat_xyz, sta_ecef, jd, lat_rad: float, lon_rad: float):
    """Combined gmst+azel+sidereal+sin/cos in one ctypes call."""
    sat = _as_cdouble(sat_xyz).reshape(-1, 3)
    sta = _as_cdouble(sta_ecef).reshape(3)
    j = _as_cdouble(jd)
    n = sat.shape[0]
    az = np.empty(n, dtype=np.float64)
    el = np.empty(n, dtype=np.float64)
    sid = np.empty(n, dtype=np.float64)
    st = np.empty(n, dtype=np.float64)
    ct = np.empty(n, dtype=np.float64)
    sa = np.empty(n, dtype=np.float64)
    ca = np.empty(n, dtype=np.float64)
    se = np.empty(n, dtype=np.float64)
    ce = np.empty(n, dtype=np.float64)
    _lib().compute_obs(
        sat.ctypes.data_as(_c_double_p), sta.ctypes.data_as(_c_double_p),
        j.ctypes.data_as(_c_double_p), lat_rad, lon_rad, n,
        az.ctypes.data_as(_c_double_p), el.ctypes.data_as(_c_double_p),
        sid.ctypes.data_as(_c_double_p), st.ctypes.data_as(_c_double_p),
        ct.ctypes.data_as(_c_double_p),
        sa.ctypes.data_as(_c_double_p), ca.ctypes.data_as(_c_double_p),
        se.ctypes.data_as(_c_double_p), ce.ctypes.data_as(_c_double_p),
    )
    return az, el, sid, st, ct, sa, ca, se, ce


def alt_only(sat_xyz, sta_ecef, jd, lat_rad: float, lon_rad: float) -> np.ndarray:
    """Elevation only (for pass search)."""
    sat = _as_cdouble(sat_xyz).reshape(-1, 3)
    sta = _as_cdouble(sta_ecef).reshape(3)
    j = _as_cdouble(jd)
    n = sat.shape[0]
    el = np.empty(n, dtype=np.float64)
    _lib().alt_only(
        sat.ctypes.data_as(_c_double_p), sta.ctypes.data_as(_c_double_p),
        j.ctypes.data_as(_c_double_p), lat_rad, lon_rad, n,
        el.ctypes.data_as(_c_double_p),
    )
    return el


def find_brackets(y: np.ndarray):
    """C-port of _choose_brackets. Returns (left, right) int arrays."""
    y = _as_cdouble(y)
    n = y.shape[0]
    left = np.empty(n, dtype=np.int32)
    right = np.empty(n, dtype=np.int32)
    count = _lib().find_brackets(
        y.ctypes.data_as(_c_double_p), n,
        left.ctypes.data_as(_c_int_p), right.ctypes.data_as(_c_int_p),
    )
    return left[:count], right[:count]


def find_threshold_crossings(y: np.ndarray, threshold: float):
    """C-port of np.flatnonzero(np.diff(y < threshold))."""
    y = _as_cdouble(y)
    n = y.shape[0]
    out = np.empty(n, dtype=np.int32)
    count = _lib().find_threshold_crossings(
        y.ctypes.data_as(_c_double_p), n, threshold,
        out.ctypes.data_as(_c_int_p),
    )
    return out[:count]


def identify_maxima(x: np.ndarray, y: np.ndarray):
    """C-port of _identify_maxima (strict peaks). Returns (peak_x, peak_y)."""
    x = _as_cdouble(x)
    y = _as_cdouble(y)
    n = x.shape[0]
    out_x = np.empty(n, dtype=np.float64)
    out_y = np.empty(n, dtype=np.float64)
    count = _lib().identify_maxima(
        x.ctypes.data_as(_c_double_p), y.ctypes.data_as(_c_double_p), n,
        out_x.ctypes.data_as(_c_double_p), out_y.ctypes.data_as(_c_double_p),
    )
    return out_x[:count], out_y[:count]


def remove_adj_dup(arr: np.ndarray):
    """C-port of _remove_adjacent_duplicates for int array."""
    arr = np.ascontiguousarray(arr, dtype=np.int32)
    n = arr.shape[0]
    out = np.empty(n, dtype=np.int32)
    count = _lib().remove_adj_dup(
        arr.ctypes.data_as(_c_int_p), n,
        out.ctypes.data_as(_c_int_p),
    )
    return out[:count]


# ========== New batch generator ==========

def make_sampler_cfg(
    az_min_rad: float = 0.0,
    az_max_rad: float = 2 * np.pi,
    el_min_rad: float = 0.0872665,  # ~5 deg
    el_max_rad: float = np.pi / 2,
    rho_min_km: float = 200.0,
    rho_max_km: float = 100000.0,
    rho_dot_max_km_s: float = 5.0,
    omega_min_rad_s: float = 1e-6,
    omega_max_rad_s: float = 0.1,
    psi_min_rad: float = 0.0,
    psi_max_rad: float = 2 * np.pi,
    v_trans_min_km_s: float = 0.5,
    v_trans_max_km_s: float = 10.0,
) -> SamplerCfg:
    """Create SamplerCfg with given parameters."""
    cfg = SamplerCfg()
    cfg.az_min_rad = az_min_rad
    cfg.az_max_rad = az_max_rad
    cfg.el_min_rad = el_min_rad
    cfg.el_max_rad = el_max_rad
    cfg.rho_min_km = rho_min_km
    cfg.rho_max_km = rho_max_km
    cfg.rho_dot_max_km_s = rho_dot_max_km_s
    cfg.omega_min_rad_s = omega_min_rad_s
    cfg.omega_max_rad_s = omega_max_rad_s
    cfg.psi_min_rad = psi_min_rad
    cfg.psi_max_rad = psi_max_rad
    cfg.v_trans_min_km_s = v_trans_min_km_s
    cfg.v_trans_max_km_s = v_trans_max_km_s
    return cfg


def make_generator_cfg(
    *,
    seed: int = 42,
    start_sample_id: int = 0,
    station_lat_deg: float = 55.7558,
    station_lon_deg: float = 37.6173,
    station_alt_km: float = 0.156,
    el_min_deg: float = 5.0,
    max_scan_s: float = 86400.0,
    scan_step_s: float = 60.0,
    max_arc_s: float = 3600.0,
    raw_cadence_s: float = 0.1,
    fit_window_s: float = 5.0,
    bias_sigma_deg: float = 0.35,
    ou_sigma_deg: float = 0.25,
    ou_tau_s: float = 2.0,
    white_sigma_deg: float = 0.25,
    derivative_method: int = DERIVATIVE_FINITE_DIFFERENCE,
    noise_enabled: bool = True,
) -> GeneratorCfg:
    cfg = GeneratorCfg()
    _lib().generator_default_config(ctypes.byref(cfg))
    cfg.master_seed = seed
    cfg.start_sample_id = start_sample_id
    cfg.station_lat_deg = station_lat_deg
    cfg.station_lon_deg = station_lon_deg
    cfg.station_alt_km = station_alt_km
    cfg.el_min_deg = el_min_deg
    cfg.max_scan_s = max_scan_s
    cfg.scan_step_s = scan_step_s
    cfg.max_arc_s = max_arc_s
    cfg.raw_cadence_s = raw_cadence_s
    cfg.fit_window_s = fit_window_s
    cfg.bias_sigma_deg = bias_sigma_deg
    cfg.ou_sigma_deg = ou_sigma_deg
    cfg.ou_tau_s = ou_tau_s
    cfg.white_sigma_deg = white_sigma_deg
    cfg.derivative_method = derivative_method
    cfg.noise_enabled = int(noise_enabled)
    return cfg


def generate(
    n_samples: int,
    seed: int = 42,
    el_min_deg: float = 5.0,
    max_scan_s: float = 86400.0,
    scan_step_s: float = 60.0,
    regime: int = 0,
    start_sample_id: int = 0,
    fit_window_s: float = 5.0,
    derivative_method: int = DERIVATIVE_FINITE_DIFFERENCE,
    noise_enabled: bool = True,
    return_metadata: bool = False,
) -> tuple[np.ndarray, int]:
    """Generate n_samples passes via C generator.

    Returns (row_data, n_valid), where
    row_data: np.ndarray [n_valid, N_OBS, N_COLS] float64
    n_valid: int -- number of valid passes.
    """
    del regime  # reserved for a future preset selector
    cfg = make_sampler_cfg()
    gen_cfg = make_generator_cfg(
        seed=seed,
        start_sample_id=start_sample_id,
        el_min_deg=el_min_deg,
        max_scan_s=max_scan_s,
        scan_step_s=scan_step_s,
        fit_window_s=fit_window_s,
        derivative_method=derivative_method,
        noise_enabled=noise_enabled,
    )
    batch = BatchResult()
    _lib().generate_batch_v2(
        ctypes.byref(batch),
        n_samples,
        ctypes.byref(cfg),
        ctypes.byref(gen_cfg),
    )

    n_valid = batch.n_valid
    if n_valid == 0:
        _lib().batch_free(ctypes.byref(batch))
        metadata = []
        if return_metadata:
            return np.empty((0, N_OBS, N_COLS), dtype=np.float64), 0, metadata
        return np.empty((0, N_OBS, N_COLS), dtype=np.float64), 0

    # Copy rows from C results into numpy array
    rows = np.empty((n_valid, N_OBS, N_COLS), dtype=np.float64)
    metadata = []
    idx = 0
    for i in range(batch.n_total):
        pr = batch.results[i]
        if pr.valid:
            raw = np.ctypeslib.as_array(pr.rows, shape=(N_OBS * N_COLS,))
            rows[idx] = raw.reshape(N_OBS, N_COLS)
            metadata.append({
                "global_sample_id": int(pr.tle_index),
                "status": int(pr.status),
                "arc_type": int(pr.arc_type),
                "arc_start_s": float(pr.arc_start_s),
                "arc_end_s": float(pr.arc_end_s),
            })
            idx += 1

    _lib().batch_free(ctypes.byref(batch))
    if return_metadata:
        return rows, n_valid, metadata
    return rows, n_valid


def batch_free(batch: BatchResult):
    """Free batch memory."""
    _lib().batch_free(ctypes.byref(batch))


# --- Удобные обёртки для проверки версий DLL (используются в тестах) ---

def generator_abi_version() -> int:
    """Версия ABI из C DLL."""
    return _lib().generator_abi_version()


def generator_schema_version() -> int:
    """Версия схемы из C DLL."""
    return _lib().generator_schema_version()


def generator_n_obs() -> int:
    """Число наблюдений на проход из C DLL."""
    return _lib().generator_n_obs()
