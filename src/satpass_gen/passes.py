"""Поиск проходов спутника — порт skyfield с C-ускорением.

C-функции (ckernels_loader): find_brackets, find_threshold_crossings,
identify_maxima, remove_adj_dup — заменяют numpy-операции в горячих циклах.
"""
from __future__ import annotations

import math
import numpy as np

from . import ckernels_loader as K

TAU = 2.0 * math.pi
DAY_S = 86400.0
HALF_SECOND_DAYS = 0.5 / DAY_S


def _remove_adj_float(a):
    """Удалить подряд идущие дубликаты из float-массива jd."""
    if a.size <= 1:
        return a
    keep = np.empty(a.size, dtype=bool)
    keep[0] = True
    keep[1:] = a[1:] != a[:-1]
    return a[keep]


# --------------------------------------------------------------------- #
#  find_maxima_core                                                      #
# --------------------------------------------------------------------- #
def find_maxima_core(jd0, jd1, step_days, altitude_fn,
                     epsilon=HALF_SECOND_DAYS, num=12):
    """Все локальные максимумы altitude в [jd0,jd1]. Возвращает (jd, alt)."""
    steps = int((jd1 - jd0) / step_days) + 3
    real_step = (jd1 - jd0) / steps
    jd = np.linspace(jd0 - real_step, jd1 + real_step, steps + 2)
    alpha = np.linspace(0.0, 1.0, num)

    while True:
        y = altitude_fn(jd)
        if (jd[1] - jd[0]) <= epsilon:
            xx, yy = K.identify_maxima(jd, y)
            if xx.size:
                keep = (xx >= jd0) & (xx <= jd1)
                xx, yy = xx[keep], yy[keep]
                if xx.size > 1:
                    keep = np.concatenate(([True], xx[1:] - xx[:-1] > epsilon))
                    xx, yy = xx[keep], yy[keep]
            return xx, yy

        left, right = K.find_brackets(y)
        if left.size == 0:
            return np.array([]), np.array([])

        starts = jd[left]
        ends = jd[right]
        pts = starts[:, None] * (1 - alpha)[None, :] + ends[:, None] * alpha[None, :]
        jd = _remove_adj_float(pts.ravel())


# --------------------------------------------------------------------- #
#  _find_discrete_core                                                   #
# --------------------------------------------------------------------- #
def _find_discrete_core(jd, altitude_fn, threshold,
                        epsilon=HALF_SECOND_DAYS, num=12):
    """Пересечения порога. Возвращает (jd_after, above_after)."""
    end_alpha = np.linspace(0.0, 1.0, num)
    while True:
        alt = altitude_fn(jd)
        indices = K.find_threshold_crossings(alt, threshold)
        if indices.size == 0:
            return np.array([]), np.array([])
        starts = jd[indices]
        ends = jd[indices + 1]
        if (ends - starts).max() <= epsilon:
            rs = alt[indices + 1] < threshold  # below after crossing?
            return ends, rs
        pts = starts[:, None] * (1 - end_alpha)[None, :] + ends[:, None] * end_alpha[None, :]
        jd = _remove_adj_float(pts.ravel())


# --------------------------------------------------------------------- #
#  find_events                                                           #
# --------------------------------------------------------------------- #
def find_events(sat, jd0, jd1, threshold_deg, altitude_fn, max_passes=None):
    """Найти rise/culminate/set в [jd0,jd1].

    Возвращает [(t_rise, t_culm, t_set, max_el_deg), ...].
    """
    orbits_per_day = 24.0 * 60.0 * sat.no_kozai / TAU
    step_days = 0.05 / max(orbits_per_day, 1.0)
    if step_days > 0.25:
        step_days = 0.25

    tmax, altmax = find_maxima_core(jd0, jd1, step_days, altitude_fn)
    if tmax.size == 0:
        return []
    keep = altmax >= threshold_deg
    jdmax = tmax[keep]
    altmax = altmax[keep]
    if jdmax.size == 0:
        return []

    boundary = np.concatenate(([jd0], jdmax, [jd1]))
    doublets = np.repeat(boundary, 2)
    jdo = (doublets[:-1] + doublets[1:]) / 2.0
    trs, rs = _find_discrete_core(jdo, altitude_fn, threshold_deg)

    ev_jd = np.concatenate((jdmax, trs))
    ev_type = np.concatenate((np.ones(jdmax.size, dtype=np.int8), (rs.astype(np.int8) * 2)))
    order = np.argsort(ev_jd)
    ev_jd, ev_type = ev_jd[order], ev_type[order]

    passes = []
    cur_rise = None
    culm_buf = []
    for tj, ty in zip(ev_jd, ev_type):
        if ty == 0:
            cur_rise = tj
            culm_buf = []
        elif ty == 1:
            culm_buf.append(tj)
        elif ty == 2:
            t_culm = culm_buf[0] if culm_buf else None
            mel = None
            if t_culm is not None:
                idx = np.argmin(np.abs(jdmax - t_culm))
                mel = float(altmax[idx])
            passes.append((cur_rise, t_culm, float(tj), mel))
            cur_rise = None
            culm_buf = []
        if max_passes and len(passes) >= max_passes:
            break
    return passes


def _refine_threshold_crossing(left_jd, right_jd, threshold_deg, altitude_fn,
                               max_iter=32):
    """Bisection threshold crossing refinement."""
    left_jd = float(left_jd)
    right_jd = float(right_jd)
    left_val = float(altitude_fn(np.asarray([left_jd]))[0] - threshold_deg)
    for _ in range(max_iter):
        mid = 0.5 * (left_jd + right_jd)
        mid_val = float(altitude_fn(np.asarray([mid]))[0] - threshold_deg)
        if (right_jd - left_jd) <= HALF_SECOND_DAYS:
            return mid
        if (left_val >= 0.0) == (mid_val >= 0.0):
            left_jd = mid
            left_val = mid_val
        else:
            right_jd = mid
    return 0.5 * (left_jd + right_jd)


def find_visibility_intervals(jd0, jd1, threshold_deg, altitude_fn,
                              scan_step_seconds=300.0):
    """Find coarse visible intervals where elevation is above threshold.

    This supports GEO/near-GEO objects that may be continuously visible and
    therefore do not produce normal rise/set events in the current window.
    """
    step_days = max(float(scan_step_seconds), 1.0) / DAY_S
    n_steps = max(2, int(math.ceil((jd1 - jd0) / step_days)) + 1)
    jd = np.linspace(jd0, jd1, n_steps)
    alt = altitude_fn(jd)
    above = alt >= threshold_deg
    if not np.any(above):
        return []

    starts = np.flatnonzero(above & np.concatenate(([True], ~above[:-1])))
    ends = np.flatnonzero(above & np.concatenate((~above[1:], [True])))

    intervals = []
    for s, e in zip(starts, ends):
        if s == 0:
            start_jd = float(jd0)
        else:
            start_jd = _refine_threshold_crossing(jd[s - 1], jd[s], threshold_deg, altitude_fn)
        if e == len(jd) - 1:
            end_jd = float(jd1)
        else:
            end_jd = _refine_threshold_crossing(jd[e], jd[e + 1], threshold_deg, altitude_fn)
        if end_jd <= start_jd:
            continue
        max_el = float(np.max(alt[s:e + 1])) if e >= s else None
        intervals.append((start_jd, end_jd, max_el))
    return intervals


def _arc_maximum(start_jd, end_jd, altitude_fn, samples=25):
    jd = np.linspace(start_jd, end_jd, max(samples, 3))
    alt = altitude_fn(jd)
    if np.nanmax(alt) - np.nanmin(alt) < 1e-9:
        return float(0.5 * (start_jd + end_jd)), float(np.nanmax(alt))
    idx = int(np.argmax(alt))
    return float(jd[idx]), float(alt[idx])


def _split_interval_to_arcs(start_jd, end_jd, max_arc_duration_seconds,
                            min_arc_duration_seconds, arcs_per_long_visibility,
                            altitude_fn):
    duration_seconds = (end_jd - start_jd) * DAY_S
    if duration_seconds < float(min_arc_duration_seconds):
        return []

    max_arc = float(max_arc_duration_seconds or 0.0)
    if max_arc <= 0.0 or duration_seconds <= max_arc:
        t_culm, max_el = _arc_maximum(start_jd, end_jd, altitude_fn)
        return [(float(start_jd), t_culm, float(end_jd), max_el)]

    n_arcs = max(1, int(arcs_per_long_visibility or 1))
    arc_days = max_arc / DAY_S
    latest_start = end_jd - arc_days
    if n_arcs == 1 or latest_start <= start_jd:
        starts = np.asarray([0.5 * (start_jd + latest_start)])
    else:
        starts = np.linspace(start_jd, latest_start, n_arcs)

    arcs = []
    for arc_start in starts:
        arc_end = float(arc_start + arc_days)
        t_culm, max_el = _arc_maximum(float(arc_start), arc_end, altitude_fn)
        arcs.append((float(arc_start), t_culm, arc_end, max_el))
    return arcs


def split_events_to_arcs(events, max_arc_duration_seconds,
                         min_arc_duration_seconds, arcs_per_long_visibility,
                         altitude_fn):
    arcs = []
    for t_rise, _t_culm, t_set, _max_el in events:
        if t_rise is None or t_set is None or t_set <= t_rise:
            continue
        arcs.extend(_split_interval_to_arcs(
            float(t_rise), float(t_set),
            max_arc_duration_seconds,
            min_arc_duration_seconds,
            arcs_per_long_visibility,
            altitude_fn,
        ))
    return arcs


def find_observation_arcs(sat, jd0, jd1, threshold_deg, altitude_fn,
                          arc_config=None, max_passes=None):
    """Find observation arcs for both normal passes and continuous visibility.

    With no config this is equivalent to ``find_events``. In ``auto`` mode,
    normal rise/set passes are used when present; if none are found and the
    object is visible, continuous visibility intervals are split into capped
    observation arcs.
    """
    cfg = dict(arc_config or {})
    mode = str(cfg.get("mode", "rise_set")).lower()
    if mode in ("rise_set", "events", "pass"):
        return find_events(sat, jd0, jd1, threshold_deg, altitude_fn, max_passes=max_passes)
    if mode not in ("auto", "continuous"):
        raise ValueError(
            f"unknown observation_arc.mode={mode!r}; "
            "expected 'rise_set', 'auto', or 'continuous'"
        )

    max_arc = float(cfg.get("max_arc_duration_seconds", 0.0) or 0.0)
    min_arc = float(cfg.get("min_arc_duration_seconds", 0.0) or 0.0)
    arcs_per_long = int(cfg.get("arcs_per_long_visibility", 1) or 1)
    scan_step = float(cfg.get("scan_step_seconds", 300.0) or 300.0)

    if mode == "continuous":
        intervals = find_visibility_intervals(jd0, jd1, threshold_deg, altitude_fn, scan_step)
        arcs = []
        for start_jd, end_jd, _max_el in intervals:
            arcs.extend(_split_interval_to_arcs(
                start_jd, end_jd, max_arc, min_arc, arcs_per_long, altitude_fn,
            ))
        return arcs[:max_passes] if max_passes else arcs

    # auto mode: use normal events if they exist, but cap overly long arcs.
    events = find_events(sat, jd0, jd1, threshold_deg, altitude_fn, max_passes=max_passes)
    if events:
        if max_arc > 0.0:
            arcs = split_events_to_arcs(events, max_arc, min_arc, arcs_per_long, altitude_fn)
            return arcs[:max_passes] if max_passes else arcs
        return events

    if not bool(cfg.get("continuous_visibility_enabled", True)):
        return []
    intervals = find_visibility_intervals(jd0, jd1, threshold_deg, altitude_fn, scan_step)
    arcs = []
    for start_jd, end_jd, _max_el in intervals:
        arcs.extend(_split_interval_to_arcs(
            start_jd, end_jd, max_arc, min_arc, arcs_per_long, altitude_fn,
        ))
    return arcs[:max_passes] if max_passes else arcs
