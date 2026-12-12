/* Visible-arc selection around an epoch which is already above the mask. */
#include "generator.h"

static int _finite_state(const double r[3], const double v[3])
{
    return isfinite(r[0]) && isfinite(r[1]) && isfinite(r[2]) &&
           isfinite(v[0]) && isfinite(v[1]) && isfinite(v[2]);
}

static double _elevation(const double r[3], double gmst, const StationCfg *station)
{
    double sr[3], sv[3], az, el;
    station_state_eci(gmst, station->lat_rad, station->lon_rad,
                      station->alt_km, sr, sv);
    compute_az_el_rad(r, sr, gmst, station->lat_rad, station->lon_rad, &az, &el);
    return el;
}

static double _gmst_at(double gmst0, double t)
{
    double g = fmod(gmst0 + GEN_EARTH_ROT_RATE * t, GEN_TAU);
    return g < 0.0 ? g + GEN_TAU : g;
}

static int _state_at(const double r0[3], const double v0[3], double t,
                     double r[3], double v[3])
{
    propagate_j2(r0, v0, t, r, v);
    return _finite_state(r, v);
}

/* Return the visible side of a threshold crossing. */
static int _refine_crossing(const double r0[3], const double v0[3], double gmst0,
                            const StationCfg *station, double mask,
                            double visible_t, double invisible_t, double *result)
{
    for (int i = 0; i < GEN_BISECTION_MAX_ITER; i++) {
        if (fabs(invisible_t - visible_t) <= GEN_BISECTION_EPS_S) break;
        double mid = 0.5 * (visible_t + invisible_t);
        double r[3], v[3];
        if (!_state_at(r0, v0, mid, r, v)) return 0;
        double el = _elevation(r, _gmst_at(gmst0, mid), station);
        if (!isfinite(el)) return 0;
        if (el >= mask) visible_t = mid;
        else invisible_t = mid;
    }
    *result = visible_t;
    return 1;
}

static int _scan_boundary(const double r0[3], const double v0[3], double gmst0,
                          const StationCfg *station, double mask,
                          double max_scan, double step, int direction,
                          int *found, double *boundary)
{
    double r[3] = {r0[0], r0[1], r0[2]};
    double v[3] = {v0[0], v0[1], v0[2]};
    double t = 0.0;
    *found = 0;
    while (fabs(t) < max_scan - 1e-12) {
        double h = fmin(step, max_scan - fabs(t)) * (double)direction;
        double prev_t = t;
        propagate_j2(r, v, h, r, v);
        t += h;
        if (!_finite_state(r, v)) return 0;
        double el = _elevation(r, _gmst_at(gmst0, t), station);
        if (!isfinite(el)) return 0;
        if (el < mask) {
            if (!_refine_crossing(r0, v0, gmst0, station, mask,
                                  prev_t, t, boundary)) return 0;
            *found = 1;
            return 1;
        }
    }
    return 1;
}

int find_visible_arc(
    const double r0[3], const double v0[3], double gmst_rad,
    const StationCfg *station, double el_min_rad,
    double max_scan_s, double scan_step_s, double max_arc_s,
    double *t_start_s, double *t_end_s,
    double r_start_out[3], double v_start_out[3], double *gmst_start_out,
    int *arc_type_out, int *status_out)
{
    *status_out = GEN_STATUS_NUMERIC_FAILURE;
    if (!_finite_state(r0, v0) || !(max_scan_s > 0.0) ||
        !(scan_step_s > 0.0) || !(max_arc_s > 0.0)) return 0;

    double el0 = _elevation(r0, gmst_rad, station);
    if (!isfinite(el0)) return 0;
    if (el0 < el_min_rad) {
        *status_out = GEN_STATUS_NOT_VISIBLE_AT_EPOCH;
        return 0;
    }

    int have_rise = 0, have_set = 0;
    double rise = 0.0, set = 0.0;
    if (!_scan_boundary(r0, v0, gmst_rad, station, el_min_rad,
                        max_scan_s, scan_step_s, -1, &have_rise, &rise)) return 0;
    if (!_scan_boundary(r0, v0, gmst_rad, station, el_min_rad,
                        max_scan_s, scan_step_s, +1, &have_set, &set)) return 0;

    double start, end;
    int arc_type;
    if (have_rise && have_set && set - rise <= max_arc_s) {
        start = rise;
        end = set;
        arc_type = GEN_ARC_NORMAL;
    } else {
        start = -0.5 * max_arc_s;
        end = 0.5 * max_arc_s;
        if (have_rise && start < rise) {
            end += rise - start;
            start = rise;
        }
        if (have_set && end > set) {
            start -= end - set;
            end = set;
        }
        if (have_rise && start < rise) start = rise;
        if (have_set && end > set) end = set;
        if (have_rise && have_set) arc_type = GEN_ARC_CAPPED;
        else if (have_rise) arc_type = GEN_ARC_RISE_ONLY;
        else if (have_set) arc_type = GEN_ARC_SET_ONLY;
        else arc_type = GEN_ARC_CONTINUOUS;
    }

    if (!isfinite(start) || !isfinite(end) ||
        end - start < (GEN_N_OBS - 1) * 0.1) {
        *status_out = GEN_STATUS_ARC_TOO_SHORT;
        return 0;
    }
    if (!_state_at(r0, v0, start, r_start_out, v_start_out)) return 0;
    *gmst_start_out = _gmst_at(gmst_rad, start);
    *t_start_s = start;
    *t_end_s = end;
    *arc_type_out = arc_type;
    *status_out = GEN_STATUS_OK;
    return 1;
}
