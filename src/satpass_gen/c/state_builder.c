/*
 * state_builder.c — Построение ECI-состояния из топоцентрических параметров.
 *
 * Прямой порт state_builder.py::build_state_from_topocentric().
 * Из 6D координат (Az, El, rho, rho_dot, omega, psi) строит (r0, v0) в ECI.
 */
#include "generator.h"

/* --- ENU -> ECEF базис --- */

static inline void enu_basis_ecef(double lat_rad, double lon_rad,
                                  double east[3], double north[3], double up[3])
{
    double sin_lat = sin(lat_rad), cos_lat = cos(lat_rad);
    double sin_lon = sin(lon_rad), cos_lon = cos(lon_rad);

    east[0] = -sin_lon;
    east[1] =  cos_lon;
    east[2] =  0.0;

    north[0] = -sin_lat * cos_lon;
    north[1] = -sin_lat * sin_lon;
    north[2] =  cos_lat;

    up[0] = cos_lat * cos_lon;
    up[1] = cos_lat * sin_lon;
    up[2] = sin_lat;
}

/* --- Касательная база (e1, e2) perpendicular to u --- */

static inline void tangent_basis(const double u[3], const double up[3],
                                 double e1_out[3], double e2_out[3])
{
    /* Нормализуем u */
    double norm = sqrt(u[0]*u[0] + u[1]*u[1] + u[2]*u[2]);
    double un[3] = { u[0]/norm, u[1]/norm, u[2]/norm };

    /* e1_raw = up - (up · u) * u */
    double dot = up[0]*un[0] + up[1]*un[1] + up[2]*un[2];
    double e1_raw[3] = { up[0] - dot*un[0], up[1] - dot*un[1], up[2] - dot*un[2] };
    double e1_norm = sqrt(e1_raw[0]*e1_raw[0] + e1_raw[1]*e1_raw[1] + e1_raw[2]*e1_raw[2]);

    if (e1_norm < 1e-12) {
        /* u aligned with up; fallback: east direction */
        double east_ref[3] = {0.0, 1.0, 0.0};
        dot = east_ref[0]*un[0] + east_ref[1]*un[1] + east_ref[2]*un[2];
        e1_raw[0] = east_ref[0] - dot*un[0];
        e1_raw[1] = east_ref[1] - dot*un[1];
        e1_raw[2] = east_ref[2] - dot*un[2];
        e1_norm = sqrt(e1_raw[0]*e1_raw[0] + e1_raw[1]*e1_raw[1] + e1_raw[2]*e1_raw[2]);

        if (e1_norm < 1e-12) {
            /* u aligned with both up and east; use north */
            double north_ref[3] = {0.0, 0.0, 1.0};
            dot = north_ref[0]*un[0] + north_ref[1]*un[1] + north_ref[2]*un[2];
            e1_raw[0] = north_ref[0] - dot*un[0];
            e1_raw[1] = north_ref[1] - dot*un[1];
            e1_raw[2] = north_ref[2] - dot*un[2];
            e1_norm = sqrt(e1_raw[0]*e1_raw[0] + e1_raw[1]*e1_raw[1] + e1_raw[2]*e1_raw[2]);
        }
    }

    e1_out[0] = e1_raw[0] / e1_norm;
    e1_out[1] = e1_raw[1] / e1_norm;
    e1_out[2] = e1_raw[2] / e1_norm;

    /* e2 = u × e1 */
    e2_out[0] = un[1]*e1_out[2] - un[2]*e1_out[1];
    e2_out[1] = un[2]*e1_out[0] - un[0]*e1_out[2];
    e2_out[2] = un[0]*e1_out[1] - un[1]*e1_out[0];
}

/* --- Основная функция --- */

void build_state_topocentric(
    double az_rad, double el_rad, double rho_km, double rho_dot_km_s,
    double omega_rad_s, double psi_rad,
    const double station_r_eci[3], const double station_v_eci[3],
    double gmst_rad, const StationCfg *station,
    double r0_out[3], double v0_out[3])
{
    double cos_el = cos(el_rad), sin_el = sin(el_rad);
    double cos_az = cos(az_rad), sin_az = sin(az_rad);

    /* 1. Unit LOS в ENU */
    double u_en[3] = { cos_el * sin_az, cos_el * cos_az, sin_el };

    /* 2. Касательная база */
    double up_en[3] = {0.0, 0.0, 1.0};
    double e1[3], e2[3];
    tangent_basis(u_en, up_en, e1, e2);

    /* 3. u_dot в ENU */
    double cos_psi = cos(psi_rad), sin_psi = sin(psi_rad);
    double u_dot_en[3];
    u_dot_en[0] = omega_rad_s * (cos_psi * e1[0] + sin_psi * e2[0]);
    u_dot_en[1] = omega_rad_s * (cos_psi * e1[1] + sin_psi * e2[1]);
    u_dot_en[2] = omega_rad_s * (cos_psi * e1[2] + sin_psi * e2[2]);

    /* 4. ENU -> ECEF -> ECI */
    double east[3], north[3], up_ecef[3];
    enu_basis_ecef(station->lat_rad, station->lon_rad, east, north, up_ecef);

    /* M @ u_en: M = [east | north | up_ecef] */
    double u_ecef[3], u_dot_ecef[3];
    for (int k = 0; k < 3; k++) {
        u_ecef[k]    = east[k]*u_en[0]    + north[k]*u_en[1]    + up_ecef[k]*u_en[2];
        u_dot_ecef[k] = east[k]*u_dot_en[0] + north[k]*u_dot_en[1] + up_ecef[k]*u_dot_en[2];
    }

    double u_eci[3], u_dot_eci[3];
    ecef_to_eci_vec(u_ecef, gmst_rad, u_eci);
    ecef_to_eci_vec(u_dot_ecef, gmst_rad, u_dot_eci);

    /* 5. r0 = station_r + rho*u, v0 = station_v + rho_dot*u + rho*u_dot */
    for (int k = 0; k < 3; k++) {
        r0_out[k] = station_r_eci[k] + rho_km * u_eci[k];
        v0_out[k] = station_v_eci[k] + rho_dot_km_s * u_eci[k] + rho_km * u_dot_eci[k];
    }
}
