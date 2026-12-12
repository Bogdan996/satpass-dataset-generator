/*
 * geometry.c — Геометрия: GMST, Az/El, ECEF/ECI, станция.
 *
 * Объединяет функции из kernels.c (GMST, Az/El) и frame.py (ECI/ECEF, станция).
 * Все константы согласованы с Python-реализацией.
 */
#include "generator.h"

/* WGS84 */
#define WGS84_A_KM  6378.137
#define WGS84_F     (1.0 / 298.257223563)

/* ====================================================================== */
/*  ECEF <-> ECI повороты                                                  */
/* ====================================================================== */

void ecef_to_eci_vec(const double v_ecef[3], double gmst_rad, double v_eci[3])
{
    double cg = cos(gmst_rad), sg = sin(gmst_rad);
    v_eci[0] = v_ecef[0] * cg - v_ecef[1] * sg;
    v_eci[1] = v_ecef[0] * sg + v_ecef[1] * cg;
    v_eci[2] = v_ecef[2];
}

void eci_to_ecef_vec(const double v_eci[3], double gmst_rad, double v_ecef[3])
{
    double cg = cos(gmst_rad), sg = sin(gmst_rad);
    v_ecef[0] = v_eci[0] * cg + v_eci[1] * sg;
    v_ecef[1] = -v_eci[0] * sg + v_eci[1] * cg;
    v_ecef[2] = v_eci[2];
}

/* ====================================================================== */
/*  WGS84 станция                                                          */
/* ====================================================================== */

void station_ecef_wgs84(double lat_rad, double lon_rad, double alt_km,
                        double ecef_out[3])
{
    double e2 = WGS84_F * (2.0 - WGS84_F);
    double N = WGS84_A_KM / sqrt(1.0 - e2 * sin(lat_rad) * sin(lat_rad));
    ecef_out[0] = (N + alt_km) * cos(lat_rad) * cos(lon_rad);
    ecef_out[1] = (N + alt_km) * cos(lat_rad) * sin(lon_rad);
    ecef_out[2] = (N * (1.0 - e2) + alt_km) * sin(lat_rad);
}

void station_state_eci(double gmst_rad, double lat_rad, double lon_rad,
                       double alt_km, double r_eci[3], double v_eci[3])
{
    double ecef[3];
    station_ecef_wgs84(lat_rad, lon_rad, alt_km, ecef);
    ecef_to_eci_vec(ecef, gmst_rad, r_eci);

    /* Скорость станции от вращения Земли: v = omega x r */
    double cg = cos(gmst_rad), sg = sin(gmst_rad);
    v_eci[0] = -GEN_EARTH_ROT_RATE * (ecef[0] * sg + ecef[1] * cg);
    v_eci[1] =  GEN_EARTH_ROT_RATE * (ecef[0] * cg - ecef[1] * sg);
    v_eci[2] = 0.0;
}

/* ====================================================================== */
/*  Az/El из ECI (только радианы, для внутреннего использования)            */
/* ====================================================================== */

void compute_az_el_rad(const double sat_eci[3], const double sta_eci[3],
                       double gmst_rad, double lat_rad, double lon_rad,
                       double *az_rad, double *el_rad)
{
    double rx = sat_eci[0] - sta_eci[0];
    double ry = sat_eci[1] - sta_eci[1];
    double rz = sat_eci[2] - sta_eci[2];

    /* ECI -> ECEF */
    double cg = cos(gmst_rad), sg = sin(gmst_rad);
    double x_ecef =  rx * cg + ry * sg;
    double y_ecef = -rx * sg + ry * cg;
    double z_ecef =  rz;

    /* ECEF -> SEZ (South-East-Zenith) */
    double sin_lat = sin(lat_rad), cos_lat = cos(lat_rad);
    double sin_lon = sin(lon_rad), cos_lon = cos(lon_rad);

    double e  = -sin_lon * x_ecef + cos_lon * y_ecef;
    double no = -sin_lat * cos_lon * x_ecef - sin_lat * sin_lon * y_ecef + cos_lat * z_ecef;
    double u  =  cos_lat * cos_lon * x_ecef + cos_lat * sin_lon * y_ecef + sin_lat * z_ecef;

    double dist = sqrt(e * e + no * no + u * u);
    if (dist < 1e-12) {
        *az_rad = 0.0;
        *el_rad = -M_PI / 2.0;
        return;
    }

    *el_rad = asin(fmin(fmax(u / dist, -1.0), 1.0));
    *az_rad = atan2(e, no);
    if (*az_rad < 0.0)
        *az_rad += GEN_TAU;
}

/* ====================================================================== */
/*  generator_init_station                                                 */
/* ====================================================================== */

void generator_init_station(StationCfg *cfg,
                            double lat_deg, double lon_deg, double alt_km)
{
    cfg->lat_deg = lat_deg;
    cfg->lon_deg = lon_deg;
    cfg->alt_km = alt_km;
    cfg->lat_rad = lat_deg * M_PI / 180.0;
    cfg->lon_rad = lon_deg * M_PI / 180.0;
    station_ecef_wgs84(cfg->lat_rad, cfg->lon_rad, alt_km, cfg->ecef);
}
