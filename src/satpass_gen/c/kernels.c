/*
 * kernels.c — ускоренные численные ядра для генератора датасета проходов.
 *
 * Содержит:
 *   - gmst1982      : угол Гринвичского среднего сидерического времени
 *                     (AIAA 2006-6753, App. C), порт skyfield sgp4lib.theta_GMST1982.
 *   - azel_teme     : азимут/угол места спутника (TEME) относительно станции (ECEF),
 *                     SEZ-геометрия (South-East-Zenith).
 *
 * Библиотека собирается в разделяемую DLL (gcc) и вызывается через ctypes.
 * Все массивы — contiguous double, C-order.
 *
 * Лицензия: MIT (авторский код). Алгоритмы — публичные (AIAA, проект).
 */
#include <math.h>
#include <stdint.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
#define TAU (2.0 * M_PI)

/* Константы, согласованные со skyfield/constants.py */
#define SKY_T0      2451545.0     /* J2000 */
#define SKY_DAY_S   86400.0

/* ------------------------------------------------------------------ */
/* theta_GMST1982(jd_ut1, fraction_ut1=0) -> theta [рад], без velocity */
/* Порт skyfield.sgp4lib.theta_GMST1982.                                */
/* Вход:  jd[n]   — юлианская дата UT1 (используются целая и дробная части) */
/* Выход: out[n]  — угол GMST в радианах [0, 2пи)                       */
/* ------------------------------------------------------------------ */
void gmst1982(const double *jd, int n, double *out)
{
    int i;
    for (i = 0; i < n; ++i) {
        double jd_ut1 = jd[i];
        double t = (jd_ut1 - SKY_T0) / 36525.0;
        /* g в секундах */
        double g = 67310.54841 +
                   (8640184.812866 +
                    (0.093104 + (-6.2e-6) * t) * t) * t;
        double theta = fmod(fmod(jd_ut1, 1.0) + fmod(g / SKY_DAY_S, 1.0), 1.0);
        if (theta < 0.0)
            theta += 1.0;
        out[i] = theta * TAU;
    }
}

/* ------------------------------------------------------------------ */
/* azel_teme: азимут и угол места спутника (TEME) над станцией (ECEF).  */
/* Порт src/physics/observation.get_az_el_from_eci.                    */
/*                                                                     */
/* Вход:                                                               */
/*   sat_xyz  [n*3] — позиции спутника в TEME, км (x,y,z подряд)        */
/*   sta_ecef [3]   — позиция станции в ECEF, км (фиксированная)        */
/*   gmst     [n]   — угол GMST, рад                                   */
/*   lat_rad, lon_rad — широта/долгота станции, рад                     */
/*   n              — число точек                                       */
/* Выход:                                                              */
/*   az_deg[n], el_deg[n] — азимут (0..360 от Севера), угол места (град)*/
/* ------------------------------------------------------------------ */
void azel_teme(const double *sat_xyz, const double *sta_ecef,
               const double *gmst, double lat_rad, double lon_rad,
               int n, double *az_deg, double *el_deg)
{
    const double slat = sin(lat_rad), clat = cos(lat_rad);
    const double slon = sin(lon_rad), clon = cos(lon_rad);
    const double sx = sta_ecef[0], sy = sta_ecef[1], sz = sta_ecef[2];
    int i;
    for (i = 0; i < n; ++i) {
        const double *s = sat_xyz + 3 * i;
        double cg = cos(gmst[i]);
        double sg = sin(gmst[i]);

        /* TEME -> ECEF: поворот вокруг Z на -theta */
        double xe = s[0] * cg + s[1] * sg - sx;
        double ye = -s[0] * sg + s[1] * cg - sy;
        double ze = s[2] - sz;

        /* ECEF -> SEZ (South-East-Zenith) */
        double e = -slon * xe + clon * ye;
        double no = -slat * clon * xe - slat * slon * ye + clat * ze;
        double u = clat * clon * xe + clat * slon * ye + slat * ze;

        double dist = sqrt(e * e + no * no + u * u);
        double el, az;
        if (dist == 0.0) {
            el_deg[i] = -90.0;
            az_deg[i] = 0.0;
            continue;
        }
        el = asin(fmin(fmax(u / dist, -1.0), 1.0));
        az = atan2(e, no);
        if (az < 0.0)
            az += TAU;
        el_deg[i] = el * (180.0 / M_PI);
        az_deg[i] = az * (180.0 / M_PI);
    }
}

/* ------------------------------------------------------------------ */
/* sidereal_phase: сидерическое время в секундах + sin/cos фазы суток. */
/* sidereal_seconds = (gmst_rad / TAU) * 86164.09  (длина сидерич. суток)*/
/* sin_time = sin(gmst_rad), cos_time = cos(gmst_rad)                   */
/* (воспроизводит структуру существующего raw-файла, corr=1.0)          */
/* ------------------------------------------------------------------ */
void sidereal_phase(const double *gmst, int n,
                     double *out_sid_sec, double *out_sin_time,
                     double *out_cos_time)
{
    const double SID_DAY = 86164.0905;   /* сидерические сутки, сек */
    int i;
    for (i = 0; i < n; ++i) {
        double th = gmst[i];
        out_sid_sec[i] = (th / TAU) * SID_DAY;
        out_sin_time[i] = sin(th);
        out_cos_time[i] = cos(th);
    }
}

/* ------------------------------------------------------------------ */
/* Внутренняя: GMST1982 для одного jd (inline).                         */
/* ------------------------------------------------------------------ */
static inline double _gmst_one(double jd_ut1)
{
    double t = (jd_ut1 - SKY_T0) / 36525.0;
    double g = 67310.54841 +
               (8640184.812866 + (0.093104 + (-6.2e-6) * t) * t) * t;
    double theta = fmod(fmod(jd_ut1, 1.0) + fmod(g / SKY_DAY_S, 1.0), 1.0);
    if (theta < 0.0)
        theta += 1.0;
    return theta * TAU;
}

/* ------------------------------------------------------------------ */
/* compute_obs: объединённый gmst + azel + sidereal + sin/cos в одном    */
/* вызове. sin/cos азимута и угла места — бесплатные промежуточные       */
/* значения SEZ (без trig-вызовов).                                      */
/* Возвращает 9 массивов: az_deg, el_deg, sid_sec, sin_time, cos_time,  */
/*   sin_az, cos_az, sin_el, cos_el.                                    */
/* ------------------------------------------------------------------ */
void compute_obs(const double *sat_xyz, const double *sta_ecef,
                 const double *jd, double lat_rad, double lon_rad,
                 int n,
                 double *az_deg, double *el_deg,
                 double *sid_sec, double *sin_time, double *cos_time,
                 double *sin_az, double *cos_az,
                 double *sin_el, double *cos_el)
{
    const double slat = sin(lat_rad), clat = cos(lat_rad);
    const double slon = sin(lon_rad), clon = cos(lon_rad);
    const double sx = sta_ecef[0], sy = sta_ecef[1], sz = sta_ecef[2];
    const double SID_DAY = 86164.0905;
    const double RAD2DEG = 180.0 / M_PI;
    int i;
    for (i = 0; i < n; ++i) {
        double gmst = _gmst_one(jd[i]);

        /* sidereal phase */
        sid_sec[i] = (gmst / TAU) * SID_DAY;
        sin_time[i] = sin(gmst);
        cos_time[i] = cos(gmst);

        /* TEME -> ECEF -> SEZ */
        const double *s = sat_xyz + 3 * i;
        double cg = cos(gmst), sg = sin(gmst);
        double xe = s[0]*cg + s[1]*sg - sx;
        double ye = -s[0]*sg + s[1]*cg - sy;
        double ze = s[2] - sz;
        double e  = -slon*xe + clon*ye;
        double no = -slat*clon*xe - slat*slon*ye + clat*ze;
        double u  =  clat*clon*xe + clat*slon*ye + slat*ze;
        double dist = sqrt(e*e + no*no + u*u);
        if (dist == 0.0) {
            el_deg[i] = -90.0; az_deg[i] = 0.0;
            sin_az[i] = 0.0; cos_az[i] = 1.0;
            sin_el[i] = -1.0; cos_el[i] = 0.0;
            continue;
        }
        double horiz = sqrt(e*e + no*no);
        /* sin/cos — прямо из компонент SEZ, без trig */
        sin_el[i] = u / dist;
        cos_el[i] = horiz / dist;
        if (horiz > 0.0) {
            sin_az[i] = e / horiz;
            cos_az[i] = no / horiz;
        } else {
            sin_az[i] = 0.0; cos_az[i] = 1.0;
        }
        /* az/el в градусах (для производных) */
        double el = asin(fmin(fmax(u / dist, -1.0), 1.0));
        double az = atan2(e, no);
        if (az < 0.0) az += TAU;
        el_deg[i] = el * RAD2DEG;
        az_deg[i] = az * RAD2DEG;
    }
}

/* ------------------------------------------------------------------ */
/* alt_only: только угол места (для поиска проходов).                   */
/* gmst вычисляется внутри — один ctypes-вызов вместо двух.             */
/* ------------------------------------------------------------------ */
void alt_only(const double *sat_xyz, const double *sta_ecef,
              const double *jd, double lat_rad, double lon_rad,
              int n, double *el_deg)
{
    const double slat = sin(lat_rad), clat = cos(lat_rad);
    const double slon = sin(lon_rad), clon = cos(lon_rad);
    const double sx = sta_ecef[0], sy = sta_ecef[1], sz = sta_ecef[2];
    const double RAD2DEG = 180.0 / M_PI;
    int i;
    for (i = 0; i < n; ++i) {
        double gmst = _gmst_one(jd[i]);
        const double *s = sat_xyz + 3 * i;
        double cg = cos(gmst), sg = sin(gmst);
        double xe = s[0]*cg + s[1]*sg - sx;
        double ye = -s[0]*sg + s[1]*cg - sy;
        double ze = s[2] - sz;
        double u = clat*clon*xe + clat*slon*ye + slat*ze;
        double dist = sqrt((xe*xe + ye*ye + ze*ze));
        if (dist == 0.0) { el_deg[i] = -90.0; continue; }
        el_deg[i] = asin(fmin(fmax(u / dist, -1.0), 1.0)) * RAD2DEG;
    }
}

/* ================================================================== */
/*  C-функции для поиска проходов (порт passes.py numpy-операций)       */
/* ================================================================== */

/* find_brackets: найти границы максимумов в массиве высот.
 * Эквивалент _choose_brackets: находит где diff(sign(diff(y))) < 0,
 * строит пары (left, right=left+1) с удалением adjacent-дубликатов.
 * Возвращает количество пар.
 */
int find_brackets(const double *y, int n, int *left_out, int *right_out)
{
    if (n < 3) return 0;
    int count = 0;

    double d_prev = y[1] - y[0];
    int s_prev = (d_prev > 0.0) ? 1 : ((d_prev < 0.0) ? -1 : 0);

    int i;
    for (i = 0; i < n - 2; ++i) {
        double d_curr = y[i + 2] - y[i + 1];
        int s_curr = (d_curr > 0.0) ? 1 : ((d_curr < 0.0) ? -1 : 0);

        if (s_curr - s_prev < 0) {
            /* кандидат: индекс i */
            if (count == 0 || left_out[count - 1] != i) {
                left_out[count] = i;
                right_out[count] = i + 1;
                count++;
            }
            if (count == 0 || left_out[count - 1] != i + 1) {
                left_out[count] = i + 1;
                right_out[count] = i + 2;
                count++;
            }
        }
        s_prev = s_curr;
    }
    return count;
}

/* find_threshold_crossings: найти пересечения порога.
 * Эквивалент np.flatnonzero(np.diff(y < threshold)).
 * Возвращает индексы k (в массиве jd), где между y[k] и y[k+1]
 * происходит пересечение порога.
 */
int find_threshold_crossings(const double *y, int n, double threshold,
                             int *out_indices)
{
    int count = 0;
    int i;
    for (i = 0; i < n - 1; ++i) {
        if ((y[i] < threshold) != (y[i + 1] < threshold)) {
            out_indices[count++] = i;
        }
    }
    return count;
}

/* identify_maxima: строгие максимумы на мелкой сетке.
 * Эквивалент _identify_maxima (только строгие пики, без плато).
 * Возвращает количество найденных максимумов.
 */
int identify_maxima(const double *x, const double *y, int n,
                    double *out_x, double *out_y)
{
    if (n < 3) return 0;
    int count = 0;

    double d_prev = y[1] - y[0];
    int s_prev = (d_prev > 0.0) ? 1 : ((d_prev < 0.0) ? -1 : 0);

    int i;
    for (i = 0; i < n - 2; ++i) {
        double d_curr = y[i + 2] - y[i + 1];
        int s_curr = (d_curr > 0.0) ? 1 : ((d_curr < 0.0) ? -1 : 0);

        if (s_prev == 1 && s_curr == -1) {
            out_x[count] = x[i + 1];
            out_y[count] = y[i + 1];
            count++;
        }
        s_prev = s_curr;
    }
    return count;
}

/* remove_adj_dup: удалить подряд идущие дубликаты из int-массива.
 * Возвращает новую длину.
 */
int remove_adj_dup(const int *src, int n, int *dst)
{
    if (n == 0) return 0;
    int count = 0;
    dst[count++] = src[0];
    int i;
    for (i = 1; i < n; ++i) {
        if (src[i] != src[i - 1])
            dst[count++] = src[i];
    }
    return count;
}
