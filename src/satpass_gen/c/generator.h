/* Public API for the deterministic synthetic observation-arc generator. */
#pragma once

#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define GEN_ABI_VERSION    2
#define GEN_SCHEMA_VERSION 2
#ifndef GEN_N_OBS
#define GEN_N_OBS          60
#endif
#define GEN_N_COLS         90
#define GEN_N_FORWARD      7
#define GEN_MAX_RAW        30000

#define GEN_MU             398600.4418
#define GEN_RE             6378.137
#define GEN_J2             1.08263e-3
#define GEN_EARTH_ROT_RATE 7.2921150e-5
#define GEN_SID_DAY_S      86164.0905
#define GEN_TAU            (2.0 * M_PI)
#define GEN_SKY_T0         2451545.0
#define GEN_SKY_DAY_S      86400.0
#define GEN_MAX_STEP_S     120.0
#define GEN_BISECTION_EPS_S 0.01
#define GEN_BISECTION_MAX_ITER 64

enum {
    GEN_STATUS_OK = 0,
    GEN_STATUS_NOT_VISIBLE_AT_EPOCH = 1,
    GEN_STATUS_ARC_TOO_SHORT = 2,
    GEN_STATUS_NUMERIC_FAILURE = 3,
    GEN_STATUS_RAW_BUFFER_OVERFLOW = 4,
    GEN_STATUS_VISIBILITY_VIOLATION = 5,
    GEN_STATUS_FIT_FAILURE = 6
};

enum {
    GEN_ARC_NORMAL = 0,
    GEN_ARC_CAPPED = 1,
    GEN_ARC_RISE_ONLY = 2,
    GEN_ARC_SET_ONLY = 3,
    GEN_ARC_CONTINUOUS = 4
};

enum {
    GEN_DERIVATIVE_FINITE_DIFFERENCE = 0,
    GEN_DERIVATIVE_QUADRATIC_FIT = 1,
    GEN_DERIVATIVE_ANCHOR_GRID = 2
};

typedef struct {
    double lat_deg, lon_deg, alt_km;
    double lat_rad, lon_rad;
    double ecef[3];
} StationCfg;

typedef struct {
    double az_min_rad, az_max_rad;
    double el_min_rad, el_max_rad;
    double rho_min_km, rho_max_km;
    double rho_dot_max_km_s;
    double omega_min_rad_s, omega_max_rad_s;
    double psi_min_rad, psi_max_rad;
    double v_trans_min_km_s, v_trans_max_km_s;
} SamplerCfg;

typedef struct {
    double az_rad, el_rad, rho_km, rho_dot_km_s;
    double omega_rad_s, psi_rad, gmst_rad;
} Sample6D;

typedef struct { uint64_t s[2]; } RngState;

typedef struct {
    uint64_t master_seed;
    int64_t start_sample_id;
    double station_lat_deg, station_lon_deg, station_alt_km;
    double el_min_deg;
    double max_scan_s, scan_step_s, max_arc_s;
    double raw_cadence_s, fit_window_s;
    double bias_sigma_deg, ou_sigma_deg, ou_tau_s, white_sigma_deg;
    int derivative_method;
    int noise_enabled;
} GeneratorCfg;

typedef struct {
    int valid;
    int status;
    int arc_type;
    int reserved;
    int64_t tle_index;
    double arc_start_s, arc_end_s;
    Sample6D sample;
    double rows[GEN_N_OBS][GEN_N_COLS];
} PassResult;

typedef struct {
    int n_total;
    int n_valid;
    PassResult *results;
} BatchResult;

extern const SamplerCfg SAMPLER_LEO, SAMPLER_MEO, SAMPLER_GEO;
extern const SamplerCfg SAMPLER_HEO, SAMPLER_ALL;

#ifdef __cplusplus
extern "C" {
#endif

int generator_abi_version(void);
int generator_schema_version(void);
int generator_n_obs(void);
void generator_default_config(GeneratorCfg *cfg);
void generator_init_station(StationCfg *cfg, double lat_deg, double lon_deg, double alt_km);

void rng_seed(RngState *rng, uint64_t seed);
uint64_t rng_next_u64(RngState *rng);
double rng_uniform(RngState *rng);
double rng_uniform_range(RngState *rng, double a, double b);
void sampler_generate(Sample6D *out, int n, const SamplerCfg *cfg, uint64_t seed);
void sampler_generate_indexed(Sample6D *out, const SamplerCfg *cfg,
                              uint64_t master_seed, uint64_t sample_id);

void generate_batch_v2(BatchResult *result, int n_samples,
                       const SamplerCfg *sampler_cfg,
                       const GeneratorCfg *generator_cfg);
void generate_batch(BatchResult *result, int n_samples, const SamplerCfg *cfg,
                    uint64_t seed, double el_min_deg,
                    double max_scan_s, double scan_step_s);
void batch_free(BatchResult *result);

void propagate_j2(const double r0[3], const double v0[3], double dt_sec,
                  double r_out[3], double v_out[3]);
void build_state_topocentric(
    double az_rad, double el_rad, double rho_km, double rho_dot_km_s,
    double omega_rad_s, double psi_rad,
    const double station_r_eci[3], const double station_v_eci[3],
    double gmst_rad, const StationCfg *station,
    double r0_out[3], double v0_out[3]);

int find_visible_arc(
    const double r0[3], const double v0[3], double gmst_rad,
    const StationCfg *station, double el_min_rad,
    double max_scan_s, double scan_step_s, double max_arc_s,
    double *t_start_s, double *t_end_s,
    double r_start_out[3], double v_start_out[3], double *gmst_start_out,
    int *arc_type_out, int *status_out);

int extract_pass_features(
    const double obs_times_s[GEN_N_OBS],
    const double obs_states[GEN_N_OBS][3],
    const double station_ecef[3], double gmst_epoch_rad,
    const double r0_current[3], const double v0_current[3],
    const double forward_states[GEN_N_FORWARD][2][3],
    const StationCfg *station, const GeneratorCfg *cfg,
    uint64_t noise_seed, double output[GEN_N_OBS][GEN_N_COLS]);
int generator_fit_quadratic(const double *time, const double *values, int n,
                            double center, double coefficients_out[3]);

void gmst1982(const double *jd, int n, double *out);
void azel_teme(const double *sat_xyz, const double *sta_ecef,
               const double *gmst, double lat_rad, double lon_rad,
               int n, double *az_deg, double *el_deg);
void compute_obs(const double *sat_xyz, const double *sta_ecef,
                 const double *jd, double lat_rad, double lon_rad, int n,
                 double *az_deg, double *el_deg, double *sid_sec,
                 double *sin_time, double *cos_time, double *sin_az,
                 double *cos_az, double *sin_el, double *cos_el);
void ecef_to_eci_vec(const double v_ecef[3], double gmst_rad, double v_eci[3]);
void eci_to_ecef_vec(const double v_eci[3], double gmst_rad, double v_ecef[3]);
void station_ecef_wgs84(double lat_rad, double lon_rad, double alt_km, double ecef_out[3]);
void station_state_eci(double gmst_rad, double lat_rad, double lon_rad,
                       double alt_km, double r_eci[3], double v_eci[3]);
void compute_az_el_rad(const double sat_eci[3], const double sta_eci[3],
                       double gmst_rad, double lat_rad, double lon_rad,
                       double *az_rad, double *el_rad);

#ifdef __cplusplus
}
#endif
