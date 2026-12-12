/*
 * sampler.c — Сэмплер 6D пространства координат.
 *
 * Прямой порт sampler.py::sample_batch().
 * Сэмплирует (Az₀, El₀, ρ, ρ̇, ω, ψ, GMST) из физически
 * осмысленного пространства.
 */
#include "generator.h"

/* --- Предустановленные конфигурации орбитальных режимов --- */

const SamplerCfg SAMPLER_LEO = {
    .az_min_rad = 0.0,
    .az_max_rad = GEN_TAU,
    .el_min_rad = 10.0 * M_PI / 180.0,
    .el_max_rad = 85.0 * M_PI / 180.0,
    .rho_min_km = 500.0,
    .rho_max_km = 1500.0,
    .rho_dot_max_km_s = 1.0,
    .omega_min_rad_s = 1e-6,
    .omega_max_rad_s = 0.1,
    .psi_min_rad = 0.0,
    .psi_max_rad = GEN_TAU,
    .v_trans_min_km_s = 6.5,
    .v_trans_max_km_s = 8.0,
};

const SamplerCfg SAMPLER_MEO = {
    .az_min_rad = 0.0,
    .az_max_rad = GEN_TAU,
    .el_min_rad = 5.0 * M_PI / 180.0,
    .el_max_rad = 90.0 * M_PI / 180.0,
    .rho_min_km = 5000.0,
    .rho_max_km = 20000.0,
    .rho_dot_max_km_s = 1.0,
    .omega_min_rad_s = 1e-6,
    .omega_max_rad_s = 0.01,
    .psi_min_rad = 0.0,
    .psi_max_rad = GEN_TAU,
    .v_trans_min_km_s = 2.5,
    .v_trans_max_km_s = 4.5,
};

const SamplerCfg SAMPLER_GEO = {
    .az_min_rad = 0.0,
    .az_max_rad = GEN_TAU,
    .el_min_rad = 5.0 * M_PI / 180.0,
    .el_max_rad = 90.0 * M_PI / 180.0,
    .rho_min_km = 35000.0,
    .rho_max_km = 42000.0,
    .rho_dot_max_km_s = 0.2,
    .omega_min_rad_s = 1e-6,
    .omega_max_rad_s = 0.001,
    .psi_min_rad = 0.0,
    .psi_max_rad = GEN_TAU,
    .v_trans_min_km_s = 2.8,
    .v_trans_max_km_s = 3.2,
};

const SamplerCfg SAMPLER_HEO = {
    .az_min_rad = 0.0,
    .az_max_rad = GEN_TAU,
    .el_min_rad = 5.0 * M_PI / 180.0,
    .el_max_rad = 90.0 * M_PI / 180.0,
    .rho_min_km = 500.0,
    .rho_max_km = 70000.0,
    .rho_dot_max_km_s = 3.0,
    .omega_min_rad_s = 1e-6,
    .omega_max_rad_s = 0.1,
    .psi_min_rad = 0.0,
    .psi_max_rad = GEN_TAU,
    .v_trans_min_km_s = 1.0,
    .v_trans_max_km_s = 10.0,
};

const SamplerCfg SAMPLER_ALL = {
    .az_min_rad = 0.0,
    .az_max_rad = GEN_TAU,
    .el_min_rad = 5.0 * M_PI / 180.0,
    .el_max_rad = 90.0 * M_PI / 180.0,
    .rho_min_km = 200.0,
    .rho_max_km = 100000.0,
    .rho_dot_max_km_s = 5.0,
    .omega_min_rad_s = 1e-6,
    .omega_max_rad_s = 0.1,
    .psi_min_rad = 0.0,
    .psi_max_rad = GEN_TAU,
    .v_trans_min_km_s = 0.5,
    .v_trans_max_km_s = 10.0,
};

/* --- Сэмплер --- */

static void _sample_one(Sample6D *out, const SamplerCfg *cfg, RngState *rng)
{
    double sin_el_min = sin(cfg->el_min_rad);
    double sin_el_max = sin(cfg->el_max_rad);
    double log_rho_min = log(cfg->rho_min_km);
    double log_rho_max = log(cfg->rho_max_km);
    double asinh_lo = asinh(-cfg->rho_dot_max_km_s);
    double asinh_hi = asinh(cfg->rho_dot_max_km_s);
    double log_vt_min = log(cfg->v_trans_min_km_s);
    double log_vt_max = log(cfg->v_trans_max_km_s);

    double u0 = rng_uniform(rng);
    double u1 = rng_uniform(rng);
    double u2 = rng_uniform(rng);
    double u3 = rng_uniform(rng);
    double u4 = rng_uniform(rng);
    double u5 = rng_uniform(rng);
    double u6 = rng_uniform(rng);

        /* Azimuth: uniform [0, 2π) */
        out->az_rad = cfg->az_min_rad + u0 * (cfg->az_max_rad - cfg->az_min_rad);

        /* Elevation: uniform in sin(El) → bias toward high El */
        double sin_el = u1 * (sin_el_max - sin_el_min) + sin_el_min;
        out->el_rad = asin(fmin(fmax(sin_el, -1.0), 1.0));

        /* Range: uniform in log space */
        double log_rho = u2 * (log_rho_max - log_rho_min) + log_rho_min;
        out->rho_km = exp(log_rho);

        /* Range rate: uniform in asinh space */
        double asinh_val = u3 * (asinh_hi - asinh_lo) + asinh_lo;
        out->rho_dot_km_s = sinh(asinh_val);

        /* Angular rate: v_transverse / rho */
        double log_vt = u4 * (log_vt_max - log_vt_min) + log_vt_min;
        double v_t = exp(log_vt);
        double omega = v_t / out->rho_km;
        out->omega_rad_s = fmin(fmax(omega, cfg->omega_min_rad_s),
                                cfg->omega_max_rad_s);

        /* Angular direction: uniform [0, 2π) */
        out->psi_rad = cfg->psi_min_rad + u5 * (cfg->psi_max_rad - cfg->psi_min_rad);

        /* GMST: uniform [0, 2π) */
        out->gmst_rad = u6 * GEN_TAU;
}

static uint64_t _mix64(uint64_t x)
{
    x += UINT64_C(0x9e3779b97f4a7c15);
    x = (x ^ (x >> 30)) * UINT64_C(0xbf58476d1ce4e5b9);
    x = (x ^ (x >> 27)) * UINT64_C(0x94d049bb133111eb);
    return x ^ (x >> 31);
}

void sampler_generate(Sample6D *out, int n,
                      const SamplerCfg *cfg, uint64_t seed)
{
    RngState rng;
    rng_seed(&rng, seed);
    for (int i = 0; i < n; i++) _sample_one(&out[i], cfg, &rng);
}

void sampler_generate_indexed(Sample6D *out, const SamplerCfg *cfg,
                              uint64_t master_seed, uint64_t sample_id)
{
    RngState rng;
    rng_seed(&rng, _mix64(master_seed ^ _mix64(sample_id)));
    _sample_one(out, cfg, &rng);
}
