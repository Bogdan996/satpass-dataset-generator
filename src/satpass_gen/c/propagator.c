/*
 * propagator.c — J2 RK4 пропагатор.
 *
 * Прямой порт generator.py::propagate_np() + _rk4_step_np() + _j2_acceleration_np().
 * RK4 с автоматическим подшагированием (макс. 120с на шаг).
 */
#include "generator.h"

/* --- J2 ускорение --- */

static inline void j2_acceleration(const double r[3], double a_out[3])
{
    double r_mag = sqrt(r[0]*r[0] + r[1]*r[1] + r[2]*r[2]);
    if (r_mag < 1e-12) {
        a_out[0] = a_out[1] = a_out[2] = 0.0;
        return;
    }

    double r3 = r_mag * r_mag * r_mag;
    double r5 = r3 * r_mag * r_mag;
    double z2 = r[2] * r[2];
    double r2 = r_mag * r_mag;

    /* Central gravity */
    double fac_c = -GEN_MU / r3;
    /* J2 perturbation */
    double fac_j2 = 1.5 * GEN_J2 * GEN_MU * (GEN_RE * GEN_RE) / r5;
    double j2_coeff = 5.0 * z2 / r2 - 1.0;

    a_out[0] = fac_c * r[0] + fac_j2 * j2_coeff * r[0];
    a_out[1] = fac_c * r[1] + fac_j2 * j2_coeff * r[1];
    a_out[2] = fac_c * r[2] + fac_j2 * (j2_coeff * r[2] - 2.0 * r[2]);
}

/* --- RK4 шаг --- */

static inline void rk4_step(const double r[3], const double v[3], double dt,
                            double r_out[3], double v_out[3])
{
    double k1r[3], k1v[3], k2r[3], k2v[3];
    double k3r[3], k3v[3], k4r[3], k4v[3];
    double tmp[3];

    /* k1 */
    j2_acceleration(r, k1v);
    k1r[0] = v[0]; k1r[1] = v[1]; k1r[2] = v[2];

    /* k2 */
    tmp[0] = r[0] + 0.5*dt*k1r[0];
    tmp[1] = r[1] + 0.5*dt*k1r[1];
    tmp[2] = r[2] + 0.5*dt*k1r[2];
    j2_acceleration(tmp, k2v);
    k2r[0] = v[0] + 0.5*dt*k1v[0];
    k2r[1] = v[1] + 0.5*dt*k1v[1];
    k2r[2] = v[2] + 0.5*dt*k1v[2];

    /* k3 */
    tmp[0] = r[0] + 0.5*dt*k2r[0];
    tmp[1] = r[1] + 0.5*dt*k2r[1];
    tmp[2] = r[2] + 0.5*dt*k2r[2];
    j2_acceleration(tmp, k3v);
    k3r[0] = v[0] + 0.5*dt*k2v[0];
    k3r[1] = v[1] + 0.5*dt*k2v[1];
    k3r[2] = v[2] + 0.5*dt*k2v[2];

    /* k4 */
    tmp[0] = r[0] + dt*k3r[0];
    tmp[1] = r[1] + dt*k3r[1];
    tmp[2] = r[2] + dt*k3r[2];
    j2_acceleration(tmp, k4v);
    k4r[0] = v[0] + dt*k3v[0];
    k4r[1] = v[1] + dt*k3v[1];
    k4r[2] = v[2] + dt*k3v[2];

    /* Итог */
    double dt6 = dt / 6.0;
    r_out[0] = r[0] + dt6*(k1r[0] + 2.0*k2r[0] + 2.0*k3r[0] + k4r[0]);
    r_out[1] = r[1] + dt6*(k1r[1] + 2.0*k2r[1] + 2.0*k3r[1] + k4r[1]);
    r_out[2] = r[2] + dt6*(k1r[2] + 2.0*k2r[2] + 2.0*k3r[2] + k4r[2]);
    v_out[0] = v[0] + dt6*(k1v[0] + 2.0*k2v[0] + 2.0*k3v[0] + k4v[0]);
    v_out[1] = v[1] + dt6*(k1v[1] + 2.0*k2v[1] + 2.0*k3v[1] + k4v[1]);
    v_out[2] = v[2] + dt6*(k1v[2] + 2.0*k2v[2] + 2.0*k3v[2] + k4v[2]);
}

/* --- Публичная функция пропагации --- */

void propagate_j2(const double r0[3], const double v0[3], double dt_sec,
                  double r_out[3], double v_out[3])
{
    if (fabs(dt_sec) < 1e-12) {
        r_out[0] = r0[0]; r_out[1] = r0[1]; r_out[2] = r0[2];
        v_out[0] = v0[0]; v_out[1] = v0[1]; v_out[2] = v0[2];
        return;
    }

    int n_sub = (int)ceil(fabs(dt_sec) / GEN_MAX_STEP_S);
    if (n_sub < 2) n_sub = 2;
    double dt_sub = dt_sec / n_sub;

    double r[3], v[3];
    r[0] = r0[0]; r[1] = r0[1]; r[2] = r0[2];
    v[0] = v0[0]; v[1] = v0[1]; v[2] = v0[2];

    for (int i = 0; i < n_sub; i++) {
        rk4_step(r, v, dt_sub, r, v);
    }

    r_out[0] = r[0]; r_out[1] = r[1]; r_out[2] = r[2];
    v_out[0] = v[0]; v_out[1] = v[1]; v_out[2] = v[2];
}
