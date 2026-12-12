/*
 * rng.c — Генератор псевдослучайных чисел Xoroshiro128+.
 *
 * Быстрый, период > 2^128, воспроизводимый с seed.
 * Используется вместо NumPy random для полного контроля на C-стороне.
 *
 * Референс: https://prng.di.unimi.it/xoroshiro128plus.c
 */
#include "generator.h"

/* --- Вспомогательные функции --- */

static inline uint64_t rotl(const uint64_t x, int k) {
    return (x << k) | (x >> (64 - k));
}

/* --- ГСЧ: Xoroshiro128+ --- */

void rng_seed(RngState *rng, uint64_t seed) {
    /* SplitMix64 для инициализации из одного seed */
    uint64_t z = seed;
    rng->s[0] = z += 0x9e3779b97f4a7c15;
    rng->s[0] = (rng->s[0] ^ (rng->s[0] >> 30)) * 0xbf58476d1ce4e5b9;
    rng->s[0] = (rng->s[0] ^ (rng->s[0] >> 27)) * 0x94d049bb133111eb;
    rng->s[0] = rng->s[0] ^ (rng->s[0] >> 31);

    rng->s[1] = z += 0x9e3779b97f4a7c15;
    rng->s[1] = (rng->s[1] ^ (rng->s[1] >> 30)) * 0xbf58476d1ce4e5b9;
    rng->s[1] = (rng->s[1] ^ (rng->s[1] >> 27)) * 0x94d049bb133111eb;
    rng->s[1] = rng->s[1] ^ (rng->s[1] >> 31);
}

uint64_t rng_next_u64(RngState *rng) {
    const uint64_t s0 = rng->s[0];
    uint64_t s1 = rng->s[1];
    const uint64_t result = s0 + s1;
    s1 ^= s0;
    rng->s[0] = rotl(s0, 24) ^ s1 ^ (s1 << 16);
    rng->s[1] = rotl(s1, 37);
    return result;
}

double rng_uniform(RngState *rng) {
    /* [0, 1) через 53-битную дробную часть */
    return (rng_next_u64(rng) >> 11) * (1.0 / 9007199254740992.0);
}

double rng_uniform_range(RngState *rng, double lo, double hi) {
    return lo + rng_uniform(rng) * (hi - lo);
}
