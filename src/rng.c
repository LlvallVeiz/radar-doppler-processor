#include "rdp_rng.h"

#include <math.h>

#define RDP_PI 3.14159265358979323846

/* xorshift64* (Marsaglia/Vigna): period 2^64 - 1, fully deterministic. */
void rdp_rng_seed(rdp_rng *rng, uint64_t seed) {
    /* Zero is a fixed point of xorshift; remap it. */
    rng->state = seed ? seed : 0x9E3779B97F4A7C15ULL;
    rng->has_spare = 0;
    rng->spare = 0.0;
    /* Warm up so nearby seeds decorrelate immediately. */
    for (int i = 0; i < 8; i++) {
        (void)rdp_rng_next_u64(rng);
    }
}

uint64_t rdp_rng_next_u64(rdp_rng *rng) {
    uint64_t x = rng->state;
    x ^= x >> 12;
    x ^= x << 25;
    x ^= x >> 27;
    rng->state = x;
    return x * 0x2545F4914F6CDD1DULL;
}

double rdp_rng_uniform(rdp_rng *rng) {
    /* Top 53 bits -> double in [0, 1). */
    return (double)(rdp_rng_next_u64(rng) >> 11) * (1.0 / 9007199254740992.0);
}

double rdp_rng_gaussian(rdp_rng *rng) {
    if (rng->has_spare) {
        rng->has_spare = 0;
        return rng->spare;
    }
    /* Box-Muller transform. */
    double u1;
    do {
        u1 = rdp_rng_uniform(rng);
    } while (u1 <= 1e-300);
    double u2 = rdp_rng_uniform(rng);
    double r = sqrt(-2.0 * log(u1));
    double theta = 2.0 * RDP_PI * u2;
    rng->spare = r * sin(theta);
    rng->has_spare = 1;
    return r * cos(theta);
}
