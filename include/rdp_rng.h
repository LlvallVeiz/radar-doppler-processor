#ifndef RDP_RNG_H
#define RDP_RNG_H

#include <stdint.h>

/**
 * Deterministic xorshift64* generator with a Box-Muller Gaussian.
 * Implemented from scratch so every demo/test run is reproducible
 * from its seed on any platform, with no libc rand() differences.
 */
typedef struct {
    uint64_t state;
    int has_spare;
    double spare;
} rdp_rng;

void rdp_rng_seed(rdp_rng *rng, uint64_t seed);
uint64_t rdp_rng_next_u64(rdp_rng *rng);
/** Uniform in [0, 1). */
double rdp_rng_uniform(rdp_rng *rng);
/** Standard normal sample (mean 0, variance 1). */
double rdp_rng_gaussian(rdp_rng *rng);

#endif /* RDP_RNG_H */
