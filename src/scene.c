#include "rdp_scene.h"

#include <math.h>

#include "rdp_rng.h"

#define RDP_C_MPS 299792458.0

rdp_params rdp_default_params(void) {
    rdp_params p;
    p.n_range = 128;
    p.n_pulses = 64;
    p.sample_rate_hz = 20.0e6; /* 7.49 m range bins */
    p.prf_hz = 2000.0;
    p.carrier_hz = 24.0e9; /* K-band, lambda ~ 12.5 mm */
    p.noise_sigma = 0.10;
    p.seed = 20261223ULL;
    return p;
}

rdp_scene rdp_default_scene(void) {
    rdp_scene s = {0};
    /* Moving targets (range m, velocity m/s, amplitude). Velocities sit
     * close to Doppler bin centres so estimates are easy to audit. */
    s.targets[0] = (rdp_target){315.0, 3.51, 1.00};
    s.targets[1] = (rdp_target){517.5, -2.15, 0.65};
    s.targets[2] = (rdp_target){705.0, 1.37, 0.50};
    s.n_targets = 3;
    /* Static clutter, up to 3x stronger than the strongest target:
     * buildings, fences, parked vehicles. MTI must reject these. */
    s.clutter[0] = (rdp_target){150.0, 0.0, 3.0};
    s.clutter[1] = (rdp_target){412.5, 0.0, 2.4};
    s.clutter[2] = (rdp_target){847.5, 0.0, 2.0};
    s.n_clutter = 3;
    return s;
}

double rdp_wavelength_m(const rdp_params *p) {
    return RDP_C_MPS / p->carrier_hz;
}

double rdp_range_resolution_m(const rdp_params *p) {
    return RDP_C_MPS / (2.0 * p->sample_rate_hz);
}

double rdp_velocity_resolution_mps(const rdp_params *p) {
    return rdp_wavelength_m(p) * p->prf_hz / (2.0 * (double)p->n_pulses);
}

double rdp_max_velocity_mps(const rdp_params *p) {
    return rdp_wavelength_m(p) * p->prf_hz / 4.0;
}

double rdp_doppler_hz(const rdp_params *p, double velocity_mps) {
    return 2.0 * velocity_mps / rdp_wavelength_m(p);
}

static void add_scatterer(const rdp_params *p, const rdp_target *t,
                          cplx *iq) {
    double range_bin = t->range_m / rdp_range_resolution_m(p);
    double fd = rdp_doppler_hz(p, t->velocity_mps);
    for (size_t pulse = 0; pulse < p->n_pulses; pulse++) {
        double doppler_phase = 2.0 * RDP_PI * fd * (double)pulse / p->prf_hz;
        for (size_t n = 0; n < p->n_range; n++) {
            double range_phase =
                2.0 * RDP_PI * range_bin * (double)n / (double)p->n_range;
            size_t idx = pulse * p->n_range + n;
            iq[idx] = cplx_add(
                iq[idx],
                cplx_from_polar(t->amplitude, range_phase + doppler_phase));
        }
    }
}

int rdp_generate_iq(const rdp_params *p, const rdp_scene *scene, cplx *iq) {
    if (!p || !scene || !iq || p->n_range == 0 || p->n_pulses == 0) {
        return -1;
    }
    size_t total = p->n_range * p->n_pulses;
    for (size_t i = 0; i < total; i++) {
        iq[i] = cplx_make(0.0, 0.0);
    }
    for (size_t i = 0; i < scene->n_targets; i++) {
        add_scatterer(p, &scene->targets[i], iq);
    }
    for (size_t i = 0; i < scene->n_clutter; i++) {
        rdp_target c = scene->clutter[i];
        c.velocity_mps = 0.0; /* clutter is static by definition */
        add_scatterer(p, &c, iq);
    }
    if (p->noise_sigma > 0.0) {
        rdp_rng rng;
        rdp_rng_seed(&rng, p->seed);
        for (size_t i = 0; i < total; i++) {
            iq[i].re += p->noise_sigma * rdp_rng_gaussian(&rng);
            iq[i].im += p->noise_sigma * rdp_rng_gaussian(&rng);
        }
    }
    return 0;
}
