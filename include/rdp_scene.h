#ifndef RDP_SCENE_H
#define RDP_SCENE_H

#include <stddef.h>
#include <stdint.h>

#include "rdp_complex.h"

/**
 * Radar / waveform parameters for the synthetic pulse-Doppler scene.
 *
 * The model is deliberately the textbook one: fast-time samples within
 * a pulse carry a tone whose frequency encodes target range (as in an
 * FMCW beat signal or a pulse-compressed return), and the pulse-to-pulse
 * phase progression encodes Doppler shift, hence radial velocity.
 */
typedef struct {
    size_t n_range;      /* fast-time samples per pulse (power of two) */
    size_t n_pulses;     /* slow-time pulses in the CPI (power of two) */
    double sample_rate_hz; /* fast-time sample rate Fs */
    double prf_hz;         /* pulse repetition frequency */
    double carrier_hz;     /* carrier frequency fc */
    double noise_sigma;    /* per-quadrature (I and Q) noise std-dev */
    uint64_t seed;         /* RNG seed for the noise */
} rdp_params;

typedef struct {
    double range_m;
    double velocity_mps; /* positive = closing */
    double amplitude;
} rdp_target;

#define RDP_MAX_TARGETS 16
#define RDP_MAX_CLUTTER 16

typedef struct {
    rdp_target targets[RDP_MAX_TARGETS];
    size_t n_targets;
    /* Static clutter points: same struct, velocity forced to zero. */
    rdp_target clutter[RDP_MAX_CLUTTER];
    size_t n_clutter;
} rdp_scene;

/** Default 24 GHz scene geometry: 128 range bins x 64 pulses. */
rdp_params rdp_default_params(void);

/** Three moving targets plus three strong static clutter points. */
rdp_scene rdp_default_scene(void);

double rdp_wavelength_m(const rdp_params *p);
/** Range bin spacing c / (2*Fs), metres. */
double rdp_range_resolution_m(const rdp_params *p);
/** Velocity bin spacing lambda*PRF / (2*Np), m/s. */
double rdp_velocity_resolution_mps(const rdp_params *p);
/** Unambiguous velocity limit lambda*PRF / 4, m/s. */
double rdp_max_velocity_mps(const rdp_params *p);
/** Doppler shift for a radial velocity: fd = 2*v/lambda, Hz. */
double rdp_doppler_hz(const rdp_params *p, double velocity_mps);

/**
 * Generate the synthetic IQ cube into iq[pulse * n_range + sample].
 * Each scatterer contributes amplitude * exp(j*(range phase + Doppler
 * phase)); complex Gaussian noise with per-quadrature sigma is added.
 * Returns 0 on success, -1 on invalid parameters.
 */
int rdp_generate_iq(const rdp_params *p, const rdp_scene *scene, cplx *iq);

#endif /* RDP_SCENE_H */
