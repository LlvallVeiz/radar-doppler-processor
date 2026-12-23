#ifndef RDP_CFAR_H
#define RDP_CFAR_H

#include <stddef.h>

#include "rdp_scene.h"

/**
 * Two-dimensional cell-averaging CFAR (CA-CFAR) over the power map.
 *
 * For each cell under test (CUT), the noise level is estimated from a
 * ring of training cells separated from the CUT by guard cells (which
 * keep target energy spilling into neighbouring bins out of the
 * estimate). The threshold is alpha * mean(training power) with
 *   alpha = N * (Pfa^(-1/N) - 1)
 * for N training cells, the standard CA-CFAR result for square-law
 * detected exponential noise (Rohling, 1983).
 *
 * Cells inside the MTI notch are never declared detections, and
 * training cells inside the notch are excluded from the estimate so
 * strong static clutter cannot raise thresholds for moving targets.
 */
typedef struct {
    size_t guard_range;
    size_t guard_doppler;
    size_t train_range;
    size_t train_doppler;
    double pfa;            /* design false-alarm probability per cell */
    size_t notch_half_width; /* MTI notch half width, Doppler bins */
} rdp_cfar_config;

typedef struct {
    size_t range_bin;
    size_t doppler_row; /* shifted row, zero Doppler = n_pulses/2 */
    double range_m;
    double velocity_mps;
    double power;
    double threshold;
    double snr_db; /* 10*log10(power / local noise estimate) */
} rdp_detection;

rdp_cfar_config rdp_default_cfar(void);

/** CA-CFAR threshold multiplier for N training cells at design Pfa. */
double rdp_cfar_alpha(size_t n_train, double pfa);

/**
 * Run CA-CFAR over power[]. threshold[] receives the per-cell threshold
 * (INFINITY where the full training window does not fit or the cell is
 * in the notch), noise_est[] the local training-cell mean power, and
 * detect[] 1 where power exceeds threshold. Any output may be NULL.
 */
int rdp_ca_cfar_2d(const rdp_params *p, const double *power,
                   const rdp_cfar_config *cfg,
                   double *threshold, double *noise_est,
                   unsigned char *detect);

/**
 * Extract detections: CFAR hits that are local maxima, sorted by power
 * descending, with non-maximum suppression within min_separation bins
 * (Chebyshev distance). Returns the number written to out[].
 */
size_t rdp_find_detections(const rdp_params *p, const double *power,
                           const double *threshold, const double *noise_est,
                           const unsigned char *detect,
                           size_t min_separation,
                           rdp_detection *out, size_t max_out);

#endif /* RDP_CFAR_H */
