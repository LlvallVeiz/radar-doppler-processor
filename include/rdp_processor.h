#ifndef RDP_PROCESSOR_H
#define RDP_PROCESSOR_H

#include <stddef.h>

#include "rdp_complex.h"
#include "rdp_scene.h"

/**
 * Range-Doppler processing chain:
 *   IQ cube -> Hann (fast time) -> range FFT per pulse
 *           -> Hann (slow time) -> Doppler FFT per range bin
 *           -> fftshift so zero Doppler sits at row n_pulses/2.
 *
 * The map is normalised by the Hann coherent gain in both dimensions,
 * so a bin-centred scatterer peaks at approximately its own amplitude.
 * Map layout: map[doppler_row * n_range + range_bin], where
 * doppler_row 0 is the most negative velocity.
 */
int rdp_range_doppler_map(const rdp_params *p, const cplx *iq, cplx *map);

/** Power map |map|^2 into power[] (same layout). */
void rdp_power_map(const rdp_params *p, const cplx *map, double *power);

/** Signed Doppler bin for a shifted row: row - n_pulses/2. */
long rdp_doppler_bin_of_row(const rdp_params *p, size_t row);

/** Velocity (m/s) represented by a shifted Doppler row. */
double rdp_velocity_of_row(const rdp_params *p, size_t row);

/** Range (m) represented by a range bin. */
double rdp_range_of_bin(const rdp_params *p, size_t range_bin);

/**
 * MTI zero-Doppler notch test: true when the row lies within
 * +/- half_width bins of zero Doppler, where static clutter lives.
 */
int rdp_in_mti_notch(const rdp_params *p, size_t row, size_t half_width);

#endif /* RDP_PROCESSOR_H */
