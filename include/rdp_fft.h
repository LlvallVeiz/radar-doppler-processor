#ifndef RDP_FFT_H
#define RDP_FFT_H

#include <stddef.h>

#include "rdp_complex.h"

/**
 * In-place iterative radix-2 FFT (decimation in time, bit-reversal
 * permutation). n must be a power of two.
 *
 * Forward transform uses the engineering convention
 *   X[k] = sum_n x[n] * exp(-j*2*pi*k*n/N)
 * and is unscaled; the inverse applies the 1/N factor, so
 * inverse(forward(x)) == x.
 *
 * Returns 0 on success, -1 if n is not a power of two (or is 0).
 */
int rdp_fft_forward(cplx *x, size_t n);
int rdp_fft_inverse(cplx *x, size_t n);

/** Periodic Hann coefficient w[i] = 0.5 - 0.5*cos(2*pi*i/n), i in [0, n). */
double rdp_hann_coeff(size_t i, size_t n);

/** Fill w[0..n) with periodic Hann coefficients. */
void rdp_hann_window(double *w, size_t n);

#endif /* RDP_FFT_H */
