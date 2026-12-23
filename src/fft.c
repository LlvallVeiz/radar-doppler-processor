#include "rdp_fft.h"

#include <math.h>

static int is_power_of_two(size_t n) {
    return n != 0 && (n & (n - 1)) == 0;
}

static void bit_reverse_permute(cplx *x, size_t n) {
    for (size_t i = 1, j = 0; i < n; i++) {
        size_t bit = n >> 1;
        for (; j & bit; bit >>= 1) {
            j ^= bit;
        }
        j ^= bit;
        if (i < j) {
            cplx tmp = x[i];
            x[i] = x[j];
            x[j] = tmp;
        }
    }
}

static int fft_core(cplx *x, size_t n, int inverse) {
    if (!is_power_of_two(n)) {
        return -1;
    }
    if (n == 1) {
        return 0;
    }
    bit_reverse_permute(x, n);
    double sign = inverse ? 1.0 : -1.0;
    for (size_t len = 2; len <= n; len <<= 1) {
        double ang = sign * 2.0 * RDP_PI / (double)len;
        cplx wlen = cplx_make(cos(ang), sin(ang));
        for (size_t i = 0; i < n; i += len) {
            cplx w = cplx_make(1.0, 0.0);
            for (size_t k = 0; k < len / 2; k++) {
                cplx u = x[i + k];
                cplx v = cplx_mul(x[i + k + len / 2], w);
                x[i + k] = cplx_add(u, v);
                x[i + k + len / 2] = cplx_sub(u, v);
                w = cplx_mul(w, wlen);
            }
        }
    }
    if (inverse) {
        for (size_t i = 0; i < n; i++) {
            x[i] = cplx_scale(x[i], 1.0 / (double)n);
        }
    }
    return 0;
}

int rdp_fft_forward(cplx *x, size_t n) {
    return fft_core(x, n, 0);
}

int rdp_fft_inverse(cplx *x, size_t n) {
    return fft_core(x, n, 1);
}

double rdp_hann_coeff(size_t i, size_t n) {
    if (n == 0) {
        return 0.0;
    }
    /* Periodic form (denominator n, not n-1): correct for FFT spectral
     * analysis, where the window is one period of a repeating signal. */
    return 0.5 - 0.5 * cos(2.0 * RDP_PI * (double)i / (double)n);
}

void rdp_hann_window(double *w, size_t n) {
    for (size_t i = 0; i < n; i++) {
        w[i] = rdp_hann_coeff(i, n);
    }
}
