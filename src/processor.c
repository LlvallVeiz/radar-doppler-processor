#include "rdp_processor.h"

#include <stdlib.h>

#include "rdp_fft.h"

int rdp_range_doppler_map(const rdp_params *p, const cplx *iq, cplx *map) {
    if (!p || !iq || !map) {
        return -1;
    }
    size_t nr = p->n_range;
    size_t np = p->n_pulses;
    double *win_r = malloc(nr * sizeof(double));
    double *win_d = malloc(np * sizeof(double));
    cplx *work = malloc(nr * np * sizeof(cplx));
    cplx *column = malloc(np * sizeof(cplx));
    if (!win_r || !win_d || !work || !column) {
        free(win_r);
        free(win_d);
        free(work);
        free(column);
        return -1;
    }
    rdp_hann_window(win_r, nr);
    rdp_hann_window(win_d, np);
    double gain_r = 0.0, gain_d = 0.0;
    for (size_t i = 0; i < nr; i++) gain_r += win_r[i];
    for (size_t i = 0; i < np; i++) gain_d += win_d[i];

    /* Fast time: window + range FFT for every pulse. */
    for (size_t pulse = 0; pulse < np; pulse++) {
        cplx *row = &work[pulse * nr];
        for (size_t n = 0; n < nr; n++) {
            row[n] = cplx_scale(iq[pulse * nr + n], win_r[n]);
        }
        if (rdp_fft_forward(row, nr) != 0) {
            free(win_r); free(win_d); free(work); free(column);
            return -1;
        }
    }

    /* Slow time: window + Doppler FFT for every range bin, then
     * fftshift so negative velocities come first. */
    double norm = 1.0 / (gain_r * gain_d);
    for (size_t bin = 0; bin < nr; bin++) {
        for (size_t pulse = 0; pulse < np; pulse++) {
            column[pulse] =
                cplx_scale(work[pulse * nr + bin], win_d[pulse]);
        }
        if (rdp_fft_forward(column, np) != 0) {
            free(win_r); free(win_d); free(work); free(column);
            return -1;
        }
        for (size_t k = 0; k < np; k++) {
            size_t row = (k + np / 2) % np; /* fftshift */
            map[row * nr + bin] = cplx_scale(column[k], norm);
        }
    }

    free(win_r);
    free(win_d);
    free(work);
    free(column);
    return 0;
}

void rdp_power_map(const rdp_params *p, const cplx *map, double *power) {
    size_t total = p->n_range * p->n_pulses;
    for (size_t i = 0; i < total; i++) {
        power[i] = cplx_abs2(map[i]);
    }
}

long rdp_doppler_bin_of_row(const rdp_params *p, size_t row) {
    return (long)row - (long)(p->n_pulses / 2);
}

double rdp_velocity_of_row(const rdp_params *p, size_t row) {
    return (double)rdp_doppler_bin_of_row(p, row) *
           rdp_velocity_resolution_mps(p);
}

double rdp_range_of_bin(const rdp_params *p, size_t range_bin) {
    return (double)range_bin * rdp_range_resolution_m(p);
}

int rdp_in_mti_notch(const rdp_params *p, size_t row, size_t half_width) {
    long bin = rdp_doppler_bin_of_row(p, row);
    long hw = (long)half_width;
    return bin >= -hw && bin <= hw;
}
