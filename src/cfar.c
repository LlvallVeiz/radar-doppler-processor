#include "rdp_cfar.h"

#include <math.h>
#include <stdlib.h>

#include "rdp_processor.h"

rdp_cfar_config rdp_default_cfar(void) {
    rdp_cfar_config cfg;
    cfg.guard_range = 2;
    cfg.guard_doppler = 2;
    cfg.train_range = 4;
    cfg.train_doppler = 4;
    cfg.pfa = 1e-4;
    cfg.notch_half_width = 1;
    return cfg;
}

double rdp_cfar_alpha(size_t n_train, double pfa) {
    if (n_train == 0 || pfa <= 0.0 || pfa >= 1.0) {
        return INFINITY;
    }
    double n = (double)n_train;
    return n * (pow(pfa, -1.0 / n) - 1.0);
}

int rdp_ca_cfar_2d(const rdp_params *p, const double *power,
                   const rdp_cfar_config *cfg,
                   double *threshold, double *noise_est,
                   unsigned char *detect) {
    if (!p || !power || !cfg) {
        return -1;
    }
    long nr = (long)p->n_range;
    long np = (long)p->n_pulses;
    long gr = (long)cfg->guard_range, gd = (long)cfg->guard_doppler;
    long wr = gr + (long)cfg->train_range;
    long wd = gd + (long)cfg->train_doppler;

    for (long row = 0; row < np; row++) {
        for (long bin = 0; bin < nr; bin++) {
            size_t idx = (size_t)row * (size_t)nr + (size_t)bin;
            if (threshold) threshold[idx] = INFINITY;
            if (noise_est) noise_est[idx] = 0.0;
            if (detect) detect[idx] = 0;

            if (rdp_in_mti_notch(p, (size_t)row, cfg->notch_half_width)) {
                continue; /* static clutter zone: never a detection */
            }
            if (bin - wr < 0 || bin + wr >= nr || row - wd < 0 ||
                row + wd >= np) {
                continue; /* full training window must fit */
            }

            double sum = 0.0;
            size_t count = 0;
            for (long dr = -wd; dr <= wd; dr++) {
                long trow = row + dr;
                if (rdp_in_mti_notch(p, (size_t)trow,
                                     cfg->notch_half_width)) {
                    continue; /* keep clutter out of the noise estimate */
                }
                for (long dc = -wr; dc <= wr; dc++) {
                    if (labs(dc) <= gr && labs(dr) <= gd) {
                        continue; /* guard cells + CUT */
                    }
                    sum += power[(size_t)trow * (size_t)nr +
                                 (size_t)(bin + dc)];
                    count++;
                }
            }
            if (count == 0) {
                continue;
            }
            double noise = sum / (double)count;
            double thr = rdp_cfar_alpha(count, cfg->pfa) * noise;
            if (threshold) threshold[idx] = thr;
            if (noise_est) noise_est[idx] = noise;
            if (detect && power[idx] > thr) {
                detect[idx] = 1;
            }
        }
    }
    return 0;
}

static int cmp_detection_power_desc(const void *a, const void *b) {
    double pa = ((const rdp_detection *)a)->power;
    double pb = ((const rdp_detection *)b)->power;
    if (pa < pb) return 1;
    if (pa > pb) return -1;
    return 0;
}

size_t rdp_find_detections(const rdp_params *p, const double *power,
                           const double *threshold, const double *noise_est,
                           const unsigned char *detect,
                           size_t min_separation,
                           rdp_detection *out, size_t max_out) {
    size_t nr = p->n_range, np = p->n_pulses;
    rdp_detection *cand = malloc(nr * np * sizeof(rdp_detection));
    if (!cand) {
        return 0;
    }
    size_t n_cand = 0;
    for (size_t row = 0; row < np; row++) {
        for (size_t bin = 0; bin < nr; bin++) {
            size_t idx = row * nr + bin;
            if (!detect[idx]) {
                continue;
            }
            /* Local maximum in the 3x3 neighbourhood, so one target
             * produces one candidate instead of a plateau of hits. */
            int is_max = 1;
            for (long dr = -1; dr <= 1 && is_max; dr++) {
                for (long dc = -1; dc <= 1; dc++) {
                    if (dr == 0 && dc == 0) continue;
                    long r2 = (long)row + dr, c2 = (long)bin + dc;
                    if (r2 < 0 || c2 < 0 || r2 >= (long)np ||
                        c2 >= (long)nr) {
                        continue;
                    }
                    if (power[(size_t)r2 * nr + (size_t)c2] > power[idx]) {
                        is_max = 0;
                        break;
                    }
                }
            }
            if (!is_max) {
                continue;
            }
            rdp_detection d;
            d.range_bin = bin;
            d.doppler_row = row;
            d.range_m = rdp_range_of_bin(p, bin);
            d.velocity_mps = rdp_velocity_of_row(p, row);
            d.power = power[idx];
            d.threshold = threshold ? threshold[idx] : 0.0;
            double noise = noise_est ? noise_est[idx] : 0.0;
            d.snr_db = (noise > 0.0 && power[idx] > 0.0)
                           ? 10.0 * log10(power[idx] / noise)
                           : 0.0;
            cand[n_cand++] = d;
        }
    }

    qsort(cand, n_cand, sizeof(rdp_detection), cmp_detection_power_desc);

    size_t written = 0;
    for (size_t i = 0; i < n_cand && written < max_out; i++) {
        int suppressed = 0;
        for (size_t j = 0; j < written; j++) {
            long dr = labs((long)cand[i].doppler_row -
                           (long)out[j].doppler_row);
            long dc = labs((long)cand[i].range_bin -
                           (long)out[j].range_bin);
            long cheb = dr > dc ? dr : dc;
            if (cheb <= (long)min_separation) {
                suppressed = 1;
                break;
            }
        }
        if (!suppressed) {
            out[written++] = cand[i];
        }
    }
    free(cand);
    return written;
}
