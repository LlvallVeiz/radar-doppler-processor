#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "rdp_cfar.h"
#include "rdp_fft.h"
#include "rdp_processor.h"
#include "rdp_rng.h"
#include "rdp_scene.h"
#include "test_util.h"

/* ---------- FFT ---------- */

static void test_fft_impulse_and_constant(void) {
    cplx x[8] = {{1, 0}};
    CHECK(rdp_fft_forward(x, 8) == 0, "fft impulse runs");
    for (int k = 0; k < 8; k++) {
        CHECK_CLOSE(x[k].re, 1.0, 1e-12, "impulse -> flat spectrum (re)");
        CHECK_CLOSE(x[k].im, 0.0, 1e-12, "impulse -> flat spectrum (im)");
    }
    cplx y[8];
    for (int i = 0; i < 8; i++) y[i] = cplx_make(1.0, 0.0);
    CHECK(rdp_fft_forward(y, 8) == 0, "fft constant runs");
    CHECK_CLOSE(y[0].re, 8.0, 1e-12, "constant -> DC = N");
    for (int k = 1; k < 8; k++) {
        CHECK_CLOSE(cplx_abs(y[k]), 0.0, 1e-12, "constant -> no AC bins");
    }
}

static void test_fft_vs_naive_dft(void) {
    enum { N = 16 };
    rdp_rng rng;
    rdp_rng_seed(&rng, 42);
    cplx x[N], orig[N];
    for (int i = 0; i < N; i++) {
        x[i] = cplx_make(rdp_rng_gaussian(&rng), rdp_rng_gaussian(&rng));
        orig[i] = x[i];
    }
    CHECK(rdp_fft_forward(x, N) == 0, "fft random runs");
    for (int k = 0; k < N; k++) {
        cplx sum = cplx_make(0.0, 0.0);
        for (int n = 0; n < N; n++) {
            double ang = -2.0 * RDP_PI * k * n / N;
            sum = cplx_add(sum, cplx_mul(orig[n],
                                         cplx_make(cos(ang), sin(ang))));
        }
        CHECK_CLOSE(x[k].re, sum.re, 1e-9, "fft matches naive DFT (re)");
        CHECK_CLOSE(x[k].im, sum.im, 1e-9, "fft matches naive DFT (im)");
    }
    /* Parseval: sum|x|^2 = (1/N) sum|X|^2 */
    double time_e = 0.0, freq_e = 0.0;
    for (int i = 0; i < N; i++) {
        time_e += cplx_abs2(orig[i]);
        freq_e += cplx_abs2(x[i]);
    }
    CHECK_CLOSE(freq_e / N, time_e, 1e-9, "Parseval identity");
    /* Round trip */
    CHECK(rdp_fft_inverse(x, N) == 0, "ifft runs");
    for (int i = 0; i < N; i++) {
        CHECK_CLOSE(x[i].re, orig[i].re, 1e-12, "ifft(fft(x)) == x (re)");
        CHECK_CLOSE(x[i].im, orig[i].im, 1e-12, "ifft(fft(x)) == x (im)");
    }
}

static void test_fft_tone_and_reject(void) {
    enum { N = 64, BIN = 5 };
    cplx x[N];
    for (int n = 0; n < N; n++) {
        x[n] = cplx_from_polar(2.0, 2.0 * RDP_PI * BIN * n / N);
    }
    CHECK(rdp_fft_forward(x, N) == 0, "fft tone runs");
    CHECK_CLOSE(cplx_abs(x[BIN]), 2.0 * N, 1e-9, "tone peak = A*N at bin");
    double leak = 0.0;
    for (int k = 0; k < N; k++) {
        if (k != BIN) leak += cplx_abs(x[k]);
    }
    CHECK(leak < 1e-9, "bin-centred tone has no leakage");
    cplx bad[12] = {{0, 0}};
    CHECK(rdp_fft_forward(bad, 12) == -1, "non-power-of-two rejected");
    CHECK(rdp_fft_forward(bad, 0) == -1, "zero length rejected");
    cplx one[1] = {{3.0, -1.0}};
    CHECK(rdp_fft_forward(one, 1) == 0 && one[0].re == 3.0,
          "length-1 fft is identity");
}

/* ---------- Window & RNG ---------- */

static void test_hann(void) {
    enum { N = 128 };
    double w[N];
    rdp_hann_window(w, N);
    CHECK_CLOSE(w[0], 0.0, 1e-15, "hann starts at 0");
    CHECK_CLOSE(w[N / 2], 1.0, 1e-15, "hann peaks at centre");
    double sum = 0.0;
    for (int i = 0; i < N; i++) sum += w[i];
    CHECK_CLOSE(sum, N / 2.0, 1e-9, "periodic hann sum = N/2");
    for (int i = 1; i < N; i++) {
        CHECK_CLOSE(w[i], w[N - i], 1e-15, "hann symmetry");
    }
}

static void test_rng(void) {
    rdp_rng a, b;
    rdp_rng_seed(&a, 1234);
    rdp_rng_seed(&b, 1234);
    int identical = 1;
    for (int i = 0; i < 1000; i++) {
        if (rdp_rng_next_u64(&a) != rdp_rng_next_u64(&b)) identical = 0;
    }
    CHECK(identical, "same seed -> identical stream");
    rdp_rng_seed(&a, 99);
    double mean = 0.0, var = 0.0;
    const int m = 20000;
    for (int i = 0; i < m; i++) {
        double g = rdp_rng_gaussian(&a);
        mean += g;
        var += g * g;
    }
    mean /= m;
    var = var / m - mean * mean;
    CHECK_CLOSE(mean, 0.0, 0.03, "gaussian mean ~ 0");
    CHECK_CLOSE(var, 1.0, 0.05, "gaussian variance ~ 1");
    rdp_rng_seed(&a, 7);
    int in_range = 1;
    for (int i = 0; i < 10000; i++) {
        double u = rdp_rng_uniform(&a);
        if (u < 0.0 || u >= 1.0) in_range = 0;
    }
    CHECK(in_range, "uniform stays in [0,1)");
}

/* ---------- Parameters ---------- */

static void test_params(void) {
    rdp_params p = rdp_default_params();
    CHECK_CLOSE(rdp_wavelength_m(&p), 0.012491, 1e-6, "lambda at 24 GHz");
    CHECK_CLOSE(rdp_range_resolution_m(&p), 7.4948, 1e-3,
                "range bin c/(2Fs)");
    CHECK_CLOSE(rdp_velocity_resolution_mps(&p), 0.19517, 1e-4,
                "velocity bin lambda*PRF/(2Np)");
    CHECK_CLOSE(rdp_max_velocity_mps(&p), 6.2456, 1e-3,
                "unambiguous velocity lambda*PRF/4");
    CHECK_CLOSE(rdp_doppler_hz(&p, rdp_velocity_resolution_mps(&p)),
                p.prf_hz / (double)p.n_pulses, 1e-9,
                "one velocity bin = PRF/Np Hz");
    CHECK(rdp_in_mti_notch(&p, p.n_pulses / 2, 1), "zero Doppler in notch");
    CHECK(rdp_in_mti_notch(&p, p.n_pulses / 2 + 1, 1), "+1 bin in notch");
    CHECK(!rdp_in_mti_notch(&p, p.n_pulses / 2 + 2, 1), "+2 bins outside");
    CHECK_CLOSE(rdp_velocity_of_row(&p, p.n_pulses / 2), 0.0, 1e-15,
                "centre row is zero velocity");
    CHECK(rdp_velocity_of_row(&p, 0) < 0.0, "first row negative velocity");
}

/* ---------- CFAR ---------- */

static void test_cfar_alpha(void) {
    /* alpha = N*(Pfa^(-1/N)-1), checked against hand-computed values. */
    CHECK_CLOSE(rdp_cfar_alpha(100, 1e-4), 9.6477, 1e-3,
                "alpha N=100 Pfa=1e-4");
    CHECK_CLOSE(rdp_cfar_alpha(120, 1e-4), 9.5730, 1e-3,
                "alpha N=120 Pfa=1e-4");
    CHECK(rdp_cfar_alpha(100, 1e-6) > rdp_cfar_alpha(100, 1e-4),
          "smaller Pfa -> larger alpha");
    CHECK(rdp_cfar_alpha(200, 1e-4) < rdp_cfar_alpha(50, 1e-4),
          "more training cells -> alpha approaches -ln(Pfa)");
    CHECK_CLOSE(rdp_cfar_alpha(100000, 1e-4), -log(1e-4), 0.01,
                "alpha limit is -ln(Pfa)");
    CHECK(isinf(rdp_cfar_alpha(0, 1e-4)), "N=0 -> infinite alpha");
    CHECK(isinf(rdp_cfar_alpha(10, 1.5)), "invalid Pfa -> infinite alpha");
}

static void test_cfar_flat_and_spike(void) {
    rdp_params p = rdp_default_params();
    rdp_cfar_config cfg = rdp_default_cfar();
    size_t total = p.n_range * p.n_pulses;
    double *power = malloc(total * sizeof(double));
    double *thr = malloc(total * sizeof(double));
    double *noise = malloc(total * sizeof(double));
    unsigned char *detect = malloc(total);
    for (size_t i = 0; i < total; i++) power[i] = 2.0;
    CHECK(rdp_ca_cfar_2d(&p, power, &cfg, thr, noise, detect) == 0,
          "cfar flat runs");
    size_t hits = 0;
    for (size_t i = 0; i < total; i++) hits += detect[i];
    CHECK(hits == 0, "flat power map -> no detections");
    size_t mid = (p.n_pulses / 2 + 10) * p.n_range + 64;
    CHECK_CLOSE(noise[mid], 2.0, 1e-12, "noise estimate = flat level");
    /* Training ring: (13x13) - (5x5 guard) = 144 cells here. */
    CHECK_CLOSE(thr[mid], rdp_cfar_alpha(144, cfg.pfa) * 2.0, 1e-9,
                "threshold = alpha * noise");
    CHECK(isinf(thr[0]), "edge cell has no threshold");
    CHECK(isinf(thr[(p.n_pulses / 2) * p.n_range + 64]),
          "notch cell has no threshold");

    power[mid] = 500.0; /* strong spike well above threshold ~19 */
    CHECK(rdp_ca_cfar_2d(&p, power, &cfg, thr, noise, detect) == 0,
          "cfar spike runs");
    CHECK(detect[mid] == 1, "spike detected");
    rdp_detection dets[8];
    size_t n = rdp_find_detections(&p, power, thr, noise, detect, 3, dets, 8);
    CHECK(n == 1, "exactly one detection extracted");
    CHECK(dets[0].range_bin == 64, "detection range bin correct");
    CHECK_CLOSE(dets[0].snr_db, 10.0 * log10(500.0 / 2.0), 0.5,
                "SNR = power / local noise");
    free(power); free(thr); free(noise); free(detect);
}

/* ---------- End-to-end ---------- */

static size_t run_scene(const rdp_params *p, const rdp_scene *scene,
                        rdp_detection *dets, size_t max_dets,
                        double **power_out) {
    size_t total = p->n_range * p->n_pulses;
    cplx *iq = malloc(total * sizeof(cplx));
    cplx *map = malloc(total * sizeof(cplx));
    double *power = malloc(total * sizeof(double));
    double *thr = malloc(total * sizeof(double));
    double *noise = malloc(total * sizeof(double));
    unsigned char *detect = malloc(total);
    rdp_cfar_config cfg = rdp_default_cfar();
    if (rdp_generate_iq(p, scene, iq) != 0 ||
        rdp_range_doppler_map(p, iq, map) != 0) {
        return 0;
    }
    rdp_power_map(p, map, power);
    rdp_ca_cfar_2d(p, power, &cfg, thr, noise, detect);
    size_t n = rdp_find_detections(p, power, thr, noise, detect, 3,
                                   dets, max_dets);
    if (power_out) {
        *power_out = power;
    } else {
        free(power);
    }
    free(iq); free(map); free(thr); free(noise); free(detect);
    return n;
}

static void test_single_target_noiseless(void) {
    rdp_params p = rdp_default_params();
    p.noise_sigma = 0.0;
    rdp_scene scene = {0};
    scene.targets[0] = (rdp_target){40.0 * rdp_range_resolution_m(&p),
                                    10.0 * rdp_velocity_resolution_mps(&p),
                                    0.8};
    scene.n_targets = 1;
    size_t total = p.n_range * p.n_pulses;
    cplx *iq = malloc(total * sizeof(cplx));
    cplx *map = malloc(total * sizeof(cplx));
    CHECK(rdp_generate_iq(&p, &scene, iq) == 0, "iq generation runs");
    CHECK(rdp_range_doppler_map(&p, iq, map) == 0, "rd map runs");
    size_t peak_row = 0, peak_bin = 0;
    double peak = -1.0;
    for (size_t row = 0; row < p.n_pulses; row++) {
        for (size_t bin = 0; bin < p.n_range; bin++) {
            double m = cplx_abs(map[row * p.n_range + bin]);
            if (m > peak) {
                peak = m;
                peak_row = row;
                peak_bin = bin;
            }
        }
    }
    CHECK(peak_bin == 40, "peak at embedded range bin");
    CHECK(rdp_doppler_bin_of_row(&p, peak_row) == 10,
          "peak at embedded Doppler bin");
    CHECK_CLOSE(peak, 0.8, 0.01,
                "coherent-gain normalisation recovers amplitude");
    free(iq); free(map);
}

static void test_default_scene_detection(void) {
    rdp_params p = rdp_default_params();
    rdp_scene scene = rdp_default_scene();
    rdp_detection dets[64];
    double *power = NULL;
    size_t n = run_scene(&p, &scene, dets, 64, &power);
    CHECK(n == scene.n_targets, "exactly the 3 moving targets detected");
    for (size_t i = 0; i < scene.n_targets; i++) {
        double truth_bin = scene.targets[i].range_m /
                           rdp_range_resolution_m(&p);
        double truth_dbin = scene.targets[i].velocity_mps /
                            rdp_velocity_resolution_mps(&p);
        int found = 0;
        for (size_t j = 0; j < n; j++) {
            long dbin = rdp_doppler_bin_of_row(&p, dets[j].doppler_row);
            if (fabs((double)dets[j].range_bin - truth_bin) <= 1.0 &&
                fabs((double)dbin - truth_dbin) <= 1.0) {
                found = 1;
                CHECK_CLOSE(dets[j].range_m, scene.targets[i].range_m,
                            rdp_range_resolution_m(&p),
                            "range estimate within one bin");
                CHECK_CLOSE(dets[j].velocity_mps,
                            scene.targets[i].velocity_mps,
                            rdp_velocity_resolution_mps(&p),
                            "velocity estimate within one bin");
                CHECK(dets[j].snr_db > 15.0, "detection SNR is strong");
            }
        }
        CHECK(found, "embedded target detected within 1 bin");
    }
    /* Clutter rejection: nothing in the notch, nothing at clutter bins. */
    rdp_cfar_config cfg = rdp_default_cfar();
    for (size_t j = 0; j < n; j++) {
        CHECK(!rdp_in_mti_notch(&p, dets[j].doppler_row,
                                cfg.notch_half_width),
              "no detection inside MTI notch");
        for (size_t c = 0; c < scene.n_clutter; c++) {
            double cbin = scene.clutter[c].range_m /
                          rdp_range_resolution_m(&p);
            long dbin = rdp_doppler_bin_of_row(&p, dets[j].doppler_row);
            CHECK(!(fabs((double)dets[j].range_bin - cbin) <= 1.0 &&
                    labs(dbin) <= 2),
                  "clutter point not reported as target");
        }
    }
    /* The clutter really is there and stronger than any target: the
     * zero-Doppler row peak must beat every detection power. */
    double clutter_peak = 0.0;
    size_t zero_row = p.n_pulses / 2;
    for (size_t bin = 0; bin < p.n_range; bin++) {
        double v = power[zero_row * p.n_range + bin];
        if (v > clutter_peak) clutter_peak = v;
    }
    for (size_t j = 0; j < n; j++) {
        CHECK(clutter_peak > dets[j].power,
              "rejected clutter was stronger than the target");
    }
    /* Sorted by power descending. */
    for (size_t j = 1; j < n; j++) {
        CHECK(dets[j - 1].power >= dets[j].power,
              "detections sorted by power");
    }
    free(power);
}

static void test_noise_only_no_false_alarms(void) {
    rdp_params p = rdp_default_params();
    rdp_scene scene = {0}; /* noise only */
    rdp_detection dets[64];
    size_t n = run_scene(&p, &scene, dets, 64, NULL);
    /* Pfa 1e-4 over ~6k testable cells expects < 1 false alarm for this
     * fixed seed; allow a small margin but demand near-zero. */
    CHECK(n <= 2, "noise-only scene: (near) zero false alarms");
    printf("  noise-only detections at Pfa 1e-4: %zu\n", n);
}

static void test_determinism(void) {
    rdp_params p = rdp_default_params();
    rdp_scene scene = rdp_default_scene();
    rdp_detection a[64], b[64];
    size_t na = run_scene(&p, &scene, a, 64, NULL);
    size_t nb = run_scene(&p, &scene, b, 64, NULL);
    CHECK(na == nb, "same seed -> same detection count");
    int same = 1;
    for (size_t i = 0; i < na && i < nb; i++) {
        if (a[i].range_bin != b[i].range_bin ||
            a[i].doppler_row != b[i].doppler_row ||
            a[i].power != b[i].power) {
            same = 0;
        }
    }
    CHECK(same, "same seed -> identical detections");
}

int main(void) {
    test_fft_impulse_and_constant();
    test_fft_vs_naive_dft();
    test_fft_tone_and_reject();
    test_hann();
    test_rng();
    test_params();
    test_cfar_alpha();
    test_cfar_flat_and_spike();
    test_single_target_noiseless();
    test_default_scene_detection();
    test_noise_only_no_false_alarms();
    test_determinism();
    printf("%d checks, %d failed\n", checks_run, checks_failed);
    if (checks_failed == 0) {
        printf("ALL TESTS PASSED\n");
        return 0;
    }
    return 1;
}
