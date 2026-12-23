#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "rdp_cfar.h"
#include "rdp_io.h"
#include "rdp_processor.h"
#include "rdp_scene.h"

typedef struct {
    rdp_params params;
    rdp_cfar_config cfar;
    rdp_detection dets[64];
    size_t n_dets;
    double *power;
    double *threshold;
    double map_peak_db;
    size_t clutter_peak_bin;
    double clutter_peak_db;
} run_result;

static int run_pipeline(const rdp_params *p, const rdp_scene *scene,
                        const rdp_cfar_config *cfg, run_result *r) {
    size_t total = p->n_range * p->n_pulses;
    cplx *iq = malloc(total * sizeof(cplx));
    cplx *map = malloc(total * sizeof(cplx));
    double *noise = malloc(total * sizeof(double));
    unsigned char *detect = malloc(total);
    r->power = malloc(total * sizeof(double));
    r->threshold = malloc(total * sizeof(double));
    if (!iq || !map || !noise || !detect || !r->power || !r->threshold) {
        fprintf(stderr, "out of memory\n");
        return -1;
    }
    r->params = *p;
    r->cfar = *cfg;
    if (rdp_generate_iq(p, scene, iq) != 0 ||
        rdp_range_doppler_map(p, iq, map) != 0) {
        fprintf(stderr, "processing failed\n");
        return -1;
    }
    rdp_power_map(p, map, r->power);
    if (rdp_ca_cfar_2d(p, r->power, cfg, r->threshold, noise, detect) != 0) {
        fprintf(stderr, "CFAR failed\n");
        return -1;
    }
    r->n_dets = rdp_find_detections(p, r->power, r->threshold, noise,
                                    detect, 3, r->dets, 64);

    r->map_peak_db = -1e30;
    r->clutter_peak_db = -1e30;
    r->clutter_peak_bin = 0;
    size_t zero_row = p->n_pulses / 2;
    for (size_t row = 0; row < p->n_pulses; row++) {
        for (size_t bin = 0; bin < p->n_range; bin++) {
            double db = 10.0 * log10(r->power[row * p->n_range + bin]);
            if (db > r->map_peak_db) r->map_peak_db = db;
            if (row == zero_row && db > r->clutter_peak_db) {
                r->clutter_peak_db = db;
                r->clutter_peak_bin = bin;
            }
        }
    }
    free(iq);
    free(map);
    free(noise);
    free(detect);
    return 0;
}

static void print_report(const run_result *r, const rdp_scene *scene) {
    const rdp_params *p = &r->params;
    printf("Radar Doppler Processor\n");
    printf("=======================\n");
    printf("carrier          : %.1f GHz (lambda %.2f mm)\n",
           p->carrier_hz / 1e9, rdp_wavelength_m(p) * 1000.0);
    printf("range bins       : %zu x %.2f m  (max %.0f m)\n", p->n_range,
           rdp_range_resolution_m(p),
           (double)p->n_range * rdp_range_resolution_m(p));
    printf("pulses (CPI)     : %zu @ PRF %.0f Hz\n", p->n_pulses, p->prf_hz);
    printf("velocity bins    : %.4f m/s  (unambiguous +/-%.2f m/s)\n",
           rdp_velocity_resolution_mps(p), rdp_max_velocity_mps(p));
    printf("noise sigma      : %.2f per quadrature, seed %llu\n",
           p->noise_sigma, (unsigned long long)p->seed);
    printf("CFAR             : CA 2D, guard %zux%zu, train %zux%zu, "
           "Pfa %.0e, MTI notch +/-%zu bins\n",
           r->cfar.guard_range, r->cfar.guard_doppler,
           r->cfar.train_range, r->cfar.train_doppler, r->cfar.pfa,
           r->cfar.notch_half_width);
    printf("map peak         : %.2f dB (zero-Doppler clutter %.2f dB at "
           "%.1f m, rejected by MTI notch)\n",
           r->map_peak_db, r->clutter_peak_db,
           rdp_range_of_bin(p, r->clutter_peak_bin));
    printf("\nEmbedded targets: %zu moving, %zu static clutter\n",
           scene->n_targets, scene->n_clutter);
    for (size_t i = 0; i < scene->n_targets; i++) {
        printf("  truth T%zu: range %7.1f m, velocity %+6.2f m/s, "
               "amplitude %.2f\n",
               i + 1, scene->targets[i].range_m,
               scene->targets[i].velocity_mps, scene->targets[i].amplitude);
    }
    printf("\nDetections: %zu\n", r->n_dets);
    printf("  %-4s %8s %10s %9s %9s %8s\n", "#", "range_m", "vel_mps",
           "bin(r,d)", "power_dB", "SNR_dB");
    for (size_t i = 0; i < r->n_dets; i++) {
        const rdp_detection *d = &r->dets[i];
        printf("  %-4zu %8.1f %+10.3f  (%3zu,%+3ld) %9.2f %8.2f\n", i + 1,
               d->range_m, d->velocity_mps, d->range_bin,
               rdp_doppler_bin_of_row(p, d->doppler_row),
               10.0 * log10(d->power), d->snr_db);
    }
}

static int write_outputs(const run_result *r, const char *out_dir) {
    char path[1024];
    snprintf(path, sizeof(path), "%s/range_doppler.csv", out_dir);
    if (rdp_write_map_csv(path, &r->params, r->power, -80.0) != 0) {
        fprintf(stderr, "cannot write %s\n", path);
        return -1;
    }
    printf("wrote %s\n", path);
    snprintf(path, sizeof(path), "%s/cfar_threshold.csv", out_dir);
    if (rdp_write_map_csv(path, &r->params, r->threshold, -80.0) != 0) {
        fprintf(stderr, "cannot write %s\n", path);
        return -1;
    }
    printf("wrote %s\n", path);
    snprintf(path, sizeof(path), "%s/detections.csv", out_dir);
    if (rdp_write_detections_csv(path, r->dets, r->n_dets) != 0) {
        fprintf(stderr, "cannot write %s\n", path);
        return -1;
    }
    printf("wrote %s\n", path);
    return 0;
}

static int validate(const run_result *r, const rdp_scene *scene) {
    const rdp_params *p = &r->params;
    int failures = 0;
    printf("\nValidation\n----------\n");
    for (size_t i = 0; i < scene->n_targets; i++) {
        double truth_bin = scene->targets[i].range_m /
                           rdp_range_resolution_m(p);
        double truth_dbin = scene->targets[i].velocity_mps /
                            rdp_velocity_resolution_mps(p);
        int found = 0;
        for (size_t j = 0; j < r->n_dets; j++) {
            long dbin = rdp_doppler_bin_of_row(p, r->dets[j].doppler_row);
            if (fabs((double)r->dets[j].range_bin - truth_bin) <= 1.0 &&
                fabs((double)dbin - truth_dbin) <= 1.0) {
                found = 1;
            }
        }
        printf("  target T%zu within 1 bin of truth: %s\n", i + 1,
               found ? "PASS" : "FAIL");
        if (!found) failures++;
    }
    int notch_clean = 1;
    for (size_t j = 0; j < r->n_dets; j++) {
        if (rdp_in_mti_notch(p, r->dets[j].doppler_row,
                             r->cfar.notch_half_width)) {
            notch_clean = 0;
        }
    }
    printf("  no detections inside MTI notch (clutter rejected): %s\n",
           notch_clean ? "PASS" : "FAIL");
    if (!notch_clean) failures++;
    printf("  detection count == embedded targets (%zu): %s\n",
           scene->n_targets,
           r->n_dets == scene->n_targets ? "PASS" : "FAIL");
    if (r->n_dets != scene->n_targets) failures++;
    printf("%s\n", failures == 0 ? "VALIDATE: PASS" : "VALIDATE: FAIL");
    return failures == 0 ? 0 : 1;
}

static void usage(const char *prog) {
    printf("Usage: %s <demo|detect|validate> [options]\n"
           "  demo      run the default scene, print detections, "
           "write CSVs\n"
           "  detect    same pipeline, options below take effect\n"
           "  validate  check detections against embedded truth\n"
           "Options:\n"
           "  --seed N     noise RNG seed (default 20261223)\n"
           "  --pfa X      CFAR design Pfa (default 1e-4)\n"
           "  --sigma X    noise sigma per quadrature (default 0.10)\n"
           "  --out DIR    CSV output directory "
           "(default examples/output)\n",
           prog);
}

int main(int argc, char **argv) {
    if (argc < 2) {
        usage(argv[0]);
        return 2;
    }
    const char *cmd = argv[1];
    if (strcmp(cmd, "demo") != 0 && strcmp(cmd, "detect") != 0 &&
        strcmp(cmd, "validate") != 0) {
        usage(argv[0]);
        return 2;
    }
    rdp_params params = rdp_default_params();
    rdp_cfar_config cfg = rdp_default_cfar();
    const char *out_dir = "examples/output";
    for (int i = 2; i < argc; i++) {
        if (strcmp(argv[i], "--seed") == 0 && i + 1 < argc) {
            params.seed = strtoull(argv[++i], NULL, 10);
        } else if (strcmp(argv[i], "--pfa") == 0 && i + 1 < argc) {
            cfg.pfa = strtod(argv[++i], NULL);
        } else if (strcmp(argv[i], "--sigma") == 0 && i + 1 < argc) {
            params.noise_sigma = strtod(argv[++i], NULL);
        } else if (strcmp(argv[i], "--out") == 0 && i + 1 < argc) {
            out_dir = argv[++i];
        } else {
            usage(argv[0]);
            return 2;
        }
    }

    rdp_scene scene = rdp_default_scene();
    run_result r = {0};
    if (run_pipeline(&params, &scene, &cfg, &r) != 0) {
        return 1;
    }
    print_report(&r, &scene);
    int rc = 0;
    if (strcmp(cmd, "validate") == 0) {
        rc = validate(&r, &scene);
    } else if (write_outputs(&r, out_dir) != 0) {
        rc = 1;
    }
    free(r.power);
    free(r.threshold);
    return rc;
}
