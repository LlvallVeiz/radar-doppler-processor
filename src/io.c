#include "rdp_io.h"

#include <math.h>
#include <stdio.h>

#include "rdp_processor.h"

static double to_db(double v, double floor_db) {
    if (!(v > 0.0) || !isfinite(v)) {
        return floor_db;
    }
    double db = 10.0 * log10(v);
    return db < floor_db ? floor_db : db;
}

int rdp_write_map_csv(const char *path, const rdp_params *p,
                      const double *values, double floor_db) {
    FILE *f = fopen(path, "w");
    if (!f) {
        return -1;
    }
    fprintf(f, "velocity_mps\\range_m");
    for (size_t bin = 0; bin < p->n_range; bin++) {
        fprintf(f, ",%.2f", rdp_range_of_bin(p, bin));
    }
    fprintf(f, "\n");
    for (size_t row = 0; row < p->n_pulses; row++) {
        fprintf(f, "%.4f", rdp_velocity_of_row(p, row));
        for (size_t bin = 0; bin < p->n_range; bin++) {
            fprintf(f, ",%.2f",
                    to_db(values[row * p->n_range + bin], floor_db));
        }
        fprintf(f, "\n");
    }
    return fclose(f) == 0 ? 0 : -1;
}

int rdp_write_detections_csv(const char *path, const rdp_detection *dets,
                             size_t n) {
    FILE *f = fopen(path, "w");
    if (!f) {
        return -1;
    }
    fprintf(f, "range_bin,doppler_row,range_m,velocity_mps,power,"
               "threshold,snr_db\n");
    for (size_t i = 0; i < n; i++) {
        fprintf(f, "%zu,%zu,%.2f,%.4f,%.6g,%.6g,%.2f\n",
                dets[i].range_bin, dets[i].doppler_row, dets[i].range_m,
                dets[i].velocity_mps, dets[i].power, dets[i].threshold,
                dets[i].snr_db);
    }
    return fclose(f) == 0 ? 0 : -1;
}
