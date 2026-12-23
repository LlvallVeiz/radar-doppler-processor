#ifndef RDP_IO_H
#define RDP_IO_H

#include "rdp_cfar.h"
#include "rdp_scene.h"

/**
 * Write a power-like map as CSV in dB (10*log10(value), floored at
 * floor_db). First row: "velocity_mps\range_m" followed by range axis;
 * each following row starts with the row velocity. This is the exact
 * file tools/make_preview.py plots, so the preview shows real output.
 */
int rdp_write_map_csv(const char *path, const rdp_params *p,
                      const double *values, double floor_db);

/** Write detections as CSV with a header row. */
int rdp_write_detections_csv(const char *path, const rdp_detection *dets,
                             size_t n);

#endif /* RDP_IO_H */
