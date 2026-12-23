#!/usr/bin/env python3
"""Render assets/preview.png from the C program's real CSV output.

Reads examples/output/range_doppler.csv, cfar_threshold.csv and
detections.csv (all written by `./radar-doppler demo`) and plots:
  left  - range-Doppler power map (dB) with detection markers; the
          bright horizontal line at 0 m/s is static clutter that the
          MTI notch rejects
  right - range profile through the strongest detection's Doppler row,
          with the CA-CFAR threshold for that row overlaid

Usage: python3 tools/make_preview.py [output_dir] [preview_path]
Requires matplotlib (preview tooling only; the processor is pure C11).
"""

import csv
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def read_map(path):
    with open(path, newline="") as f:
        rows = list(csv.reader(f))
    ranges = np.array([float(v) for v in rows[0][1:]])
    velocities = np.array([float(r[0]) for r in rows[1:]])
    values = np.array([[float(v) for v in r[1:]] for r in rows[1:]])
    return ranges, velocities, values


def read_detections(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f))


def main():
    out_dir = sys.argv[1] if len(sys.argv) > 1 else "examples/output"
    preview = sys.argv[2] if len(sys.argv) > 2 else "assets/preview.png"

    ranges, velocities, power_db = read_map(
        os.path.join(out_dir, "range_doppler.csv"))
    _, _, thr_db = read_map(os.path.join(out_dir, "cfar_threshold.csv"))
    dets = read_detections(os.path.join(out_dir, "detections.csv"))

    fig, (ax_map, ax_prof) = plt.subplots(
        1, 2, figsize=(13, 5.2),
        gridspec_kw={"width_ratios": [1.55, 1.0]})

    img = ax_map.imshow(
        power_db, origin="lower", aspect="auto", cmap="viridis",
        extent=[ranges[0], ranges[-1], velocities[0], velocities[-1]],
        vmin=-55, vmax=10, interpolation="nearest")
    fig.colorbar(img, ax=ax_map, label="power (dB, rel. amplitude 1)")
    ax_map.axhline(0.0, color="white", lw=0.8, ls="--", alpha=0.7)
    ax_map.text(ranges[-1] * 0.99, 0.25, "static clutter\n(MTI notch)",
                color="white", fontsize=8, ha="right", va="bottom")
    for i, d in enumerate(dets):
        r, v = float(d["range_m"]), float(d["velocity_mps"])
        ax_map.plot(r, v, marker="x", ms=11, mew=2.2, color="#ff5252")
        ax_map.annotate(
            f"T{i + 1} {r:.0f} m, {v:+.2f} m/s\nSNR {float(d['snr_db']):.1f} dB",
            (r, v), textcoords="offset points", xytext=(8, 8),
            color="white", fontsize=8.5,
            bbox=dict(boxstyle="round,pad=0.25", fc="black", alpha=0.55,
                      ec="none"))
    ax_map.set_xlabel("range (m)")
    ax_map.set_ylabel("radial velocity (m/s, + closing)")
    ax_map.set_title("Range-Doppler map: 3 moving targets detected,\n"
                     "stronger static clutter rejected")

    # Range profile through the strongest detection (first row of CSV,
    # detections are sorted by power descending).
    strong = dets[0]
    row = int(strong["doppler_row"])
    ax_prof.plot(ranges, power_db[row], lw=1.2, color="#1565c0",
                 label=f"power at {float(strong['velocity_mps']):+.2f} m/s")
    thr_row = np.where(thr_db[row] <= -79.0, np.nan, thr_db[row])
    ax_prof.plot(ranges, thr_row, lw=1.2, color="#c62828",
                 label="CA-CFAR threshold (Pfa 1e-4)")
    ax_prof.plot(float(strong["range_m"]), 10 * np.log10(
        float(strong["power"])), marker="x", ms=11, mew=2.2,
        color="#ff5252", ls="none", label="detection T1")
    ax_prof.set_xlabel("range (m)")
    ax_prof.set_ylabel("power (dB)")
    ax_prof.set_title("CFAR slice through strongest target")
    ax_prof.grid(alpha=0.3)
    ax_prof.legend(fontsize=8.5, loc="lower left")

    fig.tight_layout()
    os.makedirs(os.path.dirname(preview) or ".", exist_ok=True)
    fig.savefig(preview, dpi=150)
    print(f"wrote {preview} from {out_dir} "
          f"({len(dets)} detections, map {power_db.shape[1]}x"
          f"{power_db.shape[0]})")


if __name__ == "__main__":
    main()
