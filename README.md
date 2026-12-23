# Radar Doppler Processor

A pulse-Doppler / FMCW-style **range-Doppler radar signal processor written
from scratch in C11** — no external dependencies beyond libm. It generates a
synthetic IQ scene (moving targets, strong static clutter, seeded Gaussian
noise), builds the range-Doppler map with a hand-written radix-2 FFT and Hann
windowing, rejects clutter with an MTI zero-Doppler notch, and detects
targets with 2D cell-averaging CFAR at a designed false-alarm probability,
reporting each target's range, radial velocity, and SNR.

![preview](assets/preview.png)

*Real output of `./radar-doppler demo` (seed 20261223), plotted by
`tools/make_preview.py` from the CSVs the C program writes. The bright spots
on the 0 m/s line are static clutter up to 3x stronger than any target —
rejected by the MTI notch, not detected.*

## Headline result

Default scene: 24 GHz carrier, 128 range bins x 7.49 m, 64-pulse CPI at
2 kHz PRF (velocity bins 0.195 m/s, unambiguous +/-6.25 m/s), noise
sigma 0.10 per quadrature. Three moving targets are embedded alongside
three static clutter points (amplitudes 2.0-3.0 vs. targets 0.50-1.00;
map peak 9.53 dB is clutter, not a target).

| Target | Truth range | Truth velocity | Detected range | Detected velocity | SNR |
| --- | --- | --- | --- | --- | --- |
| T1 | 315.0 m | +3.51 m/s | 314.8 m | +3.513 m/s | 52.89 dB |
| T2 | 517.5 m | -2.15 m/s | 517.1 m | -2.147 m/s | 50.13 dB |
| T3 | 705.0 m | +1.37 m/s | 704.5 m | +1.366 m/s | 46.20 dB |

Exactly 3 detections, each within one bin of truth in both dimensions, zero
detections inside the MTI notch. The high SNRs are coherent integration
gain: 128 range samples x 64 pulses are summed coherently, so post-FFT SNR
far exceeds per-sample SNR (see `docs/RESEARCH.md`).

Built by [Muhammad Rivaldy Pratama](https://github.com/LlvallVeiz) (LlvallVeiz).

## Skills demonstrated

- Radar signal processing: range-Doppler maps, pulse-Doppler / FMCW beat
  model, coherent processing intervals, MTI clutter rejection
- Detection theory: 2D CA-CFAR with guard/training cells, designed Pfa,
  threshold multiplier `alpha = N * (Pfa^(-1/N) - 1)`
- DSP from first principles: iterative radix-2 FFT, Hann windowing,
  coherent-gain normalisation, fftshift conventions
- C11 engineering: modular headers/sources, deterministic seeded RNG
  (xorshift64* + Box-Muller), no dependencies beyond libm, `-Wall -Wextra
  -Wpedantic` clean, Make + CMake builds
- Verification: 299-check test harness (FFT vs. naive DFT, Parseval,
  CFAR formula values, end-to-end detection vs. embedded truth,
  noise-only false-alarm check), reproducible seeded runs

## Build and run

```sh
make            # build ./radar-doppler
make test       # 299 checks, all must pass
make demo       # default scene -> detections + CSVs in examples/output/
make validate   # check detections against embedded truth (PASS/FAIL)
make preview    # regenerate assets/preview.png from the CSVs (matplotlib)
```

CMake works too: `cmake -B build && cmake --build build && ctest --test-dir build`.

CLI options for experimenting:

```sh
./radar-doppler detect --seed 7 --sigma 0.25 --pfa 1e-5
./radar-doppler detect --seed 123 --out /tmp/rdp-out
```

## Demo output (real run)

```text
Radar Doppler Processor
=======================
carrier          : 24.0 GHz (lambda 12.49 mm)
range bins       : 128 x 7.49 m  (max 959 m)
pulses (CPI)     : 64 @ PRF 2000 Hz
velocity bins    : 0.1952 m/s  (unambiguous +/-6.25 m/s)
noise sigma      : 0.10 per quadrature, seed 20261223
CFAR             : CA 2D, guard 2x2, train 4x4, Pfa 1e-04, MTI notch +/-1 bins
map peak         : 9.53 dB (zero-Doppler clutter 9.53 dB at 149.9 m, rejected by MTI notch)

Embedded targets: 3 moving, 3 static clutter
  truth T1: range   315.0 m, velocity  +3.51 m/s, amplitude 1.00
  truth T2: range   517.5 m, velocity  -2.15 m/s, amplitude 0.65
  truth T3: range   705.0 m, velocity  +1.37 m/s, amplitude 0.50

Detections: 3
  #     range_m    vel_mps  bin(r,d)  power_dB   SNR_dB
  1       314.8     +3.513  ( 42,+18)     -0.03    52.89
  2       517.1     -2.147  ( 69,-11)     -3.78    50.13
  3       704.5     +1.366  ( 94, +7)     -6.05    46.20
```

`make test` ends with `299 checks, 0 failed` / `ALL TESTS PASSED`, and
`make validate` ends with `VALIDATE: PASS`. The noise-only test scene at
Pfa 1e-4 produces 1 false alarm over the testable map for its fixed seed,
consistent with the designed rate.

## How it works

1. **Scene generation** (`src/scene.c`) — each scatterer contributes
   `A * exp(j*(range phase + Doppler phase))` to the IQ cube: fast-time
   tone frequency encodes range (`c/(2*Fs)` per bin), pulse-to-pulse phase
   progression encodes Doppler (`fd = 2v/lambda`). Complex Gaussian noise
   from the seeded RNG is added.
2. **Range-Doppler map** (`src/processor.c`) — Hann window + FFT across
   fast time (range), then Hann + FFT across slow time (Doppler),
   fftshifted so zero Doppler is the centre row, normalised by the Hann
   coherent gain so peaks read back as scatterer amplitudes.
3. **MTI notch** — cells within +/-1 Doppler bin of zero are never
   detections, and are excluded from CFAR training so strong clutter
   cannot raise thresholds for moving targets.
4. **CA-CFAR** (`src/cfar.c`) — each cell's threshold is
   `alpha * mean(training power)` over a ring of up to 144 training cells
   separated by 2x2 guard cells; `alpha` is recomputed for the actual
   training count at the design Pfa.
5. **Detection extraction** — CFAR hits that are 3x3 local maxima, sorted
   by power, non-maximum suppressed within 3 bins; range/velocity are the
   bin-centre estimates.

Theory, references, and design decisions: `docs/RESEARCH.md` and
`docs/DESIGN.md`.

## Project structure

```text
include/    public headers (complex, rng, fft, scene, processor, cfar, io)
src/        implementations + CLI (main.c: demo / detect / validate)
tests/      299-check harness (test_radar.c, test_util.h)
examples/   demo script, notes, and real CSV/text output of the default run
tools/      make_preview.py — plots the C program's CSVs into assets/preview.png
docs/       RESEARCH.md (sources), DESIGN.md (pipeline, conventions, limits)
assets/     preview.png
```

## Limitations

- Synthetic point scatterers only: no range migration, antenna pattern,
  multipath, phase noise, or distributed clutter with a Doppler spectrum.
- Range is an FMCW-beat-style tone; no chirp de-ramping or pulse
  compression stage.
- Estimates are bin centres (within half a bin: 3.7 m / 0.10 m/s here);
  no parabolic peak interpolation yet.
- Targets with radial velocity inside the MTI notch (~<0.29 m/s) are
  invisible by design — the classic MTI blind-speed trade-off.
- FFT sizes must be powers of two; cells near the map edge have no full
  CFAR training window and are not tested.

## License

MIT — see [LICENSE](LICENSE).
