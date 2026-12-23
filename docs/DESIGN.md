# Design

## Pipeline

```
synthetic scene                processing                    detection
---------------                ----------                    ---------
targets + clutter   IQ cube    Hann (fast time)              MTI notch
+ Gaussian noise  --------->   range FFT per pulse           CA-CFAR 2D
(seeded RNG)        [pulse]    Hann (slow time)      power   local maxima
                    [sample]   Doppler FFT per bin --------> non-max suppress
                               fftshift + normalise  map     range/velocity
```

## Modules

| File | Responsibility |
| --- | --- |
| `include/rdp_complex.h` | Double-precision complex arithmetic (header-only) |
| `src/rng.c` | xorshift64* + Box-Muller Gaussian; deterministic per seed |
| `src/fft.c` | Iterative radix-2 FFT/IFFT, periodic Hann window |
| `src/scene.c` | Radar parameters, resolution formulas, synthetic IQ generation |
| `src/processor.c` | 2D windowed FFT range-Doppler map, axis helpers, MTI notch test |
| `src/cfar.c` | CA-CFAR thresholding, detection extraction + non-max suppression |
| `src/io.c` | CSV writers for maps (dB) and detections |
| `src/main.c` | CLI: `demo`, `detect`, `validate` |

## Conventions

- IQ cube layout: `iq[pulse * n_range + sample]`.
- Map layout: `map[doppler_row * n_range + range_bin]`, fftshifted so
  row `n_pulses/2` is zero Doppler and row 0 is the most negative
  velocity. Positive velocity means closing.
- The map is divided by the Hann coherent gain in both dimensions
  (`sum(w_range) * sum(w_doppler)`), so a bin-centred scatterer peaks
  at approximately its own amplitude and powers are comparable across
  CPI sizes.
- CFAR works on the power map. Cells whose full training window does
  not fit inside the map, and cells inside the MTI notch, get an
  infinite threshold and are never detections. Training cells inside
  the notch are skipped so clutter cannot inflate the noise estimate;
  the threshold multiplier `alpha` is recomputed for the actual number
  of training cells used.
- Detections are CFAR hits that are strict local maxima in their 3x3
  neighbourhood, sorted by power descending, then non-maximum
  suppressed within 3 bins (Chebyshev) so one target yields one report.

## Parameters (defaults)

| Parameter | Value | Derived quantity |
| --- | --- | --- |
| Carrier | 24 GHz | lambda = 12.49 mm |
| Fast-time samples | 128 @ 20 MHz | range bin 7.49 m, max range 959 m |
| Pulses per CPI | 64 @ PRF 2 kHz | velocity bin 0.195 m/s, unambiguous +/-6.25 m/s |
| Noise | sigma 0.10 per quadrature | seeded, reproducible |
| CFAR | guard 2x2, train 4x4, Pfa 1e-4 | up to 144 training cells |
| MTI notch | +/-1 Doppler bin | blind below ~0.29 m/s radial |

## Deliberate simplifications

- Point scatterers with constant amplitude: no range migration across
  the CPI, no antenna pattern, no multipath, no phase noise.
- Range is encoded as a fast-time tone (FMCW-beat style); there is no
  chirp de-ramping, pulse compression, or matched filter stage.
- Clutter is a few static points, not distributed clutter with a
  Doppler spectrum; real clutter would need a wider notch or adaptive
  (e.g. STAP) processing.
- No interpolation of the peak: range/velocity estimates are bin
  centres, accurate to half a bin (3.7 m / 0.10 m/s here).
- FFT sizes must be powers of two; no Bluestein/mixed-radix fallback.
