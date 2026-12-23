# Research notes

This processor follows the standard textbook pulse-Doppler chain:
windowed FFTs in fast time (range) and slow time (Doppler), an MTI
zero-Doppler notch for static clutter, and cell-averaging CFAR
detection. The synthetic scene model — a range tone whose frequency
encodes range, with a pulse-to-pulse phase progression encoding
Doppler — is the same idealisation used for FMCW beat signals and
pulse-compressed returns in the references below.

## Key design choices and where they come from

- **Range-Doppler processing as a 2D FFT.** A coherent processing
  interval (CPI) of pulses forms a data cube; FFT across fast time
  gives range, FFT across slow time (same range bin, pulse to pulse)
  gives Doppler. Richards develops this as the core of pulse-Doppler
  processing; Skolnik covers the same ground in the radar-systems
  context.
- **Hann windowing in both dimensions.** Unwindowed FFT sidelobes
  (-13 dB) would let the strong static clutter mask nearby moving
  targets. The Hann window trades a wider main lobe for -31 dB
  sidelobes. Harris (1978) is the classic survey of window properties;
  the periodic (DFT-even) form used here is the correct one for
  spectral analysis.
- **MTI zero-Doppler notch.** Static clutter concentrates at zero
  Doppler. Excluding a narrow band around zero Doppler from detection
  — and from CFAR training cells — is the simplest moving-target
  indication step, described in both Richards and Skolnik. The cost,
  also noted there, is blindness to targets whose radial velocity is
  near zero.
- **CA-CFAR detection.** A fixed threshold cannot hold a constant
  false-alarm rate when the noise/clutter level varies across the map.
  Cell-averaging CFAR estimates the local level from training cells
  around a guard region and scales it by
  `alpha = N * (Pfa^(-1/N) - 1)` for N training cells, the result
  Rohling derived for square-law-detected exponential noise. Guard
  cells keep target energy that spills into adjacent bins (window main
  lobe) out of the noise estimate.
- **Coherent integration gain.** Summing N pulses coherently raises a
  target's SNR by up to 10*log10(N) dB against uncorrelated noise,
  which is why the demo SNRs (46-53 dB) are far above the per-sample
  SNR: 128 range samples x 64 pulses are integrated. Richards treats
  this processing gain explicitly; it is also why the map is
  normalised by the Hann coherent gain so peak values read back as
  scatterer amplitudes.

## References

1. M. A. Richards, *Fundamentals of Radar Signal Processing*, 2nd ed.,
   McGraw-Hill, 2014. Range-Doppler processing, MTI, CFAR detection,
   coherent integration. Publisher page:
   https://www.mheducation.com/highered/product/fundamentals-radar-signal-processing-richards.html
2. M. I. Skolnik (ed.), *Radar Handbook*, 3rd ed., McGraw-Hill, 2008.
   Pulse-Doppler radar, clutter, and detection theory background.
3. H. Rohling, "Radar CFAR thresholding in clutter and multiple target
   situations," *IEEE Transactions on Aerospace and Electronic
   Systems*, vol. AES-19, no. 4, pp. 608-621, 1983. The CA-CFAR
   threshold multiplier used in `src/cfar.c`.
4. F. J. Harris, "On the use of windows for harmonic analysis with the
   discrete Fourier transform," *Proceedings of the IEEE*, vol. 66,
   no. 1, pp. 51-83, 1978. Hann window sidelobe/main-lobe trade-offs.
5. J. W. Cooley and J. W. Tukey, "An algorithm for the machine
   calculation of complex Fourier series," *Mathematics of
   Computation*, vol. 19, no. 90, pp. 297-301, 1965. The radix-2 FFT
   implemented in `src/fft.c`.
6. G. Marsaglia, "Xorshift RNGs," *Journal of Statistical Software*,
   vol. 8, no. 14, pp. 1-6, 2003. Basis of the seeded generator in
   `src/rng.c` (xorshift64* variant).
