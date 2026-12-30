# Preregistered PIXIE-like gain/bandpass basis audit

Created before evaluating any instrument-basis bias-transfer result.

## Question and frozen analysis

Does the previously observed tenfold reduction of the `omega_cdm` bias survive
after replacing the idealized logarithmic CMB gain slope by a basis tied to a
PIXIE-like Fourier transform spectrometer (FTS)?

The following existing analysis choices remain frozen:

- 20--600 GHz in 5 GHz bins (116 channels);
- public CRRfast Taylor responses for `omega_b`, `Y_p`, `T_0`, `omega_cdm`,
  and `N_eff`;
- the same ten foreground nuisance modes and equal pre-difference channel
  white noise;
- postprocessed adjacent-channel differencing with the exact `D C D^T`
  covariance;
- success requires `sigma_FSD / sigma_mono <= 1.1`, material monopole bias
  `>= 0.01 sigma` per stated unit, and
  `R = |bias_mono / bias_FSD| >= 10`.

The 5 GHz forecast grid is retained for direct comparability and is not the
nominal approximately 14.4 GHz PIXIE synthesized channel width.  Results are
therefore a PIXIE-like FTS basis audit inside the existing forecast, not a
PIXIE end-to-end performance prediction.

## Fixed physical basis and ranges

All multiplicative gain templates act on the 2.7255 K CMB monopole and are
reported per ppm of the named small error.  Band-center templates are reported
per ppm of frequency-scale error or per MHz of additive offset.  Apodization
templates are reported per ppm fractional weight error.

1. **Blackbody-calibration curvature.**  The gain is inferred from a
   differential blackbody calibration signal.  Use the fractional temperature
   derivative of `dB_nu/dT` at 21 temperatures uniformly spanning
   2.720--2.730 K, the published +/-5 mK low-frequency calibration excursion.
2. **Detector/readout single-pole response.**  PIXIE maps optical frequency to
   detector temporal frequency using mirror phase velocity 4 mm/s.  Use the
   fractional derivative of `|H| = [1 + (2 pi f tau)^2]^-1/2` with respect to
   `tau`, for integer `tau = 1,...,20 ms`; 7 ms is the cited nominal example.
3. **Frequency scale and zero point.**  Include one global multiplicative
   frequency-scale error (`delta nu = ppm * nu`) and one additive frequency
   zero-point error (`delta nu = 1 MHz`).
4. **FTS apodization weights.**  Start from the published PIXIE/FIRAS window
   `W(x) = (1 - x^4)^2`, `x = z/Z`.  Perturb it by each even Legendre mode
   `P_2`, `P_4`, `P_6`, and `P_8` separately.  Use numerical cosine-transform
   response matrices with 4097 uniformly spaced phase-delay samples.  Odd
   modes are excluded because they enter the imaginary/antisymmetric Fourier
   channel at first order and are separately jackknifed in the instrument.

No shape will be selected, removed, or reweighted after seeing its bias ratio.
The old idealized logarithmic slope is evaluated only as a reference and is
not part of the pass/fail set.

## Primary decision

The 14-fold survivor is considered robust only if every material template in
the complete preregistered set has `R_omega_cdm >= 10`.  Report the minimum,
median, maximum, number material, number passing, and the identity of the
worst template.  A single material template below ten rejects maintenance over
the full fixed range.

Secondary outputs report the same summaries for all five parameters and the
effect of arbitrary linear mixtures.  Mixture results are diagnostic only:
with two or more independent basis vectors, cancellation directions can make
a uniform ratio guarantee mathematically impossible.

