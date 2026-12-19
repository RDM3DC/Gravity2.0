# Pilot 24 · Matched source histories

**A transient difference is possible. Two ordinary oscillators reproduce the entire linear response.** There is no permanent DC offset in these finite-wavelength modes and no matrix-specific evidence.

## Test

Run python history.py with NumPy and SciPy. Compare a reference with zero perturbation to a source perturbation sin⁴(πt/T) for 0 < t < T, zero elsewhere. Both start from rest. A single spatial Fourier mode redistributes density with zero spatial mean. The reference perturbation remains identically zero. By linearity these differences apply over a common prescribed forcing in the same linear system. At return the source and its first derivatives agree. The fields and their velocities need not agree.

This is a prescribed lapse drive on the quadratic Minkowski scalar sector of Pilots 17–20. Only a density-like source is specified. A conserved moving matter model would also require momentum and stress sources. The readout is a preferred-frame lapse gradient, not a detector measurement. Single undamped Fourier modes omit wave escape, nonlinear response, expansion and environmental effects. The test does not address gravitational-wave memory at infinity.

## Derivation and controls

Use time in ℓ/c and distance in ℓ with ℓ = 10 pc. In a real sine/cosine basis, q contains the canonical scalar and the longitudinal vector. Set b = (2k/√K, β). With source J defined by adding −2J times the lapse gradient to the quadratic Lagrangian, its constraint gives gradient = (J − bᵀq)/α. Eliminating it yields

    q″ + H q = b J / α
    H = diag(−2k²/K, c_m²(1 + ε + k²)) + bbᵀ/α.

The static transfer for unit J is −(1 + k² + ε)/(2A(k² + ε)). Results divide the gradient difference by the magnitude of this static response at peak drive. They are dimensionless and independent of the infinitesimal source normalization.

Diagonalizing the real symmetric H gives two decoupled ordinary oscillators. For positive eigenvalues each free trajectory is a sum of sines and cosines with zero long-time mean. Equal field positions and velocities at return imply identical future evolution by uniqueness. Thus any residual here is completely encoded in the instantaneous field state. This argument applies to arbitrary forcing of this reduced system. It does not establish decay of individual undamped modes.

The code checks positive eigenvalues and the static transfer, then compares direct DOP853 integration with exact cosine forcing in the eigenbasis, including resonance. The sum of modal error amplitudes bounds subsequent normalized output mismatch between these two computed states. Its largest value was 2.63 × 10⁻¹⁰ or less across 30 runs. This is a numerical consistency check, not an independent physical model fit.

## Results

Three wavelengths (30, 100, 300 pc), two detunings (0 and 0.000001) and five pulse durations measured in slow-mode periods. At 100 pc and positive detuning the slow period is 8,962 years and fast period 138 years.

| Pulse duration in slow periods | At return | Quarter slow period later |
|---|---:|---:|
| 0.25 | −0.51534 | −0.51534 |
| 0.5 | −1.35274 | −0.00000045 |
| 1 | −0.000000008 | +1.99207 |
| 3 | −0.00000000070 | +0.00000000049 |
| 10.25 | −0.000181 | −0.000180 |

One snapshot can hide an excited mode. For a one-period pulse the field returns almost to zero while its velocity drives a large subsequent excursion. Pulse durations were chosen to probe mode response and are not inferred galaxy histories.

Next derive the conserved density, momentum and stress coupling before predicting a gauge-invariant tidal signal from a localized moving source. A comparison with an equal-state dynamical control remains necessary.
