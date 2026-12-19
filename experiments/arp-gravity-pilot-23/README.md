# Pilot 23 · Boundary sensitivity and a Crater II reality check

**No observational separation established.** The difference between models is much smaller than changes in absolute predictions from simulation boundaries or plausible input choices. These calculations extend Pilot 22 without changing its detuning, length or acceleration scale.

## Box test

Run `python boxes.py` in this directory with NumPy and SciPy. This reuses Pilot 22's solver for the 0.01 external field, where the largest split was found. The source remains the original synthetic Gaussian. Grid spacing is approximately 127 pc. Both solvers passed positivity and residual checks at all sizes.

| Side (kpc) | Grid | Maximum speed-scale gap to AQUAL |
|---|---|---|
| 8 | 63³ | 0.227322% |
| 12 | 95³ | 0.225274% |
| 16 | 127³ | 0.224765% |

At matched points the maximum shift between 12 and 16 kpc is 2.732% for AQUAL and 2.734% for Gravity2. The paired gap changes by only 0.000509 percentage points, consistent with cancellation of common boundary effects. Absolute speeds remain sensitive to the periodic images and compensating background. The gap is not an isolated-domain error bound.

## Finite host and dwarf sensitivity

Run `python dwarf.py`. Use the historical [Crater II inputs](https://arxiv.org/abs/1610.06189) of projected half-light radius 1,066 pc, luminosity 160,000 solar and approximate host distance 120 kpc. Model the dwarf as a Plummer sphere with light tracing stellar mass. Adopt stellar mass-to-light ratios 1, 2 and 3. The three illustrative spherical Hernquist host pairs (mass in billions of solar masses, scale in kpc) are (60,3), (50,5) and (70,2). These are sensitivity choices, without fitting the Milky Way. Use the spherical algebraic host field with Newtonian input GM/(R+b)². Sample the radial field change at ± one dwarf scale radius. Use only the central host field in the internal response. No live host orbit or tidal evolution is simulated.

For a steady, nonrotating system the tensor virial relation gives the global mass-weighted second moment along each axis from the integral of density times position times potential gradient divided by mass. The normalized Plummer Fourier profile is x K1(x), x = k a. Its negative logarithmic-coordinate derivative is x² K0(x). With the potential kernel proportional to 1/k² this gives radial weight x³ K0 K1, whose integral is 3π²/64. Normalize to Newtonian global variance πGM/(32a). For u the cosine to the host field, average the Pilot 19 linear response 1/(1−s) with angular weights 3u² along and 3(1−u²)/2 across, over u from 0 to 1. Here s = (1−u²)/(t+D) + u²/(r+D), t = 1/(1−w), r = t² and D = detuning + (kℓ)². Use zero length and detuning for simple AQUAL. Quadrature on x from 0 to 32 agrees within 0.000001 km/s between 96 and 192 nodes per axis. This checks integration only.

For the first host and mass-to-light ratio 2, the peak internal Newtonian field is 2.73% of the host Newtonian field. The radial host gradient changes by 0.00250 (km/s)²/pc over one scale radius, large compared with the internal variance divided by radius. The equilibrium approximation is questionable.

| Global dispersion (km/s) | Along | Across |
|---|---:|---:|
| Stellar Newtonian | 0.3560 | 0.3560 |
| AQUAL | 1.1624 | 1.3317 |
| Gravity2 | 1.1611 | 1.3297 |

The largest paired separation across nine settings and two axes is 0.00294 km/s. [Caldwell et al.](https://arxiv.org/abs/1612.06398) reported 2.7 ± 0.3 km/s. [S5](https://arxiv.org/abs/2512.02177) reports a central 2.51 (+0.33, −0.30) km/s with evidence of tidal disruption. Both illustrative predictions are low relative to those numbers. Published uncertainties are over 100 times the largest calculated separation. The central and sample dispersions differ in definition from a global equilibrium moment. No likelihood, exclusion or detection follows. Before ranking models, forward-model host tides, the observed aperture, membership and velocity gradient, or select a less disturbed target.
