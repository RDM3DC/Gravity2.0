# Pilot 22 · Uniform external fields around a diffuse dwarf

**The two branches agree within 1% under these imposed fields. The isolated failure remains.** Pilot 21 found a 1.552% speed reduction at 200 kpc for an isolated 10,000 solar mass point source. Changing the environment changes the problem. No observation was fitted and no model wins on these tests.

| External Newtonian gradient / a0 | Across / along far acceleration relative to Newtonian | Far detuning gap | Periodic detuning gap | Periodic gap to AQUAL | Periodic gap to Newtonian |
|---|---|---|---|---|---|
| 0.01 | 7.617 / 10.512 | 0.0002044% | 0.0001744% | 0.22732% | 212.46% |
| 0.1 | 2.814 / 3.702 | 0.0000416% | 0.0000345% | 0.05126% | 86.57% |
| 1 | 1.376 / 1.618 | 0.0000033% | 0.0000025% | 0.00596% | 24.94% |

Gaps are maximum absolute percentage differences in the square root of the inward internal acceleration at matched radii, relative to the named comparator or critical branch. They describe a speed scale. An anisotropic force need not support circular orbits. Tiny detuning differences can approach grid uncertainty. No host tides, disk, gas or time evolution are included.

## Reproduction and checks

Run `python field.py` here with NumPy and SciPy. The script checks the pre-run protocol digest. The protocol was recorded locally before running, without independent registration. The receipt contains the 18 nonlinear solves, in axis order x then z, each radius in ascending order and negative then positive side. The nine grid pairs passed the residual, positivity and refinement checks. Maximum grid shift was 0.000141% or less. Grid refinement leaves the periodic boundary fixed and does not bound the error of approximating an isolated source.

## Two distinct calculations

Use Pilot 19's longitudinal projector P and Pilot 20's detuning h. The background solves e = h w + w²/(1−w). The transverse and parallel derivatives of F(W) = W/(1−|W|) + h W are t = 1/(1−w)+h and r = 1/(1−w)²+h. With length terms neglected in the external-dominated far limit the linear potential obeys an anisotropic Poisson equation with diagonal coefficients (a,a,b) = (1−1/t,1−1/t,1−1/r). Rescaling coordinates in the point-source Green function gives acceleration multipliers 1/√(ab) across and 1/a along. They are radius independent in this limit. At 200 kpc the source Newtonian gradient is below 3e−8 of the weakest host gradient. This is a leading approximation, with no nonlinear 200 kpc simulation. At h=0 the far response coincides with simple-function AQUAL.

For the finite source use a periodic Gaussian with a compensating uniform density. Solve −ℓ²Δv + F(w ez + v) − F(w ez) − P v = gN/a0 for the internal vector perturbation using the inverse background linear operator to correct residuals. Set P(0)=0. The internal gradient is gN/a0 + P v. At h=ℓ=0 eliminating W gives the AQUAL function μ(x)=x/(1+x). All models use the same periodic Newtonian source. See [Banik and Zhao](https://arxiv.org/abs/1509.08457) for the external-dominated AQUAL comparison.

Next vary box size at fixed spatial resolution and include a finite host before treating the AQUAL separation as an observational target.
