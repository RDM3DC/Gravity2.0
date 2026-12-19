# Pilot 21 · Does the revised 1% target survive a wider mass range?

**Eight of nine synthetic masses pass.** At 10,000 solar masses the speed reduction reaches 1.552% at 200 kpc. The first sampled miss is at 136.77 kpc. At 30,000 solar masses the largest reduction is 0.899%. This stress test uses isolated spherical point sources. Such extreme radii around a small source should not be interpreted as measured galaxy orbits.

Run `node audit.cjs > results.json` here. The script extracts the solver from [Pilot 20](../arp-gravity-pilot-20/principal_detune.js), changing only the outer radius multiplier in the solver. Keep the revised epsilon of 0.000001 and length of 10 pc fixed throughout. Compare each detuned solution to the critical model at the same resolution and boundary. The loss in percent is 100 times one minus the ratio of circular speeds. Passing requires loss below 1% at every sampled radius. This comparison measures model sensitivity, with no observational fit.

Use 101 log-spaced radii from 0.1 to 200 kpc, nine masses and four grid configurations. The reference uses 100 times the original outer radius with 800 cells per decade. All 72 solves meet the inherited residual tolerance. The largest change from 10 to 100 times the original boundary at 400 cells per decade is under 0.000002 percentage points. Doubling resolution changes the loss by under 0.000005 percentage points. These checks support numerical robustness within this setup.

The original domain excludes 13 samples across three additional mass cases. Nulls identify these unavailable values. Never extrapolate those points. Both original galaxy masses stay within the original domain. This exploratory extension includes two previously tested masses and has no independent replication.

Next test the low-mass branch with an external field and finite source size before drawing physical conclusions from the isolated limit.
