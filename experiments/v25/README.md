# v0.25 — region-wide Kerr interpolation bound

Stationary Kerr snapshots in matched Boyer–Lindquist coordinates, r>=R>2, off axis, |a|<1, G=M=c=1. Uses v23 direct and v24 comparison arms. Absolute spin interpolation; only t-phi changes sign. No dynamical GR, physical memory, new gravity or derivative/curvature certification. The ordinary linear interpolation remainder theorem gives a continuous-domain componentwise scaled metric error bound, not an interval-arithmetic floating-point proof.

Let s=sin²(theta), q=cos²(theta), S=r²+a²q, D=r²-2r+a², f=1/S. The five components are -1+2rf, -2rasf, S/D, S, (r²+a²+2ra²sf)s. For any x,y in [lo,hi], 0<=lo<=hi<1, bound |g_i''(y)|/max(1,|g_i(x)|). For f, |f'|<=2hi/r⁴, |f''|<=2/r⁴+8hi²/r⁶. Use product rules for af and a²f and r>=R; for phi-phi, g_phiphi>=r²s. For radial metric let B=r²-q(r²-2r), 0<B<=r². Its second derivative is -2B/D²+8a²B/D³. Since g_rr(x)>=r²/D(x) and D(x)/D(y)<=k=1+(hi²-lo²)/d, d=R(R-2)+lo², its normalized bound is k(2/d+8hi²/d²). The remaining bounds appear in region.js. Multiply max bound by (hi-lo)²/8. Accept only below half the tolerance 1e-7, otherwise exact fallback; exact anchors only. Admission cost constant in grid size, output generation remains linear. No special ARP theorem or unique AMG advantage; standard mathematics applied to the project.

Protocol (PROTOCOL.md) was fixed before the initial run. 1536 points, six 120-frame workloads, five arms: 5,529,600 packed metric comparisons (five components each). Eleven initial tests passed. Zero error/tolerance or accepted-bound violations; original bracket accepted 118 frames, removed 181248 point gates. Initial bracket 13.354 ms vs best exact 12.016 ms (failed performance target); abrupt 12.226 vs LRU 11.857 ms (pass). Three of four targets passed. Maximum region scaled error 1.3926948662293074e-8, original bracket analytical bound 2.3744418575773983e-8. High-spin bound 1.3591032667137027e-8, observed 8.049904660375935e-9. Near-zero bracket abstained.

FOLLOWUP.md records the post-observation loop-unrolling optimization. Same allocations, anchors, bound, workloads and tolerance; six arms, two local executions, 6,635,520 packed metric comparisons per run. All 22 region/unrolled unit checks passed together. High-spin unrolled medians 8.283 and 9.043 ms vs best exact 11.129 and 11.290 ms, 25.6% and 19.9% lower time. Original bracket 11.560 and 10.370 ms vs 11.731 and 11.497 ms, below 10% target both runs (1.5%, 9.8% improvement). Abrupt 12.344 vs LRU 11.499 and 11.302 vs LRU 11.787; both within overhead target. Exact repeat remains better with exact LRU; near-zero spin remains worse than best exact. Not independently replicated. Timings on local Node 22.16.0, 11 rotated batches per arm, includes setup and output consumption, audits outside timing. No runtime generalization claimed. The first and both followup receipts are retained separately; followup was exploratory, not blind confirmation.

Reproduce from this directory with v23/spacetime.js and v24/reuse.js present:
```
node --test test_region.js test_unrolled.js
node benchmark.js
node benchmark_followup.js
```
Scripts overwrite results.json and followup_results.json; copy historical receipts first. followup_run1.json and followup_run2.json preserve original local runs. No real observations or new law of gravity.
