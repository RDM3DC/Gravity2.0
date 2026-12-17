# Scientific Time Laboratory v0.20 — survey camera field mapper

Numerical core for fixed-camera projection of synthetic gravitational field changes; not a direct measurement or a new theory of gravity. Local East/North/Up coordinates in metres. 128 signed rectangular voxels, 364 above-terrain sample points, 3.525 million metric tonnes transferred, three midpoint subdivisions per dimension. Demo replicates v19. Partial voxels represent fractional density. Vertical acceleration positive up; clock rate relative to a reference outside source volumes; vertical gravity derivative in Eotvos. Peak magnitudes at final epoch over the 364 grid points: 2383.254164893119 µGal, 2.7508049714609593e-20 fractional clock rate, 282.98159138485437 E; not the v19 ground station maxima.

Projection: normalized linear pinhole camera fit with 11 parameters, at least eight well-spread noncoplanar surveyed targets, last two held out. Exact synthetic calibration passes and coplanar targets rejected. No lens-distortion model, tracking, direct RTK ingestion or real camera calibration validation. The local viewer uses an illustrative 10-pixel held-out gate at 1920×1080 equivalent, not a field accuracy certificate. Camera must be stationary and recalibrated after movement or zoom. Optional independently corrected station changes may be compared with predictions, no fitting. No real site data.

Model JSON schema: sources (center, size, density in kg/m³, sign -1 cut/+1 fill, optional fraction 0–1); points (array of three-component observation coordinates); reference (three coordinates outside sources); optional stations (point, deltaMicroGal, positive up). Imported changes scale linearly with progress. Target JSON array of objects world:[E,N,Z], uv:[u,v] where u/v are image fractions from upper-left. No camera/photo uploads by local viewer. Source geometry must be derived from independent terrain surfaces; no automated photogrammetry or CAD conversion yet.

## Reproduce numerical controls
Generate v19 results first:
```sh
cd ../v19
OPENBLAS_NUM_THREADS=1 python hillside.py
cd ../v20
node --test test_field.js
```
Node 22: 13/13 passed locally, including comparison to v19 at all 364 points. Initial GitHub import includes field.js and test_field.js only, with documentation. The separately delivered local source package includes the full browser viewer and build/test scripts. Browser navigation was blocked by administrator; in-memory browser checks passed with mocked media API/canvas stream, photo upload, target import/holdout, model import and station comparison. Physical camera permissions and on-site accuracy have not been verified.
