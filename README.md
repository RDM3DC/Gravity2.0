# Gravity2.0

Scientific Time Laboratory — standalone research into gravitational potential, clock rates, GPS propagation, tidal fields and synthetic gravitational tomography. Conventional weak-field GR is the physical baseline; experimental memory models are not validated gravity theories.

## Latest experiment: v0.20

[Survey camera field mapper](experiments/v20/README.md): numerical field model and fixed-camera projection, surveyed control targets, synthetic terrain, and comparison with independently corrected gravity changes. The repository contains the numerical core and tests; the separately delivered local package contains the full browser viewer. Camera hardware and live RTK are not validated.

Reproduce numerical controls (Node 22; Python dependencies in v19):
```sh
cd experiments/v19
python -m pip install -r requirements.txt
OPENBLAS_NUM_THREADS=1 python hillside.py
cd ../v20
node --test test_field.js
```

## Earlier experiments

- [v0.19 mass-conserving hillside change](experiments/v19/README.md): synthetic excavation and gravity-based volume inversion.
- [v0.18 4D hidden point-mass tracking](experiments/v18/README.md): compare cold, warm, temporal prediction and gated rollback; the gate reduces model calls but degrades burst-trajectory localization.
- [v0.17 static tomography](experiments/v17/README.md): weak-field forward kernel and static inverse benchmark.

These are synthetic demonstrations, not validated instruments or discoveries of new physics.
