# Gravity2.0

Scientific Time Laboratory — standalone research into gravitational potential, clock rates, GPS propagation, tidal fields and synthetic gravitational tomography. Conventional weak-field GR is the physical baseline; experimental memory models are not validated gravity theories.

## Latest experiment: v0.17

See [experiments/v17](experiments/v17/README.md). The Python source reconstructs hidden synthetic masses from clock, acceleration, tidal and idealized optical/GPS coordinate-delay channels. Run the tests and build the interactive HTML viewer locally:

```sh
cd experiments/v17
python -m pip install numpy==2.3.5 scipy==1.17.0
OPENBLAS_NUM_THREADS=1 python -m unittest -v test_tomography
OPENBLAS_NUM_THREADS=1 python build.py
```

Open `tomography_explorer.html` in a browser. This is a scientific demonstration, not a validated instrument, game integration, or discovery of new physics.
