# Gravity2.0

Scientific Time Laboratory — standalone research into gravitational potential, clock rates, GPS propagation, tidal fields and synthetic gravitational tomography. Conventional weak-field GR is the physical baseline; experimental memory models are not validated gravity theories.

## Latest experiment: v0.18

[4D hidden point-mass tracking](experiments/v18/README.md): compare cold start, warm start, temporal prediction and gated rollback on 12 synthetic trajectories. The gate reduces model calls but degrades burst-trajectory localization.

```sh
cd experiments/v18
python -m pip install -r requirements.txt
OPENBLAS_NUM_THREADS=1 python tracking.py
OPENBLAS_NUM_THREADS=1 python -m unittest -v test_tracking
python build.py
```

Open `tracking_explorer.html` in a browser. The build regenerates the data and HTML; they are not checked in.

## Earlier experiments

[v0.17 static tomography](experiments/v17/README.md) supplies the weak-field forward kernel and static inverse benchmark. These are synthetic demonstrations, not validated instruments or discoveries of new physics.
