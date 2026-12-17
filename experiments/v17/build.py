import json
from pathlib import Path
import numpy as np
from tomography import run
r=[run(seed) for seed in range(2026,2036)]
D=r[0]; R=[{k:v for k,v in a.items() if k not in ('recon','train_xyz','test_xyz')} for a in r]
Path('results.json').write_text(json.dumps(D,indent=2)); Path('benchmark.json').write_text(json.dumps(R,indent=2))
B=[{'n':k,'v':float(np.median([x['arms'][k]['heldout_noise_rms'] for x in R]))} for k in D['arms']]
h=Path('template.html').read_text().replace('__DATA__',json.dumps(D)).replace('__BENCH__',json.dumps(B)).replace('122 training / 40 holdout sites (see actual counts above metrics)',f"{D['train_sites']} training / {D['test_sites']} holdout sites")
Path('tomography_explorer.html').write_text(h)
