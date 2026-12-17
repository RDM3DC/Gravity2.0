"""Synthetic causal point-mass tracking. No physical memory coupling."""
import sys,json
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'v17'))
from tomography import kernel,SIG,sensors
import numpy as np
from scipy.optimize import least_squares
SCALE=np.array([500.,500.,500.,8.5]); LO=np.array([-600.,-600.,-650.,.3])/SCALE; HI=np.array([600.,600.,-100.,15.])/SCALE
COLD=np.array([0.,0.,-350.,6.])/SCALE
METHODS=['cold','warm','predict','rollback']
FAMILIES=['smooth','turn','burst']

def sites():
 p,q=sensors(); return p[::3],p[1::3],q[::2]

def trajectory(family,seed,n=24):
 rng=np.random.default_rng(seed); t=np.linspace(0,1,n); a=rng.uniform(-35,35,3)
 if family=='smooth': x=360*np.sin(2*np.pi*t-.7); y=280*np.cos(2*np.pi*t-.7); z=-350+100*np.sin(2*np.pi*t)
 elif family=='turn': x=-400+800*t; y=300-600*abs(2*t-1); z=-300-180*abs(2*t-1)
 elif family=='burst': x=-350+700*np.clip((t-.25)/.2,0,1)-500*np.clip((t-.7)/.15,0,1); y=250*np.sin(4*np.pi*t); z=-350+80*np.cos(4*np.pi*t)
 else: raise ValueError(family)
 return np.column_stack([x+a[0],y+a[1],z+a[2],np.full(n,rng.uniform(6,10))])

def observe(p,x): return (kernel(p,x[None,:3])[:,:,0]*x[3]/SIG).ravel()
def rms(r): return float(np.sqrt(np.mean(r*r)))
def predict(history):
 if not history:return COLD.copy()
 if len(history)==1:return history[-1].copy()
 x=2*history[-1]-history[-2]; x[3]=history[-1][3]; return np.clip(x,LO+1e-8,HI-1e-8)

def step(method,history,p,y,v,z):
 calls=0
 def residual(x):
  nonlocal calls
  calls+=1; return observe(p,x*SCALE)-y
 def solve(start,budget): return least_squares(residual,start,bounds=(LO,HI),max_nfev=budget,ftol=1e-6,xtol=1e-6,gtol=1e-6).x
 warm=history[-1].copy() if history else COLD.copy(); accepted=False; rejected=False; validation_calls=0
 if method=='rollback' and len(history)>=2:
  candidate=solve(predict(history),3)
  tr=rms(residual(candidate)); va=rms(observe(v,candidate*SCALE)-z); validation_calls=1
  if tr<=1.10 and va<=1.15: x=candidate; accepted=True
  else: x=solve(warm,25); rejected=True
 else:
  start=COLD if method=='cold' else predict(history) if method=='predict' else warm
  x=solve(start,25)
 return x,dict(calls=calls+validation_calls,accepted=accepted,rejected=rejected)

def run(family,seed):
 p,v,q=sites(); truth=trajectory(family,seed); rng=np.random.default_rng(seed+10000); histories={m:[] for m in METHODS}; out={m:[] for m in METHODS}
 for x in truth:
  y=observe(p,x); y+=rng.normal(size=y.size); z=observe(v,x); z+=rng.normal(size=z.size); w=observe(q,x); w+=rng.normal(size=w.size)
  for m in METHODS:
   fit,meta=step(m,histories[m],p,y,v,z); histories[m].append(fit.copy()); a=fit*SCALE
   out[m].append(dict(state=a.tolist(),position_error=float(np.linalg.norm(a[:3]-x[:3])),mass_error_pct=float(abs(a[3]/x[3]-1)*100),test_rms=rms(observe(q,a)-w),**meta))
 return dict(family=family,seed=seed,truth=truth.tolist(),arms=out,sites=[p.tolist(),v.tolist(),q.tolist()])

def summary(runs):
 return {m:dict(position_rmse_m=float(np.sqrt(np.mean([x['position_error']**2 for r in runs for x in r['arms'][m]]))),mass_mae_pct=float(np.mean([x['mass_error_pct'] for r in runs for x in r['arms'][m]])),test_rms=float(np.sqrt(np.mean([x['test_rms']**2 for r in runs for x in r['arms'][m]]))),calls=sum(x['calls'] for r in runs for x in r['arms'][m]),accepted=sum(x['accepted'] for r in runs for x in r['arms'][m]),rejected=sum(x['rejected'] for r in runs for x in r['arms'][m])) for m in METHODS}

if __name__=='__main__':
 runs=[run(f,s) for f in FAMILIES for s in range(2026,2030)]; result=dict(runs=runs,summary=summary(runs),families={f:summary([r for r in runs if r['family']==f]) for f in FAMILIES}); Path(__file__).with_name('results.json').write_text(json.dumps(result,indent=2)); print(json.dumps({k:v for k,v in result.items() if k!='runs'},indent=2))
