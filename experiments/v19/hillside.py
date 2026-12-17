"""Mass-conserving synthetic earthworks; weak-field perturbations only."""
import numpy as np
from scipy.optimize import lsq_linear
import json
from pathlib import Path
G=6.67430e-11; C=299792458.; RHO=2000.; V=50*50*15; M=RHO*V
DAYS=np.arange(0,91,15); REF=np.array([-1000.,-800.,5.]); SAT=np.array([-2e7,-1e7,2e7]); SIG=5.; FREE_AIR=308.6
# 16 columns, four 15-m lifts. Remove upper lifts first. Fill is 650 m east, bottom first.
def geometry():
 cut=np.array([(x,y,7.5+15*k) for x in [-75,-25,25,75] for y in [-75,-25,25,75] for k in range(4)],float)
 fill=cut.copy();fill[:,0]+=650;fill[:,2]=60-cut[:,2]
 return cut,fill

def truth(day):
 cut,_=geometry(); x,y,z=cut.T
 # uneven final cut: 2-4 top lifts, known candidate envelope, unknown actual occupancy
 depth=2+((np.floor((x+75)/50)+2*np.floor((y+75)/50)).astype(int)%3)
 layer=np.rint((60-7.5-z)/15).astype(int)
 return np.clip(day/90*depth-layer,0,1)

def mass_ledger(day):
 t=truth(day)*M
 return np.r_[-t,t]

def points():
 p=np.array([(x,y,5.) for x in [-200,-150,150,200,450,500,800,850] for y in [-200,-100,0,100,200]]+[(x,y,5.) for x in [-75,25,575,675] for y in [-200,200]],float)
 test=np.arange(len(p))%4==1
 return p[~test],p[test]

def kernel(p,n=3):
 cut,fill=geometry(); u=(np.arange(n)+.5)/n-.5
 offset=np.array(np.meshgrid(u*50,u*50,u*15,indexing='ij')).reshape(3,-1).T
 def evaluate(s):
  s=(s[:,None,:]+offset).reshape(-1,3)
  q=p[:,None,:]-s; r=np.linalg.norm(q,axis=2); rr=np.linalg.norm(REF-s,axis=1)
  g=-G*M*q[:,:,2]/r**3*1e8 # microGal, positive up
  clock=-G*M/C**2*(1/r-1/rr)
  tide=G*M*(3*q[:,:,2]**2/r**5-1/r**3)*1e9 # Eotvos
  def integral(a):
   q=a[:,None,:]-s; d=SAT-a; L=np.linalg.norm(d,axis=1); unit=d/L[:,None]; x=np.sum(q*unit[:,None,:],axis=2); b=np.linalg.norm(q-x[:,:,None]*unit[:,None,:],axis=2)
   return np.arcsinh((x+L[:,None])/b)-np.arcsinh(x/b)
  gps=2*G*M/C**2*(integral(p)-integral(REF[None,:])) # equivalent range meters
  return np.stack([clock,g,tide,gps],axis=1).reshape(len(p),4,64,-1).mean(axis=-1)
 return evaluate(fill)-evaluate(cut)

def invert(A,y,method):
 # epoch common offset estimated as nuisance; no true volume/occupancy in either fit.
 if method=='uniform': B=A.sum(axis=1)[:,None]
 elif method=='voxel': B=A
 else:raise ValueError(method)
 B=np.column_stack([B,np.ones(len(y))]); lower=np.r_[np.zeros(B.shape[1]-1),-np.inf]; upper=np.r_[np.ones(B.shape[1]-1),np.inf]
 # tiny ridge stabilizes underdetermined fit, nuisance excluded
 reg=np.eye(B.shape[1])*.3;reg[-1,-1]=0
 x=lsq_linear(np.vstack([B/SIG,reg]),np.r_[y/SIG,np.zeros(B.shape[1])],bounds=(lower,upper),tol=1e-10).x
 return (np.full(64,x[0]) if method=='uniform' else x[:-1]),x[-1]

def run():
 p,q=points(); K=kernel(p); Q=kernel(q); Ktrue=kernel(p,5); Qtrue=kernel(q,5); A=K[:,1,:]; B=Q[:,1,:]
 cut,fill=geometry(); obs=np.vstack([p,q]); truth_final=truth(90); field=kernel(obs,5)@truth_final
 # separate 3D observation grid outside material, display all points above the initial hill
 grid=np.array([(x,y,z) for x in np.arange(-300,951,100) for y in np.arange(-300,301,100) for z in [80,180,280,380]],float)
 F=kernel(grid,3); times=np.array([truth(d) for d in DAYS]); gridfields=np.einsum('pck,tk->tpc',F,times)
 # integrated clock differences for piecewise linear lift changes (daily breaks align at 22.5/30/45 days)
 knots=sorted(set([0.,90.]+[90*k/d for d in [2,3,4] for k in range(1,d)])); wt=np.trapezoid(np.array([truth(d) for d in knots]),knots,axis=0)*86400
 accumulated=(kernel(obs,5)[:,0,:]@wt)*1e15
 trials=[]; default=[]
 for seed in range(20):
  rng=np.random.default_rng(seed+2026)
  for day in DAYS[1:]:
   t=truth(day); offset=rng.normal(0,3); y=Ktrue[:,1,:]@t+offset+rng.normal(0,SIG,len(p)); yt=Qtrue[:,1,:]@t+offset+rng.normal(0,SIG,len(q))
   for method in ['uniform','voxel']:
    w,b=invert(A,y,method); row=dict(seed=seed,day=int(day),method=method,volume=float(w.sum()*V),true_volume=float(t.sum()*V),heldout=float(np.sqrt(np.mean((B@w+b-yt)**2))),offset=float(b),weights=w.tolist());trials.append(row)
    if seed==0:default.append(row)
 def metrics(rows):
  return {m:dict(volume_mape=float(np.mean([abs(r['volume']/r['true_volume']-1)*100 for r in rows if r['method']==m])),heldout_rms=float(np.sqrt(np.mean([r['heldout']**2 for r in rows if r['method']==m])))) for m in ['uniform','voxel']}
 # ideal sensitivity scales from peak final signal (not instrument detection limits)
 peaks=np.max(np.abs(field),axis=0); maxidx=np.argmax(np.abs(field),axis=0)
 result=dict(days=DAYS.tolist(),cut=cut.tolist(),fill=fill.tolist(),train=p.tolist(),holdout=q.tolist(),grid=grid.tolist(),fields=gridfields.tolist(),truth=times.tolist(),default=default,summary=metrics(trials),final_summary=metrics([r for r in trials if r['day']==90]),peaks=peaks.tolist(),peak_sites=obs[maxidx].tolist(),accumulated_peak_fs=float(np.max(np.abs(accumulated))),volume=float(truth_final.sum()*V),mass_t=float(truth_final.sum()*M/1000),quad_rel=float(np.linalg.norm(K-Ktrue)/np.linalg.norm(Ktrue)),trials=[{k:v for k,v in r.items() if k!='weights'} for r in trials]);return result

if __name__=='__main__':
 r=run();Path('results.json').write_text(json.dumps(r,separators=(',',':')));print(json.dumps({k:r[k] for k in ['summary','final_summary','peaks','peak_sites','accumulated_peak_fs','volume','mass_t','quad_rel']},indent=2))
