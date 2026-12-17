"""Synthetic positive point-mass inversion; not a real measurement or unique tomography."""
import numpy as np
from scipy.optimize import nnls
from scipy.optimize import linprog
import json, time
from pathlib import Path
G=6.67430e-11; C=299792458.; GM=G*1e9
# independent synthetic per-channel standard deviations, SI (phase in rad)
SIG=np.array([2e-22, 2e-8,2e-8,2e-8, 1e-10,1e-10,1e-10,1e-10,1e-10, 2e-27,2e-27, 2e-13])
NAMES=['clock','gx','gy','gz','Txx','Tyy','Txy','Txz','Tyz','GPS A','GPS B','optical']
REF=np.array([1800.,1800.,0.]); SAT=np.array([[2e7,0,2e7],[-1e7,1.6e7,2e7]])
L=63.; WL=1064e-9

def grid(step):
 return np.array(np.meshgrid(np.arange(-600,601,step),np.arange(-600,601,step),np.arange(-500,-99,step),indexing='ij')).reshape(3,-1).T.astype(float)

def integral(p,end,s):
 q=p[:,None,:]-s[None,:,:]; d=end-p; ell=np.linalg.norm(d,axis=1); u=d/ell[:,None]; a=np.sum(q*u[:,None,:],axis=2); b=np.linalg.norm(q-a[:,:,None]*u[:,None,:],axis=2)
 return np.arcsinh((a+ell[:,None])/b)-np.arcsinh(a/b)

def kernel(p,s):
 q=p[:,None,:]-s[None,:,:]; r=np.linalg.norm(q,axis=2); rr=np.linalg.norm(REF-s,axis=1)
 clock=-GM/C**2*(1/r-1/rr); grav=-GM*q/r[:,:,None]**3
 def t(i,j): return GM*(3*q[:,:,i]*q[:,:,j]/r**5-(i==j)/r**3)
 gps=[2*GM/C**3*(integral(p,np.broadcast_to(sat,p.shape),s)-integral(REF[None,:],sat[None,:],s)) for sat in SAT]
 # ideal coordinate optical differential for equal coordinate arms; prescribed rigid endpoints, not full instrument
 optical=2*np.pi*C/WL*4*GM/C**3*(integral(p,p+[L,0,0],s)-integral(p,p+[0,L,0],s))
 return np.stack([clock,*np.moveaxis(grav,-1,0),t(0,0),t(1,1),t(0,1),t(0,2),t(1,2),*gps,optical],axis=1)

def sensors():
 p=np.array(np.meshgrid(np.arange(-800,801,200),np.arange(-800,801,200),[20.,180.],indexing='ij')).reshape(3,-1).T
 # entire spatial columns held out, no leakage from other sensor height
 test=((np.round((p[:,0]+800)/200)+2*np.round((p[:,1]+800)/200))%4)==0
 return p[~test],p[test]

def design(p,s,channels): return (kernel(p,s)[:,channels,:]/SIG[channels,None]).reshape(-1,len(s))

def fit(A,y):
 # fixed ridge regularization, same per mass coefficient; no truth in solver
 return nnls(np.vstack([A,.2*np.eye(A.shape[1])]),np.r_[y,np.zeros(A.shape[1])],maxiter=10*A.shape[1])[0]

def refine(coarse,w):
 # only training estimate selects eight coarse centers; 50 m neighborhood
 offsets=np.array(np.meshgrid([-100,-50,0,50,100],[-100,-50,0,50,100],[-100,-50,0,50,100],indexing='ij')).reshape(3,-1).T
 chosen=coarse[np.argsort(w)[-8:]]; cand=np.unique(np.vstack([coarse,(chosen[:,None,:]+offsets).reshape(-1,3)]),axis=0)
 return cand[(abs(cand[:,0])<=600)&(abs(cand[:,1])<=600)&(cand[:,2]>=-500)&(cand[:,2]<=-100)]

def stats(s,w,truth,m,A,y):
 from scipy.spatial.distance import cdist
 # Wasserstein-1 distance between normalized positive recovered and true masses.
 keep=w>1e-10; ww=w[keep]; d=cdist(s[keep],truth)
 if ww.size:
  n,k=d.shape; eq=np.vstack([np.kron(np.eye(n),np.ones((1,k))),np.tile(np.eye(k),(1,n))]); lp=linprog(d.ravel(),A_eq=eq,b_eq=np.r_[ww/ww.sum(),m/m.sum()],bounds=(0,None),method='highs'); loc=lp.fun if lp.success else None
 else: loc=None
 return dict(total_mass_Mt=float(w.sum()),mass_error_pct=float(100*(w.sum()/m.sum()-1)),heldout_noise_rms=float(np.sqrt(np.mean((A@w-y)**2))),location_wasserstein_m=loc,active_cells=int((w>0.05).sum()))

def run(seed=2026):
 rng=np.random.default_rng(seed); p,q=sensors(); truth=np.array([[-275.,-135.,-235.],[315.,225.,-365.],[35.,-325.,-145.]])+rng.uniform(-25,25,(3,3)); m=np.array([3.5,3.,2.]); m*=rng.uniform(.85,1.15,3); m*=8.5/m.sum()
 clean=kernel(p,truth)@m; clean_test=kernel(q,truth)@m; y=clean+rng.normal(size=clean.shape)*SIG; yt=clean_test+rng.normal(size=clean_test.shape)*SIG
 allch=np.arange(12); coarse=grid(200); fine=grid(100); arms={}; payload={}
 for label,ch in [('clock only',[0]),('gravity only',[1,2,3]),('tidal only',[4,5,6,7,8]),('GPS only',[9,10]),('optical only',[11]),('all coarse',allch),('all fine',allch),('all adaptive',allch)]:
  ch=np.asarray(ch); train=(y[:,ch]/SIG[ch]).ravel(); test=(yt/SIG).ravel(); s=fine if label=='all fine' else coarse
  start=time.perf_counter(); w=fit(design(p,s,ch),train); columns=len(s)
  if label=='all adaptive':
   s=refine(s,w); w=fit(design(p,s,ch),train); columns+=len(s)
  elapsed=time.perf_counter()-start
  arms[label]={**stats(s,w,truth,m,design(q,s,allch),test),'candidates':len(s),'evaluated_columns':columns,'solve_seconds':elapsed}
  payload[label]={'xyz':s[w>0.005].tolist(),'mass':w[w>0.005].tolist()}
 return {'seed':seed,'truth_xyz':truth.tolist(),'truth_mass':m.tolist(),'train_sites':len(p),'test_sites':len(q),'arms':arms,'train_xyz':p.tolist(),'test_xyz':q.tolist(),'recon':payload}

if __name__=='__main__':
 r=run(); Path(__file__).with_name('results.json').write_text(json.dumps(r,indent=2)); print(json.dumps(r['arms'],indent=2))
