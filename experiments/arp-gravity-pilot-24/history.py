"""Pilot 24. Time in ell/c, lengths in ell. Prescribed lapse-source experiment."""
import json
import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import eigh
alpha=.5
K=2*(2+3*.01)/.01
cm2=.5
A=1-alpha/2
beta=np.sqrt(2*A*cm2)
years=10*3.085677581491367e16/299792458/31557600

def experiment(wavelength,eps,duration):
    k=2*np.pi*10/wavelength
    b=np.array([2*k/np.sqrt(K),beta])
    H=np.diag([-2*k*k/K,cm2*(1+eps+k*k)])+np.outer(b,b)/alpha
    lam,V=eigh(H)
    assert min(lam)>0
    omega=np.sqrt(lam)
    drive=b/alpha
    static=np.linalg.solve(H,drive)
    # Lapse gradient (source - b dot q)/alpha for unit source.
    scale=(1-b@static)/alpha
    assert np.isclose(scale,-(1+k*k+eps)/(2*A*(k*k+eps)),rtol=1e-8)
    period=2*np.pi/omega[0]
    T=duration*period
    # Pulse sin^4(pi t/T). Exact forced oscillator endpoint for each cosine.
    def endpoint(w):
        x=v=0.
        for j,weight in enumerate([3/8,-.5,1/8]):
            f=2*np.pi*j/T
            if abs(w-f)<1e-11*w:
                v+=weight*T/2
            else:
                x+=weight*(1-np.cos(w*T))/(w*w-f*f)
                v+=weight*w*np.sin(w*T)/(w*w-f*f)
        return x,v
    modal=np.array([endpoint(w) for w in omega])*(V.T@drive)[:,None]
    def read(t):
        return -b@V@(modal[:,0]*np.cos(omega*t)+modal[:,1]*np.sin(omega*t)/omega)/alpha/abs(scale)
    def rhs(t,z):
        return np.r_[z[2:],drive*np.sin(np.pi*t/T)**4-H@z[:2]]
    sol=solve_ivp(rhs,[0,T],np.zeros(4),method='DOP853',rtol=2e-10,atol=1e-12)
    assert sol.success
    state=sol.y[:,-1]
    diff=V.T@state.reshape(2,2).T-modal
    err=np.sum(abs(b@V)*np.hypot(diff[:,0],diff[:,1]/omega))/alpha/abs(scale)
    assert err<1e-7,err
    assert np.linalg.norm(H@static-drive)<1e-9
    return dict(wavelengthPc=wavelength,eps=eps,durationPeriods=duration,
                slowPeriodYears=years*period,fastPeriodYears=years*2*np.pi/omega[1],
                normalizedAtReturn=read(0),quarterLater=read(period/4),
                envelopeBound=sum(abs(b@V)*np.hypot(modal[:,0],modal[:,1]/omega))/alpha/abs(scale),
                oscillatorMismatchBound=err)
rows=[experiment(l,e,d) for l in (30,100,300) for e in (0,1e-6) for d in (.25,.5,1,3,10.25)]
for r in rows:
    if r['wavelengthPc']==100 and r['eps']:print(r)
print('max error',max(r['oscillatorMismatchBound'] for r in rows))
open('results.json','w').write(json.dumps(rows,indent=2,allow_nan=False)+'\n')
