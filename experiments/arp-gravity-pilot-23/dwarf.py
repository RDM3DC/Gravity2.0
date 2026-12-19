"""Crater II sensitivity experiment. Lengths in pc and velocities in km/s."""
import numpy as np,json
from scipy.special import k0,k1
from scipy.special import roots_legendre
G=1.32712440018e20/3.085677581491367e16/1e6
a0=1.3638810639891551e-10*3.085677581491367e16/1e6
R=120000.
a=1066.
def host(M,b,r,h):
    e=G*M/(r+b)**2/a0
    w=2*e/(e+h+np.sqrt((e+h)**2+4*(1-h)*e))
    return e,w,a0*(e+w)
def dispersion(w,h,length,m,n):
    z,wt=roots_legendre(n)
    x=(z+1)*16
    radial=wt*16*x**3*k0(x)*k1(x)
    base=np.pi*G*m/(32*a)
    assert abs(sum(radial)-3*np.pi**2/64)<1e-6
    u=(z+1)/2
    D=(length*x[:,None]/a)**2+h
    s=(1-u**2)/(1/(1-w)+D)+u**2/(1/(1-w)**2+D)
    boost=radial@(1/(1-s))/sum(radial)
    return np.sqrt(base*np.array([sum(wt*1.5*u**2*boost),sum(wt*.75*(1-u**2)*boost)]))
rows=[]
for M,b in [(6e10,3000),(5e10,5000),(7e10,2000)]:
    for ml in [2,1,3]:
        m=1.6e5*ml
        e,w,g=host(M,b,R,0)
        eta=G*m*2/(3*np.sqrt(3)*a*a)/(a0*e)
        tidal=max(abs(host(M,b,R+i*a,0)[2]-g) for i in [-1,1])
        models={}
        for name,h,length in [('AQUAL',0,0),('critical',0,10),('Gravity2',1e-6,10)]:
            W=host(M,b,R,h)[1]
            low,high=[dispersion(W,h,length,m,n) for n in [96,192]]
            assert max(abs(low-high))<1e-6
            models[name]=high.tolist()
        delta=np.array(models['Gravity2'])-models['AQUAL']
        rows.append(dict(hostSolar=M,scalePc=b,ml=ml,externalNewton=e,hostGradient=g,radialTideAcrossOneRadius=tidal,peakNewtonRatio=eta,newton=np.sqrt(np.pi*G*m/(32*a)),models=models,delta=delta.tolist()))
print(rows[0])
print('max split',max(abs(x) for r in rows for x in r['delta']))
open('dwarf.json','w').write(json.dumps(rows,indent=2))
