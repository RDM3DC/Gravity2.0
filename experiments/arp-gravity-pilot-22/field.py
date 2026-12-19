"""Run from this directory with Python, NumPy and SciPy."""
import hashlib,json
from pathlib import Path
import numpy as np
from scipy.fft import fftn,ifftn,fftfreq
protocol=hashlib.sha256(Path('PROTOCOL.md').read_bytes()).hexdigest()
assert protocol=='11fed7a73a129aab8ca2cb63ea9e02a7a2e36e9e52cc6d44ec16ef7274b82483'
pc=3.085677581491367e16
a0=1.3638810639891551e-10
m=1.32712440018e20*1e4/a0/pc**2
fields=[.01,.1,1.]
def background(e,h):
    w=2*e/(e+h+np.sqrt((e+h)**2+4*(1-h)*e))
    assert abs(w*w/(1-w)+h*w-e)<1e-14
    return w,1/(1-w)+h,1/(1-w)**2+h

def far(e,h):
    w,t,r=background(e,h)
    a,b=1-1/t,1-1/r
    return np.array([1/np.sqrt(a*b),1/a])

def transform(x):return fftn(x,axes=(1,2,3))
def inverse(x):return ifftn(x,axes=(1,2,3)).real
def dot(a,b):return np.sum(a*b,axis=0)
def peak(x):return np.max(np.abs(x))
def solve(n,e,h,ell):
    L=8000.
    k=np.array(np.meshgrid(*([2*np.pi*fftfreq(n,L/n)]*3),indexing='ij'))
    k2=dot(k,k)
    inv=np.divide(1,k2,out=np.zeros_like(k2),where=k2>0)
    source=-4j*np.pi*m*k*inv*np.exp(-400**2*k2/2)*(n/L)**3
    w,t,r=background(e,h)
    d=np.array([t,t,r])[:,None,None,None]
    adj=k2*ell**2
    u=1/(d+adj)
    den=1-dot(k,k*u)*inv
    def project(x):return k*(dot(k,x)*inv)
    def linear(x):
        y=u*x
        return y+u*project(y)/den
    v=linear(source)
    for it in range(40):
        real=inverse(v)
        total=real.copy()
        total[2]+=w
        norm=np.sqrt(dot(total,total))
        assert norm.max()<1
        # Stable subtraction of the uniform background.
        change=(2*w*real[2]+dot(real,real))/(norm+w)
        f=real*(1/(1-norm)+h)
        f[2]+=w*change/((1-norm)*(1-w))
        residual=adj*v+transform(f)-project(v)-source
        error=peak(residual)/peak(source)
        if error<1e-8:break
        if it<39:v-=linear(residual)
    def sample(g):
        vals=[]
        for axis in (0,2):
            coeff=g[axis].sum(axis=tuple(i for i in range(3) if i!=axis))/n**3
            for radius in (1000,2000,3000):
                for sign in (-1,1):
                    phase=np.exp(2j*np.pi*fftfreq(n)*n*radius*sign/L)
                    vals.append(sign*np.sum(coeff*phase).real)
        return np.array(vals)
    newton=sample(source)
    response=sample(source+project(v))
    return dict(residual=error,steps=it+1,positive=bool(min(response.min(),newton.min())>0),
                acceleration_a0=response.tolist(),newton_a0=newton.tolist())
def gap(x,y):return float(100*np.max(np.abs(np.sqrt(np.array(x)/np.array(y))-1)))
rows=[]
for e in fields:
    crit,det=far(e,0),far(e,1e-6)
    row=dict(e=e,criticalFar=crit.tolist(),detunedFar=det.tolist(),farPct=gap(det,crit),
             sourceToExternal200kpc=m/200000**2/e,models={})
    for name,h,length in [('AQUAL',0,0),('critical',0,10),('detuned',1e-6,10)]:
        coarse,fine=[solve(n,e,h,length) for n in (31,63)]
        grid=gap(fine['acceleration_a0'],coarse['acceleration_a0'])
        row['models'][name]=dict(coarse=coarse,fine=fine,gridPct=grid,
            checks=bool(grid<1 and all(x['positive'] and x['residual']<1e-8 for x in (coarse,fine))))
    a,c,b=[x['fine']['acceleration_a0'] for x in row['models'].values()]
    row.update(detuningPct=gap(b,c),vsAQUALPct=gap(b,a),vsNewtonPct=gap(b,fine['newton_a0']))
    rows.append(row)
    print(e,det,[(k,round(row[k],8)) for k in ['farPct','detuningPct','vsAQUALPct','vsNewtonPct']],[(x['checks'],x['gridPct']) for x in row['models'].values()])
Path('results.json').write_text(json.dumps(dict(protocol=protocol,rows=rows),allow_nan=False,indent=2)+'\n')
