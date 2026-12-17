"""Finite-difference curvature of the reconstructed coordinate metric. Requires NumPy and Node."""
import json, subprocess
from pathlib import Path
import numpy as np

def metrics(a, points):
    code="const F=require('./spacetime');const p=JSON.parse(process.argv[1]);console.log(JSON.stringify(p.map(x=>F.extended(...x))))"
    packed=json.loads(subprocess.check_output(['node','-e',code,json.dumps([[a,*x] for x in points])],cwd=Path(__file__).parent,text=True))
    out=[]
    for tt,tp,rr,qq,pp in packed:
        g=np.diag([tt,rr,qq,pp]);g[0,3]=g[3,0]=tp;out.append(g)
    return out

def curvature(a,r,t,h):
    offsets=[(0,0),(1,0),(-1,0),(0,1),(0,-1),(1,1),(1,-1),(-1,1),(-1,-1)]
    d=dict(zip(offsets,metrics(a,[(r+i*h,t+j*h) for i,j in offsets])))
    g=d[0,0]; gi=np.linalg.inv(g); dg=np.zeros((4,4,4));dd=np.zeros((4,4,4,4))
    for k,p,m in [(1,(1,0),(-1,0)),(2,(0,1),(0,-1))]:
        dg[k]=(d[p]-d[m])/(2*h);dd[k,k]=(d[p]-2*g+d[m])/h**2
    dd[1,2]=dd[2,1]=(d[1,1]-d[1,-1]-d[-1,1]+d[-1,-1])/(4*h*h)
    Gamma=np.zeros((4,4,4))
    for i,j,k in np.ndindex(4,4,4):
        Gamma[i,j,k]=.5*sum(gi[i,l]*(dg[j,l,k]+dg[k,l,j]-dg[l,j,k]) for l in range(4))
    R=np.zeros((4,4,4,4))
    for i,j,k,l in np.ndindex(4,4,4,4):
        R[i,j,k,l]=.5*(dd[j,k,i,l]+dd[i,l,j,k]-dd[j,l,i,k]-dd[i,k,j,l])+Gamma[:,i,l]@g@Gamma[:,j,k]-Gamma[:,i,k]@g@Gamma[:,j,l]
    K=np.einsum('abcd,ae,bf,cg,dh,efgh',R,gi,gi,gi,gi,R,optimize=True)
    ric=np.einsum('ac,abcd->bd',gi,R)
    q=a*np.cos(t); exact=48*(r**6-15*r**4*q*q+15*r*r*q**4-q**6)/(r*r+q*q)**6
    return {'spin':a,'radius':r,'theta':t,'step':h,'K_numerical':float(K),'K_exact':float(exact),'relative_error':float(abs(K/exact-1)),'ricci_max_component':float(np.max(np.abs(ric)))}

if __name__=='__main__':
    rows=[curvature(a,r,t,h) for a,r,t in [(0,4,1.1),(.9,7.848,1.1),(-.9,3.2,.7)] for h in [.002,.001]]
    for a,b in zip(rows[::2],rows[1::2]):
        assert b['relative_error']<1e-4 and b['relative_error']<a['relative_error']
        assert b['ricci_max_component']<1e-4
    Path('curvature_results.json').write_text(json.dumps(rows,indent=2));print(json.dumps(rows,indent=2))
