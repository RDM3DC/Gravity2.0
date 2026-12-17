// Pilot16: local healthy two-field directional completion of a regulated scalar stiffness.
// All lengths in r_M; time in r_M/c; frozen coefficients. Not a full relativistic action.
const A0=1.3638810639891551e-10,GM=1.32712440018e20,PC=3.085677581491367e16,RM=Math.sqrt(GM/A0);
function nu(y){return 2/(y*(1+Math.sqrt(1+4/y)))}
function Q(y){let s=Math.sqrt(y*y+4*y);return .5*((y+2)*4*y/(s+y)+2*y-4*Math.acosh(1+y/2))}
function old(r,L,c){let y=1/r**2,H2=6/r**6,Hd=(1-3*c*c)/r**3,S=1/(1+L*L*H2),SH=-L*L*S*S,SHH=2*L**4*S**3;return {b0:S*(nu(y)-c*c/(y*Math.sqrt(1+4/y))),b2:Q(y)*(SH+2*SHH*Hd*Hd)}}
function params(r,L,c){let {b0,b2}=old(r,L,c);if(!(b0>0&&b2<0))throw Error('negative Hessian direction required');let d=-b2/b0,K=Math.max(406,8/b0),g0=2/(K*b0),gInf=2*g0,cm2=.5,m2=cm2/d,h2=g0*m2;return {r,L,c,b0,b2,d,K,g0,gInf,cm2,m2,h2}}
function modes(p,k){let a=p.gInf*k*k,b=p.m2+p.cm2*k*k,h2=p.h2*k*k,tr=a+b,det=k*k*(p.gInf*b-p.h2),hi=(tr+Math.hypot(a-b,2*Math.sqrt(h2)))/2,lo=det/hi;return {k,lo,hi,det,staticG:p.gInf-p.h2/b,regulatedG:p.g0*(1+2*p.d*k*k)/(1+p.d*k*k),oldG:p.g0/(1-p.d*k*k),gradientLimit:Math.sqrt(Math.max(p.gInf,p.cm2)),traceError:Math.abs(lo+hi-tr)/tr,detError:Math.abs(lo*hi-det)/det}}
function rk(p,k,dt,T){let a=p.gInf*k*k,b=p.m2+p.cm2*k*k,h=Math.sqrt(p.h2)*k;let y=[1,0,.3,0],energy=y=>.5*(y[1]**2+y[3]**2+a*y[0]**2+b*y[2]**2+2*h*y[0]*y[2]),E=energy(y),max=0;let f=y=>[y[1],-a*y[0]-h*y[2],y[3],-h*y[0]-b*y[2]];let steps=Math.ceil(T/dt);dt=T/steps;for(let i=0;i<steps;i++){let q=f(y),r=f(y.map((v,j)=>v+dt*q[j]/2)),s=f(y.map((v,j)=>v+dt*r[j]/2)),t=f(y.map((v,j)=>v+dt*s[j]));y=y.map((v,j)=>v+dt*(q[j]+2*r[j]+2*s[j]+t[j])/6);max=Math.max(max,Math.abs(energy(y)/E-1))}return {dt,T,maxEnergyDrift:max,final:y}}
function run(){let checks=[];function ck(name,ok){checks.push({name,pass:!!ok});if(!ok)throw Error(name)}
 let P=[];for(let r of [.3,1,3,10])for(let L of [.001,.01,1,30,100])for(let c of [0,1/Math.sqrt(3)])P.push(params(r,L,c));
 ck('40 negative-Hessian background directions',P.length===40&&P.every(p=>p.b2<0));
 ck('kinetic normalization gives positive subluminal characteristic cones',P.every(p=>p.g0>0&&p.gInf<=.5+1e-15&&p.cm2===.5));
 let rows=[];for(let p of P)for(let s of [.001,.01,.1,.3,.9,1.1,2,10,100])rows.push({...p,s,...modes(p,s/Math.sqrt(p.d))});
 ck('360 positive mode pairs',rows.length===360&&rows.every(r=>r.lo>0&&r.hi>0&&r.det>0));
 ck('static elimination exactly matches regulated response',rows.every(r=>Math.abs(r.staticG/r.regulatedG-1)<1e-14));
 ck('static long wavelength expansion preserves O(k²) term',rows.filter(r=>r.s===.001).every(r=>Math.abs((r.staticG/r.g0-1)/r.s**2-1)<2e-6));
 ck('unregulated response negative above original singularity',rows.filter(r=>r.s>1).every(r=>r.oldG<0&&r.staticG>0));
 ck('trace and determinant eigenvalue checks',rows.every(r=>r.traceError<1e-12&&r.detError<1e-12));
 ck('regulated response bounded between endpoints',rows.every(r=>r.staticG>=r.g0&&r.staticG<=r.gInf));
 let time=[];for(let p of [P[0],P[10],P[20],P[30],P[39]]){let k=1/Math.sqrt(p.d),m=modes(p,k),scale=Math.sqrt(m.hi),T=20/scale,a=rk(p,k,.02/scale,T),b=rk(p,k,.01/scale,T);time.push({r:p.r,L:p.L,c:p.c,k,a,b})}
 ck('five oscillator energy-conservation runs',time.every(t=>t.a.maxEnergyDrift<1e-7&&t.b.maxEnergyDrift<1e-8&&t.b.maxEnergyDrift<t.a.maxEnergyDrift));
 let demo=params(1,1,0);return {checks,backgrounds:P.length,modePairs:rows.length,previousK:406,normalizationChanges:P.filter(p=>p.K>406).length,rows,time,examples:P.filter(p=>p.r===1&&p.c===0),demo:[.01,.1,.5,.9,1.1,2,5,10].map(s=>({s,...modes(demo,s/Math.sqrt(demo.d))})),maxEnergyDrift:Math.max(...time.map(t=>t.b.maxEnergyDrift)),maxTraceError:Math.max(...rows.map(r=>r.traceError)),maxStaticError:Math.max(...rows.map(r=>Math.abs(r.staticG/r.regulatedG-1)))};
}
if(typeof module!=='undefined')module.exports={params,modes,rk,run};
if(typeof require!=='undefined'&&typeof module!=='undefined'&&require.main===module)console.log(JSON.stringify(run(),null,2));
