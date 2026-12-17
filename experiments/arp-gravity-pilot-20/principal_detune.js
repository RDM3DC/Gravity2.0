// Pilot18: nonlinear covariant spatial vector, leading weak-static spherical BVP.
const a0=1.3638810639891551e-10,GM=1.32712440018e20,PC=3.085677581491367e16,AU=149597870700,C=299792458,RM=Math.sqrt(GM/a0),YEAR=31557600,ARC=206264.806247;
const A=.75,alpha=.5,lambda=.01,cm2=.5,K=2*(2+3*lambda)/lambda;
function alg(y){return 2/(1+Math.sqrt(1+4/y))}
let EPS=0;function f(w){return EPS*w+w*w/(1-w)}
function fp(w){return EPS+w*(2-w)/(1-w)**2}
function tridiag(a,b,c,d){let n=b.length,bp=b.slice(),dp=d.slice();for(let i=1;i<n;i++){let v=a[i]/bp[i-1];bp[i]-=v*c[i-1];dp[i]-=v*dp[i-1]}let x=Array(n);x[n-1]=dp[n-1]/bp[n-1];for(let i=n-2;i>=0;i--)x[i]=(dp[i]-c[i]*x[i+1])/bp[i];return x}
function solve(L,N=1600,core=0){let rmin=core?1e-10:1e-4,rmax=Math.max(1e4,1e4*L*L),lo=Math.log(rmin),h=(Math.log(rmax)-lo)/N,rs=Array.from({length:N+1},(_,i)=>Math.exp(lo+i*h)),l2=L*L;
 function balance(r){let rhs=core&&r<core?(r/core)**3:1,b=rhs+2*l2;return 2*rhs/(b+Math.sqrt((rhs-2*l2)**2+4*r*r*rhs))}
 let w=rs.map(balance);w[0]=core?0:balance(rmin);w[N]=equilibrium(1/rmax**2,EPS);
 let lower=-l2*(1/h**2-1/(2*h)),upper=-l2*(1/h**2+1/(2*h)),diag=l2*(2/h**2+2);
 function residual(v){let a=[],max=0;for(let i=1;i<N;i++){let R=rs[i],rhs=core&&R<core?(R/core)**3:1,rr=lower*(v[i-1]-v[i])+upper*(v[i+1]-v[i])+2*l2*v[i]+R*R*f(v[i])-rhs;a.push(rr);max=Math.max(max,Math.abs(rr))}return {a,max}}
 let iter=0,res=residual(w);for(;iter<200&&res.max>2e-8;iter++){let d=rs.slice(1,N).map((r,i)=>diag+r*r*fp(w[i+1])),a=d.map((_,i)=>i?lower:0),c=d.map((_,i)=>i===N-2?0:upper),step=tridiag(a,d,c,res.a.map(x=>-x));let s=1,ok=false;for(let j=0;j<60;j++){let v=w.slice();for(let i=1;i<N;i++)v[i]+=s*step[i-1];if(v.slice(1,N).every(x=>x>0&&x<1)){let rr=residual(v);if(rr.max<res.max){w=v;res=rr;ok=true;break}}s*=.5}if(!ok)break}
 return {L,N,core,rmin,rmax,h,lo,w,iter,res:res.max}}
function interp(s,r){let t=(Math.log(r)-s.lo)/s.h,i=Math.max(0,Math.min(s.N-1,Math.floor(t))),q=t-i;return s.w[i]*(1-q)+s.w[i+1]*q}
function simpson(f,a,b,n=2048){let h=(b-a)/n,z=f(a)+f(b);for(let i=1;i<n;i++)z+=(i%2?4:2)*f(a+i*h);return z*h/3}

function equilibrium(y,e){let b=y+e;return 2*y/(b+Math.sqrt(b*b+4*(1-e)*y))}
function principal(W,mu){let z=W*mu,p=W*Math.sqrt(Math.max(0,1-mu*mu)),g=(4/alpha-2)/K,delta=cm2*(z*z+p*p/2),a=g+cm2*(2*z*z+p*p)/K,b=cm2*p*p/Math.sqrt(2*K),gap=1+delta-a,extra=2*b*b/(Math.hypot(gap,2*b)+gap);return {W,mu,scalar:a-extra,tensorCrossExcess:delta,tensorPlusExcess:delta+extra,vector:[cm2,cm2*(1+z*z/2),cm2*(1+W*W/2)],kineticMin:1/(1+W*W/2)}}
function direct(W,mu,z,plus,cross,v){let w=[W*Math.sqrt(Math.max(0,1-mu*mu)),0,W*mu],H=[[2*z+plus,cross,0],[cross,2*z-plus,0],[0,0,2*z]],norm=0;for(let i=0;i<3;i++)for(let j=0;j<3;j++){let d=i===2?v[j]:0;for(let k=0;k<3;k++)d+=.5*w[k]*((k===2?H[i][j]:0)-(j===2?H[i][k]:0));norm+=d*d}return Math.abs(norm-(v.reduce((q,t)=>q+t*t,0)+.25*(w[2]*w[2]*(8*z*z+2*plus*plus+2*cross*cross)+w[0]*w[0]*((2*z+plus)**2+cross*cross))))}
function qCoeff(e,eps,n=2048){let w=equilibrium(e,eps),t=1/(1-w)+eps,r=1/(1-w)**2+eps;return simpson(u=>{let v=Math.sqrt(Math.max(0,1-u*u)),a=t-v*v,b=r-u*u,c=-v*u,d=Math.sqrt(a*b-c*c);return (3*u*u-1)/2*(v*v*a+2*v*u*c+u*u*b+d)/Math.sqrt(a+b+2*d)},0,1,n)}
function run(){let checks=[];function ck(name,v){checks.push({name,pass:!!v})}
 const principalRows=[];for(let W of [0,1e-9,1e-6,.001,.1,.5,1,2])for(let i=0;i<=40;i++)principalRows.push(principal(W,i/40));
 ck('328 principal symbols positive',principalRows.length===328&&principalRows.every(r=>r.scalar>0&&r.vector.every(x=>x>0)&&r.kineticMin>0));
 ck('exact luminal tensor control W=0',principalRows.filter(r=>r.W===0).every(r=>r.tensorCrossExcess===0&&r.tensorPlusExcess===0));
 ck('nonzero vector shifts both tensor branches',principalRows.filter(r=>r.W>0).every(r=>r.tensorCrossExcess>0&&r.tensorPlusExcess>=r.tensorCrossExcess));
 let audit=[];for(let W of [.001,.1,1,2])for(let mu of [0,.25,.5,.75,1])for(let j=0;j<10;j++)audit.push(direct(W,mu,Math.sin(j),Math.cos(2*j),Math.sin(j*.3),[.3,-.5,.7]));
 ck('200 direct spatial connection contractions',Math.max(...audit)<1e-12);
 let physical=[];for(let ell of [1,3,10,30])for(let e of [.5,1,1.5,2])for(let i=0;i<=40;i++){let w=equilibrium(e,0),W=Math.sqrt(2*A/cm2)*a0*ell*PC/C**2*w,p=principal(W,i/40);physical.push({ell,e,w,...p,tensorSpeedMinus1:p.tensorPlusExcess/(1+Math.sqrt(1+p.tensorPlusExcess))})}
 ck('656 physical background principal checks',physical.length===656&&physical.every(x=>x.scalar>0&&x.vector.every(v=>v<=1)&&x.tensorSpeedMinus1>0));
 let reg=[];for(let eps of [0,1e-6,1e-5,1e-4,.001,.01]){let gInf=(4/alpha-2)/K,g0=gInf*eps/(4+eps);let q=[];for(let e of [.5,1,1.5,2])q.push({e,Q2e27:qCoeff(e,eps)*GM/(10*PC)**3*1e27});let a=[];for(let mass of [1e6,1e8,5e10])for(let r of [.1,1,5,10,20,50,100,200]){let x=r*1000*PC/(RM*Math.sqrt(mass)),y=1/x**2,w=equilibrium(y,eps),ref=equilibrium(y,0);a.push({mass,r,x,w,relativeSpeed:Math.sqrt((y+w)/(y+ref))-1})}reg.push({eps,g0,soundKmS:C/1000*Math.sqrt(g0),crossoverRM:eps?1/eps:null,q,algebraic:a,maxAlgebraicChange:Math.max(...a.map(x=>Math.abs(x.relativeSpeed)))})}
 ck('positive mass detuning gives strictly positive infrared sound speed',reg.slice(1).every(x=>x.g0>0));
 ck('critical branch exactly zero sound speed',reg[0].g0===0);
 ck('detuned linear quadrupoles within prior illustrative upper scale',reg.every(x=>x.q.every(y=>y.Q2e27>=-2&&y.Q2e27<=5.2)));
 let bvp=[];for(let mass of [1,1e6,5e10]){let rm=RM*Math.sqrt(mass),L=10*PC/rm,core=mass===1?6.957e8/RM:0,radii=mass===1?[1,9.537,30.07].map(r=>r*AU/rm):[.1,1,5,10,20,50,100,200].map(r=>r*1000*PC/rm);EPS=0;let ref=solve(L,3200,core);for(let eps of [1e-6,1e-5,1e-4,.001]){EPS=eps;let s=solve(L,1600,core),fine=solve(L,3200,core);let vals=radii.map(r=>{let y=1/r**2,w=interp(fine,r),w0=interp(ref,r);return {r,rPhysical:mass===1?r*rm/AU:r*rm/PC/1000,w,relativeSpeed:Math.sqrt((y+w)/(y+w0))-1,refinement:Math.abs(interp(s,r)/w-1),anomaly:a0*w}});bvp.push({mass,eps,L,res:s.res,fineRes:fine.res,refRes:ref.res,vals,maxChange:Math.max(...vals.map(x=>Math.abs(x.relativeSpeed))),maxRefinement:Math.max(...vals.map(x=>x.refinement))})}}
 ck('12 detuned spherical solutions and refinements',bvp.every(x=>x.res<2e-7&&x.fineRes<2e-7&&x.refRes<2e-7&&x.maxRefinement<.01));
 ck('original epsilon=1e-5 galaxy design gate (<1%)',bvp.filter(x=>x.eps===1e-5&&x.mass>1).every(x=>x.maxChange<.01));
 ck('revised epsilon=1e-6 galaxy design gate (<1%)',bvp.filter(x=>x.eps===1e-6&&x.mass>1).every(x=>x.maxChange<.01));
 EPS=0;
 return {checks,principalRows,physical,reg,bvp,maxConnectionError:Math.max(...audit),maxPhysicalTensorShift:Math.max(...physical.map(x=>x.tensorSpeedMinus1)),initialFailure:'epsilon=1e-5 galaxy design gate failed; retained and added epsilon=1e-6 after inspection (not holdout)'};
}
if(typeof module!=='undefined')module.exports={principal,equilibrium,qCoeff,solve,run};
if(typeof require!=='undefined'&&typeof module!=='undefined'&&require.main===module)console.log(JSON.stringify(run(),null,2));
