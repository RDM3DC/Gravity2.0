// Pilot18: nonlinear covariant spatial vector, leading weak-static spherical BVP.
const a0=1.3638810639891551e-10,GM=1.32712440018e20,PC=3.085677581491367e16,AU=149597870700,C=299792458,RM=Math.sqrt(GM/a0),YEAR=31557600,ARC=206264.806247;
const A=.75,alpha=.5,lambda=.01,cm2=.5,K=2*(2+3*lambda)/lambda;
function alg(y){return 2/(1+Math.sqrt(1+4/y))}
function f(w){return w*w/(1-w)}
function fp(w){return w*(2-w)/(1-w)**2}
function tridiag(a,b,c,d){let n=b.length,bp=b.slice(),dp=d.slice();for(let i=1;i<n;i++){let v=a[i]/bp[i-1];bp[i]-=v*c[i-1];dp[i]-=v*dp[i-1]}let x=Array(n);x[n-1]=dp[n-1]/bp[n-1];for(let i=n-2;i>=0;i--)x[i]=(dp[i]-c[i]*x[i+1])/bp[i];return x}
function solve(L,N=1600,core=0){let rmin=core?1e-10:1e-4,rmax=Math.max(1e4,1e4*L*L),lo=Math.log(rmin),h=(Math.log(rmax)-lo)/N,rs=Array.from({length:N+1},(_,i)=>Math.exp(lo+i*h)),l2=L*L;
 function balance(r){let rhs=core&&r<core?(r/core)**3:1,b=rhs+2*l2;return 2*rhs/(b+Math.sqrt((rhs-2*l2)**2+4*r*r*rhs))}
 let w=rs.map(balance);w[0]=core?0:balance(rmin);w[N]=alg(1/rmax**2);
 let lower=-l2*(1/h**2-1/(2*h)),upper=-l2*(1/h**2+1/(2*h)),diag=l2*(2/h**2+2);
 function residual(v){let a=[],max=0;for(let i=1;i<N;i++){let R=rs[i],rhs=core&&R<core?(R/core)**3:1,rr=lower*(v[i-1]-v[i])+upper*(v[i+1]-v[i])+2*l2*v[i]+R*R*f(v[i])-rhs;a.push(rr);max=Math.max(max,Math.abs(rr))}return {a,max}}
 let iter=0,res=residual(w);for(;iter<200&&res.max>2e-8;iter++){let d=rs.slice(1,N).map((r,i)=>diag+r*r*fp(w[i+1])),a=d.map((_,i)=>i?lower:0),c=d.map((_,i)=>i===N-2?0:upper),step=tridiag(a,d,c,res.a.map(x=>-x));let s=1,ok=false;for(let j=0;j<60;j++){let v=w.slice();for(let i=1;i<N;i++)v[i]+=s*step[i-1];if(v.slice(1,N).every(x=>x>0&&x<1)){let rr=residual(v);if(rr.max<res.max){w=v;res=rr;ok=true;break}}s*=.5}if(!ok)break}
 return {L,N,core,rmin,rmax,h,lo,w,iter,res:res.max}}
function interp(s,r){let t=(Math.log(r)-s.lo)/s.h,i=Math.max(0,Math.min(s.N-1,Math.floor(t))),q=t-i;return s.w[i]*(1-q)+s.w[i+1]*q}
function simpson(f,a,b,n=2048){let h=(b-a)/n,z=f(a)+f(b);for(let i=1;i<n;i++)z+=(i%2?4:2)*f(a+i*h);return z*h/3}
function precess(s,au,e){let a=au*AU,n=Math.sqrt(GM/a**3),v=simpson(t=>{let u=1+e*Math.cos(t),r=a*(1-e*e)/u;return a0*interp(s,r/RM)*Math.cos(t)/u**2},0,2*Math.PI)/(2*Math.PI);return (1-e*e)**2/(n*a*e)*v*100*YEAR*ARC*1000}
function spectrum(k){let m2=1/(2*A),M2=m2+1/alpha,h2=4/(alpha*alpha*K),g=(4/alpha-2)/K,a=g*k*k,b=M2+cm2*k*k,det=g*cm2*k**4,hi=(a+b+Math.hypot(a-b,2*Math.sqrt(h2)*k))/2;return {k,lo:det/hi,hi,det,transverse:m2+cm2*k*k,TT:k*k,quartic:det/hi/k**4}}
function run(){let checks=[];function ck(name,v){checks.push({name,pass:!!v})}
 let spec=Array.from({length:401},(_,i)=>spectrum(10**(-6+9*i/400)));ck('401 positive nonzero-wavenumber vacuum mode pairs',spec.every(x=>x.lo>0&&x.hi>0&&x.transverse>0&&x.TT>0));ck('critical gapless k^4 limit',Math.abs(spec[0].quartic/( (4/alpha-2)/K*cm2/(1/(2*A)+1/alpha))-1)<1e-10);
 let masses=[1,1e6,1e8,5e10],ells=[1,3,10,30],rows=[],diagnostics=[],planets=[],lensRows=[];
 for(let ell of ells)for(let mass of masses){let rm=RM*Math.sqrt(mass),L=ell*PC/rm,core=mass===1?6.957e8/RM:0,s=solve(L,1600,core),fine=solve(L,3200,core);let radii=mass===1?[.387098,.723332,1,1.523679,5.203,9.537,19.19,30.07].map(x=>x*AU/rm):[.1,1,5,10,20,50].map(x=>x*1000*PC/rm);
 let vals=radii.map(r=>{let w=interp(fine,r),y=1/r**2,base=y+alg(y),v=Math.sqrt(a0*rm*r*(y+w))/1000;return {ell,mass,r,rPhysical:mass===1?r*rm/AU:r*rm/PC/1000,w,anomaly:a0*w,v,relativeSpeed:Math.sqrt((y+w)/base)-1,refinement:Math.abs(interp(s,r)-w)/Math.max(1e-20,w)}});rows.push(...vals);
 diagnostics.push({ell,mass,L,core,res:s.res,refinedRes:fine.res,iterations:s.iter,refinedIterations:fine.iter,maxRefinement:Math.max(...vals.map(x=>x.refinement)),outerVratio:Math.sqrt((1/(fine.rmax/10)**2+interp(fine,fine.rmax/10))*(fine.rmax/10))});
 if(mass===1){for(let [name,au,e] of [['Mercury',.387098,.20563],['Earth',1,.01671],['Mars',1.523679,.0934],['Saturn',9.537,.05415],['Neptune',30.07,.0086]]){let p=precess(fine,au,e),q=precess(s,au,e);planets.push({ell,name,au,precession:p,coarse:q,refinement:Math.abs(p-q)})}}
 if(mass===5e10){for(let b of [5,10,20,50,100]){let R=300,theta=Math.acos(b/R),g=r=>{let x=r*1000*PC/rm;return a0*(1/x**2+interp(fine,x))},eff=g(R)*(R*1000*PC)**2,calc=n=>ARC*(4*b*1000*PC/C**2*simpson(t=>g(b/Math.cos(t))/Math.cos(t),0,theta,n)+4*eff/(C*C*b*1000*PC)*(1-Math.sin(theta)));lensRows.push({ell,b,deflection:calc(2048),refined:calc(4096),gr:4*GM*mass/(C*C*b*1000*PC)*ARC})}}
 }
 ck('16 spherical boundary solves and 16 refinements',diagnostics.length===16&&diagnostics.every(x=>x.res<2e-7&&x.refinedRes<2e-7));
 ck('all sampled fields positive and below saturation',rows.every(x=>x.w>0&&x.w<1));
 ck('sampled radial field mesh refinement below 1 percent',diagnostics.every(x=>x.maxRefinement<.01));
 ck('outer rotation asymptote within 1 percent at test radius',diagnostics.every(x=>Math.abs(x.outerVratio-1)<.01));
 ck('20 lens quadrature comparisons',lensRows.every(x=>Math.abs(x.deflection-x.refined)<1e-6&&x.deflection>x.gr));
 let summary=ells.map(ell=>({ell,solarMaxInnerPrecession:Math.max(...planets.filter(x=>x.ell===ell&&x.name!=='Neptune').map(x=>Math.abs(x.precession))),neptune:planets.find(x=>x.ell===ell&&x.name==='Neptune').precession,galaxyMaxDeviation:Math.max(...rows.filter(x=>x.ell===ell&&x.mass===5e10&&x.rPhysical>=1).map(x=>Math.abs(x.relativeSpeed))),dwarfMaxDeviation:Math.max(...rows.filter(x=>x.ell===ell&&x.mass===1e6).map(x=>Math.abs(x.relativeSpeed))),solarEarth:rows.find(x=>x.ell===ell&&x.mass===1&&Math.abs(x.rPhysical-1)<1e-10).anomaly}));
 return {checks,spec,diagnostics,rows,planets,lensRows,summary,RMpc:RM/PC,asymptoticSpeed:Math.pow(GM*5e10*a0,.25)/1000,alpha,lambda,cm2,K,initialFailure:'Initial rmin=1e-10 for point masses, capped algebraic initial guess and smaller rmax did not pass boundary solver gate; revised point-mass inner boundary and balance initial guess.'};
}
if(typeof module!=='undefined')module.exports={solve,interp,run};
if(typeof require!=='undefined'&&typeof module!=='undefined'&&require.main===module)console.log(JSON.stringify(run(),null,2));
