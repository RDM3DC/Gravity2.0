// Pilot 17: covariant foliation with spatial-vector memory, Minkowski reduction.
const C=299792458,GM=1.32712440018e20,PC=3.085677581491367e16,AU=149597870700,G=4.30091e-6,ARC=206264.806247;
function pars(A,lambda,m,c2,beta2){let K=2*(2+3*lambda)/lambda,gInf=(4/A-2)/K,M2=m*m+beta2/A,h2=4*beta2/(A*A*K),g0=gInf-h2/M2,q=beta2/((2-A)*m*m-beta2),kap2=(m*m-beta2/(2-A))/c2;return {A,lambda,m,c2,beta2,K,gInf,M2,h2,g0,q,kap2,stable:A>0&&A<2&&lambda>0&&m>0&&c2>0&&beta2<(2-A)*m*m}}
function eig(p,k){let a=p.gInf*k*k,b=p.M2+p.c2*k*k,h=p.h2*k*k,det=a*b-h,hi=(a+b+Math.hypot(a-b,2*Math.sqrt(h)))/2,lo=det/hi;return {k,lo,hi,det,transverse:p.m*p.m+p.c2*k*k,TT:k*k,traceErr:Math.abs((lo+hi)/(a+b)-1),schur:p.gInf-p.h2/b}}
function fitPilot16(K,g0,d){let A=4/(2+2*K*g0),c2=.5,M2=c2/d,beta2=A*A*K*g0*M2/4,m2=M2-beta2/A;return pars(A,4/(K-6),Math.sqrt(m2),c2,beta2)}
function old(r,L,c){let y=1/r**2,H2=6/r**6,Hd=(1-3*c*c)/r**3,S=1/(1+L*L*H2),SH=-L*L*S*S,SHH=2*L**4*S**3,nu=2/(y*(1+Math.sqrt(1+4/y))),Q=.5*((y+2)*4*y/(Math.sqrt(y*y+4*y)+y)+2*y-4*Math.acosh(1+y/2)),b0=S*(nu-c*c/(y*Math.sqrt(1+4/y))),b2=Q*(SH+2*SHH*Hd*Hd),K=Math.max(406,8/b0);return {K,d:-b2/b0,g0:2/(K*b0)}}
function forceShape(s){if(s===Infinity)return 1;if(s<.001)return s*s*(.5+s*(-1/3+s*(1/8+s*(-1/30+s/144))));return -Math.expm1(-s)-s*Math.exp(-s)}
function boost(p,s){return 1+p.q*forceShape(s)}
function simpson(f,a,b,n=4096){let h=(b-a)/n,s=f(a)+f(b);for(let i=1;i<n;i++)s+=(i%2?4:2)*f(a+i*h);return s*h/3}
function lens(p,b,L,n=4096){return 4*G*5e10/(C/1000)**2/b*ARC*simpson(t=>{let u=Math.cos(t);return u*boost(p,u<1e-15?Infinity:b/(L*u))},0,Math.PI/2,n)}
function run(){let checks=[];function ck(n,v){checks.push({name:n,pass:!!v});if(!v)throw Error(n)}
 let rows=[];for(let A of [.01,.1,.5,1,1.5,1.9])for(let lambda of [.001,.01,.1])for(let m of [.1,1,10])for(let ratio of [0,.1,.5,.9,.99,1.01,1.5])for(let k of [.001,.1,1,10,100]){let p=pars(A,lambda,m,.5,ratio*(2-A)*m*m);rows.push({A,lambda,m,ratio,...eig(p,k),stable:p.stable,g0:p.g0})}
 ck('1890 scalar configurations',rows.length===1890);
 ck('analytic stability gate classifies strict stable family',rows.every(x=>x.stable?(x.lo>0&&x.hi>0):(x.g0<0)));
 let bad=rows.filter(x=>!x.stable&&x.k===.001);ck('above threshold low-k instability',bad.every(x=>x.lo<0));
 ck('transverse vector and TT mode frequencies positive',rows.every(x=>x.transverse>0&&x.TT>0));
 ck('trace audit',rows.every(x=>x.traceErr<1e-13));
 let fits=[];for(let r of [.3,1,3,10])for(let L of [.001,.01,1,30,100])for(let c of [0,1/Math.sqrt(3)]){let a=old(r,L,c),p=fitPilot16(a.K,a.g0,a.d);for(let s of [.001,.01,.1,.3,.9,1.1,2,10,100]){let k=s/Math.sqrt(a.d),v=eig(p,k),target=a.g0*(1+2*s*s)/(1+s*s);fits.push({r,L,c,s,...p,...v,target,error:Math.abs(v.schur/target-1)})}}
 ck('360 matched Pilot16 response points',fits.length===360&&fits.every(x=>x.error<1e-12&&x.lo>0&&x.hi>0));
 ck('matched scalar and memory characteristic speeds at most c/sqrt2',fits.every(x=>x.gInf<=.5+1e-12&&x.c2===.5));
 const p=pars(.5,.01,1,.5,.3);ck('fixed representative stable action',p.stable&&Math.abs(p.q-.25)<1e-14&&Math.abs(p.g0/p.gInf-.5)<1e-14);
 let source=[];for(let k of [.001,.01,.1,1,10,100,1000]){let den=1-p.A/2-p.beta2/(2*(p.m*p.m+p.c2*k*k)),lhs=(1-p.A/2)/den,rhs=1+p.q*p.kap2/(k*k+p.kap2);source.push({k,lhs,rhs})}
 ck('static matter-source Fourier response partial fractions',source.every(x=>Math.abs(x.lhs/x.rhs-1)<1e-14));
 ck('lens endpoint finite exact limit',forceShape(Infinity)===1);
 let gals=[1,2,5,10,20,50,100,200,1000].map(r=>({r,vNewton:Math.sqrt(G*5e10/r),v:Math.sqrt(G*5e10/r*boost(p,r/5)),boost:boost(p,r/5),lens:lens(p,r,5),lensRefined:lens(p,r,5,8192),grLens:4*G*5e10/(C/1000)**2/r*ARC}));
 ck('nine equal-potential lens integrals converge',gals.every(x=>Math.abs(x.lens-x.lensRefined)<1e-9));
 ck('finite mass Keplerian asymptote, not flat',Math.abs(gals.at(-1).v/gals.at(-2).v-Math.sqrt(.2))<1e-12);
 let solar=[1,9.537,30.07,100,1000].map(au=>{let r=au*AU,s=r/PC;return {au,anomaly:GM/r**2*p.q*forceShape(s)}});
 ck('solar short-distance analytic constant acceleration limit',Math.abs(solar[0].anomaly/(GM*p.q/(2*PC**2))-1)<1e-5);
 return {checks,scans:rows.length,stableScans:rows.filter(x=>x.stable).length,unstableLongWave:bad.length,fits:fits.length,maxFitError:Math.max(...fits.map(x=>x.error)),maxTraceError:Math.max(...rows.map(x=>x.traceErr)),maxLensDifference:Math.max(...gals.map(x=>Math.abs(x.lens-x.lensRefined))),initialFailure:'lens integrand evaluated Infinity*exp(-Infinity), NaN; corrected using exact limit forceShape(Infinity)=1',p,source,gals,solar,rows,matchReceipts:fits};
}
if(typeof module!=='undefined')module.exports={pars,eig,fitPilot16,boost,run};
if(typeof require!=='undefined'&&typeof module!=='undefined'&&require.main===module)console.log(JSON.stringify(run(),null,2));
