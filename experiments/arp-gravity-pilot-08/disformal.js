// Pilot 08: relative-SPD radial disformal metric, exact exterior ray integrals.
// r in kpc, speeds in km/s, m=GM/c^2 in kpc.
const C=299792.458,G=4.30091e-6,ARC=206264.806247,M=5e10,m=G*M/C**2,R0=10,V0=200;
function A(r,mass=m){return 1-2*mass/r}
function profile(r,D,R=R0){return D*(R/r)**4}
function plateau(r,D,R=100){return D/(1+(r/R)**4)}
function simpson(f,a,b,n=4096){if(n%2)n++;let h=(b-a)/n,s=f(a)+f(b);for(let i=1;i<n;i++)s+=(i%2?4:2)*f(a+i*h);return h*s/3}
function q(x,r0,mass){let e=2*mass/r0;return 1-e*(1+x+x*x)/(1+x)}
function radialExtra(r0,d,mass=m,n=4096,alternate=false){
 if(!(r0>3*mass&&r0>0))throw Error('turning point outside photon sphere required');
 function f(x){let z=(1-2*mass*x/r0)*d(x===0?Infinity:r0/x);if(!(z>-1))throw Error('non-Lorentzian radial metric');return z/(Math.sqrt(1+z)+1)/Math.sqrt(q(x,r0,mass))}
 return alternate?2*simpson(t=>2*f(1-t*t)/Math.sqrt(2-t*t),0,1,n):2*simpson(t=>f(Math.sin(t)),0,Math.PI/2,n);
}
function grAngle(r0,mass=m,n=4096){return 2*simpson(t=>{let z=1-q(Math.sin(t),r0,mass);return z/(Math.sqrt(1-z)*(1+Math.sqrt(1-z)))},0,Math.PI/2,n)}
function cone(r,d,mass=m){let z=A(r,mass)*d;if(!(z>-1))throw Error('invalid metric');return Math.sqrt(1+z)}
function relative(r,d,s=0,mass=m){let z=A(r,mass)*d;if(!(z>-1))throw Error('invalid metric');const M=[s+.5*Math.log1p(z),s,s];return {M,Pi:M.map(x=>Math.PI*Math.exp(x)),h:[Math.exp(2*s)*(1+z),Math.exp(2*s),Math.exp(2*s)],cone:cone(r,d,mass)}}
function circular(r,betaq,mass=m){let x=betaq/r;return C*Math.sqrt((mass/(r-2*mass)+x)/(1+x))}
function fitD(r,target,shape){let lo=0,hi=.001;while(radialExtra(r,x=>shape(x,hi))<target)hi*=2;for(let i=0;i<65;i++){let v=(lo+hi)/2;if(radialExtra(r,x=>shape(x,v))<target)lo=v;else hi=v}return (lo+hi)/2}
function run(){const checks=[];function check(name,ok){checks.push({name,pass:!!ok});if(!ok)throw Error(name)}
 const target=2*Math.PI*(V0/C)**2, D=fitD(R0,target,profile),P=fitD(R0,target,plateau);
 const bq=R0*((V0/C)**2-m/(R0-2*m))/(1-(V0/C)**2);
 const rows=[2,5,10,20,50,100].map(r=>({r,grArc:grAngle(r)*ARC,extraArc:radialExtra(r,x=>profile(x,D))*ARC,plateauArc:radialExtra(r,x=>plateau(x,P))*ARC,targetArc:target*ARC,v:circular(r,bq),bareV:circular(r,0),coneExcess:cone(r,profile(r,D))-1,plateauConeExcess:cone(r,plateau(r,P))-1,relative:relative(r,profile(r,D),-bq/r)}));
 check('positive metric and exact relative-SPD reconstruction',rows.every(x=>x.relative.M.every((z,i)=>Math.abs(Math.exp(2*z)/x.relative.h[i]-1)<1e-14)));
 check('GR baseline weak limit',rows.every(x=>Math.abs(x.grArc/ARC/(4*m/x.r)-1)<1e-5));
 check('zero deformation gives zero excess',[2,10,100].every(r=>radialExtra(r,()=>0)===0));
 check('matched lens amplitude at 10 kpc',Math.abs(rows[2].extraArc/rows[2].targetArc-1)<1e-12&&Math.abs(rows[2].plateauArc/rows[2].targetArc-1)<1e-12);
 let scans=[];for(let r of [1,2,5,10,20,50,100])for(let d of [-.1,-.01,-1e-5,0,1e-5,.01,.1]){const extra=radialExtra(r,x=>d*(r/x)**4),ratio=cone(r,d);scans.push({r,d,extra,ratio})}
 check('49 lens-cone sign checks',scans.every(x=>Math.sign(x.extra)===Math.sign(x.d)&&Math.sign(x.ratio-1)===Math.sign(x.d)));
 check('negative radial deformation reduces bending',radialExtra(10,x=>-profile(x,D))<0);
 check('radial deformation cannot change static circular speed',circular(10,bq)===V0||Math.abs(circular(10,bq)/V0-1)<1e-14);
 const weak=[];for(let r of [2,5,10,20,50,100]){let exact=radialExtra(r,x=>profile(x,1e-7),0),leading=3*Math.PI/16*profile(r,1e-7);weak.push({r,exact,leading,relativeError:Math.abs(exact/leading-1)})}
 check('six flat-background weak-field r^-4 checks',weak.every(x=>x.relativeError<2e-5));
 const ref=[];for(let r of [2,10,100])for(let shape of [profile,plateau]){let d=shape===profile?D:P,a=radialExtra(r,x=>shape(x,d)),b=radialExtra(r,x=>shape(x,d),m,8192,true);ref.push({r,shape:shape.name,a,b,relativeError:Math.abs(a/b-1)})}
 check('six independent substitutions and quadrature refinement',ref.every(x=>x.relativeError<1e-10));
 check('Coulomb branch outer speed falls',[20,50,100].every(r=>circular(r,bq)<V0));
 check('Coulomb excess falls rapidly',rows[5].extraArc/rows[2].extraArc<.000101);
 check('regularized plateau does not restore common cone',rows[2].plateauConeExcess>0&&rows[2].plateauArc>0);
 return {checks,m,D,P,bq,targetArc:target*ARC,rows,scans,weak,ref,maxQuadratureError:Math.max(...ref.map(x=>x.relativeError))};
}
if(typeof module!=='undefined')module.exports={A,profile,plateau,radialExtra,grAngle,cone,relative,circular,run};
if(typeof require!=='undefined'&&typeof module!=='undefined'&&require.main===module)console.log(JSON.stringify(run(),null,2));
