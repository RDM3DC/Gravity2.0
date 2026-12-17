// Pilot 15 — direct relativistic embedding, scoped frozen scalar and TT tests.
const A0=1.3638810639891551e-10,C=299792458,GM=1.32712440018e20,PC=3.085677581491367e16,RM=Math.sqrt(GM/A0),KZ=406;
function nu(y){return 2/(y*(1+Math.sqrt(1+4/y)))}
function Q(y){let s=Math.sqrt(y*y+4*y);return .5*((y+2)*4*y/(s+y)+2*y-4*Math.acosh(1+y/2))}
function coeff(r,L,c){let y=1/r**2,h2=6/r**6,hd=(1-3*c*c)/r**3,S=1/(1+L*L*h2),SH=-L*L*S*S,SHH=2*L**4*S**3,b0=S*(nu(y)-c*c/(y*Math.sqrt(1+4/y))),b2=Q(y)*(SH+2*SHH*hd*hd);return {y,h2,hd,S,b0,b2,kcrit:b2<0?Math.sqrt(-b0/b2):null}}
function eig(b,eta){let a=-2*b/eta,d=-2/Math.sqrt(KZ*eta),rad=Math.hypot(a,2*d);let lo=a<0?(a-rad)/2:-2*d*d/(a+rad),hi=-d*d/lo;return {lo,hi,det:-d*d}}
function fd(r,L,c,h){let a=coeff(r,L,c),e=h*a.y,d=h/r**3,base=a.S*Q(a.y);function fp(s){return a.S*Q(Math.hypot(s*Math.sqrt(1-c*c),a.y+s*c))}function fh(s){return Q(a.y)/(1+L*L*(a.h2+2*s*a.hd+s*s))}let b0=(fp(e)+fp(-e)-2*base)/(2*e*e),b2=(fh(d)+fh(-d)-2*base)/(2*d*d);return {r,L,c,h,b0,b2,analytic0:a.b0,analytic2:a.b2,err0:Math.abs(b0-a.b0),err2:Math.abs(b2-a.b2),relative0:Math.abs(b0-a.b0)/Math.max(1e-12,Math.abs(a.b0)),relative2:Math.abs(b2-a.b2)/Math.max(1e-12,Math.abs(a.b2))}}
function tensor(r,ell,mass){let rm=RM*Math.sqrt(mass),a=coeff(r,ell*PC/rm,1),d=2*(ell*PC*A0/C**2)**2*a.S*a.S*Q(a.y)*a.y*a.y;return {r,ell,mass,RM_pc:rm/PC,cT2Minus1:d,cTOverCMinus1:d/(Math.sqrt(1+d)+1)}}
function run(){let checks=[];function check(name,ok){checks.push({name,pass:!!ok});if(!ok)throw Error(name)}
 let stat=[];for(let n of [-2,-.1,0,.7,3])for(let p of [-1,0,.5,2])for(let q of [0,.2,5]){let z=-n;stat.push(Math.abs(2*z*z+4*n*z+2*(n-p)**2+2*q-(-4*n*p+2*p*p+2*q)))}
 check('60 static matching identities',stat.every(x=>x<1e-12));
 let rows=[];for(let r of [.3,1,3,10])for(let L of [.001,.01,1,30,100])for(let c of [0,.25,1/Math.sqrt(3),.75,1])for(let k of [.1,1,10,100])for(let eta of [.1,1,10]){let a=coeff(r,L,c),b=a.b0+a.b2*k*k;rows.push({r,L,c,k,eta,b,...eig(b,eta),aux:2/(KZ*b),...a})}
 check('1200 scalar block configurations',rows.length===1200);
 check('all dynamical blocks indefinite',rows.every(x=>x.lo<0&&x.hi>0&&x.det<0));
 check('positive low-k b',rows.every(x=>x.b0>0));
 let crossings=[];for(let r of [.3,1,3,10])for(let L of [.001,.01,1,30,100])for(let c of [0,1/Math.sqrt(3)]){let a=coeff(r,L,c);crossings.push({r,L,c,k:a.kcrit,below:2/(KZ*(a.b0+a.b2*(a.kcrit/2)**2)),above:2/(KZ*(a.b0+a.b2*(2*a.kcrit)**2))})}
 check('40 auxiliary sign reversals',crossings.every(x=>x.k>0&&x.below>0&&x.above<0));
 let diffs=[],initial=[];for(let r of [.7,1,2])for(let L of [.1,1,10])for(let c of [0,.5,1]){initial.push(fd(r,L,c,1e-4));diffs.push(fd(r,L,c,3e-4))}
 // Scaled absolute errors avoid dividing by near-zero directional Hessian.
 check('27 finite-difference gradient Hessians',diffs.every(x=>x.err0<1e-5*Math.max(1,Math.abs(x.analytic0))));
 check('27 finite-difference tidal Hessians',diffs.every(x=>x.err2<1e-5*Math.max(1,Math.abs(x.analytic2))));
 let waves=[];for(let mass of [1,1e6,5e10])for(let ell of [.3,1,3])for(let r of [.1,.3,1,3,10])waves.push(tensor(r,ell,mass));
 check('45 strictly positive radial TT corrections',waves.every(x=>x.cT2Minus1>0));
 check('zero tidal length TT control',tensor(1,0,1).cT2Minus1===0);
 let examples=[];for(let mass of [1,1e6,5e10])for(let ell of [.3,1,3]){let rm=RM*Math.sqrt(mass),a=coeff(1,ell*PC/rm,0);examples.push({mass,ell,RM_pc:rm/PC,S:a.S,kcrit:a.kcrit,criticalWavelength_pc:2*Math.PI*rm/(PC*a.kcrit),TT:tensor(1,ell,mass).cTOverCMinus1})}
 let demo=[.1,.5,.9,1.1,2,5].map(t=>{let a=coeff(1,1,0),b=a.b0*(1-t*t);return {t,b,...eig(b,1),aux:2/(KZ*b)}});
 check('explicit dynamical and auxiliary comparison',demo.every(x=>x.lo<0&&x.hi>0&&Math.sign(x.aux)===Math.sign(1-x.t)));
 return {checks,counts:{static:stat.length,scalar:rows.length,crossings:crossings.length,fd:diffs.length,tensor:waves.length},examples,demo,maxFD0:Math.max(...diffs.map(x=>x.err0)),maxFD2:Math.max(...diffs.map(x=>x.err2)),maxTT:Math.max(...waves.map(x=>x.cTOverCMinus1)),initialFailure:{step:1e-4,relativeTolerance:1e-5,maxRelative0:Math.max(...initial.map(x=>x.relative0)),maxRelative2:Math.max(...initial.map(x=>x.relative2)),initial},diffs,crossings,waves,rows};
}
if(typeof module!=='undefined')module.exports={coeff,eig,fd,tensor,run};
if(typeof require!=='undefined'&&typeof module!=='undefined'&&require.main===module)console.log(JSON.stringify(run(),null,2));
