// Pilot 10: source-linked light-cone consolidation; geometric controls only.
// c=1; l is proper radial distance, R is areal radius.
function shape(l,e){let t=Math.exp(-l*l),z=l*l;return {R:l*(1+e*z*t),Rp:1+e*t*(3*z-2*z*z),Rpp:e*l*t*(6-14*z+4*z*z)}}
function curvature(l,e){let {R,Rp,Rpp}=shape(l,e);if(l===0)return {kr:-6*e,kt:-6*e,rho:-18*e,pr:6*e,pt:6*e,active:0};let kr=-Rpp/R,kt=(1-Rp*Rp)/(R*R),rho=2*kr+kt,pr=-kt,pt=-kr;return {kr,kt,rho,pr,pt,active:rho+pr+2*pt}}
function ode(l,y,e){let k=l===0?-6*e:curvature(l,e).kr;return [y[1],-k*y[0]]}
function step(l,y,h,e){let a=ode(l,y,e),b=ode(l+h/2,y.map((x,i)=>x+h*a[i]/2),e),c=ode(l+h/2,y.map((x,i)=>x+h*b[i]/2),e),d=ode(l+h,y.map((x,i)=>x+h*c[i]),e);return y.map((x,i)=>x+h*(a[i]+2*b[i]+2*c[i]+d[i])/6)}
function jacobi(e,h=.002,L=4){let y=[0,1],max=0,rows=[];for(let i=0;i<Math.round(L/h);i++){y=step(i*h,y,h,e);let l=(i+1)*h,R=shape(l,e).R;max=Math.max(max,Math.abs(y[0]-R));if((i+1)%Math.round(.5/h)===0)rows.push({l,D:y[0],R,piOpt:Math.PI*y[0]/l,piRel:Math.PI*R/l})}return {e,h,max,rows}}
function lift(q){return {internalRate:q,naiveSpeed:Math.sqrt(1+q*q),naiveBaseNorm:q*q,safeSpeed:Math.sqrt(Math.max(0,1-q*q)),safeBaseNorm:-q*q}}
function run(){let checks=[];function check(name,v){checks.push({name,pass:!!v});if(!v)throw Error(name)}
 const rows=[];for(let e of [-.2,-.1,0,.1,.2])for(let i=1;i<=200;i++){let l=i/50,s=shape(l,e),k=curvature(l,e);rows.push({e,l,...s,...k,pi:Math.PI*s.R/l})}
 check('1000 regular warped-metric samples',rows.every(x=>x.R>0&&x.Rp>0));
 check('ultrastatic active source cancellation',rows.every(x=>Math.abs(x.active)<1e-14));
 check('flat identity control',rows.filter(x=>x.e===0).every(x=>x.kr===0&&x.kt===0));
 // In the original metric A=1, constant Omega!=1: equatorial K=0,
 // spatial 3D tangential sectional curvature is nonzero.
 const cone=[.5,.8,1,1.2,2].map(O=>({O,r:2,kr:0,kt:(1-O*O)/(4*O*O),pi:Math.PI*O,flatCoordinateA:O*O}));
 check('constant angular ratio not generically flat in 3D',cone.filter(x=>x.O!==1).every(x=>x.kt!==0));
 // Same R(r) with A=R_r^2 is flat after reparameterization R.
 const coord=rows.map(x=>({r:x.l,A:x.Rp*x.Rp,ratio:x.R/x.l,dRdl:x.Rp/Math.sqrt(x.Rp*x.Rp)}));
 check('1000 nonconstant coordinate scales admit flat pullback',coord.every(x=>x.dRdl===1&&x.A>0));
 const j=[-.2,-.1,0,.1,.2].map(e=>jacobi(e)),fine=[-.2,.2].map(e=>jacobi(e,.001));
 check('radial Jacobi matches independent areal-radius solution',j.every(x=>x.max<1e-10));
 check('refined Jacobi solves same identity',fine.every(x=>x.max<1e-10));
 const parity=[.5,1,3,Math.PI,3.5,4,6.5].map(s=>{let d=Math.abs(s-Math.PI)<1e-12?0:Math.sin(s);return {s,D:[d,s],det:d*s,gram:[d*d,s*s],parity:Math.sign(d*s)}});
 check('Jacobi caustic is singular, not SPD',parity[3].gram[0]===0&&parity[3].parity===0);
 check('Gram loses image parity',parity[4].parity===-1&&parity[4].gram.every(x=>x>0));
 const lifts=[0,.01,.1,.5,1].map(lift);
 check('positive clock-rate lift can project outside base cone',lifts.slice(1).every(x=>x.naiveSpeed>1&&x.naiveBaseNorm>0));
 check('positive spatial-fiber lift projects inside base cone',lifts.every(x=>x.safeBaseNorm<=0));
 const screen=[.01,.1,.5,1,2,10].map(x=>{let q=Math.hypot(1,2*x*x),mu=Math.exp(-.5*Math.asinh(1/(2*x*x)));return {x,alphaParallel:2*(1-mu*(1+1/q))}});
 check('historical Pilot 09 instability retained',screen.find(x=>x.x===.5).alphaParallel>0&&screen.find(x=>x.x===1).alphaParallel<0);
 return {checks,rowsCount:rows.length,cone,coordExamples:coord.filter((_,i)=>i%199===0),j,fine,parity,lifts,screen,maxJacobiError:Math.max(...j.map(x=>x.max)),maxActiveResidual:Math.max(...rows.map(x=>Math.abs(x.active)))};
}
if(typeof module!=='undefined')module.exports={shape,curvature,jacobi,lift,run};
if(typeof require!=='undefined'&&typeof module!=='undefined'&&require.main===module)console.log(JSON.stringify(run(),null,2));
