// Pilot 09: single physical metric, restricted khronometric local principal-symbol test.
// Natural units in action; illustrative spherical weak-field lens in kpc, km/s.
const C=299792.458,G=4.30091e-6,KPC=3.085677581491367e19,ARC=206264.806247,A0=1.9261180026156824e-10*KPC/1e6;
function coeff(x,floor=0){if(!(x>0&&floor>=0&&floor<2))throw Error('domain');let q=Math.hypot(1,2*x*x),lm=-.5*Math.asinh(1/(2*x*x)),mu=Math.exp(lm),a=-2*Math.expm1(lm),d=2*mu/q;return {mu,alpha:floor+(1-floor/2)*a,parallel:floor+(1-floor/2)*(a-d),deriv:d}}
function scalar(x,cos,floor=0,lambda=.01){let a=coeff(x,floor),ak=a.alpha+(a.parallel-a.alpha)*cos*cos,K=2*(2+3*lambda)/lambda;return {ak,K,c2:(4/ak-2)/K,negative:ak<0}}
function bisect(f,a,b){if(f(a)*f(b)>=0)throw Error('no bracket');for(let i=0;i<100;i++){let m=(a+b)/2;if(f(a)*f(m)>0)a=m;else b=m}return(a+b)/2}
function simp(f,a,b,n=4096){let h=(b-a)/n,s=f(a)+f(b);for(let i=1;i<n;i++)s+=(i%2?4:2)*f(a+i*h);return s*h/3}
function gMOND(r,M=5e10){let y=G*M/(A0*r*r);return A0*y*Math.exp(Math.log1p(1/(y*y))/4)}
function lens(b,R,M=5e10,n=4096){let t=Math.acos(b/R),inner=simp(z=>gMOND(b/Math.cos(z),M)/Math.cos(z),0,t,n),GM_eff=gMOND(R,M)*R*R;return 4*b/C**2*inner+4*GM_eff/(C*C*b)*(1-Math.sin(t))}
function run(){let checks=[];function check(name,ok){checks.push({name,pass:!!ok});if(!ok)throw Error(name)}
 const xstar=(3/4)**.25,minimum=coeff(xstar).parallel,peak=1-minimum/2,floorcrit=-minimum/(1-minimum/2);
 const root=bisect(x=>coeff(x).parallel,.1,1);
 const rows=[];for(let i=0;i<=1000;i++){let x=10**(-4+8*i/1000),a=coeff(x),b=coeff(x,floorcrit+1e-6);rows.push({x,...a,repairedParallel:b.parallel,unstableDirectionFraction:a.parallel<0?1-Math.sqrt(a.alpha/(a.alpha-a.parallel)):0})}
 check('1001 acceleration values obey analytic minimum',rows.every(r=>r.parallel>=minimum-1e-14));
 check('positive transverse lapse coefficient',rows.every(r=>r.alpha>0&&r.alpha<2));
 check('parallel sign change at analytic root',coeff(root*.999).parallel>0&&coeff(root*1.001).parallel<0);
 check('minimum at q=2',Math.abs(Math.hypot(1,2*xstar*xstar)-2)<1e-14&&Math.abs(minimum-2*(1-1.5*3**(-.25)))<1e-14);
 check('constant floor exactly saturates threshold',Math.abs(coeff(xstar,floorcrit).parallel)<1e-14&&coeff(xstar,floorcrit-1e-6).parallel<0);
 check('floor repair positive throughout scan',rows.every(r=>r.repairedParallel>0));
 check('large-x rapid decay gives negative parallel coefficient',[10,100,1000,1e4].every(x=>coeff(x).parallel<0&&Math.abs(coeff(x).parallel/coeff(x).alpha+1)<.01));
 const fd=[];for(let x of [.001,.01,.1,.5,1,2,10,100]){let h=x*1e-5,d=( (x+h)*coeff(x+h).alpha-(x-h)*coeff(x-h).alpha)/(2*h);fd.push({x,analytic:coeff(x).parallel,numeric:d,error:Math.abs(d-coeff(x).parallel)})}
 check('eight numerical derivative checks',fd.every(r=>r.error<1e-8));
 check('principal scalar speed squared changes sign',scalar(1,0).c2>0&&scalar(1,1).c2<0&&scalar(1,1,floorcrit+.01).c2>0);
 check('GR-calibrated static interpolation unaffected by floor',[.01,.1,1,10,100].every(x=>Math.abs((1-coeff(x,.3).alpha/2)/(1-.3/2)-coeff(x).mu)<1e-14));
 // positive floor is ordinary constant-coefficient high-acceleration khronometric alpha
 const ppn=-4*floorcrit,limit=1e-4;
 check('constant-floor PPN conflict under standard asymptotic assumptions',Math.abs(ppn)>1000*limit);
 const lensRows=[2,5,10,20,50,100].map(b=>({b,gr:4*G*5e10/(C*C*b)*ARC,modified:lens(b,300)*ARC,refined:lens(b,300,5e10,8192)*ARC,v:Math.sqrt(b*gMOND(b))}));
 check('six spherical lens quadratures converge',lensRows.every(r=>Math.abs(r.modified-r.refined)<1e-8));
 check('extra spherical deflection on static common-metric branch',lensRows.every(r=>r.modified>r.gr));
 check('flat outer speed approaches BTFR',Math.abs(Math.sqrt(1e5*gMOND(1e5))/(G*5e10*A0)**.25-1)<1e-6);
 // EH transverse-traceless principal coefficients, K^2 trace contribution vanishes.
 // Tensor cone equality is an analytic principal-part statement, not a numerical test.
 return {checks,root,xstar,minimum,peak,floorcrit,ppn,ppnLimit:limit,rows,fd,lensRows,examples:[.01,.1,.5,1,2,10,100].map(x=>({x,...coeff(x),transverse:scalar(x,0).c2,radial:scalar(x,1).c2,repaired:coeff(x,floorcrit+.01).parallel})),lensScale:300,lambda:.01,asymptoticV:(G*5e10*A0)**.25};
}
if(typeof module!=='undefined')module.exports={coeff,scalar,gMOND,lens,run};
if(typeof require!=='undefined'&&typeof module!=='undefined'&&require.main===module)console.log(JSON.stringify(run(),null,2));
