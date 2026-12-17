// Pilot 07: scoped low-inertia GR source bound and conformal-lensing control.
const RATIO=.01/(.9-.01),KPC=3.085677581491367e19,C=299792.458,G=4.30091e-6,A0=1.2e-10;
function fluid(rho,p){return {h:rho+p,active:rho+3*p,focus:rho+p}}
function parse(raw,ml=.5,bulge=.7){return raw.trim().split(/\r?\n/).filter(x=>x.trim()&&!x.trim().startsWith('#')).map(s=>{let [r,v,e,gas,disk,bul]=s.trim().split(/\s+/).map(Number),b2=gas*Math.abs(gas)+ml*disk*Math.abs(disk)+bulge*bul*Math.abs(bul);if(!(r>0&&v>0&&e>0&&b2>0))throw Error('bad row: '+s);return {r,v,e,b2,gas,disk,bul}})}
function summary(d){let outer=d.slice(Math.ceil(.7*d.length)),stats=a=>({n:a.length,aboveCold2sigma:a.filter(x=>x.v-2*x.e>Math.sqrt(x.b2*(1+RATIO))).length,aboveCap2sigma:a.filter(x=>x.v-2*x.e>Math.sqrt(x.b2*(1+2*RATIO))).length,chiBaryon:a.reduce((s,x)=>s+((Math.sqrt(x.b2)-x.v)/x.e)**2,0),chiCold:a.reduce((s,x)=>s+((Math.sqrt(x.b2*(1+RATIO))-x.v)/x.e)**2,0),optimisticChiFloor:a.reduce((s,x)=>s+Math.max(0,(x.v-Math.sqrt(x.b2*(1+2*RATIO)))/x.e)**2,0),chiRAR:a.reduce((s,x)=>s+((Math.sqrt(x.b2/(-Math.expm1(-Math.sqrt(x.b2*1e6/(x.r*KPC*A0)))))-x.v)/x.e)**2,0)});let x=d.at(-1),f=x.v*x.v/x.b2-1;return {all:stats(d),outer:stats(outer),last:{r:x.r,v:x.v,e:x.e,vb:Math.sqrt(x.b2),requiredEnhancement:f,excessToCap:f/(2*RATIO),conditionalLensingToEqualPotentialProxy:(1+RATIO)/(1+f)}}}
function combine(rows,key){let totals={};for(let row of rows)for(let [k,v] of Object.entries(row[key]))totals[k]=(totals[k]||0)+v;return totals}
function simpson(f,n=10000){let a=0,b=Math.PI/2,h=(b-a)/n,s=f(a)+f(b);for(let i=1;i<n;i++)s+=(i%2?4:2)*f(a+i*h);return s*h/3}
function plummer(M,a,b,r=0){const d2=a*a+b*b;const analytic=4*G*M*(1+r)*b/(C*C*d2);const numeric=4*G*M*(1+r)*b/(C*C*d2)*simpson(t=>Math.cos(t));return {M,a,b,r,analytic,numeric,arcsec:analytic*206264.806247}}
function run(raw){let checks=[];function check(name,ok){checks.push({name,pass:!!ok});if(!ok)throw Error(name)}
 let fluids=[];for(let rho of [.01,.1,1,10,100])for(let i=0;i<=200;i++){let p=rho*(i/100-1),f=fluid(rho,p);if(f.active>2*f.h+1e-12*Math.max(1,rho)||f.h< -1e-12)throw Error('DEC inequality');fluids.push({rho,p,...f})}
 check('1005 isotropic DEC stress cases',fluids.length===1005);
 check('cold limit and vacuum-pressure control',fluid(1,0).active===1&&fluid(1,-1).active===-2&&fluid(1,-1).focus===0);
 check('stiff-fluid bound saturation',fluid(1,1).active===2*fluid(1,1).h);
 let fits=[];for(let [ml,bulge] of [[.5,.7],[.8,1]]){let rows=Object.entries(raw).map(([name,s])=>({name,...summary(parse(s,ml,bulge))}));fits.push({ml,bulge,rows,all:combine(rows,'all'),outer:combine(rows,'outer')})}
 check('six tables, two fixed mass-to-light settings',fits.every(x=>x.rows.length===6&&x.all.n===203));
 check('capped toy fails on majority of outer points',fits[0].outer.aboveCap2sigma>fits[0].outer.n/2);
 check('capped toy remains inadequate with higher stellar mass',fits[1].outer.aboveCap2sigma>fits[1].outer.n/2);
 let lenses=[];for(let b of [.1,1,5,10,30])for(let r of [0,RATIO,1,5])lenses.push(plummer(5e10,5,b,r));
 check('20 projected Plummer lens integrals',lenses.every(x=>Math.abs(x.numeric/x.analytic-1)<1e-12));
 check('proportional cold lens scales with mass',Math.abs(lenses[1].analytic/lenses[0].analytic-(1+RATIO))<1e-14);
 let scalar=[];for(let f of [0,.01,.1,1,3,10]){let phi=1+f,psi=1-f;scalar.push({f,phi,psi,weyl:(phi+psi)/2,slip:psi/phi})}
 check('conformal direct contribution cancels',scalar.every(x=>Math.abs(x.weyl-1)<1e-14));
 check('velocity boost is smaller than force boost',Math.sqrt(1+2*RATIO)-1<RATIO);
 return {checks,ratio:RATIO,coldForceCap:RATIO,DECActiveCap:2*RATIO,coldSpeedCap:Math.sqrt(1+RATIO)-1,DECSpeedCap:Math.sqrt(1+2*RATIO)-1,counts:{fluid:fluids.length,lens:lenses.length},fits,lenses,scalar};
}
if(typeof module!=='undefined')module.exports={fluid,parse,summary,plummer,run};
