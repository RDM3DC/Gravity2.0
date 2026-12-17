// Screened ARP equilibrium pilot; not a covariant field theory.
const KPC=3.085677581491367e19, GMS=1.3271244e20, AU=149597870700, C=299792458;
const A0=1.2e-10;
function nu(y,n){return Math.exp(Math.log1p(y**(-n))/(2*n))}
function u(y,n){return Math.expm1(Math.log1p(y**(-n))/(2*n))}
function step(u0,y,n,mu,t){return u0*Math.exp(-mu*t)+u(y,n)*(-Math.expm1(-mu*t))}
function parse(raw){return raw.trim().split(/\r?\n/).filter(s=>s.trim()&&!s.trim().startsWith('#')).map(s=>{let [r,v,e,gas,disk,bul]=s.trim().split(/\s+/).map(Number),b2=gas*Math.abs(gas)+.5*disk*Math.abs(disk)+.7*bul*Math.abs(bul);if(!(r>0&&e>0&&b2>0))throw Error('invalid row '+s);return {r,v,e,b2,g:b2*1e6/(r*KPC)}})}
function predict(p,a,n){return Math.sqrt(p.b2*nu(p.g/a,n))}
function rar(p,a){return Math.sqrt(p.b2/(-Math.expm1(-Math.sqrt(p.g/a))))}
function simple(p,a){return Math.sqrt(p.b2*(.5+Math.sqrt(.25+a/p.g)))}
function chi(d,f){return d.reduce((s,p)=>s+((f(p)-p.v)/p.e)**2,0)}
function minimize(f,l,h){let x=l+(h-l)*.38196601125,y=h-(h-l)*.38196601125,fx=f(x),fy=f(y);for(let i=0;i<100;i++){if(fx<fy){h=y;y=x;fy=fx;x=l+(h-l)*.38196601125;fx=f(x)}else{l=x;x=y;fx=fy;y=h-(h-l)*.38196601125;fy=f(y)}}return fx<fy?[x,fx]:[y,fy]}
function fit(d,f){let [q,loss]=minimize(q=>chi(d,p=>f(p,Math.exp(q))),Math.log(1e-12),Math.log(1e-8));return {a:Math.exp(q),chi:loss}}
function nfw(p,rs,vs){let x=p.r/rs;return Math.sqrt(p.b2+vs*vs*(Math.log1p(x)-x/(1+x))/x)}
function fitNFW(d){let f=q=>{let rs=Math.exp(q),[vs,loss]=minimize(v=>chi(d,p=>nfw(p,rs,v)),0,3000);return {rs,vs,chi:loss}};let lo=Math.log(.05),hi=Math.log(500),best=f(lo),bi=0;for(let i=1;i<=120;i++){let z=f(lo+(hi-lo)*i/120);if(z.chi<best.chi){best=z;bi=i}}let [q]=minimize(q=>f(q).chi,lo+(hi-lo)*Math.max(0,bi-1)/120,lo+(hi-lo)*Math.min(120,bi+1)/120);let z=f(q);return z.chi<best.chi?z:best}
function run(raw,trainNames){const d=Object.fromEntries(Object.entries(raw).map(([n,s])=>[n,parse(s)])),training=trainNames.flatMap(n=>d[n]);const methods={screened:(p,a)=>predict(p,a,2),simple,rar};const fits=Object.fromEntries(Object.entries(methods).map(([n,f])=>[n,fit(training,f)]));let galaxies=[];for(const [name,rows] of Object.entries(d)){let cut=Math.ceil(rows.length*.7),inner=rows.slice(0,cut),outer=rows.slice(cut),halo=fitNFW(inner);galaxies.push({name,group:trainNames.includes(name)?'train':'holdout',n:rows.length,nOuter:outer.length,chi:Object.fromEntries(Object.entries(methods).map(([n,f])=>[n,chi(rows,p=>f(p,fits[n].a))])),outerChi:{...Object.fromEntries(Object.entries(methods).map(([n,f])=>[n,chi(outer,p=>f(p,fits[n].a))])),nfw:chi(outer,p=>nfw(p,halo.rs,halo.vs))},halo})}let totals={};for(const group of ['train','holdout']){let rows=galaxies.filter(r=>r.group===group);totals[group]={n:rows.reduce((a,r)=>a+r.n,0),nOuter:rows.reduce((a,r)=>a+r.nOuter,0),chi:Object.fromEntries(Object.keys(methods).map(k=>[k,rows.reduce((a,r)=>a+r.chi[k],0)])),outerChi:Object.fromEntries([...Object.keys(methods),'nfw'].map(k=>[k,rows.reduce((a,r)=>a+r.outerChi[k],0)]))}}let a=fits.screened.a;return {fits,galaxies,totals,solar:{at1AU:u(GMS/AU**2/a,2),atSaturn:u(GMS/(9.58*AU)**2/a,2)},conditionalFlatLensingArcsec:2*Math.PI*200000**2/C**2*206264.806}}
if(typeof module!=='undefined')module.exports={nu,u,step,parse,fit,run};
