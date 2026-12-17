// ARP tidal-source equilibrium pilot. Observational SPARC data fetched separately.
// r in kpc, speed in km/s. I=|d g_b/dr| / 1e-30 s^-2.
// Fixed stellar M/L disk .5, bulge .7; signed gas term.
const KPC=3.085677581491367e19, T0=1e-30, A0=1.2e-10;
function prepare(raw){const rows=raw.trim().split(/\r?\n/).filter(x=>x.trim()&&!x.startsWith('#')).map(x=>x.trim().split(/\s+/).map(Number));const a=rows.map(([r,v,e,gas,disk,bul])=>({r,v,e,b2:gas*Math.abs(gas)+.5*disk*Math.abs(disk)+.7*bul*Math.abs(bul)}));for(let i=0;i<a.length;i++){const p=a[i];p.g=p.b2*1e6/(p.r*KPC);if(!(p.b2>0&&p.e>0))throw Error('nonpositive baryonic acceleration or uncertainty')}for(let i=0;i<a.length;i++){let l=a[Math.max(0,i-1)],h=a[Math.min(a.length-1,i+1)];a[i].I=Math.abs((h.g-l.g)/((h.r-l.r)*KPC))/T0;}return a}
function chi(d,fn){return d.reduce((s,p)=>s+((fn(p)-p.v)/p.e)**2,0)}
function golden(fn,lo,hi){let x=lo+(hi-lo)*.38196601125,y=hi-(hi-lo)*.38196601125,fx=fn(x),fy=fn(y);for(let i=0;i<120;i++){if(fx<fy){hi=y;y=x;fy=fx;x=lo+(hi-lo)*.38196601125;fx=fn(x)}else{lo=x;x=y;fx=fy;y=hi-(hi-lo)*.38196601125;fy=fn(y)}}return fx<fy?[x,fx]:[y,fy]}
function arp(p,A){return Math.sqrt(p.b2*(1+A*p.I))}
function mond(p,a0=A0){return Math.sqrt(p.b2*(.5+Math.sqrt(.25+a0/p.g)))}
function nfw(p,rs,vs){let x=p.r/rs;return Math.sqrt(p.b2+vs*vs*(Math.log1p(x)-x/(1+x))/x)}
function fitARP(d){const f=A=>chi(d,p=>arp(p,A));let hi=1;while(f(hi*2)<f(hi)&&hi<1e10)hi*=2;let [A,c]=golden(f,0,hi*2);return f(0)<c?{A:0,chi:f(0)}:{A,chi:c}}
function fitNFW(d){const f=logrs=>{let rs=Math.exp(logrs);let [vs,c]=golden(v=>chi(d,p=>nfw(p,rs,v)),0,3000);return {rs,vs,chi:c}};let lo=Math.log(.05),hi=Math.log(500),n=120,best=f(lo),bi=0;for(let i=1;i<=n;i++){let z=f(lo+(hi-lo)*i/n);if(z.chi<best.chi){best=z;bi=i}}let [x]=golden(z=>f(z).chi,lo+(hi-lo)*Math.max(0,bi-1)/n,lo+(hi-lo)*Math.min(n,bi+1)/n);let b=f(x);return b.chi<best.chi?b:best}
function run(raw){let galaxies=Object.entries(raw).map(([name,txt])=>({name,d:prepare(txt)})),all=galaxies.flatMap(x=>x.d),global=fitARP(all);let rows=galaxies.map(({name,d})=>({name,n:d.length,baryonic:chi(d,p=>Math.sqrt(p.b2)),arpGlobal:chi(d,p=>arp(p,global.A)),arpLocal:fitARP(d),mond:chi(d,p=>mond(p)),nfw:fitNFW(d),Irange:[Math.min(...d.map(p=>p.I)),Math.max(...d.map(p=>p.I))]}));return {global,rows,totals:{n:all.length,baryonic:rows.reduce((s,r)=>s+r.baryonic,0),arpGlobal:global.chi,arpLocal:rows.reduce((s,r)=>s+r.arpLocal.chi,0),mond:rows.reduce((s,r)=>s+r.mond,0),nfw:rows.reduce((s,r)=>s+r.nfw.chi,0)}}}
if(typeof module!=='undefined')module.exports={prepare,chi,golden,arp,mond,nfw,fitARP,fitNFW,run};
