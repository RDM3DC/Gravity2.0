// Exploratory fixed-M/L SPARC mirror pilot; spherical-equivalent tidal proxy, not a full disk Hessian.
const KPC=3.0856775814913673e19,I0=1e-30,A0=1.2e-10;
function parse(s){let a=s.trim().split(/\r?\n/).filter(l=>l.trim()&&!l.startsWith('#')).map(l=>l.trim().split(/\s+/).map(Number)).filter(x=>x[0]>0&&x[1]>0&&x[2]>0).map(([r,v,e,gas,disk,bul])=>({r,v,e,b:gas*Math.abs(gas)+.5*disk*disk+.7*bul*bul}));if(a.some(x=>x.b<=0))throw Error('nonpositive baryonic acceleration');for(let i=0;i<a.length;i++){let x=a[i],l=a[Math.max(0,i-1)],h=a[Math.min(a.length-1,i+1)];const g=x.b/x.r,d=(h.b/h.r-l.b/l.r)/(h.r-l.r);x.I=Math.max(Math.abs(d),Math.abs(g/x.r))*1e6/KPC**2/I0;}return a}
function chi(a,fn){return a.reduce((s,x)=>s+((Math.sqrt(Math.max(0,fn(x)))-x.v)/x.e)**2,0)}
function min(f,lo,hi,n=180){const dx=(hi-lo)/n;let best={x:lo,y:f(lo)};for(let i=1;i<=n;i++){let x=lo+i*dx,y=f(x);if(y<best.y)best={x,y}}let a=Math.max(lo,best.x-dx),b=Math.min(hi,best.x+dx);for(let i=0;i<70;i++){let u=(2*a+b)/3,v=(a+2*b)/3;if(f(u)<f(v))b=v;else a=u}let x=(a+b)/2,y=f(x);return y<best.y?{x,y}:best}
function arp(a){let f=k=>chi(a,x=>x.b*(1+k*x.I)),z=min(l=>f(Math.exp(l)),-30,25);return f(0)<z.y?{k:0,chi2:f(0)}:{k:Math.exp(z.x),chi2:z.y}}
function mond(a,a0=A0){return chi(a,x=>x.b/(-Math.expm1(-Math.sqrt(x.b*1e6/(x.r*KPC*a0)))))}
function nfw(a){const g=x=>Math.log1p(x)-x/(1+x);function at(rs){const f=A=>chi(a,x=>x.b+A*g(x.r/rs)/(x.r/rs));let z=min(l=>f(Math.exp(l)),-10,Math.log(1e9),100);return {A:Math.exp(z.x),chi2:z.y}}let z=min(l=>at(Math.exp(l)).chi2,Math.log(.1),Math.log(1000),100),rs=Math.exp(z.x);return {rs,...at(rs)}}
function run(data){const all=Object.values(data).flat(),global=arp(all);return {points:all.length,global_arp:global,rows:Object.fromEntries(Object.entries(data).map(([n,a])=>[n,{points:a.length,newton:chi(a,x=>x.b),arp:arp(a),arp_global:chi(a,x=>x.b*(1+global.k*x.I)),mond:mond(a),nfw:nfw(a)}]))}}
if(typeof module!=='undefined')module.exports={parse,run};
