// Pilot 12: stability-shaped screening, frozen static khronometric block.
// SI for solar diagnostics; kpc, km/s for galaxy data.
const G=4.30091e-6,KPC=3.085677581491367e19,C=299792.458,AU=149597870700,GM=1.32712440018e20,YEAR=31557600,ARC=206264.806247,F=1e-5;
function coeff(x,f=F){if(!(x>0&&f>=0&&f<2))throw Error('domain');let b=2/(2+f),u=1+b*x,A=Math.hypot(f,Math.sqrt(4-f*f)/u),P=(f*f+(4-f*f)/u**3)/A,mu=(2+f)*b*x*(2+b*x)/(u*u*(2+A)),def=(2+f)/(u*u*(A+f)),lambda=P/(1+100*P);return {A,P,mu,def,lambda}}
function speed(x,cos,f=F){let a=coeff(x,f),ak=a.A+(a.P-a.A)*cos*cos;return a.lambda/(2+3*a.lambda)*(2-ak)/ak}
function inverse(y,f=F){let lo=0,hi=Math.max(1,2*y);while(hi*coeff(hi,f).mu<y)hi*=2;for(let i=0;i<90;i++){let m=(lo+hi)/2;if(m*coeff(m,f).mu<y)lo=m;else hi=m}return(lo+hi)/2}
function boost(y,kind){if(kind==='simple')return .5+Math.hypot(.5,1/Math.sqrt(y));if(kind==='rar')return 1/(-Math.expm1(-Math.sqrt(y)));if(kind==='n2')return Math.exp(.25*Math.log1p(1/(y*y)));return inverse(y)/y}
function ppn(f){let l=f/(1+100*f);return {alpha1:-4*f,alpha2:f*(f+l*(-1+2*f))/(l*(2-f)),lambda:l}}
function parse(s){return s.trim().split(/\r?\n/).filter(s=>s.trim()&&!s.trim().startsWith('#')).map(s=>{let [r,v,e,gas,disk,bul]=s.trim().split(/\s+/).map(Number),b2=gas*Math.abs(gas)+.5*disk*Math.abs(disk)+.7*bul*Math.abs(bul);if(!(r>0&&e>0&&b2>0))throw Error('bad row');return {r,v,e,b2}})}
function chi(rows,a0,kind){return rows.reduce((s,x)=>{let y=x.b2*1e6/(x.r*KPC*a0),v=Math.sqrt(x.b2*boost(y,kind));return s+((v-x.v)/x.e)**2},0)}
function fit(rows,kind){let a=Math.log(1e-11),b=Math.log(1e-9);for(let i=0;i<75;i++){let u=(2*a+b)/3,v=(a+2*b)/3;if(chi(rows,Math.exp(u),kind)<chi(rows,Math.exp(v),kind))b=v;else a=u}return Math.exp((a+b)/2)}
function simpson(f,a,b,n=4096){let h=(b-a)/n,s=f(a)+f(b);for(let i=1;i<n;i++)s+=(i%2?4:2)*f(a+i*h);return s*h/3}
function anomaly(r,a0,f=F){let x=inverse(GM/(r*r*a0),f);return a0*x*coeff(x,f).def}
function precess(au,e,a0,f=F,nq=2048){let a=au*AU,n=Math.sqrt(GM/a**3),w=simpson(t=>{let u=1+e*Math.cos(t),r=a*(1-e*e)/u;return anomaly(r,a0,f)*Math.cos(t)/(u*u)},0,2*Math.PI,nq)/(2*Math.PI);return (1-e*e)**2/(n*a*e)*w*100*YEAR*ARC*1000}
function lens(b,R,a0,kind){let a0k=a0*KPC/1e6,M=5e10,g=r=>{let gn=G*M/r**2;return gn*boost(gn/a0k,kind)},t=Math.acos(b/R),inner=simpson(z=>g(b/Math.cos(z))/Math.cos(z),0,t),Geff=g(R)*R*R;return ARC*(4*b/C**2*inner+4*Geff/(C*C*b)*(1-Math.sin(t)))}
function run(raw){let checks=[];function check(name,ok){checks.push({name,pass:!!ok});if(!ok)throw Error(name)}
 const scan=[];for(let i=0;i<=1200;i++){let x=10**(-8+16*i/1200),a=coeff(x),cs=[0,.25,.5,.75,1].map(c=>speed(x,c));scan.push({x,...a,minC2:Math.min(...cs),maxC2:Math.max(...cs)})}
 check('1201 positive lapse Hessians',scan.every(r=>r.P>0&&r.P<=r.A&&r.A<2));
 check('6005 positive subluminal frozen scalar principal speeds',scan.every(r=>r.minC2>0&&r.maxC2<1));
 check('normalized response bounded and complementary',scan.every(r=>r.mu>0&&r.mu<1&&Math.abs(r.mu+r.def-1)<1e-14));
 check('deep MOND normalization',Math.abs(coeff(1e-8).mu/1e-8-1)<1e-7);
 check('high acceleration residual falls as x^-2',Math.abs(coeff(1e8).def/coeff(5e7).def-.25)<1e-5);
 const fd=[];for(let x of [.01,.1,1,10,100,1e4,1e5,1e6]){let h=x*1e-4,d=((x+h)*coeff(x+h).A-(x-h)*coeff(x-h).A)/(2*h);fd.push({x,analytic:coeff(x).P,numeric:d,error:Math.abs(d-coeff(x).P)})}
 check('eight numerical lapse Hessian derivatives',fd.every(r=>r.error<1e-8));
 const inv=[1e-12,1e-8,.001,.1,1,10,1e4,1e8].map(y=>({y,x:inverse(y)}));
 check('eight static inversions',inv.every(r=>Math.abs(r.x*coeff(r.x).mu/r.y-1)<1e-12));
 const params=ppn(F);check('asymptotic constant coefficient PPN diagnostic',Math.abs(params.alpha1)<1e-4&&Math.abs(params.alpha2)<1e-7);
 const trainNames=['DDO154','NGC2403','NGC3198'],testNames=['DDO168','NGC6503','NGC2903'],train=trainNames.flatMap(n=>parse(raw[n])),test=testNames.flatMap(n=>parse(raw[n]));
 const fits=['candidate','simple','n2','rar'].map(kind=>{let a0=fit(train,kind);return {kind,a0,trainChi:chi(train,a0,kind),heldoutChi:chi(test,a0,kind)}});
 check('same six-galaxy split',train.length===128&&test.length===75);
 check('candidate approaches simple law on galaxy sample',Math.abs(fits[0].heldoutChi/fits[1].heldoutChi-1)<.001);
 const a0=fits[0].a0;
 const planets=[['Mercury',.387098,.20563],['Earth',1,.01671],['Mars',1.523679,.0934],['Saturn',9.537,.05415]].map(([name,a,e])=>({name,a,e,anomaly:anomaly(a*AU,a0),simpleAnomaly:anomaly(a*AU,a0,0),precession:precess(a,e,a0),simplePrecession:precess(a,e,a0,0),refined:precess(a,e,a0,F,4096)}));
 check('isolated solar radial anomalies smaller than simple law',planets.every(r=>r.anomaly<r.simpleAnomaly));
 check('four planetary quadrature refinements',planets.every(r=>Math.abs(r.precession-r.refined)<1e-7));
 const lenses=[2,5,10,20,50,100].map(b=>({b,candidate:lens(b,300,a0,'candidate'),simple:lens(b,300,a0,'simple'),gr:ARC*4*G*5e10/(C*C*b)}));
 check('six static shared-potential lens enhancements',lenses.every(r=>r.candidate>r.gr&&Math.abs(r.candidate/r.simple-1)<.001));
 const y=1e-12,x=inverse(y);check('flat asymptotic speed normalization',Math.abs((x*x/y)**.25-1)<1e-5);
 return {checks,floor:F,params,scan,fd,inv,fits,planets,lenses,trainRows:train.length,heldoutRows:test.length,maxC2:Math.max(...scan.map(r=>r.maxC2)),minP:Math.min(...scan.map(r=>r.P)),historicalResidualComparison:{Mercury:.6,Earth:.19,Mars:.037,Saturn:.47}};
}
if(typeof module!=='undefined')module.exports={coeff,speed,inverse,boost,ppn,parse,chi,fit,anomaly,precess,lens,run};
