// Pilot 13: C2 compact screening and QUMOND external-field comparison.
const F=1e-5,DELTA=F/4,B=1-F/2,A0=1.3638810639891551e-10,GM=1.32712440018e20,AU=149597870700;
function coeff(x){let u=1+B*x,a=2/u,p=2/(u*u),t=a-F,w,S;if(t<=-DELTA){S=0;w=0}else if(t>=DELTA){S=t;w=1}else{let v=(t+DELTA)/(2*DELTA);S=2*DELTA*(v**3-.5*v**4);w=v*v*(3-2*v)}let A=F+S,P=A-w*(a-p),mu=t>=DELTA?x/u:1-S/(2-F),lambda=P/(1+100*P);return {A,P,mu,lambda,def:S/(2-F)}}
const xLow=(2/(F+DELTA)-1)/B,xHigh=(2/(F-DELTA)-1)/B,yLow=xLow*coeff(xLow).mu;
function simple(y){return 2/(y*(1+Math.sqrt(1+4/y)))}
function nuMinus(y,kind){if(kind==='newton')return 0;if(kind==='rar')return 1/Math.expm1(Math.sqrt(y));if(kind==='simple')return simple(y);if(kind==='standard')return Math.expm1(.5*Math.log1p(2/(y*y*(1+Math.sqrt(1+4/(y*y))))));if(y>=xHigh)return 0;if(y<=yLow)return B*simple(B*B*y)+(B-1);let lo=xLow,hi=xHigh;for(let i=0;i<45;i++){let x=(lo+hi)/2;if(x*coeff(x).mu<y)lo=x;else hi=x}let c=coeff((lo+hi)/2);return c.def/c.mu}
function gauss(n){let z=[],w=[];for(let i=0;i<Math.ceil(n/2);i++){let x=Math.cos(Math.PI*(i+.75)/(n+.5)),d;for(let j=0;j<30;j++){let a=1,b=x;for(let k=2;k<=n;k++){let c=((2*k-1)*x*b-(k-1)*a)/k;a=b;b=c}d=n*(x*b-a)/(x*x-1);let step=b/d;x-=step;if(Math.abs(step)<2e-16)break}let wt=2/((1-x*x)*d*d);z.push(-x);w.push(wt);if(i!==n-1-i){z.push(x);w.push(wt)}}return {z,w}}
function quad(e,kind,n=96,V=1000){let g=gauss(n),r=gauss(12),s=0,logS=Math.log(Math.sqrt(e));let cuts=[Math.log(1e-6)];for(let j=1;j<=80;j++)cuts.push(Math.log(1e-6)+j*(Math.log(V)-Math.log(1e-6))/80);cuts.push(logS,logS-.01,logS+.01,logS-.1,logS+.1);cuts.sort((a,b)=>a-b);
 for(let i=1;i<cuts.length;i++){let a=cuts[i-1],b=cuts[i],h=(b-a)/2,m=(a+b)/2;if(!h)continue;for(let j=0;j<r.z.length;j++){let v=Math.exp(m+h*r.z[j]),v2=v*v,ang=0,ref=nuMinus(Math.hypot(e,v2),kind);for(let k=0;k<g.z.length;k++){let u=g.z[k],y=Math.sqrt((e-v2)**2+2*e*v2*(1+u));ang+=g.w[k]*(nuMinus(y,kind)-ref)*(e*(3*u-5*u**3)+v2*(1-3*u*u))}s+=h*r.w[j]*v*ang}}
 const q=1.5*s,Q2=-1.5*A0**1.5/Math.sqrt(GM)*q;return {e,kind,n,V,q,Q2,Q2e27:Q2*1e27}}
function run(){let checks=[];function check(name,v){checks.push({name,pass:!!v});if(!v)throw Error(name)}
 const scan=Array.from({length:2001},(_,i)=>{let x=10**(-8+18*i/2000),a=coeff(x),c=[0,.25,.5,.75,1].map(t=>{let ak=a.A+(a.P-a.A)*t*t;return a.lambda/(2+3*a.lambda)*(2-ak)/ak});return {x,...a,min:Math.min(...c),max:Math.max(...c)}});
 check('2001 positive lapse Hessians',scan.every(r=>r.P>0&&r.P<=r.A&&r.A<2));
 check('10005 positive subluminal local directional speeds',scan.every(r=>r.min>0&&r.max<1));
 check('deep MOND normalization',Math.abs(coeff(1e-8).mu/1e-8-1)<1e-7);
 check('exact Newtonian high branch', [xHigh*1.01,1e7,1e10].every(x=>coeff(x).mu===1&&coeff(x).def===0&&coeff(x).P===F));
 let fd=[];for(let x of [.01,.1,1,10,1e4,xLow*.999,xLow*1.001,(xLow+xHigh)/2,xHigh*.999,xHigh*1.001,1e6]){let h=x*1e-5,d=((x+h)*coeff(x+h).A-(x-h)*coeff(x-h).A)/(2*h);fd.push({x,analytic:coeff(x).P,numeric:d,error:Math.abs(d-coeff(x).P)})}
 check('11 Hessian derivative checks including transition',fd.every(r=>r.error<1e-8));
 check('low branch exact scaled simple law', [1e-8,.001,1,100].every(y=>Math.abs((1+nuMinus(y,'candidate'))/(1+nuMinus(B*B*y,'simple'))-B)<1e-14));
 let planets=[['Mercury',.387098,.20563],['Venus',.723332,.00677],['Earth',1,.01671],['Mars',1.523679,.0934],['Jupiter',5.203,.0489],['Saturn',9.537,.05415],['Uranus',19.19,.0472],['Neptune',30.07,.0086]].map(([name,a,e])=>{let minY=GM/(a*(1+e)*AU)**2/A0;return {name,a,e,minY,exactNewton:minY>=xHigh,aphelionAnomaly:A0*minY*nuMinus(minY,'candidate')}});
 check('six inner planets exactly Newtonian in isolated spherical model',planets.slice(0,6).every(r=>r.exactNewton));
 const rows=[];for(let e of [.5,1,1.5,2])for(let kind of ['candidate','simple','rar','standard']){let low=quad(e,kind,96),high=quad(e,kind,192),fine=quad(e,kind,384);rows.push({...fine,lowQ2:low.Q2e27,highQ2:high.Q2e27,refinement:Math.abs(fine.Q2e27-high.Q2e27),externalBoost:1+nuMinus(e,kind),sigmaOffset:(fine.Q2e27-1.6)/1.8})}
 check('16 quadrupoles converge within 0.1e-27',rows.every(r=>r.refinement<.1));
 check('compact screening retains simple external-field quadrupole',rows.filter(r=>r.kind==='candidate').every(r=>Math.abs(r.Q2e27-rows.find(z=>z.e===r.e&&z.kind==='simple').Q2e27)<.01));
 check('candidate comparator exceeds Cassini 2-sigma upper scale',rows.filter(r=>r.kind==='candidate').every(r=>r.Q2e27>5.2));
 check('Newtonian external field comparator zero',quad(1,'newton',24).Q2===0);
 return {checks,F,delta:DELTA,B,A0,xLow,xHigh,yLow,planets,rows,fd,maxC2:Math.max(...scan.map(r=>r.max)),minP:Math.min(...scan.map(r=>r.P)),maxRefinement:Math.max(...rows.map(r=>r.refinement)),observed:{Q2e27:1.6,sigma:1.8},originalFailure:{b:2/(2-F),reason:'deep MOND normalization wrong; corrected b=1-F/2'}};
}
if(typeof module!=='undefined')module.exports={coeff,nuMinus,quad,run};
if(typeof require!=='undefined'&&typeof module!=='undefined'&&require.main===module)console.log(JSON.stringify(run(),null,2));
