// Pilot 11: five spatial STF memory components; frozen constrained scalar block.
// z canonical normalization, k>0, unit physical light speed. No full nonlinear action.
function base(x,cos,lambda=.01){let q=Math.hypot(1,2*x*x),lm=-.5*Math.asinh(1/(2*x*x)),mu=Math.exp(lm),a=-2*Math.expm1(lm),ak=a-2*mu/q*cos*cos;return {ak,g:(4/ak-2)/(2*(2+3*lambda)/lambda)}}
function dot(a,b){return a.reduce((s,x,i)=>s+x*b[i],0)}
function mul(A,x){return A.map(r=>dot(r,x))}
function eig(A){A=A.map(r=>r.slice());let n=A.length;for(let it=0;it<600;it++){let p=0,q=1;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(Math.abs(A[i][j])>Math.abs(A[p][q])){p=i;q=j}if(Math.abs(A[p][q])<1e-12*Math.max(1,...A.map((r,i)=>Math.abs(r[i]))))return A.map((r,i)=>r[i]).sort((a,b)=>a-b);let a=A[p][p],b=A[q][q],v=A[p][q],theta=.5*Math.atan2(2*v,b-a),c=Math.cos(theta),s=Math.sin(theta);for(let i=0;i<n;i++)if(i!==p&&i!==q){let u=A[i][p],w=A[i][q];A[i][p]=A[p][i]=c*u-s*w;A[i][q]=A[q][i]=s*u+c*w}A[p][p]=c*c*a-2*c*s*v+s*s*b;A[q][q]=s*s*a+2*c*s*v+c*c*b;A[p][q]=A[q][p]=0}throw Error('Jacobi eigensolver convergence')}
function make(g,k,B,D,mass,delta=0){let DB=mul(D,B),A=[[g+delta+dot(B,DB),...DB.map(v=>-v)],...D.map((r,i)=>[-DB[i],...r])];let H=A.map((r,i)=>r.map((v,j)=>k*k*v/Math.sqrt(mass[i]*mass[j]))),ev=eig(H),v=[1,...B],rq=k*k*(g+delta)/v.reduce((s,x,i)=>s+x*x*mass[i],0);return {ev,rq,relaxed:g+delta,energy:dot(v,mul(A,v)),H}}
function run(){let checks=[];function check(name,ok){checks.push({name,pass:!!ok});if(!ok)throw Error(name)}
 let seed=7139;function rand(){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed/4294967296}
 let rows=[];for(let x of [.1,.5,.6,1,2,10])for(let cos of [0,.5,1])for(let k of [.3,1,10])for(let arm=0;arm<12;arm++){
  let {ak,g}=base(x,cos);if(Math.abs(ak)<1e-8)continue;
  let B=Array.from({length:5},()=>4*rand()-2),u=B.map(()=>2*rand()-1),di=B.map(()=>.1+3*rand()),D=B.map((_,i)=>B.map((_,j)=>u[i]*u[j]+(i===j?di[i]:0))),mass=[1,...B.map(()=>.2+2*rand())];
  let p=make(g,k,B,D,mass),delta=g<0?-g+.02:0,repair=make(g,k,B,D,mass,delta);
  rows.push({x,cos,k,arm,ak,g,B,D,mass,ev:p.ev,rq:p.rq,relaxedEnergy:p.energy,delta,repairedEv:repair.ev,repairedEnergy:repair.energy});
 }
 let neg=rows.filter(r=>r.g<0),pos=rows.filter(r=>r.g>0);
 check('648 deterministic five-component tensor configurations',rows.length===648);
 check('all relaxed stiffness identities',rows.every(r=>Math.abs(r.relaxedEnergy-r.g)<1e-12*Math.max(1,Math.abs(r.g))));
 check('negative scalar stiffness survives all passive tensor couplings',neg.every(r=>r.ev[0]<0&&r.ev.slice(1).every(x=>x>0)));
 check('positive baseline remains positive',pos.every(r=>r.ev.every(x=>x>0)));
 check('Rayleigh upper bound on lowest generalized eigenvalue',rows.every(r=>r.ev[0]<=r.rq+1e-9*Math.max(1,Math.abs(r.rq))));
 check('direct stiffness repair positive',rows.every(r=>r.repairedEv.every(x=>x>0)));
 check('direct repair changes relaxed static stiffness',neg.every(r=>Math.abs(r.repairedEnergy-r.g-r.delta)<1e-12&&r.delta>0));
 let no=make(base(1,1).g,1,[0,0,0,0,0],Array.from({length:5},(_,i)=>Array.from({length:5},(_,j)=>+(i===j))),[1,1,1,1,1,1]);check('decoupled eigenvalue baseline',Math.abs(no.ev[0]-base(1,1).g)<1e-14);
 let maxTraceErr=Math.max(...rows.map(r=>Math.abs(r.ev.reduce((s,x)=>s+x,0)-r.k*r.k*(r.g+dot(r.B,mul(r.D,r.B))+r.D.reduce((s,x,i)=>s+x[i]/r.mass[i+1],0)))));
 check('generalized eigenvalue trace audit',maxTraceErr<1e-8);
 let demo=[];for(let b of [0,.25,.5,1,2,4,8]){let B=[b,0,0,0,0],D=Array.from({length:5},(_,i)=>Array.from({length:5},(_,j)=>+(i===j))),mass=[1,1,1,1,1,1],g=base(1,1).g,p=make(g,1,B,D,mass),r=make(g,1,B,D,mass,-g+.02);let tr=g+b*b+1,det=g,exact=2*det/(tr+Math.sqrt(tr*tr-4*det));demo.push({b,g,minimum:p.ev[0],exact,repair:r.ev[0],rayleigh:p.rq,growth:Math.sqrt(-p.ev[0])})}
 check('independent two-mode analytic eigenvalues',demo.every(r=>Math.abs(r.minimum-r.exact)<1e-12));
 check('strong finite coupling slows growth without removing instability',demo.at(-1).growth<demo[0].growth&&demo.every(r=>r.minimum<0));
 return {checks,counts:{total:rows.length,negative:neg.length,positive:pos.length,passiveRepaired:neg.filter(r=>r.ev[0]>=0).length,directRepaired:neg.filter(r=>r.repairedEv[0]>0).length},maxTraceErr,demo,rows};
}
if(typeof module!=='undefined')module.exports={base,make,eig,run};
if(typeof require!=='undefined'&&typeof module!=='undefined'&&require.main===module)console.log(JSON.stringify(run(),null,2));
