// Pilot 05: finite positive spectral medium + local compressible matter control.
// Dimensionless units, fixed flat rest background. Not a coupled GR solver.
const C=299792.458,KPC=3.085677581491367e19,YEAR=31557600;
function response(p,w){
 const d=p*p-w*w;
 return d>=0?1/(1+Math.sqrt(d)):1/Math.sqrt(1-d);
}
function physical(L,T,cs,v){
 const f=T*1e9*YEAR*1000/(L*KPC),p=cs*f,w=v*f;
 return {L_kpc:L,T_Gyr:T,cs_km_s:cs,v_km_s:v,p,w,static:response(p,0),moving:response(p,w),comoving:response(p,0),half_static_max_cs:1/f};
}
function modes(N=128,lo=.001,hi=16){
 const h=(hi-lo)/N;
 return Array.from({length:N},(_,i)=>{let l=lo+(i+.5)*h;return {l,w:Math.sqrt(h*2/Math.PI*l*l/(1+l*l))}});
}
function parameters(k,b,cm,kappa,gamma,N=128){
 if(!(k>0&&b>0&&b<=1&&cm>0&&cm<=1&&gamma>=0))throw Error('invalid parameters');
 const ms=modes(N),D=ms.map(({l})=>l*l+b*b*k*k),W=ms.map(x=>x.w),H=W.reduce((s,w,i)=>s+w*w/D[i],0),Hgamma=H/(1+gamma*H);
 return {k,b,cm,kappa,gamma,D,W,H,Hgamma,margin:cm*cm-kappa*kappa*Hgamma};
}
// q is canonical longitudinal matter displacement; phi are canonical modes.
// Potential V=1/2(cm²k² q²+sum D phi²+gamma(W.phi)²-2 kappa*k*q*(W.phi)).
function dot(a,b){return a.reduce((s,x,i)=>s+x*b[i],0)}
function force(P,x){let q=x[0],z=0;for(let i=0;i<P.W.length;i++)z+=P.W[i]*x[i+1];return [-P.cm*P.cm*P.k*P.k*q+P.kappa*P.k*z,...P.W.map((w,i)=>-P.D[i]*x[i+1]+w*(P.kappa*P.k*q-P.gamma*z))]}
function energy(P,x,v){return .5*(dot(v,v)-dot(x,force(P,x)))}
function relaxed(P,q){return [q,...P.W.map((w,i)=>P.kappa*P.k*q*w/P.D[i]/(1+P.gamma*P.H))]}
function minimumEigen(P){
 // Below min(D), eliminate modes with rank-one mass correction; lowest eigenvalue
 // is the unique zero of f(z)=cm²k²-z-kappa²k² H(z)/(1+gamma H(z)).
 let f=z=>{let H=P.W.reduce((s,w,i)=>s+w*w/(P.D[i]-z),0);return P.cm*P.cm*P.k*P.k-z-P.kappa*P.kappa*P.k*P.k*H/(1+P.gamma*H)};
 let hi=Math.min(P.cm*P.cm*P.k*P.k,...P.D)-1e-10,lo=-1;while(f(lo)<0)lo*=2;
 if(f(hi)>0)return null;
 for(let i=0;i<100;i++){let m=(hi+lo)/2;if(f(m)>0)lo=m;else hi=m}return (lo+hi)/2;
}
function integrate(P,dt=.005,T=20){
 let x=relaxed(P,.01),v=x.map(()=>0),e0=energy(P,x,v),maxDrift=0,initialNorm=Math.abs(x[0]),samples=[];
 for(let i=0;i<Math.round(T/dt);i++){
  let a=force(P,x);v=v.map((z,j)=>z+.5*dt*a[j]);x=x.map((z,j)=>z+dt*v[j]);a=force(P,x);v=v.map((z,j)=>z+.5*dt*a[j]);
  maxDrift=Math.max(maxDrift,Math.abs(energy(P,x,v)-e0)/Math.max(Math.abs(e0),1e-30));
  if((i+1)%Math.round(1/dt)===0)samples.push({t:(i+1)*dt,q:x[0]});
 }return {dt,T,initialEnergy:e0,maxRelativeEnergyDrift:maxDrift,finalDisplacement:x[0],amplitudeRatio:Math.abs(x[0])/initialNorm,samples};
}
function run(){
 const checks=[];function check(name,ok){checks.push({name,pass:!!ok});if(!ok)throw Error(name)}
 const sel=physical(19,10**-1.3,10**4.45,650),slow=physical(19,10**-1.3,100,650);
 check('comoving does not change static suppression',sel.comoving===sel.static&&sel.static<.02);
 check('slower field improves static retention',slow.static>.75&&slow.static>sel.static);
 const stable=parameters(1,.1,.2,.1,.01),unstable=parameters(1,.1,.2,.3,.09);
 check('stable Schur margin',stable.margin>0);
 check('unstable Schur margin',unstable.margin<0);
 let E=(P,q)=>energy(P,relaxed(P,q),P.W.map(()=>0).concat(0));
 check('completed-square minimum stable',Math.abs(E(stable,.7)-.5*stable.k**2*stable.margin*.7**2)<1e-13);
 check('completed-square minimum unstable',Math.abs(E(unstable,.7)-.5*unstable.k**2*unstable.margin*.7**2)<1e-13);
 let roots=[minimumEigen(stable),minimumEigen(unstable)];
 check('negative mode appears for negative margin',roots[0]>0&&roots[1]<0);
 let scan=[];for(let k of [.01,.1,1,10,100])for(let cm of [.05,.1,.2,.5])for(let a of [.01,.05,.1,.2,.3,.5]){
  let P=parameters(k,.1,cm,a,a*a),v=relaxed(P,.5),en=energy(P,v,v.map(()=>0)),expected=.5*k*k*P.margin*.25;
  if(Math.abs(en-expected)>1e-10*Math.max(1,Math.abs(expected)))throw Error('scan square');
  scan.push({k,cm,kappa:a,margin:P.margin,stable:P.margin>0});
 }
 check('120 Schur-complement numerical identities',scan.length===120);
 let st=integrate(stable),un=integrate(unstable),fine=integrate(unstable,.0025);
 check('stable energy bounded',st.maxRelativeEnergyDrift<1e-4);
 check('unstable displacement grows',un.amplitudeRatio>5);
 check('unstable energy drift small',un.maxRelativeEnergyDrift<.01);
 check('time refinement',Math.abs(un.finalDisplacement-fine.finalDisplacement)/Math.abs(fine.finalDisplacement)<1e-4);
 // At constant background memory gradients, delta U only enters cubic kinetic interactions:
 // evaluate exact kinetic term for perturbation amplitude eps, compare with frozen U.
 function delta(e){let Ut=1/Math.sqrt(1-(.3*e)**2),Ux=.3*e*Ut,pt=.7*e,px=.4*e;return .5*(1-.1**2)*((Ut*pt+Ux*px)**2-pt*pt)}
 let ratios=[.01,.005,.0025].map(e=>delta(e)/delta(e/2));
 check('clock-memory mixing begins at cubic order',ratios.every(x=>Math.abs(x-8)<.05));
 return {checks,selected:sel,slow,roots,stable:{margin:stable.margin,H:stable.H,Hgamma:stable.Hgamma,...st},unstable:{margin:unstable.margin,H:unstable.H,Hgamma:unstable.Hgamma,...un},fine,scan,clockMixingRatios:ratios};
}
if(typeof module!=='undefined')module.exports={response,physical,modes,parameters,force,energy,relaxed,minimumEigen,integrate,run};
if(typeof require!=='undefined'&&typeof module!=='undefined'&&require.main===module)console.log(JSON.stringify(run(),null,2));
