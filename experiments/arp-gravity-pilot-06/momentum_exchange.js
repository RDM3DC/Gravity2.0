// Pilot 06: conservative momentum ledger and dissipative two-fluid control.
// Nonrelativistic homogeneous parcel limit, constant positive inertia.
const KPC=3.085677581491367e19,YEAR=31557600;
function state(t,r,tau,v0=650){
 if(!(r>0&&tau>0&&t>=0))throw Error('domain');
 const x=Math.exp(-t/tau),aligned=-Math.expm1(-t/tau);
 const vm=v0*(1-r/(1+r)*aligned),vx=v0*aligned/(1+r);
 const heat=.5*r/(1+r)*v0*v0*(-Math.expm1(-2*t/tau));
 return {t,r,tau,vm,vx,relative:v0*x,alignment:aligned,recoil:r/(1+r)*aligned,heat,momentum:vm+r*vx,totalEnergy:.5*(vm*vm+r*vx*vx)+heat};
}
function response(p,w){let d=p*p-w*w;return d>=0?1/(1+Math.sqrt(d)):1/Math.sqrt(1-d)}
function physical(L,T,cs,v){let f=T*1e9*YEAR*1000/(L*KPC);return {p:cs*f,w:v*f,static:response(cs*f,0),moving:response(cs*f,v*f)}}
function derivative(y,r,tau){const d=y[0]-y[1],g=r/((1+r)*tau);return [-g*d,g*d/r,g*d*d]}
function rk4(f,y,dt){let a=f(y),b=f(y.map((v,i)=>v+dt*a[i]/2)),c=f(y.map((v,i)=>v+dt*b[i]/2)),d=f(y.map((v,i)=>v+dt*c[i]));return y.map((v,i)=>v+dt*(a[i]+2*b[i]+2*c[i]+d[i])/6)}
function integrate(r,tau,t,n=2000,v0=650){let y=[v0,0,0];for(let i=0;i<n;i++)y=rk4(x=>derivative(x,r,tau),y,t/n);return y}
function modeEnergy(y,r,cm,cx,k){return .5*(y[2]**2+r*y[3]**2+k*k*(cm*cm*y[0]**2+r*cx*cx*y[1]**2))+y[4]}
function acoustic(r,tau,cm,cx,k,dt=.005,T=20){
 let y=[.1,-.02,.2,-.1,0],E0=modeEnergy(y,r,cm,cx,k),g=r/((1+r)*tau),maxError=0,minHeatIncrement=Infinity,maxMechanical=0;
 const f=y=>{let d=y[2]-y[3];return [y[2],y[3],-k*k*cm*cm*y[0]-g*d,-k*k*cx*cx*y[1]+g*d/r,g*d*d]};
 for(let i=0;i<Math.round(T/dt);i++){let old=y[4];y=rk4(f,y,dt);maxError=Math.max(maxError,Math.abs(modeEnergy(y,r,cm,cx,k)/E0-1));minHeatIncrement=Math.min(minHeatIncrement,y[4]-old);maxMechanical=Math.max(maxMechanical,(modeEnergy(y,r,cm,cx,k)-y[4])/E0)}
 return {r,tau,cm,cx,k,dt,T,maxError,minHeatIncrement,maxMechanical,final:y};
}
function run(){
 const checks=[];function check(name,ok){checks.push({name,pass:!!ok});if(!ok)throw Error(name)}
 const T=10**-1.3,L=19,cs=148,v0=650,required=.9,recoilLimit=.01,tau=T/Math.log(10),rLimit=recoilLimit/(required-recoilLimit);
 const scan=[];for(let r of [.0001,.001,.01,.1,1,10,100])for(let t of [0,.1,1,2,5,10]){let s=state(t,r,1,v0);scan.push(s)}
 check('42 exact momentum identities',scan.every(s=>Math.abs(s.momentum/v0-1)<1e-12));
 check('42 exact energy identities',scan.every(s=>Math.abs(s.totalEnergy/(.5*v0*v0)-1)<1e-12));
 check('nonnegative heat',scan.every(s=>s.heat>=0));
 check('relative velocity decays exponentially',scan.every(s=>Math.abs((s.vm-s.vx)-s.relative)<1e-10));
 check('recoil identity',scan.every(s=>Math.abs((v0-s.vm)/v0-s.recoil)<1e-12));
 const edge=state(T,rLimit,tau,v0);
 check('90 percent alignment threshold',Math.abs(edge.alignment-.9)<1e-12);
 check('1 percent recoil threshold',Math.abs(edge.recoil-.01)<1e-12);
 check('larger inertia violates illustrative recoil limit',state(T,2*rLimit,tau,v0).recoil>.01);
 const ode=[];for(let r of [.001,.01,.1,1,10])for(let t of [.1,1,5]){
  const y=integrate(r,1,t),s=state(t,r,1,v0),err=Math.max(Math.abs(y[0]-s.vm)/v0,Math.abs(y[1]-s.vx)/v0,Math.abs(y[2]-s.heat)/(.5*v0*v0));
  ode.push({r,t,error:err})
 }
 check('15 independent RK4 integrations',ode.every(a=>a.error<1e-9));
 const waves=[];for(let r of [.01,.1,1])for(let k of [.1,1,3])waves.push(acoustic(r,.7,.2,.1,k));
 check('nine acoustic energy ledgers',waves.every(a=>a.maxError<1e-8));
 check('acoustic mechanical energy not increasing',waves.every(a=>a.maxMechanical<=1+1e-10&&a.minHeatIncrement>=-1e-14));
 const fine=acoustic(.1,.7,.2,.1,3,.0025);
 check('acoustic time refinement',Math.max(...fine.final.map((x,i)=>Math.abs(x-waves.find(a=>a.r===.1&&a.k===3).final[i])))<1e-8);
 const initial=physical(L,T,cs,v0),end=physical(L,T,cs,edge.relative);
 check('frozen response diagnostic increases in selected case',end.moving>initial.moving);
 const cases=[.001,.01,rLimit,.1,1,5].map(r=>({...state(T,r,tau,v0),heatFraction:state(T,r,tau,v0).heat/(.5*v0*v0)}));
 // Covariant algebra: Q_m=G(U_x-gamma_rel U_m), Q_x=-Q_m, metric -+++.
 let cov=[];for(let a of [-.4,0,.3])for(let b of [-.5,0,.6]){
  let u=[1/Math.sqrt(1-a*a),a/Math.sqrt(1-a*a)],v=[1/Math.sqrt(1-b*b),b/Math.sqrt(1-b*b)],dot=(x,y)=>-x[0]*y[0]+x[1]*y[1],g=-dot(u,v),q=v.map((x,i)=>x-g*u[i]);
  cov.push({a,b,g,matterHeating:-dot(u,q),mediumHeating:dot(v,q),expected:g*g-1})
 }
 check('nine covariant projection and heating identities',cov.every(x=>Math.abs(x.matterHeating)<1e-14&&Math.abs(x.mediumHeating-x.expected)<1e-14&&x.mediumHeating>=-1e-14));
 return {checks,selected:{L,T,cs,v0,tau,rLimit,initial,end,edge,cases},scan,ode,waves,fine,cov,maxODEError:Math.max(...ode.map(x=>x.error)),maxWaveEnergyError:Math.max(...waves.map(x=>x.maxError))};
}
if(typeof module!=='undefined')module.exports={state,response,physical,integrate,acoustic,run};
if(typeof require!=='undefined'&&typeof module!=='undefined'&&require.main===module)console.log(JSON.stringify(run(),null,2));
