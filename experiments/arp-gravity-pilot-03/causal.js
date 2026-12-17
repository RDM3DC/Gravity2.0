// Dimensionless tau=mu*t, p=c*k/mu, lambda=mass frequency/mu.
// Positive canonical scalar continuum, externally prescribed source J.
const C=299792458,KPC=3.085677581491367e19,YEAR=31557600;
function weight(l){return 2/Math.PI*l*l/(1+l*l)}
function transfer(s,p){if(s<0||p<0)throw Error('nonnegative real Laplace argument and wave number required');return 1/(1+Math.hypot(s,p))}
function simpson(f,L=1000,h=.02){let n=2*Math.ceil(L/(2*h)),d=L/n,z=f(0)+f(L);for(let i=1;i<n;i++)z+=(i%2?4:2)*f(i*d);return z*d/3}
function finiteTransfer(s,p,L=1000,h=.02){const q=Math.hypot(s,p);return simpson(l=>l===0&&q===0?2/Math.PI:weight(l)/(l*l+q*q),L,h)}
function finiteStep(t,p,L=1000,h=.02){if(t<0)return 0;return simpson(l=>{let q=Math.hypot(l,p);return q===0?0:weight(l)*2*Math.sin(q*t/2)**2/(q*q)},L,h)}
function arpStep(t){return t>0?-Math.expm1(-t):0}
function pulse(S,t,a,b){return S(t-a)-S(t-b)}
function history(S,t){let early=pulse(S,t,0,1),late=pulse(S,t,2,3);return {early,late,difference:late-early}}
function pPhysical(Lkpc,Tgyr){return C*Tgyr*1e9*YEAR/(Lkpc*KPC)}
function run(){let checks=[];function check(name,ok){checks.push({name,pass:!!ok});if(!ok)throw Error(name)}
const cutoff=1000,tail=2/(Math.PI*cutoff),laplace=[];
for(let s of [0,.1,1,3,10])for(let p of [0,.1,1,3,10,100]){let exact=transfer(s,p),numeric=finiteTransfer(s,p,cutoff);laplace.push({s,p,exact,numeric,error:Math.abs(numeric-exact)})}
check('30 positive-spectrum Laplace integrals obey cutoff bound',laplace.every(r=>r.error<=tail+1e-9&&r.numeric<=r.exact+1e-9));
check('all sampled spectral weights nonnegative',[0,.1,1,10,1000].every(l=>weight(l)>=0));
check('homogeneous Laplace response equals ARP',[0,.1,1,10].every(s=>transfer(s,0)===1/(1+s)));
const steps=[.1,.25,.5,1,2,4,8].map(t=>({t,exact:arpStep(t),numeric:finiteStep(t,0,cutoff)}));
check('7 homogeneous steps obey analytic cutoff bound',steps.every(r=>Math.abs(r.numeric-r.exact)<=2*tail+1e-8));
const histories=[0,.1,1,3,10,100].map(p=>({p,...history(t=>finiteStep(t,p,cutoff),4),staticGain:transfer(0,p),historyBound:4*transfer(0,p)}));
const arp=history(arpStep,4);
check('equal present-day source, nonzero homogeneous history difference',arp.difference>.2&&arp.difference<.21);
check('homogeneous history matches continuum within cutoff bound',Math.abs(histories[0].difference-arp.difference)<=4*2*tail+1e-8);
check('6 finite spatial histories satisfy uniform pulse bound',histories.every(r=>Math.abs(r.difference)<=r.historyBound+1e-8));
check('no response before source',finiteStep(-1,3)===0);
const coarse=finiteStep(4,3,cutoff,.02),fine=finiteStep(4,3,cutoff,.01);
check('quadrature refinement at nonzero p',Math.abs(coarse-fine)<1e-8);
check('half-response tradeoff',transfer(0,1)===.5&&transfer(0,10)<.1);
const physical=[];for(let T of [.01,.1,1])for(let L of [1,10,100]){let p=pPhysical(L,T);physical.push({Lkpc:L,Tgyr:T,p,staticGain:transfer(0,p),historyBound:4*transfer(0,p),halfResponseMaxYears:L*KPC/C/YEAR})}
check('galactic one Gyr ten kpc suppression',physical.find(r=>r.Lkpc===10&&r.Tgyr===1).staticGain<.00004);
return {cutoff,laplace,steps,histories,arp,physical,checks,maxLaplaceError:Math.max(...laplace.map(r=>r.error)),maxStepError:Math.max(...steps.map(r=>Math.abs(r.numeric-r.exact))),quadratureDifference:Math.abs(coarse-fine)}
}
if(typeof module!=='undefined')module.exports={weight,transfer,finiteTransfer,finiteStep,arpStep,pulse,history,pPhysical,run};
if(typeof require!=='undefined'&&typeof module!=='undefined'&&require.main===module)console.log(JSON.stringify(run(),null,2));
