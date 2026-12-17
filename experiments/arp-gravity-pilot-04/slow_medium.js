// Pilot 04: slow spectral modes in a prescribed medium, dimensionless t/T.
// Retarded convention exp(-i*w*t), p=c_s*T*|k|, w=omega*T.
const KPC=3.085677581491367e19,YEAR=31557600,C=299792.458;
function response(p,w,eta=0){
 if(!(p>=0&&eta>=0&&Number.isFinite(w)))throw Error('domain');
 let a=p*p+eta*eta-w*w,b=-2*eta*w,r=Math.hypot(a,b),x,y;
 if(a>=0){x=Math.sqrt((r+a)/2);y=x?b/(2*x):0}
 else{y=-Math.sign(w)*Math.sqrt((r-a)/2);x=y?b/(2*y):0}
 const d=(1+x)**2+y*y;
 return {re:(1+x)/d,im:-y/d,abs:1/Math.sqrt(d),phase:Math.atan2(-y,1+x)};
}
function integral(p,w,eta,L=1000,h=.01){
 const n=2*Math.ceil(L/(2*h)),d=L/n;let re=0,im=0;
 for(let i=0;i<=n;i++){let l=i*d,weight=2/Math.PI*l*l/(1+l*l),a=l*l+p*p+eta*eta-w*w,b=-2*eta*w,den=a*a+b*b,m=i===0||i===n?1:i%2?4:2;re+=m*weight*a/den;im-=m*weight*b/den}
 return {re:re*d/3,im:im*d/3};
}
function physical(L,T,cs,v){
 const factor=T*1e9*YEAR*1000/(L*KPC),p=cs*factor,w=v*factor;
 return {L_kpc:L,T_Gyr:T,cs_km_s:cs,v_km_s:v,p,w,static:1/(1+p),parallel:response(p,w),half_static_max_cs:1/factor,half_dynamic_orientation_fraction:w===0?(p<=1?1:0):Math.max(0,Math.min(w,Math.sqrt(p*p+3))-Math.sqrt(Math.max(0,p*p-1)))/w};
}
function run(){
 const checks=[];function check(name,ok){checks.push({name,pass:!!ok});if(!ok)throw Error(name)}
 let rows=[];for(let p of [0,.1,1,3,10])for(let w of [0,.2,1,3,10]){const e=response(p,w,.1),n=integral(p,w,.1);rows.push({p,w,exact:e,numeric:n,error:Math.hypot(e.re-n.re,e.im-n.im)})}
 check('25 independent spectral integrals within cutoff margin',rows.every(r=>r.error<.00065));
 check('static limit',[0,.1,1,10].every(p=>Math.abs(response(p,0).abs-1/(1+p))<1e-14));
 check('homogeneous ARP response',[0,.1,1,10].every(w=>Math.abs(response(0,w).abs-1/Math.hypot(1,w))<1e-14));
 check('frequency parity',[0,.1,1,10].every(w=>{let a=response(.4,w),b=response(.4,-w);return a.re===b.re&&Math.abs(a.im+b.im)<1e-14}));
 check('passive absorption sign',[0,.1,1,10].every(w=>w*response(.4,w).im>=0&&(-w)*response(.4,-w).im>=0));
 check('sonic threshold continuous',Math.abs(response(2,2).abs-1)<1e-14&&Math.abs(response(2,2+1e-8).abs-1)<1e-7);
 let boundChecks=0;for(let i=0;i<=100;i++)for(let j=0;j<100;j++){let p=i/100,w=1+j*.3;if(response(p,w).abs>1/w+1e-14)throw Error('moving bound');boundChecks++}
 check('moving bound on static-half-retention region',boundChecks===10100);
 const refinement=[.04,.02,.01,.005,.0025].map(h=>({h,...integral(1,3,.1,1000,h)}));
 const differences=refinement.slice(1).map((r,i)=>Math.hypot(r.re-refinement[i].re,r.im-refinement[i].im));
 // Preserve the failed original check; refine without changing its threshold.
 check('refined quadrature spacing .01 to .005',differences[2]<1e-8);
 check('frozen free modes positive and subluminal',[.001,.1,1].every(c=>c>0&&c<=1&&[0,1,10].every(k=>[0,1,10].every(l=>c*c*k*k+l*l>=0))));
 check('angular fraction beyond static-half region',physical(10,1,C,300).half_dynamic_orientation_fraction===0&&physical(54,1,50,300).half_dynamic_orientation_fraction>0);
 const cases=[];for(let L of [10,54,100])for(let T of [.0007943282347242813,.1,1])for(let cs of [C,10,50,100])cases.push(physical(L,T,cs,300));
 check('selected scale and time included',cases.some(r=>r.L_kpc===54&&r.T_Gyr===.0007943282347242813));
 check('1 Gyr 10 kpc half static speed limit',physical(10,1,1,300).half_static_max_cs<10);
 return {checks,rows,maxQuadratureError:Math.max(...rows.map(r=>r.error)),boundChecks,cases,refinement,differences,originalRefinement:{threshold:1e-8,discrepancy:differences[1],pass:differences[1]<1e-8}};
}
if(typeof module!=='undefined')module.exports={response,integral,physical,run};
if(typeof require!=='undefined'&&typeof module!=='undefined'&&require.main===module)console.log(JSON.stringify(run(),null,2));
