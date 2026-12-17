// Pilot 14: action-derived Newtonian Hessian screening; GQUMOND class.
// All local variables dimensionless in r_M=sqrt(GM/a0), a0; physical outputs SI.
const A0=1.3638810639891551e-10,GM=1.32712440018e20,PC=3.085677581491367e16,AU=149597870700,RM=Math.sqrt(GM/A0);
function nu(y){return 2/(y*(1+Math.sqrt(1+4/y)))}
function Q(y){if(y===0)return 0;if(y<.001)return 4/3*y**1.5-.5*y*y+.1*y**2.5-y**3.5/224+y**4.5/2304;let s=Math.sqrt(y*y+4*y);return .5*((y+2)*4*y/(s+y)+2*y-4*Math.acosh(1+y/2))}
function gauss(n){let z=[],w=[];for(let i=0;i<Math.ceil(n/2);i++){let x=Math.cos(Math.PI*(i+.75)/(n+.5)),d;for(let j=0;j<30;j++){let a=1,b=x;for(let k=2;k<=n;k++){let c=((2*k-1)*x*b-(k-1)*a)/k;a=b;b=c}d=n*(x*b-a)/(x*x-1);let dx=b/d;x-=dx;if(Math.abs(dx)<2e-16)break}let wt=2/((1-x*x)*d*d);z.push(-x);w.push(wt);if(i!==n-1-i){z.push(x);w.push(wt)}}return {z,w}}
function gate(v,L){let S=1/(1+6*L*L*v**6);return {S,SH:-L*L*S*S}}
function quad(e,pc,n=96,V=1000){let L=pc*PC/RM,g=gauss(n),r=gauss(12),s=0,t=0,logS=Math.log(Math.sqrt(e)),cuts=[Math.log(1e-6)];for(let j=1;j<=96;j++)cuts.push(Math.log(1e-6)+j*(Math.log(V)-Math.log(1e-6))/96);cuts.push(logS,logS-.01,logS+.01,logS-.1,logS+.1);cuts.sort((a,b)=>a-b);
 for(let i=1;i<cuts.length;i++){let a=cuts[i-1],b=cuts[i],h=(b-a)/2,m=(a+b)/2;if(!h)continue;for(let j=0;j<r.z.length;j++){let v=Math.exp(m+h*r.z[j]),v2=v*v,ang=0,ang2=0,ref=nu(Math.hypot(e,v2)),refQ=Q(Math.hypot(e,v2)),{S,SH}=gate(v,L);
 for(let k=0;k<g.z.length;k++){let u=g.z[k],y=Math.sqrt((e-v2)**2+2*e*v2*(1+u)),p2=(3*u*u-1)/2;ang+=g.w[k]*(nu(y)-ref)*(e*(3*u-5*u**3)+v2*(1-3*u*u));ang2+=g.w[k]*(Q(y)-refQ)*p2}
 s+=h*r.w[j]*v*(-2.25*S*ang);t+=h*r.w[j]*v*54*SH*v**4*ang2}}
 let scale=A0/RM*1e27;return {e,pc,n,V,Q2:(s+t)*scale,grad:s*scale,hessian:t*scale}}
function spherical(r,L){let y=1/r**2,{S,SH}=gate(1/r,L),Sp=6*S*(1-S)/r,Tp=-L*L*(2*S*Sp*Q(y)-4*S*S*nu(y)/r**5);return {r,L,boost:1+S*nu(y)+2*Tp/r,base:1+nu(y),S,extra:2*Tp/r}}
function run(){let checks=[];function check(n,v){checks.push({name:n,pass:!!v});if(!v)throw Error(n)}
 let fd=[1e-6,1e-4,.01,.1,1,10,100,1e5].map(y=>{let h=y*1e-5,d=(Q(y+h)-Q(y-h))/(4*y*h);return {y,d,exact:nu(y),err:Math.abs(d/nu(y)-1)}});check('eight action primitive derivative tests',fd.every(x=>x.err<1e-6));
 let rows=[];for(let pc of [0,.03,.1,.3,1,3,10,30,100])for(let e of [.5,1,1.5,2]){let a=quad(e,pc,96),b=quad(e,pc,192);rows.push({...b,coarse:a.Q2,refinement:Math.abs(a.Q2-b.Q2)})}
 check('36 quadrupole angular refinement checks',rows.every(x=>x.refinement<.001));
 check('ordinary QUMOND reproduces Pilot 13 simple control',rows.filter(x=>x.pc===0).every((x,i)=>Math.abs(x.Q2-[18.9826788654,34.7933610142,48.6672478553,61.1490680769][i])<.001));
 check('Hessian derivative vanishes at zero scale',rows.filter(x=>x.pc===0).every(x=>x.hessian===0));
 check('nonzero Hessian contribution included',rows.filter(x=>x.pc===1).every(x=>Math.abs(x.hessian)>1e-5));
 let refined=[.3,1,3,10,30].map(pc=>{let a=quad(1,pc,192,1000),b=quad(1,pc,384,2000);return {...b,error:Math.abs(a.Q2-b.Q2)}});check('five radial cutoff and angular refinement checks',refined.every(x=>x.error<.001));
 let galaxies=[];for(let pc of [.3,1,3,10,30,100])for(let mass of [1e6,1e8,5e10])for(let rKpc of [.1,1,5,10,20,50]){let rm=RM*Math.sqrt(mass),s=spherical(rKpc*1000*PC/rm,pc*PC/rm);galaxies.push({pc,mass,rKpc,...s,relativeSpeedChange:Math.sqrt(s.boost/s.base)-1})}
 check('108 isolated spherical action-derived galaxy points',galaxies.length===108&&galaxies.every(x=>x.boost>0));
 check('asymptotic BTFR retained',Math.abs(spherical(1e5,100).boost/1e5-1)<1e-5);
 let solar=[];for(let pc of [1,3,10,30,100])for(let au of [1,9.537,30.07,100,1000]){let s=spherical(au*AU/RM,pc*PC/RM);solar.push({pc,au,...s,radialAnomaly:A0*(s.boost-1)/(s.r*s.r)})}
 const feasible=[.03,.1,.3,1,3,10,30,100].filter(pc=>rows.filter(x=>x.pc===pc).every(x=>x.Q2>=-2&&x.Q2<=5.2)&&galaxies.filter(x=>x.pc===pc&&x.mass===5e10&&x.rKpc>=1).length===5&&galaxies.filter(x=>x.pc===pc&&x.mass===5e10&&x.rKpc>=1).every(x=>Math.abs(x.relativeSpeedChange)<.01));
 check('at least one restricted design gate pass',feasible.length>0);
 return {checks,rows,refined,galaxies,solar,feasible,fd,RM_AU:RM/AU,RM_pc:RM/PC,maxRefinement:Math.max(...rows.map(x=>x.refinement))};
}
if(typeof module!=='undefined')module.exports={nu,Q,gate,quad,spherical,run};
if(typeof require!=='undefined'&&typeof module!=='undefined'&&require.main===module)console.log(JSON.stringify(run(),null,2));
