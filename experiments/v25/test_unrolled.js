const test=require('node:test'),A=require('node:assert/strict'),R=require('./region_unrolled'),V=require('../v24/reuse'),{direct,err}=require('../v23/spacetime');
const p=V.grid(5,7);function check(a,z){for(let i=0;i<p.length;i++){let v=Array.from(z.v.slice(5*i,5*i+5));v[1]*=z.sign;A.ok(err(v,direct(a,...p[i]))<=V.TOL)}}
test('domain',()=>{A.throws(()=>R.bounds(2,0,.5));A.throws(()=>R.bounds(3,.5,.2));A.throws(()=>R.bounds(3,0,1))});
test('zero width',()=>A.equal(R.certificate(2.01,.7,.7),0));
test('small bracket passes',()=>A.ok(R.certificate(2.01,.7,.7001)<V.TOL/2));
test('wide bracket fails',()=>A.ok(R.certificate(2.01,.1,.9)>V.TOL/2));
test('accept no per-point gate',()=>{let e=R.engine(p);e.frame(.7);e.frame(.7001);let z=e.frame(.70005);check(.70005,z);A.ok(z.bound>0);A.equal(e.stats.gatePoints,0);A.equal(e.stats.accepted,1);A.deepEqual(e.keys(),[.7,.7001])});
test('rollback exact',()=>{let e=R.engine(p),b=V.engine(p,'lru');for(let a of [.1,.9,.5])A.deepEqual(e.frame(a).v,b.frame(a).v);A.equal(e.stats.rejected,1);A.deepEqual(e.keys(),b.keys())});
test('spin parity',()=>{let e=R.engine(p);e.frame(.7);e.frame(.7001);let z=e.frame(-.70005);check(-.70005,z);A.equal(z.sign,-1)});
test('invalid spin',()=>A.throws(()=>R.engine(p).frame(1)));
test('cache exact hit',()=>{let e=R.engine(p);let a=e.frame(.8),b=e.frame(-.8);A.equal(a.v,b.v);A.equal(e.stats.hits,1)});
test('whole continuous region sampled independently',()=>{for(let lo of [0,.01,.3,.7,.95])for(let width of [.0001,.001,.02]){let hi=lo+width,B=R.certificate(2.01,lo,hi);for(let i=0;i<100;i++){let r=2.01+40*(i/99)**3,t=.001+(Math.PI-.002)*((i*37%101)/101),w=(i%19+1)/20,x=lo+w*width,l=direct(lo,r,t),h=direct(hi,r,t);A.ok(err(l.map((a,j)=>a+w*(h[j]-a)),direct(x,r,t))<=B+2e-14)}}});
test('all v24 workloads',()=>{for(let seq of Object.values(V.workloads())){let e=R.engine(p);for(let a of seq)check(a,e.frame(a));A.equal(e.stats.exact+e.stats.hits+e.stats.accepted,seq.length)}});
