const R=require('./regional'),A=require('node:assert/strict'),test=require('node:test');const p=R.setup(100,50);function check(a,z){for(let i=0;i<p.nr;i++)for(let j=0;j<p.nt;j++){let ref=R.direct(a,p.r[i],p.t[j]),k=(i*p.nt+j)*5;for(let c=0;c<5;c++)A.ok(Math.abs(z.v[k+c]*(c===1?z.sign:1)-ref[c])/Math.max(1,Math.abs(ref[c]))<=R.TOL)}}
test('all modes exact first frame',()=>{for(const m of ['exact','whole','subdivision'])check(.9,R.engine(p,m).frame(.9))});
test('spin sign cache reuse',()=>{let e=R.engine(p,'subdivision');let a=e.frame(.9),b=e.frame(-.9);A.equal(a.v,b.v);check(-.9,b)});
test('near high spin accepted',()=>{let e=R.engine(p,'subdivision');e.frame(.94);e.frame(.9401);check(.94005,e.frame(.94005));A.equal(e.stats.whole,1)});
test('mixed block plan',()=>{let q=R.plan(p,.1,.103,'subdivision',5);A.ok(q.some(x=>x.pass)&&q.some(x=>!x.pass))});
test('partial reuse and anchor retention',()=>{let e=R.engine(p,'subdivision',5);e.frame(.1);e.frame(.103);check(.1015,e.frame(.1015));A.equal(e.stats.partial,1);A.deepEqual(e.keys(),[.1,.103])});
test('wide rollback exact',()=>{let e=R.engine(p,'subdivision');e.frame(.1);e.frame(.9);let z=e.frame(.5);check(.5,z);A.equal(e.stats.rejected,1);A.deepEqual(e.keys(),[.9,.5])});
test('invalid spin',()=>A.throws(()=>R.engine(p,'exact').frame(1)));
test('all workloads',()=>{for(let seq of Object.values(R.workloads()))for(let m of ['exact','whole','subdivision']){let e=R.engine(p,m);for(let a of seq)check(a,e.frame(a));A.equal(e.stats.exactPoints+e.stats.reusedPoints,seq.length*p.nr*p.nt)}});
