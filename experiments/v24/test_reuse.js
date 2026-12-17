const test=require('node:test'),assert=require('node:assert/strict'),F=require('./reuse'),{direct,err}=require('../v23/spacetime');
const p=F.grid(4,5),c=F.coefficients(p);function check(a,z){for(let i=0;i<p.length;i++){const v=Array.from(z.v.slice(5*i,5*i+5));v[1]*=z.sign;assert.ok(err(v,direct(a,...p[i]))<=F.TOL)}}
test('coefficient exact matches direct',()=>{const e=F.engine(p,'spatial');for(const a of [-.998,0,.7,.998])check(a,e.frame(a))});
test('spin parity',()=>{const e=F.engine(p,'lru');let a=e.frame(.9),b=e.frame(-.9);assert.equal(a.v,b.v);assert.equal(b.sign,-1);check(-.9,b)});
test('exact cache LRU eviction',()=>{const e=F.engine(p,'lru');[.2,.3,.2,.4].forEach(a=>e.frame(a));assert.deepEqual(e.keys(),[.2,.4]);assert.equal(e.stats.hits,1)});
test('gate exact acceptance',()=>{for(const a of [0,.9]){let v=new Float64Array(5);F.exact(c[0],a,v,0);assert.ok(F.gate(c[0],a,v,0))}});
test('gate rejects corrupted components',()=>{for(let j=0;j<5;j++){let v=new Float64Array(5);F.exact(c[0],.9,v,0);v[j]+=Math.max(1,Math.abs(v[j]))*.001;assert.equal(F.gate(c[0],.9,v,0),false)}});
test('gate rejects NaN',()=>assert.equal(F.gate(c[0],.9,[NaN,0,0,0,0],0),false));
test('close bracket accepted without promotion',()=>{let e=F.engine(p,'gated');e.frame(.7);e.frame(.7001);check(.70005,e.frame(.70005));assert.equal(e.stats.accepted,1);assert.deepEqual(e.keys(),[.7,.7001])});
test('wide bracket rollback equals exact LRU fallback',()=>{let e=F.engine(p,'gated'),b=F.engine(p,'lru');for(const a of [.1,.9,.5]){let x=e.frame(a),y=b.frame(a);assert.deepEqual(x.v,y.v)}assert.equal(e.stats.rejected,1);assert.deepEqual(e.keys(),b.keys())});
test('outside bracket abstains',()=>{let e=F.engine(p,'gated');[.1,.2,.3].forEach(a=>e.frame(a));assert.equal(e.stats.accepted+e.stats.rejected,0)});
test('invalid spin rejected',()=>assert.throws(()=>F.engine(p,'gated').frame(1)));
test('all workload frames audited on small grid',()=>{for(let s of Object.values(F.workloads()))for(let mode of ['direct','spatial','lru','gated']){let e=F.engine(p,mode);for(let a of s)check(a,e.frame(a));assert.equal(e.stats.exact+e.stats.hits+e.stats.accepted,s.length)}});
