// Run node audit.cjs > results.json. Reuse the parent solver without editing it.
const fs=require('node:fs'),assert=require('node:assert/strict')
const src=fs.readFileSync(require.resolve('../arp-gravity-pilot-20/principal_detune.js'),'utf8')
const marker='rmax=Math.max(1e4,1e4*L*L)'
assert(src.includes(marker))
const run=Function('factor','mass','eps','cells',src.slice(0,src.indexOf('function principal(')).replace(marker,'rmax=factor*Math.max(1e4,1e4*L*L)')+`
 EPS=eps
 const rm=RM*Math.sqrt(mass), L=10*PC/rm
 const n=Math.ceil(cells*Math.log10(factor*Math.max(1e4,1e4*L*L)/1e-4))
 const s=solve(L,n)
 assertValid(s)
 function assertValid(t){if(!(t.res<2e-7&&t.w.every(x=>x>=0&&x<1)))throw Error([mass,eps,factor,t.res])}
 return {outerKpc:s.rmax*rm/PC/1000,res:s.res,n,at(kpc){
 const x=kpc*1000*PC/rm
 if(x<s.rmin||x>s.rmax)return null
 return 1/x**2+interp(s,x)
 }}
`)
const radii=Array.from({length:101},(_,i)=>.1*2000**(i/100))
const rows=[]
for(const mass of [1e4,3e4,1e5,3e5,1e6,3e6,1e7,1e8,5e10]){
 const trials=[]
 for(const [factor,cells] of [[1,400],[10,400],[100,400],[100,800]]){
   const [a,b]=[0,1e-6].map(e=>run(factor,mass,e,cells))
   const loss=radii.map(r=>a.at(r)===null?null:100*(1-Math.sqrt(b.at(r)/a.at(r))))
   const first=loss.findIndex(x=>x>=1)
   trials.push({factor,cells,n:a.n,outerKpc:a.outerKpc,res:Math.max(a.res,b.res),firstMissKpc:first<0?null:radii[first],loss})
 }
 const diff=(i,j)=>Math.max(...trials[i].loss.flatMap((x,k)=>x===null||trials[j].loss[k]===null?[]:[Math.abs(x-trials[j].loss[k])]))
 const fine=trials[3]
 assert(fine.loss.every(x=>x!==null&&Number.isFinite(x)))
 rows.push({mass,baseExcluded:trials[0].loss.filter(x=>x===null).length,boundaryPP:diff(1,2),resolutionPP:diff(2,3),maxLossPct:Math.max(...fine.loss),pass:Math.max(...fine.loss)<1,trials})
}
console.log(JSON.stringify({epsilon:1e-6,ellPc:10,radiiKpc:radii,rows},null,2))
