const {direct}=require('../v23/spacetime');
const TOL=1e-7;
function grid(nr=32,nt=48){const p=[];for(let i=0;i<nr;i++)for(let j=0;j<nt;j++)p.push([2.01*Math.pow(40/2.01,i/(nr-1)),.08+(Math.PI-.16)*j/(nt-1)]);return p}
function coefficients(p){return p.map(([r,t])=>[r*r,2*r,Math.sin(t)**2,Math.cos(t)**2,r*r-2*r])}
function exact(c,a,out,k){const [r2,d,s,q,d0]=c,A=a*a,S=r2+A*q,D=d0+A;out[k]=-1+d/S;out[k+1]=-d*a*s/S;out[k+2]=S/D;out[k+3]=S;out[k+4]=(r2+A+d*A*s/S)*s}
function gate(c,a,v,k,tol=TOL){const [r2,d,s,q,d0]=c,A=a*a,S=r2+A*q,D=d0+A;const res=[v[k]*S+S-d,v[k+1]*S+d*a*s,v[k+2]*D-S,v[k+3]-S,v[k+4]*S-(r2+A)*s*S-d*A*s*s];const den=[S,S,D,1,S];for(let j=0;j<5;j++)if(!Number.isFinite(res[j])||Math.abs(res[j])>den[j]*Math.max(1,Math.abs(v[k+j]))*tol/(2*(1+tol)))return false;return true}
function engine(points,mode){const cs=mode==='direct'?null:coefficients(points),cache=[];const stats={exact:0,hits:0,accepted:0,rejected:0,gatePoints:0};function build(a){const out=new Float64Array(points.length*5);for(let i=0;i<points.length;i++){if(cs)exact(cs[i],a,out,i*5);else out.set(direct(a,...points[i]),i*5)}stats.exact++;return out}
function frame(a){if(!Number.isFinite(a)||Math.abs(a)>=1)throw Error('subextremal spin required');const x=Math.abs(a),sgn=a<0?-1:1;if(mode==='direct'||mode==='spatial')return {v:build(a),sign:1};const idx=cache.findIndex(c=>c.x===x);if(idx>=0){const c=cache.splice(idx,1)[0];cache.push(c);stats.hits++;return {v:c.v,sign:sgn}}
if(mode==='gated'&&cache.length===2){const [l,h]=[...cache].sort((a,b)=>a.x-b.x);if(l.x<x&&x<h.x){const w=(x-l.x)/(h.x-l.x),v=new Float64Array(points.length*5);let ok=true;for(let i=0;i<points.length;i++){const k=i*5;for(let j=0;j<5;j++)v[k+j]=l.v[k+j]+w*(h.v[k+j]-l.v[k+j]);stats.gatePoints++;if(!gate(cs[i],x,v,k)){ok=false;break}}if(ok){stats.accepted++;return {v,sign:sgn}}stats.rejected++}}
const v=build(x);if(cache.length===2)cache.shift();cache.push({x,v});return {v,sign:sgn}}
return {frame,stats,keys:()=>cache.map(c=>c.x)}}
function workloads(){return {repeat:Array.from({length:120},(_,i)=>[.3,-.3,.9,-.9][i%4]),bracket:[.7,.7001,...Array.from({length:118},(_,i)=>(i%2?-1:1)*(.7+.0001*((i%29+1)/30)))],drift:Array.from({length:120},(_,i)=>.1+.85*i/119),abrupt:Array.from({length:120},(_,i)=>.998*Math.sin(i*2.39996323))}}
module.exports={TOL,grid,coefficients,exact,gate,engine,workloads};
