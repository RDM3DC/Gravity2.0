const V=require('../v24/reuse');
// r>=R>2, any theta away from coordinate poles, 0<=lo<=a<=hi<1.
// Bounds on |component''(y)| / max(1,|component(x)|), for ANY x,y in bracket.
function bounds(R,lo,hi){
 if(!(R>2&&lo>=0&&hi>=lo&&hi<1))throw Error('invalid region');
 const d=R*(R-2)+lo*lo, k=1+(hi*hi-lo*lo)/d;
 const r2=R*R, fp=2*hi/r2**2, fpp=2/r2**2+8*hi*hi/r2**3;
 return [2*R*fpp,2*R*(2*fp+hi*fpp),k*(2/d+8*hi*hi/(d*d)),2/r2,2/r2+2/R*(2/r2+4*hi*fp+hi*hi*fpp)];
}
function certificate(R,lo,hi){return (hi-lo)**2/8*Math.max(...bounds(R,lo,hi))}
function engine(points){const cs=V.coefficients(points),R=Math.min(...points.map(p=>p[0])),cache=[];const stats={exact:0,hits:0,accepted:0,rejected:0,gatePoints:0,regionChecks:0};
 function build(a){const v=new Float64Array(points.length*5);for(let i=0;i<points.length;i++)V.exact(cs[i],a,v,i*5);stats.exact++;return v}
 function frame(a){if(!Number.isFinite(a)||Math.abs(a)>=1)throw Error('subextremal spin required');const x=Math.abs(a),sign=a<0?-1:1;let idx=cache.findIndex(c=>c.x===x);if(idx>=0){const c=cache.splice(idx,1)[0];cache.push(c);stats.hits++;return {v:c.v,sign,bound:0}}
 if(cache.length===2){let l=cache[0],h=cache[1];if(l.x>h.x)[l,h]=[h,l];if(l.x<x&&x<h.x){stats.regionChecks++;const bound=certificate(R,l.x,h.x);if(bound<=V.TOL/2){const w=(x-l.x)/(h.x-l.x),u=l.v,z=h.v,v=new Float64Array(u.length);for(let j=0,n=v.length;j<n;j+=5){v[j]=u[j]+w*(z[j]-u[j]);v[j+1]=u[j+1]+w*(z[j+1]-u[j+1]);v[j+2]=u[j+2]+w*(z[j+2]-u[j+2]);v[j+3]=u[j+3]+w*(z[j+3]-u[j+3]);v[j+4]=u[j+4]+w*(z[j+4]-u[j+4]);}stats.accepted++;return {v,sign,bound}}stats.rejected++}}
 const v=build(x);if(cache.length===2)cache.shift();cache.push({x,v});return {v,sign,bound:0}}
 return {frame,stats,keys:()=>cache.map(c=>c.x)};
}
module.exports={bounds,certificate,engine};
