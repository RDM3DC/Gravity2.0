// M=G=c=1. Fixed matched Boyer-Lindquist coordinates, r>2, off axis.
function base(r,t){return [Math.sqrt(1-2/r),1/(1-2/r),r*r,r*r*Math.sin(t)**2]}
function adm(a,r,t){if(!(Math.abs(a)<1&&r>2&&t>0&&t<Math.PI))throw Error('outside common reference domain');const s=Math.sin(t),S=r*r+a*a*Math.cos(t)**2,D=r*r-2*r+a*a,A=(r*r+a*a)**2-a*a*D*s*s;return [Math.sqrt(S*D/A),-2*a*r/A,S/D,S,A*s*s/S]}
// Packed metric: tt,tphi,rr,thetatheta,phiphi, all other entries zero.
function direct(a,r,t){const s=Math.sin(t),S=r*r+a*a*Math.cos(t)**2,D=r*r-2*r+a*a;return [-1+2*r/S,-2*a*r*s*s/S,S/D,S,(r*r+a*a+2*a*a*r*s*s/S)*s*s]}
function ordinary([n,b,R,T,P]){return [-n*n+P*b*b,P*b,R,T,P]}
function encode(a,r,t){const [n,b,R,T,P]=adm(a,r,t),[n0,R0,T0,P0]=base(r,t);return [Math.log(n/n0),Math.sqrt(P0)*b/n0,.5*Math.log(R/R0),.5*Math.log(T/T0),.5*Math.log(P/P0)]}
function decode(q,r,t){const [l,b,mr,mt,mp]=q,[n0,R0,T0,P0]=base(r,t);return [n0*Math.exp(l),b*n0/Math.sqrt(P0),R0*Math.exp(2*mr),T0*Math.exp(2*mt),P0*Math.exp(2*mp)]}
function extended(a,r,t){return ordinary(decode(encode(a,r,t),r,t))}
function read(a,r,t){const q=encode(a,r,t),[n,b,R,T,P]=decode(q,r,t),m=ordinary([n,b,R,T,P]);return {q,pi:q.slice(2).map(v=>Math.PI*Math.exp(v)),metric:m,lapse:n,omega:-b,nullPlus:-b+n/Math.sqrt(P),nullMinus:-b-n/Math.sqrt(P),det:-n*n*R*T*P}}
function err(x,y){return Math.max(...x.map((v,i)=>Math.abs(v-y[i])/Math.max(1,Math.abs(y[i]))))}
if(typeof module!=='undefined')module.exports={base,adm,direct,ordinary,encode,decode,extended,read,err};
