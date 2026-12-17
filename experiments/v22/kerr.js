// Geometrized units: radius GM/c², time GM/c³, dimensionless signed spin a.
const G=6.67430e-11,C=299792458,MS=1.98847e30;
function horizon(a){if(!Number.isFinite(a)||Math.abs(a)>=1)throw Error('subextremal spin required');return 1+Math.sqrt(1-a*a)}
function field(a,r,theta=Math.PI/2){if(!(r>horizon(a)&&theta>0&&theta<Math.PI))throw Error('exterior, off axis only');let s=Math.sin(theta),q=Math.cos(theta),S=r*r+a*a*q*q,D=r*r-2*r+a*a,A=(r*r+a*a)**2-a*a*D*s*s;let alpha=Math.sqrt(S*D/A),omega=2*a*r/A,phi=A*s*s/S,tt=-(1-2*r/S);let relative=r>2?[S/D*(1-2/r),S/(r*r),phi/(r*r*s*s)].map(v=>.5*Math.log(v)):null;return {alpha,omega,phi,tt,relative,pi:relative&&relative.map(v=>Math.PI*Math.exp(v)),nullPlus:omega+alpha/Math.sqrt(phi),nullMinus:omega-alpha/Math.sqrt(phi),staticRate:tt<0?Math.sqrt(-tt):null,ergo:1+Math.sqrt(1-a*a*q*q),S,D,A}}
function photon(a,dir=1){horizon(a);return 2*(1+Math.cos(2/3*Math.acos(-dir*a)))}
function isco(a,dir=1){horizon(a);let b=dir*a,z=1+Math.cbrt(1-b*b)*(Math.cbrt(1+b)+Math.cbrt(1-b)),w=Math.sqrt(3*b*b+z*z);return 3+w-Math.sign(b)*Math.sqrt((3-z)*(3+z+2*w))}
function orbit(a,r,dir=1){return dir/(r**1.5+dir*a)}
function readout(a,r,m){let f=field(a,r),T=G*m*MS/C**3,R=G*m*MS/C**2;return {...f,T,R,horizon:horizon(a),photonPlus:photon(a),photonMinus:photon(a,-1),iscoPlus:isco(a),iscoMinus:isco(a,-1),dragPeriod:f.omega?2*Math.PI*T/Math.abs(f.omega):null,ringPlus:f.nullPlus>0?2*Math.PI*T/f.nullPlus:null,ringMinus:f.nullMinus<0?-2*Math.PI*T/f.nullMinus:null}}
if(typeof module!=='undefined')module.exports={G,C,MS,horizon,field,photon,isco,orbit,readout};
