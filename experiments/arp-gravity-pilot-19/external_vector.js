// Pilot19: external field of Pilot18, analytic continuum linear response and
// nonlinear periodic-box spectral check. Units x=r/ell, g/a0.
const A0=1.3638810639891551e-10,GM=1.32712440018e20,PC=3.085677581491367e16,RM=Math.sqrt(GM/A0);
function sim(f,a,b,n){let h=(b-a)/n,s=f(a)+f(b);for(let i=1;i<n;i++)s+=(i%2?4:2)*f(a+i*h);return s*h/3}
function coeff(e){let w=2/(1+Math.sqrt(1+4/e)),t=1/(1-w);return {w,t,r:t*t}}
function matrix(u,t,r){let v=Math.sqrt(Math.max(0,1-u*u)),a=t-v*v,b=r-u*u,c=-v*u;return {v,u,a,b,c}}
function analytic(e,n=2048,isotropic=false){let {w,t,r}=coeff(e);if(isotropic)r=t;let C=sim(u=>{let {v,a,b,c}=matrix(u,t,r),d=Math.sqrt(a*b-c*c);return (3*u*u-1)/2*(v*v*a+2*v*u*c+u*u*b+d)/Math.sqrt(a+b+2*d)},0,1,n);return {w,t,r,C}}
function integral(e,n=256,m=512){let {t,r}=coeff(e);return -2/Math.PI*sim(u=>{let {v,a,b,c}=matrix(u,t,r),p=(3*u*u-1)/2;return p*sim(th=>{if(th===0)return 0;let k=Math.tan(th),k2=k*k;if(th>=Math.PI/2-1e-14)return v*v*(1-a)+u*u*(1-b)-2*v*u*c;let d=(k2+a)*(k2+b)-c*c,x=((k2+b)*v-c*u)/d,y=((k2+a)*u-c*v)/d;return k2*(v*((1-a)*x-c*y)+u*(-c*x+(1-b)*y))},0,Math.PI/2,m)},0,1,n)}
function fft3(re,im,N,inv){let step=N*N,M=N*N*N,tr=new Float64Array(N),ti=new Float64Array(N),br=new Int32Array(N);for(let j=1,i=0;j<N;j++){let b=N>>1;while(i&b){i^=b;b>>=1}i^=b;br[j]=i}let cs=new Float64Array(N/2),sn=new Float64Array(N/2);for(let i=0;i<N/2;i++){cs[i]=Math.cos(2*Math.PI*i/N);sn[i]=(inv?1:-1)*Math.sin(2*Math.PI*i/N)}
 function line(off,str){for(let j=0;j<N;j++){tr[br[j]]=re[off+j*str];ti[br[j]]=im[off+j*str]}for(let len=2;len<=N;len*=2){let half=len>>1,skip=N/len;for(let p=0;p<N;p+=len)for(let j=0;j<half;j++){let i=p+j,k=i+half,c=cs[j*skip],s=sn[j*skip],x=c*tr[k]-s*ti[k],y=s*tr[k]+c*ti[k],a=tr[i],b=ti[i];tr[i]=a+x;ti[i]=b+y;tr[k]=a-x;ti[k]=b-y}}let norm=inv?1/N:1;for(let j=0;j<N;j++){re[off+j*str]=tr[j]*norm;im[off+j*str]=ti[j]*norm}}
 for(let x=0;x<N;x++)for(let y=0;y<N;y++)line(x*step+y*N,1);
 for(let x=0;x<N;x++)for(let z=0;z<N;z++)line(x*step+z,N);
 for(let y=0;y<N;y++)for(let z=0;z<N;z++)line(y*N+z,step);
}
function box(e,ell,N,B,sigmaFactor=1){let {w,t,r}=coeff(e),eps=(RM/(ell*PC))**2,M=N**3,V=B**3,dx=B/N,sigma=dx*sigmaFactor,ks=Array.from({length:N},(_,i)=>2*Math.PI*(i<=N/2?i:i-N)/B),arr=()=>Array.from({length:3},()=>new Float64Array(M)),L=arr(),R=arr(),I=arr(),dR=arr(),dI=arr(),A=arr(),Bv=arr();
 // Linear spectral source is imaginary and odd. Drop all Nyquist planes to
 // preserve the real discrete derivative and cubic reflection symmetry.
 function loop(fn){let j=0;for(let x=0;x<N;x++)for(let y=0;y<N;y++)for(let z=0;z<N;z++,j++){let kx=ks[x],ky=ks[y],kz=ks[z],k2=kx*kx+ky*ky+kz*kz;if(!k2||x===N/2||y===N/2||z===N/2)continue;fn(j,kx,ky,kz,k2)}}
 loop((j,x,y,z,k2)=>{let a=1/(k2+t),b=1/(k2+r),s=(a*(x*x+y*y)+b*z*z)/k2,f=-4*Math.PI*eps*M/V*Math.exp(-.5*sigma*sigma*k2)/(k2*(1-s));L[0][j]=f*a*x;L[1][j]=f*a*y;L[2][j]=f*b*z});
 for(let c=0;c<3;c++){I[c].set(L[c]);fft3(R[c],I[c],N,true)}
 let maxW=0,imagLeak=0,err=Infinity,iterations=0;
 for(;iterations<12;iterations++){for(let j=0;j<M;j++){let x=R[0][j],y=R[1][j],z=R[2][j],s=Math.hypot(x,y,w+z),dif=(2*w*z+x*x+y*y+z*z)/(s+w),fac=dif/((1-s)*(1-w));if(s>=1)throw Error('field saturates');A[0][j]=x*fac;A[1][j]=y*fac;A[2][j]=(w+z)*fac-(r-t)*z;maxW=Math.max(maxW,Math.hypot(x,y,z));}
 for(let c=0;c<3;c++){Bv[c].fill(0);fft3(A[c],Bv[c],N,false);dR[c].fill(0);dI[c].fill(0)}
 loop((j,x,y,z,k2)=>{let a=1/(k2+t),b=1/(k2+r),s=(a*(x*x+y*y)+b*z*z)/k2;for(let part=0;part<2;part++){let src=part?Bv:A,out=part?dI:dR,p=-a*src[0][j],q=-a*src[1][j],v=-b*src[2][j],f=(x*p+y*q+z*v)/(k2*(1-s));out[0][j]=p+a*x*f;out[1][j]=q+a*y*f;out[2][j]=v+b*z*f}});
 for(let c=0;c<3;c++){A[c].set(dR[c]);for(let j=0;j<M;j++)Bv[c][j]=L[c][j]+dI[c][j];fft3(A[c],Bv[c],N,true)}
 err=0;for(let c=0;c<3;c++)for(let j=0;j<M;j++){err=Math.max(err,Math.abs(A[c][j]-R[c][j]));imagLeak=Math.max(imagLeak,Math.abs(Bv[c][j]));R[c][j]=A[c][j]}
 if(err<1e-14){iterations++;break}}
 let linear=0,delta=0;loop((j,x,y,z,k2)=>{let fac=(z*z-x*x)/k2/M;linear+=fac*(x*L[0][j]+y*L[1][j]+z*L[2][j]);delta+=fac*(x*dI[0][j]+y*dI[1][j]+z*dI[2][j])});let scale=A0/(ell*PC)*1e27,C=analytic(e).C,continuum=eps*C*scale;
 return {e,ell,N,box:B,sigma,eps,iterations,fixedPointChange:err,maxPerturbation:maxW,imagLeak,linear:linear*scale,nonlinear:(linear+delta)*scale,delta:delta*scale,continuum,continuumPlusBoxDelta:continuum+delta*scale,gridLinearRatio:linear*scale/continuum,relativeNonlinearCorrection:delta/linear}}
function run(){let checks=[];function ck(name,ok){checks.push({name,pass:!!ok});if(!ok)throw Error(name)}
 let rows=[];for(let e of [.5,1,1.5,2]){let a=analytic(e),b=integral(e),fine=analytic(e,4096);for(let ell of [1,3,10,30])rows.push({e,ell,...a,independent:b,angularRefinement:Math.abs(a.C-fine.C),Q2:a.C*A0*RM**2/(ell*PC)**3*1e27})}
 ck('four analytic vs independent radial-angular integrals',rows.every(x=>Math.abs(x.C-x.independent)<2e-8));
 ck('angular refinement',rows.every(x=>x.angularRefinement<1e-10));
 ck('isotropic response quadrupole vanishes',[.5,1,2].every(e=>Math.abs(analytic(e,2048,true).C)<1e-12));
 ck('16 linear response values within Cassini central two-sigma range',rows.every(x=>x.Q2>=-2&&x.Q2<=5.2));
 ck('ell inverse-cube scaling',rows.filter(x=>x.ell===10).every(x=>Math.abs(x.Q2/rows.find(y=>y.e===x.e&&y.ell===1).Q2-.001)<1e-15));
 let fftTest=new Float64Array(8**3),im=new Float64Array(8**3);for(let i=0;i<fftTest.length;i++)fftTest[i]=Math.sin(i*.17)+.3*Math.cos(i*.57);let orig=fftTest.slice();fft3(fftTest,im,8,false);fft3(fftTest,im,8,true);ck('FFT round trip',orig.every((x,i)=>Math.abs(x-fftTest[i])<1e-12&&Math.abs(im[i])<1e-12));
 let boxes=[];for(let e of [.5,1,1.5,2])boxes.push(box(e,1,32,12),box(e,1,64,12));boxes.push(box(1,1,64,18),box(1,10,64,12));
 ck('ten nonlinear periodic-box fixed-point convergence checks',boxes.every(b=>b.fixedPointChange<1e-14&&b.imagLeak<1e-12));
 ck('nonlinear perturbation remains small',boxes.every(b=>b.maxPerturbation<.001));
 ck('all box nonlinear corrections below 1 percent of box linear response',boxes.every(b=>Math.abs(b.relativeNonlinearCorrection)<.01));
 return {checks,rows,boxes,RMpc:RM/PC,measurement:{Q2:1.6,sigma:1.8},units:'1e-27 s^-2',maxBoxCorrection:Math.max(...boxes.map(x=>Math.abs(x.relativeNonlinearCorrection))),maxBoxResidual:Math.max(...boxes.map(x=>x.fixedPointChange)),maxIntegralDiscrepancy:Math.max(...rows.map(x=>Math.abs(x.C-x.independent)))};
}
if(typeof module!=='undefined')module.exports={coeff,analytic,integral,fft3,box,run};
if(typeof require!=='undefined'&&typeof module!=='undefined'&&require.main===module)console.log(JSON.stringify(run(),null,2));
