// Research 240; node, binary64, deterministic geometry.
const {sqrt,sin,cos,cosh,sinh,exp,log,abs,hypot,atan2}=Math;
let n=0, both=0, mismatch=0, errM=0, errFold=0, errRoot=0, errReflect=0, errCorr=0, errCritical=0;
for(const R of [.7,1,1.5]) for(const d of [.4,1,1.6]){
 const a=R*d/2,v=sqrt(R*R-a*a);
 for(const rho of [.7*v,v,1.3*v,2*v]) for(const side of [-1,1]){
  const ct=-a/R,st=-side*v/R,theta=atan2(st,ct),K=2*v*rho;
  for(const t of [-.95,-.6,-.2,0,.2,.6,.95,v*v/(R*rho)].filter(t=>abs(t)<1)){
   const j=rho*t,g=sqrt(rho*rho-j*j),B=-side*2*v*j,S=2*v*g,L=B*st-2*v*v;
   const q=v*abs(R-j)/(R*g)-a/R;
   const qc=(v*v*(R-j)**2-a*a*g*g)/(R*g*(v*abs(R-j)+a*g));
   errCorr=Math.max(errCorr,abs(q-qc));
   if(rho===v && t===v*v/(R*rho)) errCritical=Math.max(errCritical,abs(q));
   for(const xi of [-5,-2,-.7,-.1,0,.1,.7,2,5]){
    // inverse z=iv(1+zeta)/(1-zeta)
    const den=cosh(xi)-ct, x=-v*st/den,y=-v*sinh(xi)/den;
    const nx=(x+side*a)/R,ny=y/R;
    const centers=[];
    for(const s of [-1,1]){
     const X=-side*a+(R-j)*nx-s*g*ny,Y=(R-j)*ny+s*g*nx;
     const mr=v*v+rho*rho-X*X-Y*Y,mi=-2*v*X;
     const pp=X*X+(Y-v)**2-rho*rho,pm=X*X+(Y+v)**2-rho*rho;
     const A=mr*ct-mi*st, Bb=mr*st+mi*ct;
     errM=Math.max(errM,abs(mr*mr+mi*mi-K*K-pp*pm),abs(Bb-B));
     errFold=Math.max(errFold,abs(4*v*v*Y*Y-((mr-2*v*v)**2+K*K-mr*mr-mi*mi)));
     const G=pm*exp(xi)-pp*exp(-xi);
     if(pp*pm < -1e-9){
      const root=(-A+Math.sign(pm)*S)/pm;
      errRoot=Math.max(errRoot,abs(log(root)-xi));
      if(Math.sign(G)!==Math.sign(Y)) throw Error("sign");
     }
     centers.push({A,G,sep:pp*pm < 0,margin:K*K-mr*mr-mi*mi});
    }
    errReflect=Math.max(errReflect,abs(centers[0].A+centers[0].G*sinh(xi)/den-centers[1].A));
    const pred=exp(-abs(xi))>q, actual=centers.every(c=>c.sep);
    if(Math.min(...centers.map(c=>abs(c.margin)))>1e-9 && abs(exp(-abs(xi))-q)>1e-10){n++;if(pred!==actual)mismatch++;if(actual)both++;}
   }
  }
 }
}
console.log(JSON.stringify({n,both,mismatch,errM,errFold,errRoot,errReflect,errCorr,errCritical}));
if(mismatch)throw Error("corridor mismatch");
