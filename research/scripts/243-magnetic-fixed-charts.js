// Research 243; node, binary64.
function test(){
 const {sqrt,atan,atan2,cos,sin,tan,PI,abs,max,hypot}=Math;
 let n=0,err=0,errInv=0,errArea=0,errI1=0,errI2=0;
 const K=(p,q)=>[-atan(q),p*(1+q*q)];
 const Ki=(P,Q)=>[Q*cos(P)**2,-tan(P)];
 for(const R of [.7,1,1.5])for(const dr of [.4,1,1.6]){
  const D=R*dr,a=D/2,l=R-a;
  for(const rho of [1.1*l,2*l,5*l,10*l]){
   const h=sqrt(rho*rho-l*l);
   for(let i=-3;i<=3;i++)for(let j=-3;j<=3;j++){
    const X=a+i*.0001*Math.min(a,h),Y=-h+j*.0001*Math.min(a,h);
    const p=Y*Y/2,q=-X/Y;
    const r0=Ki(...K(p,q));errInv=max(errInv,abs(r0[0]-p)/R**2,abs(r0[1]-q));
    const qa=D/sqrt(2*p)-q,pa=p;
    const H=sqrt(2*pa),Xa=qa*H,Ya=-H;
    errI1=max(errI1,hypot(Xa-(D-X),Ya-Y)/R);
    const [P,Q]=K(pa,qa),s=2*Q,A=(R*R+s-rho*rho)/(2*R),B=sqrt(s-A*A);
    const delta=atan2(B,A),Pb=2*delta-PI-P;
    const [pn,qn]=Ki(Pb,Q);
    const hn=sqrt(2*pn),xn=hn*qn,yn=-hn;
    // independent vector reflection of incoming center w=(D-X,-Y) about the physical normal
    const wx=D-X,wy=-Y,ss=wx*wx+wy*wy,aa=(R*R+ss-rho*rho)/(2*R),bb=sqrt(ss-aa*aa);
    const nx=(aa*wx+bb*wy)/ss,ny=(aa*wy-bb*wx)/ss;
    const xp=wx+2*bb*ny,yp=wy-2*bb*nx;
    err=max(err,hypot(xn-xp,yn-yp)/R);
    const Pb2=2*delta-PI-Pb;
    const r2=Ki(Pb2,Q);
    errI2=max(errI2,abs(r2[0]-pa)/R**2,abs(r2[1]-qa));
    const dp=1e-6*pa,dq=1e-6*Math.max(1,abs(qa));
    const k1=K(pa+dp,qa),k2=K(pa-dp,qa),k3=K(pa,qa+dq),k4=K(pa,qa-dq);
    const det=((k1[0]-k2[0])*(k3[1]-k4[1])-(k3[0]-k4[0])*(k1[1]-k2[1]))/(4*dp*dq);
    errArea=max(errArea,abs(det-1));n++;
   }
  }
 }
 const result={n,err,errInv,errI1,errI2,errArea};if(err>1e-10||errArea>1e-6)throw Error(JSON.stringify(result));return result;
}
console.log(JSON.stringify(test()));
