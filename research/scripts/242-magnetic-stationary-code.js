// Research 242: node, binary64, deterministic local checks.
function test(){
 const {sin,cos,sqrt,atan2,acos,asin,abs,max,hypot}=Math;
 let n=0,errMap=0,errStat=0,errAction=0,errMomentum=0,errDet=0,maxIter=0;
 const step=(x,p,R,D,rho)=>{
  const B=R*R/(2*rho),L0=2*R-D;
  let k=sqrt(1-L0*L0/(4*rho*rho))/(2*L0),d=0,iter=0;
  for(;iter<15;iter++){
   const A=2*R*R*k,m=2*D*R*k,u=p+m*sin(x),amp=hypot(A,B);
   d=acos(u/amp)-atan2(A,B);
   const y=x+d,K=D*D+2*R*R+2*R*R*cos(d)-2*D*R*(cos(x)+cos(y));
   const target=4*rho*rho/(1+16*rho*rho*k*k),res=K-target;
   if(abs(res)<2e-14*R*R)break;
   const dk=(2*D*R*sin(x)+2*R*R*sin(d))/(-B*sin(d)-A*cos(d));
   const der=(-2*R*R*sin(d)+2*D*R*sin(y))*dk+128*rho**4*k/(1+16*rho*rho*k*k)**2;
   k-=res/der;
  }
  if(iter===15||!(k>0))throw Error("stationary solve");
  const y=x+d,P=p+2*D*R*k*(sin(x)+sin(y));
  return {y,P,k,iter};
 };
 for(const R of [.7,1,1.5])for(const dr of [.4,1,1.6]){
  const D=dr*R,l=R-D/2,L0=2*l;
  for(const rho of [1.1*l,2*l,5*l,10*l]){
   const B=R*R/(2*rho),c=sqrt(1-l*l/(rho*rho));
   for(let i=-3;i<=3;i++)for(let j=-3;j<=3;j++){
    const x=i*.0005*c,y=j*.0005*c,d=y-x;
    const Zx=R*(cos(x)+cos(y))-D,Zy=R*(sin(x)+sin(y)),L=hypot(Zx,Zy),K=L*L;
    const gamma=asin(L/(2*rho)),w=rho*gamma+L*cos(gamma)/2,k=cos(gamma)/(2*L),m=2*D*R*k,A=2*R*R*k;
    const p=B*cos(d)-A*sin(d)-m*sin(x),P=B*cos(d)-A*sin(d)+m*sin(y);
    const px=R*cos(x),py=R*sin(x),qx=D-R*cos(y),qy=-R*sin(y);
    const hh=sqrt(rho*rho-K/4),cx=(px+qx)/2+hh*Zy/L,cy=(py+qy)/2-hh*Zx/L;
    const t1=-((cx-px)*cos(x)+(cy-py)*sin(x))/rho;
    const t2=((cx-qx)*cos(y)+(cy-qy)*sin(y))/rho;
    const pphys=R*t1-B+D*R/(2*rho)*cos(x),Pphys=R*t2-B+D*R/(2*rho)*cos(y);
    errMomentum=max(errMomentum,abs(pphys-p)/R,abs(Pphys-P)/R);
    const pred=step(x,pphys,R,D,rho);
    errMap=max(errMap,abs(pred.y-y),abs(pred.P-Pphys)/R);
    errStat=max(errStat,abs(pred.k-k)*R);maxIter=max(maxIter,pred.iter);
    errAction=max(errAction,abs(w-(k*K+rho*atan2(1,4*rho*k)))/R);
    const h=1e-6*c;
    const X1=step(x+h,p,R,D,rho),X2=step(x-h,p,R,D,rho),Y1=step(x,p+h*R,R,D,rho),Y2=step(x,p-h*R,R,D,rho);
    const det=((X1.y-X2.y)*(Y1.P-Y2.P)-(Y1.y-Y2.y)*(X1.P-X2.P))/(4*h*h*R);
    errDet=max(errDet,abs(det-1));n++;
   }
  }
 }
 const result={n,errMap,errStat,errAction,errMomentum,errDet,maxIter};
 if(Math.max(errMap,errStat,errAction,errMomentum)>1e-10||errDet>1e-6)throw Error(JSON.stringify(result));
 return result;
}
console.log(JSON.stringify(test()));
