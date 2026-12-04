function audit(){
let n=0,eCurve=0,eGrad=0,eRef=0,eInv=0,eJ=0,eRec=0,eMeasure=0;
for(const R of [.7,1,1.5])for(const ratio of [.4,1,1.6])for(const fac of [1.1,2,5,10]){
 const a=ratio*R/2,l=R-a,v=Math.sqrt(R*R-a*a),rho=fac*l;
 const coeff=(X,Y)=>({p:X*X+(Y-v)**2-rho*rho,q:X*X+(Y+v)**2-rho*rho,M:v*v+rho*rho-X*X-Y*Y,N:-2*v*X});
 const log=(x,y)=>({u:.5*Math.log((x*x+(y-v)**2)/(x*x+(y+v)**2)),theta:Math.atan2(-2*v*x,x*x+y*y-v*v)});
 for(const side of [-1,1])for(let i=-3;i<=3;i++)for(let k=-3;k<=3;k++){
 const phi=(side===1?0:Math.PI)+i*.001,t=l/rho+k*.0001*Math.min(1,1-l/rho);
 const j=rho*t,b=Math.sqrt(rho*rho-j*j),nx=Math.cos(phi),ny=Math.sin(phi),O=-side*a;
 const x=O+R*nx,y=R*ny,X=O+(R-j)*nx-b*ny,Y=(R-j)*ny+b*nx,XX=O+(R-j)*nx+b*ny,YY=(R-j)*ny-b*nx;
 const c=coeff(X,Y),d=coeff(XX,YY),{u,theta}=log(x,y),ct=Math.cos(theta),st=Math.sin(theta),A=c.M*ct-c.N*st,B=c.M*st+c.N*ct,hu=c.q*Math.exp(u)-c.p*Math.exp(-u),H=c.q*Math.exp(u)+c.p*Math.exp(-u)+2*A;
 eCurve=Math.max(eCurve,Math.abs(H));
 eGrad=Math.max(eGrad,Math.abs(hu*hu+4*B*B-16*v*v*rho*rho));
 eJ=Math.max(eJ,Math.abs(B+side*2*v*j));
 const Ap=A+hu*Math.sinh(u)/(Math.cosh(u)-ct),pp=(-Ap+hu/2)*Math.exp(u),qp=(-Ap-hu/2)*Math.exp(-u),Mp=Ap*ct+B*st,Np=-Ap*st+B*ct;
 eRef=Math.max(eRef,Math.abs(pp-d.p),Math.abs(qp-d.q),Math.abs(Mp-d.M),Math.abs(Np-d.N));
 eInv=Math.max(eInv,Math.abs(c.M*c.M+c.N*c.N-c.p*c.q-4*v*v*rho*rho),Math.abs(c.p+c.q+2*c.M-4*v*v));
 eRec=Math.max(eRec,Math.abs(-Np/(2*v)-XX),Math.abs((qp-pp)/(4*v)-YY));
 const step=1e-6,um=log(O+R*Math.cos(phi-step),R*Math.sin(phi-step)).u,up=log(O+R*Math.cos(phi+step),R*Math.sin(phi+step)).u;
 eMeasure=Math.max(eMeasure,Math.abs(Math.abs((up-um)/(2*step))*v/(Math.cosh(u)-ct)-R));
 n++;
 }
}
return {n,eCurve,eGrad,eRef,eInv,eJ,eRec,eMeasure}
}
console.log(audit());
