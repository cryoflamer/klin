function audit(){
 const rot=([x,y],b)=>[Math.cos(b)*x-Math.sin(b)*y,Math.sin(b)*x+Math.cos(b)*y];
 const norm=([x,y])=>Math.hypot(x,y);
 let n=0,errMid=0,errT=0,errRoundtrip=0,errInv=0,errTrace=0,errGrad=0,errDet=0;
 for(const D of [.4,1,1.6]){
  const R=1,l=R-D/2;
  for(const rho of [1.1*l,2*l,5*l,10]){
   const h=Math.sqrt(rho*rho-l*l),k=D/rho,k0=R/rho;
   function map([a,b]){
    const A=[a,b+k/2],r=rho*norm(A);
    const t=(R*R+rho*rho-r*r)/(2*R*rho);
    const delta=Math.atan2(rho*Math.sqrt(1-t*t),R-rho*t);
    const B=rot(A,Math.PI-2*delta);
    return {z:[B[0],B[1]+k/2],t};
   }
   const z0=[-h/rho,0];
   const eps=1e-6;
   const x1=map([z0[0]+eps,0]).z,x2=map([z0[0]-eps,0]).z,y1=map([z0[0],eps]).z,y2=map([z0[0],-eps]).z;
   const aa=(x1[0]-x2[0])/(2*eps),ab=(y1[0]-y2[0])/(2*eps),ba=(x1[1]-x2[1])/(2*eps),bb=(y1[1]-y2[1])/(2*eps);
   errTrace=Math.max(errTrace,Math.abs(aa+bb-(2-2*D/R)));errDet=Math.max(errDet,Math.abs(aa*bb-ab*ba-1));
   for(let i=-3;i<=3;i++)for(let j=-3;j<=3;j++){
    const eps0=.0003*Math.min(1,h/rho,l/rho),z=[z0[0]+i*eps0,j*eps0],v=map(z),Z=v.z,M=[(z[0]+Z[0])/2,(z[1]+Z[1])/2],r=norm(M),t=Math.sqrt(1-r*r),g=2*(k0-t)/r;
    if(!(v.t>0&&r>0&&r<1))throw Error("branch");
    const delta=[-g*M[1],k+g*M[0]];
    errMid=Math.max(errMid,norm([Z[0]-z[0]-delta[0],Z[1]-z[1]-delta[1]]));
    errT=Math.max(errT,Math.abs(t-v.t));
    const zn=[M[0]-delta[0]/2,M[1]-delta[1]/2],zp=[M[0]+delta[0]/2,M[1]+delta[1]/2];
    errRoundtrip=Math.max(errRoundtrip,norm([map(zn).z[0]-zp[0],map(zn).z[1]-zp[1]]));
    const A=[z[0],z[1]+k/2],B=[-Z[0],-Z[1]+k/2];
    errInv=Math.max(errInv,Math.abs(norm(A)-norm(B)),Math.abs(norm([A[0]-B[0],A[1]-B[1]])/2-r));
    // derivative of radial term checked with stable finite difference
    const U=r=>-2*k0*r+r*Math.sqrt(1-r*r)+Math.asin(r);
    const e=1e-5*Math.min(r,1-r);
    errGrad=Math.max(errGrad,Math.abs((U(r+e)-U(r-e))/(2*e)+2*(k0-t)));
    n++;
   }
  }
 }
 return {n,errMid,errT,errRoundtrip,errInv,errTrace,errGrad,errDet};
}
console.log(audit());
