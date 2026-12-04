function audit(){
let count=0,err1=0,err2=0,errF=0,errII=0,errArea=0;
const norm=(u,v)=>Math.hypot(u[0]-v[0],u[1]-v[1]);
for(const D of [.4,1,1.6]){
 const R=1,a=D/2,l=R-a;
 for(const rho of [1.1*l,2*l,5*l,10]){
  const h=Math.sqrt(rho*rho-l*l),ts=l/rho,s0=a*a+h*h,c=R*rho/D;
  const chart=([x,y])=>{const t1=(R*R+rho*rho-x*x-y*y)/(2*R*rho),t2=(R*R+rho*rho-(x-D)**2-y*y)/(2*R*rho);return [t1-ts,t1+t2-2*ts]};
  const inv=([p,q])=>{let x=a+c*(q-2*p);return [x,-Math.sqrt(s0-2*R*rho*p-x*x)]};
  const IB=([x,y])=>{const r=Math.hypot(x,y),de=Math.acos((r*r+R*R-rho*rho)/(2*R*r));return [x*Math.cos(2*de)-y*Math.sin(2*de),-x*Math.sin(2*de)-y*Math.cos(2*de)]};
  const A=([p,q])=>[q-p,q];
  const B=([p,q])=>{const t=ts+p,r2=s0-2*R*rho*p,x=a+c*(q-2*p),y=-Math.sqrt(r2-x*x),de=Math.atan2(rho*Math.sqrt(1-t*t),R-rho*t);return [p,2*p+(x*Math.cos(2*de)-y*Math.sin(2*de)-a)/c]};
  for(let i=-3;i<=3;i++)for(let j=-3;j<=3;j++){
   const u=[a+i*.001*Math.min(h,l,D),-h+j*.001*Math.min(h,l,D)],z=chart(u),a1=A(z),b1=B(z),fa=B(a1);
   const v=[D-u[0],u[1]],w=IB(u),f=IB(v);
   err1=Math.max(err1,norm(a1,chart(v)));
   err2=Math.max(err2,norm(b1,chart(w)));
   errF=Math.max(errF,norm(inv(fa),f));
   errII=Math.max(errII,norm(A(a1),z),norm(B(b1),z));
   // independent finite difference of chart determinant
   const e=1e-6,px=chart([u[0]+e,u[1]]),mx=chart([u[0]-e,u[1]]),py=chart([u[0],u[1]+e]),my=chart([u[0],u[1]-e]);
   const jac=((px[0]-mx[0])*(py[1]-my[1])-(px[1]-mx[1])*(py[0]-my[0]))/(4*e*e);
   errArea=Math.max(errArea,Math.abs(jac-D*u[1]/(R*rho)**2));count++;
  }
 }
}
return {count,err1,err2,errF,errII,errArea};
}
console.log(audit());
