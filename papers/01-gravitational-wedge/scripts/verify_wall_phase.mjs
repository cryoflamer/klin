// Run with node verify_wall_phase.mjs (no dependencies).
const dot=(a,b)=>a[0]*b[0]+a[1]*b[1];
const focus=(K,v)=>[K[0]+v[0]*v[1],K[1]+(v[1]**2-v[0]**2)/2];
let error=0, collisions=0, returns=0;
const test=(a,b)=>{error=Math.max(error,Math.abs(a-b));};
for(let i=1;i<=64;i++){
 const alpha=.09+(Math.PI-.18)*i/65, c=Math.cos(alpha), sn=Math.sin(alpha),
 e=[c,sn], n=[-sn,c], u=[Math.cos(2*alpha),Math.sin(2*alpha)],
 w=[-u[1],u[0]], b=.13;
 for(let j=1;j<=32;j++){
  const y=.02+.92*j/33, K=[(y-b)/Math.tan(alpha),y],
  angle=.13+j*.31+i*.17, speed=Math.sqrt(2*(1-y)),
  v=[speed*Math.cos(angle),speed*Math.sin(angle)], p=dot(e,v), q=dot(n,v);
  if(Math.abs(q)<.04)continue;
  const d=q*q,tau=-p*q,F=focus(K,v),V=v.map((x,k)=>x-2*q*n[k]),G=focus(K,V);
  test(d,1-b+(F[1]-b)*u[0]-F[0]*u[1]);
  test(d,1-b+(G[1]-b)*u[0]-G[0]*u[1]);
  test(tau,-dot(F.map((x,k)=>x-K[k]),u));
  test(dot(G.map((x,k)=>x-F[k]),u),2*tau);
  test(dot(G.map((x,k)=>x-F[k]),w),0);
  test(y,1-(d*d+tau*tau)/(2*d));
  test(1-F[1],(tau*c+d*sn)**2/d);
  test(1-G[1],(tau*c-d*sn)**2/d);
  test((d-(1-y))**2+tau*tau,(1-y)**2);
  collisions++;
  const T=-2*q/c;
  if(T>0&&T<20){
   const W=[V[0],V[1]-T],P=[K[0]+V[0]*T,K[1]+V[1]*T-T*T/2];
   test(P[1],P[0]*Math.tan(alpha)+b);
   test(dot(n,W),q);
   test(-dot(e,W)*dot(n,W),tau-2*d*Math.tan(alpha));
   test(dot(n,W)**2,d);returns++;
  }
 }
}
if(error>1e-9)throw Error("phase map check failed: "+error);
console.log(JSON.stringify({collisions,returns,maxAbsoluteResidual:error}));
