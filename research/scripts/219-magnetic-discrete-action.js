function audit(){
 const R=1,D=1;
 let n=0,errAction=0,errChord=0,errOrbit=0,errShear=0,errJac=0;
 const wrap=x=>Math.atan2(Math.sin(x),Math.cos(x));
 function step(t,phi,rho){
  const a=1-rho*t,b=-rho*Math.sqrt(1-t*t),x=a*Math.cos(phi)-b*Math.sin(phi),y=a*Math.sin(phi)+b*Math.cos(phi),X=1-x,Y=-y;
  const tn=(1+rho*rho-X*X-Y*Y)/(2*rho);
  return [tn,wrap(Math.atan2(Y,X)-Math.atan2(rho*Math.sqrt(1-tn*tn),1-rho*tn))];
 }
 function chord(p,q){const x=Math.cos(p)+Math.cos(q)-1,y=Math.sin(p)+Math.sin(q);return [Math.hypot(x,y),Math.atan2(y,x),x,y]}
 function grad(p,q,rho){
  const [L,theta,x,y]=chord(p,q),b=1/(2*rho),c=Math.sqrt(1-(L*b)**2);
  return [c*(-x*Math.sin(p)+y*Math.cos(p))/L-b*Math.cos(q-p),c*(-x*Math.sin(q)+y*Math.cos(q))/L+b*Math.cos(q-p)];
 }
 function pair4(p,q,rho){
  const [L,theta]=chord(p,q),g=Math.asin(L/(2*rho));
  let t=Math.sin(p+g-theta);
  for(let j=0;j<4;j++)[t,p]=step(t,p,rho);
  return [p,step(t,p,rho)[1]];
 }
 function shear(s,rho){
  const b=1/(2*rho),c=Math.sqrt(1-b*b),C=Math.cos(s),T=Math.sin(s),A=c*C+b*T,B=c*C-b*T,U=-b*b/c*T*T+c*(C*C-C);
  return (2*U+2*b*T)/B+(2*U-2*b*T)*B/(A*A);
 }
 const critical=[];
 for(const rho of [.55,.6,.8,Math.sqrt(3)/2,1,2,10]){
  const b=1/(2*rho),c=Math.sqrt(1-b*b);
  for(let i=-3;i<=3;i++)for(let j=-3;j<=3;j++){
   const phi=i*.001*c,t=b+j*.001*(1-b),[tn,psi]=step(t,phi,rho),[t2,chi]=step(tn,psi,rho);
   const err=grad(phi,psi,rho)[1]+grad(psi,chi,rho)[0];errAction=Math.max(errAction,Math.abs(err));n++;
  }
  for(const s of [-.03,-.015,.01,.025].map(s=>s*c)){
   const [p,q]=pair4(s,0,rho);errOrbit=Math.max(errOrbit,Math.abs(p-s),Math.abs(q));
   errChord=Math.max(errChord,Math.abs(chord(s,0)[0]-1),Math.abs(chord(0,s)[0]-1));
   const e=1e-6;
   const xp=pair4(s+e,0,rho),xm=pair4(s-e,0,rho),yp=pair4(s,e,rho),ym=pair4(s,-e,rho);
   const J=[(xp[0]-xm[0])/(2*e),(yp[0]-ym[0])/(2*e),(xp[1]-xm[1])/(2*e),(yp[1]-ym[1])/(2*e)];
   const S=shear(s,rho);
   errShear=Math.max(errShear,Math.abs(J[1]-S));errJac=Math.max(errJac,Math.abs(J[0]-1),Math.abs(J[2]),Math.abs(J[3]-1));
  }
 }
 const rho=Math.sqrt(3)/2,b=1/(2*rho),c=Math.sqrt(1-b*b);
 for(const s of [.1,.03,.01,.003,.001]){
  const C=Math.cos(s),T=Math.sin(s),A=c*C+b*T,B=c*C-b*T;
  const exact=(2*c/3)*(2*Math.sin(s/2)**2)**2*(3*C*C-1)/(B*A*A);
  critical.push({s,shear:exact,ratio:exact/s**4});
 }
 return {n,axisTests:28,errAction,errChord,errOrbit,errShear,errJac,critical};
}
console.log(JSON.stringify(audit(),null,2));
