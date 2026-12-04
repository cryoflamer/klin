function audit(){
 const rot=([x,y],a)=>[Math.cos(a)*x-Math.sin(a)*y,Math.sin(a)*x+Math.cos(a)*y];
 let n=0,errMap=0,errTensor=0,errI=0,errGen=0,errBracket=0;
 for(const D of [.4,1,1.6]){
  const R=1,l=R-D/2;
  for(const rho of [1.1*l,2*l,5*l,10]){
   const h=Math.sqrt(rho*rho-l*l),aa=-h/rho,bb=-D/(2*rho);
   function delta(S){return Math.acos((S+R*R-rho*rho)/(2*R*Math.sqrt(S)))}
   function W(I){const S=2*rho*rho*I,de=delta(S),disc=4*R*R*S-(S+R*R-rho*rho)**2;return (S*(de-Math.PI/2)-Math.sqrt(disc)/2+rho*rho*Math.asin((S-R*R-rho*rho)/(2*R*rho)))/(rho*rho)}
   for(let i=-3;i<=3;i++)for(let j=-3;j<=3;j++){
    const a=aa+i*.0003*Math.min(1,h/rho),b=bb+j*.0003*Math.min(1,h/rho);
    const B=b+D/rho,I=(a*a+B*B)/2,S=2*rho*rho*I,de=delta(S);
    const v=rot([a,B],Math.PI-2*de);
    const u=[-rho*b,rho*a],w=[D-u[0],-u[1]],up=rot(w,-2*delta(w[0]**2+w[1]**2));
    errMap=Math.max(errMap,Math.hypot(v[0]-up[1]/rho,v[1]+up[0]/rho));
    const d=a*a,tau=a*b,T=tau+(D/rho)*a,C=Math.cos(Math.PI-2*de),S1=Math.sin(Math.PI-2*de);
    const dp=C*C*d-2*C*S1*T+S1*S1*T*T/d,tp=C*S1*(d-T*T/d)+(C*C-S1*S1)*T;
    errTensor=Math.max(errTensor,Math.abs(dp-v[0]**2),Math.abs(tp-v[0]*v[1]));
    errI=Math.max(errI,Math.abs((v[0]**2+v[1]**2)/2-I));
    const e=1e-6*Math.min(1,I, (Math.hypot(a,B)-Math.abs(R/rho-1))**2);
    errGen=Math.max(errGen,Math.abs((W(I+e)-W(I-e))/(2*e)-(2*de-Math.PI)));
    const disc=4*R*R*S-(S+R*R-rho*rho)**2;
    const dd=-(S-R*R+rho*rho)/(2*S*Math.sqrt(disc));
    const dW=2*(de-Math.PI/2+S*dd-(R*R+rho*rho-S)/(2*Math.sqrt(disc))+rho*rho/Math.sqrt(disc));
    errBracket=Math.max(errBracket,Math.abs(dW-(2*de-Math.PI)));
    n++;
   }
  }
 }
 return {n,errMap,errTensor,errI,errGen,errAnalyticDerivative:errBracket};
}
console.log(audit());
