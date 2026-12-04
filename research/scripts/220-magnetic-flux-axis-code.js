function audit(){
 const rho=Math.sqrt(3)/2,b=1/(2*rho),c=Math.sqrt(1-b*b);
 const f=x=>.75*x+.5*Math.atanh(Math.sin(x))-Math.atanh(Math.sqrt(3)*Math.tan(x/2))/(2*Math.sqrt(3));
 const fp=x=>{const C=Math.cos(x);return (3*C*C-1)/(2*C*(2*C-1))};
 const g=y=>Math.sin(y)+b/c*(1-Math.cos(y)),gp=y=>Math.cos(y)+b/c*Math.sin(y);
 function inv(fun,der,v){let x=v;for(let i=0;i<8;i++)x-=(fun(x)-v)/der(x);return x}
 const chord=(x,y)=>[Math.cos(x)+Math.cos(y)-1,Math.sin(x)+Math.sin(y)];
 function S1(x,y){const [u,v]=chord(x,y),L=Math.hypot(u,v);return Math.sqrt(1-(b*L)**2)*(-u*Math.sin(x)+v*Math.cos(x))/L-b*Math.cos(y-x)}
 function chart(x,y){const Y=inv(g,gp,(S1(x,y)-S1(x,0))/(c*fp(x)));return [inv(f,fp,f(x)*gp(Y)),Y]}
 const wrap=x=>Math.atan2(Math.sin(x),Math.cos(x));
 function step(t,phi){
  const a=1-rho*t,B=-rho*Math.sqrt(1-t*t),x=a*Math.cos(phi)-B*Math.sin(phi),y=a*Math.sin(phi)+B*Math.cos(phi),X=1-x,Y=-y;
  const tn=(1+rho*rho-X*X-Y*Y)/(2*rho);
  return [tn,wrap(Math.atan2(Y,X)-Math.atan2(rho*Math.sqrt(1-tn*tn),1-rho*tn))];
 }
 function pair(x,y){const [u,v]=chord(x,y);let t=Math.sin(x+Math.asin(b*Math.hypot(u,v))-Math.atan2(v,u));const [tn,yn]=step(t,x);return [yn,step(tn,yn)[1]]}
 function chm(x,y){const U=inv(f,fp,f(x+y)-f(x));return [U,U-x-y]}
 let errFlux=0,errShear=0,errAxes=0,errDensity=0,maxOffAxis=0,n=0;
 for(let i=-5;i<=5;i++)for(let j=-5;j<=5;j++){
  const x=i*.01,y=j*.01,[u,v]=chord(x,y),L=Math.hypot(u,v);
  errFlux=Math.max(errFlux,Math.abs(b*(Math.sin(y-x)-Math.sin(y)+Math.sin(x))-(L*L-1)/(4*rho)*Math.tan((y-x)/2)));
  const z=chart(x,y),next=chart(...pair(x,y)),G=chm(...z);
  if(i*j===0)errAxes=Math.max(errAxes,Math.hypot(z[0]-x,z[1]-y),Math.hypot(next[0]-G[0],next[1]-G[1]));else maxOffAxis=Math.max(maxOffAxis,Math.hypot(next[0]-G[0],next[1]-G[1]));
  const e=1e-6,xp=chart(x+e,y),xm=chart(x-e,y),yp=chart(x,y+e),ym=chart(x,y-e);
  const det=((xp[0]-xm[0])*(yp[1]-ym[1])-(yp[0]-ym[0])*(xp[1]-xm[1]))/(4*e*e);
  const mu=(S1(x,y+e)-S1(x,y-e))/(2*e*c);
  errDensity=Math.max(errDensity,Math.abs(det*fp(z[0])-mu));n++;
 }
 for(let i=-10;i<=10;i++){
  const s=i*.01,C=Math.cos(s),T=Math.sin(s),A=c*C+b*T,B=c*C-b*T;
  const S=(2*c/3)*(2*Math.sin(s/2)**2)**2*(3*C*C-1)/(B*A*A);
  errShear=Math.max(errShear,Math.abs(c*fp(s)*S/B-4*(1-fp(s))));
 }
 const residual=[];
 for(const e of [.04,.02,.01,.005,.0025]){
  const z=chart(e,2*e),next=chart(...pair(e,2*e)),G=chm(...z);
  residual.push([e,Math.hypot(next[0]-G[0],next[1]-G[1])])
 }
 return {n,errFlux,errShear,errAxes,errDensity,maxOffAxis,residual};
}
console.log(JSON.stringify(audit(),null,2));
