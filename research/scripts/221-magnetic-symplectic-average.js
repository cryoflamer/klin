function audit(){
 const rho=Math.sqrt(3)/2,b=1/(2*rho),c=Math.sqrt(1-b*b),h=rho*c;
 const f=x=>.75*x+.5*Math.atanh(Math.sin(x))-Math.atanh(Math.sqrt(3)*Math.tan(x/2))/(2*Math.sqrt(3));
 const fp=x=>{const C=Math.cos(x);return (3*C*C-1)/(2*C*(2*C-1))};
 const g=y=>Math.sin(y)+b/c*(1-Math.cos(y)),gp=y=>Math.cos(y)+b/c*Math.sin(y);
 function inv(fun,der,v){let x=v;for(let i=0;i<6;i++)x-=(fun(x)-v)/der(x);return x}
 const fi=x=>inv(f,fp,x),gi=x=>inv(g,gp,x);
 function flat(t,x){const Y=gi((b-t)/(c*fp(x)));return [f(x)*gp(Y),Y]}
 function unflat([p,Y]){const x=fi(p/gp(Y));return [b-c*fp(x)*g(Y),x]}
 function F(z){
  const [t,x]=unflat(z),a=1-rho*t,B=-rho*Math.sqrt(1-t*t),u=a*Math.cos(x)-B*Math.sin(x),v=a*Math.sin(x)+B*Math.cos(x),X=1-u,Y=-v;
  const tn=(1+rho*rho-X*X-Y*Y)/(2*rho),phi=Math.atan2(Y,X)-Math.atan2(rho*Math.sqrt(1-tn*tn),1-rho*tn);
  return flat(tn,phi);
 }
 function G([p,y]){const q=fi(p)+y,P=f(q)-p;return [P,fi(P)-q]}
 function Gi([p,y]){const q=fi(p)-y,P=f(q)-p;return [P,q-fi(P)]}
 function C(j,z){for(let i=0;i<j;i++)z=F(z);for(let i=0;i<j;i++)z=Gi(z);return z}
 function mixed(p,Y){
  let x=0,y=0;
  for(let j=0;j<4;j++){
   let q=Y;
   for(let k=0;k<8;k++){const v=C(j,[p,q]);q+=Y-v[1]}
   const v=C(j,[p,q]);x+=v[0]/4;y+=q/4;
  }
  return [x,y];
 }
 function K([p,y]){
  let Y=y;
  for(let k=0;k<8;k++){const v=mixed(p,Y);Y+=y-v[1]}
  return [mixed(p,Y)[0],Y];
 }
 const dist=(a,b)=>Math.hypot(a[0]-b[0],a[1]-b[1]);
 function residual(z){return [dist(F(z),G(z)),dist(K(F(z)),G(K(z)))]}
 let n=0,max0=0,max1=0,axis=0,maxDet=0;
 for(let i=-3;i<=3;i++)for(let j=-3;j<=3;j++){
  const z=[i*.015,j*.015],v=residual(z);max0=Math.max(max0,v[0]);max1=Math.max(max1,v[1]);if(i*j===0)axis=Math.max(axis,dist(K(z),z));
  const e=1e-5,xp=K([z[0]+e,z[1]]),xm=K([z[0]-e,z[1]]),yp=K([z[0],z[1]+e]),ym=K([z[0],z[1]-e]);
  maxDet=Math.max(maxDet,Math.abs(((xp[0]-xm[0])*(yp[1]-ym[1])-(yp[0]-ym[0])*(xp[1]-xm[1]))/(4*e*e)-1));n++;
 }
 return {n,max0,max1,axis,maxDet,ray:[.04,.02,.01,.005,.0025].map(e=>[e,...residual([e,2*e])])}
}
console.log(JSON.stringify(audit(),null,2));
