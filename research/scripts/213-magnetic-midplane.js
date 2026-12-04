function audit(){
const J=([x,y])=>[-y,x],add=([x,y],[u,v])=>[x+u,y+v],sub=([x,y],[u,v])=>[x-u,y-v],mul=(a,[x,y])=>[a*x,a*y],dot=([x,y],[u,v])=>x*u+y*v,norm=u=>Math.hypot(...u),arg=u=>Math.atan2(u[1],u[0]),mod=a=>(a%(2*Math.PI)+2*Math.PI)%(2*Math.PI);
let n=0,errT=0,errQ=0,errC=0,errRecover=0,errMeasure=0,minAngle=Infinity;
function step(t,Q,R,D,rho){
 const a=D/2,x=a+rho*Math.sin(Q),y=-Math.sqrt(R*R+rho*rho-2*R*rho*t-x*x);
 const tn=t+D/R*Math.sin(Q),X=D-x,Y=-y;
 const delta=Math.atan2(rho*Math.sqrt(1-tn*tn),R-rho*tn);
 const c=Math.cos(2*delta),s=Math.sin(2*delta),u=[c*X+s*Y,-s*X+c*Y];
 return {tn,qn:Math.asin((u[0]-a)/rho),u,old:[x,y]};
}
function physical(C,R,D,rho){
 let start=[];
 function intersects(O){
  const z=sub(C,O),r=norm(z),a=(r*r+R*R-rho*rho)/(2*r),b2=R*R-a*a;
  if(b2<=0)return [];
  const v=mul(1/r,z);
  return [-1,1].map(k=>add(O,add(mul(a,v),mul(k*Math.sqrt(b2),J(v)))));
 }
 for(const P of intersects([0,0])){
  const v=mul(1/rho,J(sub(P,C)));
  if(dot(v,P)<0&&norm(sub(P,[D,0]))<R)start.push(P);
 }
 if(start.length!==1)throw Error("start");
 const P=start[0],angle0=arg(sub(P,C));let hits=[];
 for(let k=0;k<2;k++){
  const O=[k*D,0];
  for(const H of intersects(O)){
   const angle=mod(arg(sub(H,C))-angle0),v=mul(1/rho,J(sub(H,C))),nr=mul(1/R,sub(H,O));
   if(Math.min(angle,2*Math.PI-angle)>1e-8&&dot(v,nr)>0&&norm(sub(H,[(1-k)*D,0]))<=R+1e-12)hits.push({angle,k,H,v,nr});
  }
 }
 hits.sort((a,b)=>a.angle-b.angle);
 const {angle,k,H,v,nr}=hits[0];if(k!==1)throw Error("wrong next wall");
 const vout=sub(v,mul(2*dot(v,nr),nr)),Cp=add(H,mul(rho,J(vout)));
 return {u:sub([D,0],Cp),t:dot(v,J(nr)),angle};
}
let curvature=[];
for(const D of [.4,1,1.6]){
 const R=1,a=D/2,l=R-a;
 for(const rho of [1.1*l,2*l,5*l,10]){
  const ts=l/rho,h=Math.sqrt(rho*rho-l*l);
  function G(Q){return step(ts-D/R*Math.sin(Q),Q,R,D,rho).qn;}
  const d=1e-4*Math.min(1,h/rho),num=(G(d)+G(-d)-2*G(0))/(d*d),exact=-2*a*rho/(h*h);
  curvature.push({D,rho,num,exact,rel:Math.abs(num/exact-1)});
  for(let i=-3;i<=3;i++)for(let j=-3;j<=3;j++){
   let t=ts+i*.0003*Math.min(1-ts,h*h/(R*rho)),Q=j*.0003*Math.min(1,h/rho);
   for(let k=0;k<4;k++){
    const f=step(t,Q,R,D,rho),p=physical(f.old,R,D,rho);
    errT=Math.max(errT,Math.abs(p.t-f.tn));errQ=Math.max(errQ,Math.abs(Math.asin((p.u[0]-a)/rho)-f.qn));
    errC=Math.max(errC,norm(sub(p.u,f.u)));
    const rec=step(f.tn,f.qn,R,D,rho).old;errRecover=Math.max(errRecover,norm(sub(rec,f.u)));
    const eps=1e-7,fp=step(t+eps,Q,R,D,rho),fm=step(t-eps,Q,R,D,rho),gp=step(t,Q+eps,R,D,rho),gm=step(t,Q-eps,R,D,rho);
    const det=((fp.tn-fm.tn)*(gp.qn-gm.qn)-(gp.tn-gm.tn)*(fp.qn-fm.qn))/(4*eps*eps);
    const weight=(q,y)=>Math.cos(q)/y;
    errMeasure=Math.max(errMeasure,Math.abs(det*weight(f.qn,f.u[1])/weight(Q,f.old[1])-1));
    minAngle=Math.min(minAngle,p.angle);n++;t=f.tn;Q=f.qn;
   }
  }
 }
}
return {n,errT,errQ,errC,errRecover,errMeasure,minAngle,curvature};
}
console.log(JSON.stringify(audit(),null,2));
