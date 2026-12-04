function audit(){
const J=([x,y])=>[-y,x],add=([x,y],[u,v])=>[x+u,y+v],sub=([x,y],[u,v])=>[x-u,y-v],mul=(a,[x,y])=>[a*x,a*y],dot=([x,y],[u,v])=>x*u+y*v,norm=u=>Math.hypot(...u),unit=a=>[Math.cos(a),Math.sin(a)],arg=u=>Math.atan2(u[1],u[0]),wrap=a=>Math.atan2(Math.sin(a),Math.cos(a)),mod=a=>(a%(2*Math.PI)+2*Math.PI)%(2*Math.PI);
let n=0,eT=0,eP=0,eQ=0,eC=0,eFlight=0,minAngle=Infinity,eArea=0;
function formula(t,phi,R,D,rho){
 const c=Math.sqrt(1-t*t),a=R-rho*t,b=rho*c,u=add(mul(a,unit(phi)),mul(-b,J(unit(phi)))),w=sub([D,0],u);
 const q=phi-Math.asin(t),tn=t+D/R*(Math.sin(q)+(R*Math.cos(phi)-D/2)/rho);
 const cn=Math.sqrt(1-tn*tn),de=Math.atan2(rho*cn,R-rho*tn),phin=wrap(arg(w)-de),qn=wrap(phin-Math.asin(tn));
 return {tn,phin,qn,u};
}
for(const D of [.4,1,1.6]){
 const R=1,l=R-D/2;
 for(const rho of [1.1*l,2*l,5*l,10]){
  const ts=l/rho;
  for(let i=-3;i<=3;i++)for(let j=-3;j<=3;j++){
   let t=ts+i*.001*(1-ts),phi=j*.001;
   for(let iter=0;iter<4;iter++){
    const f=formula(t,phi,R,D,rho),nn=unit(phi),e=J(nn),c=Math.sqrt(1-t*t),P=mul(R,nn);
    const vin=add(mul(c,nn),mul(t,e)),vout=sub(vin,mul(2*c,nn)),Cminus=add(P,mul(rho,J(vin))),C=add(P,mul(rho,J(vout))),T=mul(1/(2*rho),sub(C,Cminus));
    eT=Math.max(eT,norm(add(T,mul(c,e))));eC=Math.max(eC,norm(sub(C,f.u)));
    let hits=[];
    for(const k of [0,1]){
     const O=[k*D,0],u=sub(C,O),r=norm(u),a=(r*r+R*R-rho*rho)/(2*r),bb=R*R-a*a;
     if(bb<=0)continue;
     const n0=mul(1/r,u),b=Math.sqrt(bb);
     for(const s of [-1,1]){
      const Q=add(O,add(mul(a,n0),mul(s*b,J(n0)))),angle=mod(arg(sub(Q,C))-arg(sub(P,C)));
      if(Math.min(angle,2*Math.PI-angle)<1e-8)continue;
      const v=mul(1/rho,J(sub(Q,C))),nr=mul(1/R,sub(Q,O));
      if(dot(v,nr)>0 && norm(sub(Q,[(1-k)*D,0]))<=R+1e-12)hits.push({k,Q,angle,v,nr});
     }
    }
    hits.sort((a,b)=>a.angle-b.angle);
    const {k,Q,angle,v,nr}=hits[0];if(k!==1)throw Error("branch");
    const tactual=dot(v,J(nr)),phia=arg(mul(-1,nr)),qa=wrap(phia-Math.asin(tactual));
    eP=Math.max(eP,Math.abs(f.tn-tactual));eQ=Math.max(eQ,Math.abs(wrap(f.qn-qa)),Math.abs(wrap(f.phin-phia)));
    eFlight=Math.max(eFlight,Math.abs(wrap(f.qn-(phi-Math.asin(t)+angle-2*Math.asin(f.tn)))));
    const eps=1e-6,fp=formula(t+eps,phi,R,D,rho),fm=formula(t-eps,phi,R,D,rho),gp=formula(t,phi+eps,R,D,rho),gm=formula(t,phi-eps,R,D,rho);
    const det=((fp.tn-fm.tn)*wrap(gp.phin-gm.phin)-(gp.tn-gm.tn)*wrap(fp.phin-fm.phin))/(4*eps*eps);
    eArea=Math.max(eArea,Math.abs(det-1));
    minAngle=Math.min(minAngle,angle);n++;t=f.tn;phi=f.phin;
   }
  }
 }
}
return {n,eT,eP,eQ,eC,eFlight,minAngle,eArea};
}
console.log(audit());
