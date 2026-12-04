function audit(){
let n=0,err=0,errK=0,errStep=0,errDensity=0,errEta=0;
for(const R of [.7,1,1.5])for(const ratio of [.4,1,1.6])for(const fac of [1.1,2,5,10]){
 const D=ratio*R,l=R-D/2,hv=Math.sqrt(R*R-D*D/4),rho=fac*l,h=Math.sqrt(rho*rho-l*l),k=R*R;
 const O=[-D/2,-hv],N=O.map(x=>x/R),e=[-N[1],N[0]],a=k/(2*R),dot=(x,y)=>x[0]*y[0]+x[1]*y[1];
 const central=[0,-h-hv],K0=(dot(central,central)-rho*rho)/k,j0=l;
 const r=[l,-hv],q=r.map(x=>k*x/dot(r,r)),u0=dot(q,e);
 const gsign=Math.sign(K0*u0-dot(central,e));
 const geom=(j,u,sg)=>{const g=sg*Math.sqrt(rho*rho-j*j),K=(k-2*a*j+2*u*g)/(a*a+u*u);return {K,c:[(j+a*K)*N[0]+(K*u-g)*e[0],(j+a*K)*N[1]+(K*u-g)*e[1]]}};
 for(let i=-3;i<=3;i++)for(let t=-3;t<=3;t++){
 const j=j0+i*.0001*Math.min(l,rho-l),u=u0+t*.0001*R,g=gsign*Math.sqrt(rho*rho-j*j),p=geom(j,u,gsign),z=geom(j,u,-gsign);
 err=Math.max(err,Math.abs(dot(p.c,p.c)-rho*rho-k*p.K));errK=Math.max(errK,Math.abs(z.K-p.K+4*u*g/(a*a+u*u)));
 if(Math.abs(p.K)>1e-8){const u2=u-2*g/p.K,back=geom(j,u2,-gsign);errStep=Math.max(errStep,Math.hypot(back.c[0]-p.c[0],back.c[1]-p.c[1]));}
 const plus=geom(j,u,1),minus=geom(j,u,-1);
 errEta=Math.max(errEta,Math.abs((plus.K-minus.K)/(plus.K+minus.K)*(k-2*a*j)/(2*Math.sqrt(rho*rho-j*j))-u));
 const eps=1e-6*R,jp=geom(j+eps,u,gsign).c,jm=geom(j-eps,u,gsign).c,up=geom(j,u+eps,gsign).c,um=geom(j,u-eps,gsign).c;
 const det=((jp[0]-jm[0])*(up[1]-um[1])-(jp[1]-jm[1])*(up[0]-um[0]))/(4*eps*eps);
 errDensity=Math.max(errDensity,Math.abs(Math.abs(det)-k/(a*a+u*u)));n++;
 }}
return {n,err,errK,errStep,errDensity,errEta}}
console.log(audit());
