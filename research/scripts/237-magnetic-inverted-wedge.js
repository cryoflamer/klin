function audit(){let n=0,err=0,errInv=0,errGrad=0,errDisc=0;for(const R of [.7,1,1.5])for(const d of [.4,1,1.6])for(const rho of [.6*R,R,3*R]){
const D=d*R,V=[D/2,Math.sqrt(R*R-D*D/4)],k=R*R;
for(const O of [[0,0],[D,0]])for(let i=-4;i<=4;i++)for(let j=-4;j<=4;j++){
const phi=(O[0]===0?0:Math.PI)+i*.04,t=j*.1,b=rho*Math.sqrt(1-t*t),A=R-rho*t,nx=Math.cos(phi),ny=Math.sin(phi);
const r=[O[0]+R*nx-V[0],R*ny-V[1]],c=[O[0]+A*nx-b*ny-V[0],A*ny+b*nx-V[1]],cp=[O[0]+A*nx+b*ny-V[0],A*ny-b*nx-V[1]];
const dot=(u,v)=>u[0]*v[0]+u[1]*v[1],r2=dot(r,r),q=r.map(x=>k*x/r2),o=[O[0]-V[0],-V[1]],N=o.map(x=>x/R),e=[-N[1],N[0]],a=k/(2*R),u=dot(q,e),kap=(dot(c,c)-rho*rho)/k,kp=(dot(cp,cp)-rho*rho)/k;
const g=q.map((x,z)=>kap*x-c[z]),gp=q.map((x,z)=>kp*x-cp[z]),j0=dot(c,N)-a*kap,j1=dot(cp,N)-a*kp,gt=dot(g,e);
err=Math.max(err,Math.abs(kp-kap+4*u*gt/dot(q,q)));errInv=Math.max(errInv,Math.abs(j0-j1),Math.abs(j0-rho*t));errGrad=Math.max(errGrad,Math.abs(dot(g,g)-rho*rho),Math.abs(dot(gp,N)-dot(g,N)),Math.abs(dot(gp,e)+gt));errDisc=Math.max(errDisc,Math.abs(gt*gt+j0*j0-rho*rho));n++;
}}
return {n,err,errInv,errGrad,errDisc}}
console.log(audit());
