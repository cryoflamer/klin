function audit(){
 let n=0,err=0,errCircle=0,errLens=0,errMeasure=0;
 const R=1;
 const ab=(d,rho)=>{const a=(R*R+d*d-rho*rho)/(2*R);return [a,Math.sqrt(d*d-a*a)]};
 const rec=(d,s,rho)=>{const [a,b]=ab(d,rho),t=2*b,m=s/t,k=Math.sqrt(1-m*m);return [a*k+s/2,a*m-b*k]};
 const reflect=(x,y,rho)=>{const d=Math.hypot(x,y),[a,b]=ab(d,rho);return [((a*a-b*b)*x+2*a*b*y)/(d*d),((a*a-b*b)*y-2*a*b*x)/(d*d)]};
 const proj=(x,y,rho)=>{const d=Math.hypot(x,y),[a,b]=ab(d,rho);return 2*b*(a*y+b*x)/(d*d)};
 for(const D of [.4,1,1.6])for(const rho of [1.1*(1-D/2),2*(1-D/2),3,10]){
 const h=Math.sqrt(rho*rho-(1-D/2)**2),ds=Math.hypot(D/2,h);
 for(let i=-3;i<=3;i++)for(let j=-3;j<=3;j++){
 const d=ds+i*.0001*Math.min(ds,h),s=j*.0001*h,[a,b]=ab(d,rho),t=2*b,[x,y]=rec(d,s,rho);
 err=Math.max(err,Math.abs(proj(x,y,rho)-s),Math.abs(Math.hypot(x,y)-d));
 const [X,Y]=reflect(x,y,rho);
 const ss=(1-t*t/(2*d*d))*s-a*t/(d*d)*Math.sqrt(t*t-s*s);
 errCircle=Math.max(errCircle,Math.abs((X-x)-ss));
 const dd=Math.sqrt(d*d+D*D-D*s-2*D*a*Math.sqrt(1-s*s/(t*t))),[aa,bb]=ab(dd,rho);
 const snew=2*bb*(-aa*y-bb*(D-x))/(dd*dd);
 const [xx,yy]=reflect(D-x,-y,rho);
 errLens=Math.max(errLens,Math.hypot(...rec(dd,snew,rho).map((v,k)=>v-[xx,yy][k])));
 const e=1e-6*Math.min(h,d),xp=rec(d+e,s,rho),xm=rec(d-e,s,rho),yp=rec(d,s+e,rho),ym=rec(d,s-e,rho);
 const det=((xp[0]-xm[0])*(yp[1]-ym[1])-(yp[0]-ym[0])*(xp[1]-xm[1]))/(4*e*e);
 errMeasure=Math.max(errMeasure,Math.abs(det-d/Math.sqrt(t*t-s*s)));n++;
 }}
 return {n,err,errCircle,errLens,errMeasure}
}
console.log(audit());
