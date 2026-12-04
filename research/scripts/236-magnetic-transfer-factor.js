function audit(){let n=0,err=0,errJ=0,errAxes=0;const rows=[];for(const rho of [.6,Math.sqrt(3)/2,1,2]){const h=Math.sqrt(rho*rho-.25);
const geo=(m,w)=>{const B=2*Math.sqrt(1-m*m),U=Math.sqrt(B*B-w*w),L=Math.hypot(U-1,w),b=Math.sqrt(rho*rho-L*L/4),lam=b/L-m/B,X=.5+lam*w,Y=m*U/B-b*(U-1)/L;return {lam,s:X*X+Y*Y,S:(1-X)**2+Y*Y}};
const e=1e-5,a=geo(e,0),b=geo(-e,0),c=geo(0,e),d=geo(0,-e);errJ=Math.max(errJ,Math.abs(((a.s-b.s)*(c.lam-d.lam)-(c.s-d.s)*(a.lam-b.lam))/(4*e*e)-h/2));
for(const w of [.02,.01,.005,.0025]){let m=0;for(let i=0;i<8;i++){const f=geo(m,w).lam-h,df=(geo(m+1e-6,w).lam-geo(m-1e-6,w).lam)/2e-6;m-=f/df}const g=geo(m,w);rows.push({rho,w,coeff:(g.s+g.S-2*rho*rho)/(w*w),target:2*rho*rho-.25});err=Math.max(err,Math.abs(g.lam-h),Math.abs(g.S-g.s+2*g.lam*w));n++}
for(const x of [.01,.03,-.04]){const f=(x,y)=>geo(Math.sin((x-y)/2),Math.sin(x)+Math.sin(y));let z=f(x,0),z1=f(0,-x),z2=f(-x,0),z3=f(0,x);errAxes=Math.max(errAxes,Math.abs(z.lam-z1.lam),Math.abs(z2.lam-z3.lam),Math.abs(z.lam+z2.lam-2*h));}}
return {n,err,errJ,errAxes,rows}}
console.log(JSON.stringify(audit(),null,2));
