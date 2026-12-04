function audit(){
 let n=0,err=0,errTransfer=0,errNext=0,errBranch=0,errSum=0;
 for(const R of [.7,1,1.5])for(const k of [.4,1,1.6])for(const fac of [1.1,2,5,10]){
 const D=k*R,l=R-D/2,rho=fac*l,h=Math.sqrt(rho*rho-l*l);
 const rec=(m,w)=>{
 const B=2*Math.sqrt(R*R-m*m),U=Math.sqrt(B*B-w*w),L=Math.hypot(U-D,w),b=Math.sqrt(rho*rho-L*L/4);
 return [D/2-m*w/B+b*w/L,m*U/B-b*(U-D)/L];
 };
 const normal=(x,y)=>{const s=x*x+y*y,a=(R*R+s-rho*rho)/(2*R),b=Math.sqrt(s-a*a);return [(a*x+b*y)/s,(a*y-b*x)/s,b]};
 const F=(x,y)=>{const [nx,ny,b]=normal(D-x,-y);return [D-x+2*b*ny,-y-2*b*nx]};
 const extract=(nx,ny,mx,my)=>{const U=R*(nx+mx),w=R*(ny+my),B=Math.hypot(U,w);return [R*(ny-my)*B/(2*U),w]};
 for(let i=-3;i<=3;i++)for(let j=-3;j<=3;j++){
 const x=i*.0001*h/rho,y=j*.0001*h/rho,m=R*Math.sin((x-y)/2),w=R*(Math.sin(x)+Math.sin(y));
 const X=R*Math.cos(x),Y=R*Math.sin(x),QX=D-R*Math.cos(y),QY=-R*Math.sin(y),L=Math.hypot(X-QX,Y-QY),b=Math.sqrt(rho*rho-L*L/4),C=[(X+QX)/2+b*(Y-QY)/L,(Y+QY)/2-b*(X-QX)/L];
 const [cx,cy]=rec(m,w),B=2*Math.sqrt(R*R-m*m),s=cx*cx+cy*cy,S=(D-cx)**2+cy*cy;
 err=Math.max(err,Math.hypot(cx-C[0],cy-C[1]));
 errTransfer=Math.max(errTransfer,Math.abs(S-s+D*w*(2*b/L-2*m/B)));
 const [nx,ny]=normal(D-cx,-cy),[xx,yy]=F(cx,cy),[mx,my]=normal(D-xx,-yy),[mn,wn]=extract(nx,ny,mx,my),[rx,ry]=rec(mn,wn);
 errNext=Math.max(errNext,Math.hypot(rx-xx,ry-yy));
 errBranch=Math.max(errBranch,Math.abs(nx-Math.cos(y)),Math.abs(ny-Math.sin(y)));
 const [c0,d0]=rec(0,w),sum=c0*c0+(D-c0)**2+2*d0*d0;
 errSum=Math.max(errSum,Math.abs(sum-(2*rho*rho-2*R*R+D*Math.sqrt(4*R*R-w*w))));
 n++;
 }
 }
 return {n,err,errTransfer,errNext,errBranch,errSum};
}
console.log(audit());
