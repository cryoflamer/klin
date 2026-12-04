function audit(){
 let n=0,err=0,errShift=0,errArea=0,errLin=0,errInv=0;
 for(const R of [.7,1,1.5])for(const ratio of [.4,1,1.6])for(const factor of [1.1,2,5,10]){
 const D=ratio*R,l=R-D/2,rho=factor*l,h=Math.sqrt(rho*rho-l*l),s0=D*D/4+h*h;
 const ab=s=>{const a=(R*R+s-rho*rho)/(2*R);return [a,Math.sqrt(s-a*a)]};
 const F=(s,q)=>{const S=s-D*q,H=Math.sqrt(s-(D+q)**2/4),[a,b]=ab(S);return [S,-q+4*b*(a*H-b*(D-q)/2)/S]};
 const I=(s,q)=>{const [a,b]=ab(s),H=Math.sqrt(s-(D+q)**2/4);return [s,-D+((a*a-b*b)*(D+q)+4*a*b*H)/s]};
 for(let i=-3;i<=3;i++)for(let j=-3;j<=3;j++){
 const X=D/2+i*.0001*Math.min(h,D),Y=-h+j*.0001*Math.min(h,D),s=X*X+Y*Y,q=2*X-D;
 const [S,Q]=F(s,q),w=D-X,v=-Y,[a,b]=ab(w*w+v*v),xx=((a*a-b*b)*w+2*a*b*v)/S,yy=((a*a-b*b)*v-2*a*b*w)/S;
 err=Math.max(err,Math.hypot((D+Q)/2-xx,-Math.sqrt(S-(D+Q)**2/4)-yy));
 errShift=Math.max(errShift,Math.abs(Q+q-2*(xx-w)));
 const e=1e-6*Math.min(h,D),sp=F(s+e*R,q),sm=F(s-e*R,q),qp=F(s,q+e),qm=F(s,q-e);
 const det=((sp[0]-sm[0])*(qp[1]-qm[1])-(qp[0]-qm[0])*(sp[1]-sm[1]))/(4*e*e*R);
 errArea=Math.max(errArea,Math.abs(det-yy/Y));
 const inv=I(...I(s,q));errInv=Math.max(errInv,Math.abs(inv[1]-q));n++;
 }
 const e=1e-6*Math.min(h,D),sp=F(s0+e*R,0),sm=F(s0-e*R,0),qp=F(s0,e),qm=F(s0,-e);
 errLin=Math.max(errLin,Math.abs((sp[1]-sm[1])/(2*e*R)-2/R),Math.abs((qp[1]-qm[1])/(2*e)-(1-2*D/R)));
 }
 return {n,err,errShift,errArea,errLin,errInv}
}
console.log(audit());
