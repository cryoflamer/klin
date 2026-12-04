function audit(){
let n=0,err=0,errI=0,errTransfer=0,errCurv=0,minJac=Infinity;
for(const R of [.7,1,1.5])for(const ratio of [.4,1,1.6])for(const m of [1.1,2,5,10]){
const D=ratio*R,a=D/2,l=R-a,rho=m*l,h=Math.sqrt(rho*rho-l*l);
const p=(x,q)=>{const s=x*x+q*q,A=(R*R+s-rho*rho)/(2*R),B=Math.sqrt(s-A*A);return B*(A*x+B*q)/s};
const step=1e-4*Math.min(a,h);
const curv=-a*(a*l*l+(2*a-R)*h*h)/(R*R*h**3);
errCurv=Math.max(errCurv,Math.abs((p(a+step,h)+p(a-step,h)-2*p(a,h))/(step*step)-curv));
minJac=Math.min(minJac,a*l/(R*h));
for(let i=-3;i<=3;i++)for(let j=-3;j<=3;j++){
const x=a+i*.0001*Math.min(a,h),q=h+j*.0001*Math.min(a,h),s=x*x+q*q,A=(R*R+s-rho*rho)/(2*R),B=Math.sqrt(s-A*A),P=p(x,q);
const cos=(A*x+B*q)/s,sin=(B*x-A*q)/s;
const qB=B*cos+A*sin,xB=A*cos-B*sin;
err=Math.max(err,Math.abs(qB-(2*P-q)),Math.abs(P-B*cos));
errI=Math.max(errI,Math.abs(p(xB,qB)-P));
const S=(D-x)**2+q*q,AA=(R*R+S-rho*rho)/(2*R),BB=Math.sqrt(S-AA*AA);
const X=((AA*AA-BB*BB)*(D-x)+2*AA*BB*q)/S,Y=((AA*AA-BB*BB)*q-2*AA*BB*(D-x))/S;
const PP=p(D-x,q),QQ=2*PP-q;
errTransfer=Math.max(errTransfer,Math.abs(QQ+Y),Math.abs(p(X,-Y)-PP));n++;
}}
return {n,err,errI,errTransfer,errCurv,minJac}
}
console.log(audit());
