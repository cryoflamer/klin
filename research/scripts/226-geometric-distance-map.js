function audit(){
 let n=0,err=0,ed=0,et=0,etr=0;
 for(const R of [.7,1,1.5])for(const rho of [.3,.8,2,5])for(let i=1;i<10;i++)for(let j=0;j<12;j++){
 const d=Math.abs(R-rho)+(R+rho-Math.abs(R-rho))*i/10,a=(R*R+d*d-rho*rho)/(2*R),b=Math.sqrt(d*d-a*a),q=j*Math.PI/6,x=d*Math.cos(q),y=d*Math.sin(q);
 const X=((a*a-b*b)*x+2*a*b*y)/(d*d),Y=((a*a-b*b)*y-2*a*b*x)/(d*d);
 const nx=(a*x+b*y)/(d*d),ny=(a*y-b*x)/(d*d);
 err=Math.max(err,Math.hypot(X-(x+2*b*ny),Y-(y-2*b*nx)));
 ed=Math.max(ed,Math.abs(Math.hypot(X,Y)-d));et=Math.max(et,Math.abs(Math.hypot(X-x,Y-y)-2*b));
 const D=.8*R;etr=Math.max(etr,Math.abs((X-D)**2+Y*Y-(d*d+D*D-2*D*X)));n++;
 }
 return {n,err,ed,et,etr};
}
console.log(audit());
