function audit(){
 let n=0,e=0,ej=0,ex=0,er=0;const R=1;
 for(const D of [.4,1,1.6])for(const m of [1.1,2,5,10]){
 const L0=2-D,rho=m*L0/2,h=Math.sqrt(rho*rho-L0*L0/4),c=h/rho;
 const geom=(x,y)=>{const zx=Math.cos(x)+Math.cos(y)-D,zy=Math.sin(x)+Math.sin(y),L=Math.hypot(zx,zy),th=Math.atan2(zy,zx),b=Math.sqrt(rho*rho-L*L/4),X=(D+Math.cos(x)-Math.cos(y))/2+b*zy/L,Y=(Math.sin(x)-Math.sin(y))/2-b*zx/L;return {L,th,T:2*b*zy/L,s:X*X+Y*Y,X,Y,b}};
 const e0=1e-6,dx=geom(e0,0),mx=geom(-e0,0),dy=geom(0,e0),my=geom(0,-e0);
 const det=((dx.s-mx.s)*(dy.T-my.T)-(dy.s-my.s)*(dx.T-mx.T))/(4*e0*e0);
 ej=Math.max(ej,Math.abs(det+4*rho*rho*c*c/L0));
 for(let i=-3;i<=3;i++)for(let j=-3;j<=3;j++){
 const x=i*.0001*c,y=j*.0001*c,g=geom(x,y);
 const S=(D-g.X)**2+g.Y*g.Y;
 e=Math.max(e,Math.abs(S-g.s+D*(Math.cos(x)-Math.cos(y)+g.T)));
 const a=(1+S-rho*rho)/2,b=Math.sqrt(S-a*a),w=D-g.X,v=-g.Y;
 const X=((a*a-b*b)*w+2*a*b*v)/S,Y=((a*a-b*b)*v-2*a*b*w)/S;
 const s2=(D-X)**2+Y*Y,A=(1+s2-rho*rho)/2,B=Math.sqrt(s2-A*A),wx=D-X,vy=-Y;
 const z=Math.atan2(A*vy-B*wx,A*wx+B*vy);
 const gg=geom(y,z);ex=Math.max(ex,Math.hypot(gg.X-X,gg.Y-Y));
 const t=(1+rho*rho-g.s)/(2*rho),gamma=Math.asin(g.L/(2*rho));
 er=Math.max(er,Math.abs(x-(g.th-gamma+Math.asin(t))));n++;
 }}return {n,e,ej,ex,er}
}
console.log(audit());
