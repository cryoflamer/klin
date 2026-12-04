// Research 241; node, binary64, deterministic midpoint quadrature and direct circle intersections.
function overlap(b,rho){if(rho<=b)return 0;return 2*(rho*rho*Math.acos(b/rho)-b*Math.sqrt(rho*rho-b*b));}
function main(){
 const {sin,cos,acos,atan2,sqrt,PI,abs,min,max}=Math;
 let n=0,mismatch=0,escapeSame=0,escapeOpp=0,escUnclassified=0,errArea=0,errSurv=0,errEscape=0;
 const rows=[];
 for(const R of [.7,1,1.5])for(const d of [.4,1,1.6]){
  const a=d*R/2,alpha=acos(a/R),v=R*sin(alpha),b=R*sin(alpha/2);
  for(const rho of [.6*b,1.01*b,.9*v,v,min(1.05*v,.999*R),.999*R]){
   if(rho>=R)continue;
   let area=0,surv=0,escape=0;
   const N=32768,dt=PI/N;
   for(let i=0;i<N;i++){
    const t=-PI/2+(i+.5)*dt,j=rho*sin(t),g=rho*cos(t),delta=atan2(g,R-j),weight=R*g*dt;
    const w=2*min(alpha,delta),s=max(0,min(2*alpha,4*delta-2*alpha));
    area+=weight*w;surv+=weight*s;escape+=weight*(w-s);
   }
   const A=PI*rho*rho-overlap(v,rho),S=2*(overlap(b,rho)-overlap(v,rho)),E=A-S;
   errArea=max(errArea,abs(A-area));errSurv=max(errSurv,abs(S-surv));errEscape=max(errEscape,abs(E-escape));
   if(R===1&&d===1)rows.push({rho,A,S,E,fraction:E/A});
   for(let i=0;i<101;i++)for(let k=0;k<101;k++){
    const j=rho*(-1+2*(i+.37)/101),g=sqrt(rho*rho-j*j),phi=alpha*(-1+2*(k+.43)/101),delta=atan2(g,R-j);
    const p=[-a+R*cos(phi),R*sin(phi)];
    const centers=[1,-1].map(s=>[-a+(R-j)*cos(phi)-s*g*sin(phi),(R-j)*sin(phi)+s*g*cos(phi)]);
    const sep=centers.map(([x,y])=>((x*x+(y-v)**2-rho*rho)*(x*x+(y+v)**2-rho*rho)<0));
    const pred=[phi>alpha-2*delta,phi<2*delta-alpha];
    n++;if(sep[0]!==pred[0]||sep[1]!==pred[1])mismatch++;
    if(sep[0]&&!sep[1]){
     const [x,y]=centers[1],theta0=atan2(p[1]-y,p[0]-x);
     let best=Infinity,side=0;
     for(const s of [-1,1]){
      const ox=s*a,dx=x-ox,dy=y,rr=Math.hypot(dx,dy);
      if(rr<1e-12||rr>R+rho||rr<abs(R-rho))continue;
      const z=(R*R-rho*rho+rr*rr)/(2*rr),h=sqrt(max(0,R*R-z*z)),nx=dx/rr,ny=dy/rr;
      for(const e of [-1,1]){
       const px=ox+z*nx-e*h*ny,py=z*ny+e*h*nx;
       if((px+s*a)**2+py*py>R*R+1e-9*R*R||Math.hypot(px-p[0],py-p[1])<1e-8*R)continue;
       let angle=atan2(py-y,px-x)-theta0;angle=(angle+2*PI)%(2*PI);
       if(angle>1e-9&&angle<best){best=angle;side=s;}
      }
     }
     if(side===-1)escapeSame++;else if(side===1)escapeOpp++;else escUnclassified++;
    }
   }
  }
 }
 const singular=[];for(const eps of [.01,.001,.0001,.00001]){const v=sqrt(3)/2;singular.push({eps,ratio:overlap(v,v+eps)/eps**1.5,target:8*sqrt(2*v)/3});}
 const result={n,mismatch,escapeSame,escapeOpp,escUnclassified,errArea,errSurv,errEscape,rows,singular};
 if(mismatch||escUnclassified||Math.max(errArea,errSurv,errEscape)>1e-6)throw Error(JSON.stringify(result));
 return result;
}
console.log(JSON.stringify(main()));
