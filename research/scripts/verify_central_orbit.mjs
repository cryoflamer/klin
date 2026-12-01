// Deterministic central orbit and Jacobian verification, IEEE-754 double precision.
function verifyCentral(){
 const angles=[[20,70],[30,140],[110,160],[30,90],[90,140],[45,135],[60,120],[70,125],[5,150],[15,165],[65,130]];
 let tested=0,invalid=0,maxOrbit=0,maxJac=0,maxDet=0,maxReturnTrace=0,maxBezier=0;
 for(const [a,b] of angles){const A=a*Math.PI/180,B=b*Math.PI/180,u=1/Math.tan(A),v=-1/Math.tan(B),den=3+u*u-u*v+v*v,s2=2/den,d=[s2*(1+u*u),s2*(1+v*v)],y=d.map(z=>1-z/2);if(y.some(z=>z<=0)){invalid++;continue;}
 const theta=[A,B],S=Math.sin(2*(B-A)),C=Math.cos(2*(B-A)),a1=C+u*S/2,a2=C+v*S/2,k=-S+(u+v)*C/2+u*v*S/4,J=[[a1,-S,k,-a2],[a2,S,-k,-a1]],numJ=[];
 function map(i,d,tau){const j=1-i,ai=theta[i],aj=theta[j],eps=i===0?1:-1,q=-eps*Math.sqrt(d),p=-tau/q,Y=1-(d*d+tau*tau)/(2*d),X=Y/Math.tan(ai),vx=p*Math.cos(ai)+q*Math.sin(ai),vy=p*Math.sin(ai)-q*Math.cos(ai),nx=eps*Math.sin(aj),ny=-eps*Math.cos(aj),aa=nx*X+ny*Y,bb=nx*vx+ny*vy,D=bb*bb+2*aa*ny,T=2*aa/(Math.sqrt(D)-bb),same=eps*Math.cos(ai)>1e-14?2*Math.sqrt(d)/(eps*Math.cos(ai)):Infinity;if(!(T<same))throw Error("wrong branch");const P=vx*Math.cos(aj)+(vy-T)*Math.sin(aj),Q=-vx*Math.sin(aj)+(vy-T)*Math.cos(aj);return [Q*Q,-P*Q,T,X,Y,vx,vy];}
 for(let i=0;i<2;i++){const j=1-i,M=map(i,d[i],0);maxOrbit=Math.max(maxOrbit,Math.abs(M[0]-d[j]),Math.abs(M[1]));let step=1e-6*Math.min(d[i],2-d[i]),D1=map(i,d[i]+step,0),D0=map(i,d[i]-step,0),T1=map(i,d[i],step),T0=map(i,d[i],-step),num=[(D1[0]-D0[0])/(2*step),(T1[0]-T0[0])/(2*step),(D1[1]-D0[1])/(2*step),(T1[1]-T0[1])/(2*step)];numJ.push(num);maxJac=Math.max(maxJac,...num.map((x,k)=>Math.abs(x-J[i][k])));maxDet=Math.max(maxDet,Math.abs(J[i][0]*J[i][3]-J[i][1]*J[i][2]+1));tested++;}
 const [j,k2]=numJ;maxReturnTrace=Math.max(maxReturnTrace,Math.abs((j[0]*k2[0]+j[1]*k2[2]+j[2]*k2[1]+j[3]*k2[3])/2-(2*a1*a2-1)));
 if(a===65&&b===130){const M=map(0,d[0],0),T=M[2],P=[M[3],M[4]],V=[M[5],M[6]],R=[P[0]+V[0]*T,P[1]+V[1]*T-T*T/2],U=[P[0]+V[0]*T/3,P[1]+V[1]*T/3],W=[R[0]-V[0]*T/3,R[1]-(V[1]-T)*T/3];const controls=[P,U,W,R].map(p=>p.map(x=>Number(x.toFixed(10))));for(let z=0;z<=1000;z++){const t=z/1000,r=1-t;for(let i=0;i<2;i++){const f=r*r*r*controls[0][i]+3*r*r*t*controls[1][i]+3*r*t*t*controls[2][i]+t*t*t*controls[3][i],g=P[i]+V[i]*T*t-(i===1?(T*t)**2/2:0);maxBezier=Math.max(maxBezier,Math.abs(f-g));}}}
 }
 if(maxOrbit>1e-10||maxJac>1e-6||maxDet>1e-10||maxReturnTrace>1e-6||maxBezier>1e-9)throw Error("residual");return{tested,invalid,maxOrbit,maxJac,maxDet,maxReturnTrace,maxBezier};
}
console.log(JSON.stringify(verifyCentral(),null,2));
