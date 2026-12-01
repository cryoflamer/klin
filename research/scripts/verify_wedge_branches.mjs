// Deterministic IEEE-754 double precision grid. Node.js, no dependencies.
function verify(){
 const angles=[[20,70],[30,140],[110,160],[30,90],[90,140],[45,135],[15,35],[10,170],[60,89],[91,120]];
 let states=0,excluded=0,branches=[0,0,0,0],maxD=0,maxTau=0,maxHeight=0,tilted=0,upright=0,vertical=0;
 for(const deg of angles){const a=deg.map(x=>x*Math.PI/180),e=a.map(x=>[Math.cos(x),Math.sin(x)]),n=e.map(([x,y],k)=>[k===0?-y:y,k===0?x:-x]);for(let i=0;i<2;i++){const j=1-i,A=a[i],B=a[j],sg=i===0?1:-1,c=n[i][1],cj=n[j][1];for(let k=1;k<100;k++){const d=2*k/100,r=Math.sqrt(2*d-d*d);for(let l=1;l<100;l++){const tau=r*(2*l/100-1),y=1-(d*d+tau*tau)/(2*d),x=y/Math.tan(A),q=-sg*Math.sqrt(d),p=-tau/q,vx=p*e[i][0]+q*e[i][1],vy=p*e[i][1]-q*e[i][0];
 const aa=n[j][0]*x+n[j][1]*y,bb=n[j][0]*vx+n[j][1]*vy,disc=bb*bb+2*aa*cj,D=1+(d-1)*Math.cos(2*(B-A))-(x+tau)*Math.sin(2*(B-A));maxD=Math.max(maxD,Math.abs(D-disc));
 const times=n.map(([nx,ny],k)=>{const u=k===i?0:nx*x+ny*y,v=nx*vx+ny*vy,z=v*v+2*u*ny;let roots=[];if(Math.abs(ny)<1e-14){if(v<0)roots=[-u/v];}else if(z>0){roots=[(v+Math.sqrt(z))/ny,(v-Math.sqrt(z))/ny];}return Math.min(Infinity,...roots.filter(t=>t>1e-10&&v-ny*t<0));});
 const S=c>1e-14?2*Math.sqrt(d)/c:Infinity,T=D>0&&Math.sqrt(D)>bb?2*aa/(Math.sqrt(D)-bb):Infinity;
 if(Math.abs(S-T)<1e-10||Math.abs(D)<1e-12){excluded++;continue;}
 const hit=T<S?j:i,ref=times[j]<times[i]?j:i;if(!Number.isFinite(Math.min(S,T))||hit!==ref)throw Error("branch mismatch");
 if(c>1e-14&&cj>1e-14){if(((d-1)**2+(tau-2*d*Math.tan(A))**2<1)!==(hit===i))throw Error("upright mismatch");upright++;}
 if(c>1e-14&&cj< -1e-14){const t=Math.max(0,Math.min(S,bb/cj)),minimum=aa+bb*t-cj*t*t/2;if((minimum>0)!==(hit===i))throw Error("tilted mismatch");tilted++;}
 if(Math.abs(c)<1e-14||Math.abs(cj)<1e-14)vertical++;
 const time=times[hit],X=x+vx*time,Y=y+vy*time-time*time/2,P=vx*e[hit][0]+(vy-time)*e[hit][1],Q=-vx*e[hit][1]+(vy-time)*e[hit][0],dd=Q*Q,tt=-P*Q;
 if(hit===j){const pred=(j===0?1:-1)*Math.sqrt(D)*(vx*e[j][0]+(vy-T)*e[j][1]);maxTau=Math.max(maxTau,Math.abs(pred-tt),Math.abs(D-dd));if(Math.abs(Math.cos(B))>1e-12){const f=-D*Math.tan(B)+(d*Math.sin(A)-tau*Math.cos(A))/Math.cos(B)*Math.sqrt(D/d);maxTau=Math.max(maxTau,Math.abs(f-tt));}}else{maxTau=Math.max(maxTau,Math.abs(dd-d),Math.abs(tt-(tau-2*d*Math.tan(A))));}
 maxHeight=Math.max(maxHeight,Math.abs(Y-(1-(dd*dd+tt*tt)/(2*dd))),Math.abs(X-Y/Math.tan(a[hit])));if(Y<-1e-9||Y>1+1e-9)throw Error("invalid height");branches[2*i+hit]++;states++;
 }} }}
 if(Math.max(maxD,maxTau,maxHeight)>1e-8)throw Error("residual");
 return {states,excluded,branches,maxD,maxTau,maxHeight,tilted,upright,vertical};
}
console.log(JSON.stringify(verify(), null, 2));
