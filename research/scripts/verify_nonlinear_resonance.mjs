// Deterministic double precision phase portraits and independent ballistic checks.
function generate(){
 const rad=Math.PI/180,phi=(1+Math.sqrt(5))/2,alpha3=Math.acos((1-Math.sqrt(3))/2)/2,alpha4=Math.acos(-1/phi)/2;
 function central(a,b){const u=1/Math.tan(a),v=-1/Math.tan(b),q=3+u*u-u*v+v*v;return [2*(1+u*u)/q,2*(1+v*v)/q];}
 function K(a,b){const C=Math.cos(2*(b-a)),S=Math.sin(2*(b-a));return(C+S/(2*Math.tan(a)))*(C-S/(2*Math.tan(b)));}
 let lo=94*rad,hi=95*rad;for(let i=0;i<52;i++){const x=(lo+hi)/2;if((K(60*rad,lo)-.25)*(K(60*rad,x)-.25)<=0)hi=x;else lo=x;}
 const beta=(lo+hi)/2;
 let maxMap=0,maxCycle=0,maxShear=0,maxArea=0,physicalSteps=0,points=0,exits=0;
 function exact(x,y,k){const u=Math.sqrt(2-k-(1+x)**2+k*(1+x+y)**2)-1;return [u,u-x-y];}
 function derivative(x,y,k){const U=exact(x,y,k)[0],a=(-1-x+k*(1+x+y))/(1+U),b=k*(1+x+y)/(1+U);return [a,b,a-1,b-1];}
 function mul(a,b){return[a[0]*b[0]+a[1]*b[2],a[0]*b[1]+a[1]*b[3],a[2]*b[0]+a[3]*b[2],a[2]*b[1]+a[3]*b[3]];}
 function phase(x,y,a,d0){return[d0*(1+x)**2,-Math.tan(a)*d0*(1+x)*y];}
 function local(d,t,a,d0){return[Math.sqrt(d/d0)-1,-t/(Math.tan(a)*Math.sqrt(d*d0))];}
 function physical(i,d,t,angles){const A=angles[i],B=angles[1-i],eps=i===0?1:-1,q=-eps*Math.sqrt(d),p=-t/q,y=1-(d*d+t*t)/(2*d),x=y/Math.tan(A),vx=p*Math.cos(A)+q*Math.sin(A),vy=p*Math.sin(A)-q*Math.cos(A),nx=eps*Math.sin(B),ny=-eps*Math.cos(B),a=nx*x+ny*y,b=nx*vx+ny*vy,D=b*b+2*a*ny,T=D>0&&Math.sqrt(D)>b?2*a/(Math.sqrt(D)-b):Infinity,Ts=eps*Math.cos(A)>0?2*Math.sqrt(d)/(eps*Math.cos(A)):Infinity;if(!(y>0&&y<1&&T<Ts&&Number.isFinite(T)))throw Error("nonalternating branch");const P=vx*Math.cos(B)+(vy-T)*Math.sin(B),Q=-vx*Math.sin(B)+(vy-T)*Math.cos(B);physicalSteps++;return[Q*Q,-P*Q];}
 for(let i=-40;i<=40;i++){const a=i/500;let x=a,y=0,J=[1,0,0,1];for(let j=0;j<4;j++){J=mul(derivative(x,y,1),J);[x,y]=exact(x,y,1);}maxCycle=Math.max(maxCycle,Math.abs(x-a),Math.abs(y));maxShear=Math.max(maxShear,Math.abs(J[0]-1),Math.abs(J[1]-4*a*a/(1-a)),Math.abs(J[2]),Math.abs(J[3]-1));}
 const configs=[{a:alpha3,b:Math.PI-alpha3,n:3,title:"(a) $1:3$",kind:3},{a:alpha4,b:Math.PI-alpha4,n:4,title:"(b) $1:4$",kind:4},{a:alpha4+.3*rad,b:Math.PI-alpha4-.3*rad,n:4,title:"(c) $\\alpha=\\alpha_{1:4}+\\pi/600$",kind:0},{a:60*rad,b:beta,n:6,title:"(d) $\\alpha=\\pi/3,\\ \\beta\\simeq1.648$",kind:-3}];
 // Time reversal on the collision section is (xi,eta) -> (xi,-eta).
 function strobe(x,y,cfg){const {a,b,n,kind}=cfg,d0=central(a,b)[0],k=Math.cos(2*a)**2-Math.cos(2*a);
 if(kind!==-3){for(let z=0;z<n;z++)[x,y]=exact(x,y,k);return [x,y];}
 let [d,t]=phase(x,y,a,d0);for(let z=0;z<n;z++)[d,t]=physical(z%2,d,t,[a,b]);return local(d,t,a,d0);}
 let maxReverse=0;
 for(const cfg of configs)for(let j=0;j<48;j++){const x=.04*Math.cos(j),y=.04*Math.sin(j),[u,v]=strobe(x,y,cfg),[p,q]=strobe(u,-v,cfg);maxReverse=Math.max(maxReverse,Math.abs(p-x),Math.abs(q+y));}
 // Even finite difference isolates the quadratic displacement to O(h^4).
 const asym=configs[3],h=1e-4;
 function angularJet(t){const x=h*Math.cos(t),y=h*Math.sin(t),[u,v]=strobe(x,y,asym),[p,q]=strobe(-x,-y,asym);const dx=(u+p)/2,dy=(v+q)/2;return {cross:(x*dy-y*dx)/h**3,radial:(x*dx+y*dy)/h**3};}
 const asymRays=[];for(let j=0;j<720;j++){let l=j*Math.PI/360,r=(j+1)*Math.PI/360;if(angularJet(l).cross*angularJet(r).cross>=0)continue;for(let i=0;i<25;i++){const m=(l+r)/2;if(angularJet(l).cross*angularJet(m).cross<=0)r=m;else l=m;}const t=(l+r)/2;asymRays.push({degrees:t/rad,radial:angularJet(t).radial});}
 const chunks=[];
 for(const cfg of configs){const {a,b,n,title,kind}=cfg,d0=central(a,b),k=Math.cos(2*a)**2-Math.cos(2*a),sym=kind!==-3;let paths=[],count=0,escaped=0;
 const radii=kind===0?[.012,.024,.036,.048,.060,.072]:[.018,.037,.063],nangle=kind===0?1:12,limit=kind===0?350:1400, spacing=kind===0?.0018:.00085;
 for(const radius of radii)for(let j=0;j<nangle;j++)for(const direction of (kind===0?[1]:[1,-1])){const angle=2*Math.PI*(j+.27)/12;let x=radius*Math.cos(angle),y=direction*radius*Math.sin(angle),last=null,coords=[];
 for(let l=0;l<limit;l++){if(Math.max(Math.abs(x),Math.abs(y))>.09){exits++;escaped++;break;}
 if(!last||Math.hypot(x-last[0],y-last[1])>spacing){coords.push("("+x.toFixed(6)+","+(direction*y).toFixed(6)+")");last=[x,y];count++;points++;}
 if(sym){for(let z=0;z<n;z++){const [d,t]=phase(x,y,a,d0[0]),[D,T]=physical(0,d,t,[a,b]),ref=local(D,-T,a,d0[0]),out=exact(x,y,k);maxMap=Math.max(maxMap,Math.abs(ref[0]-out[0]),Math.abs(ref[1]-out[1]));const J=derivative(x,y,k);maxArea=Math.max(maxArea,Math.abs((J[0]*J[3]-J[1]*J[2])*(1+out[0])-(1+x)));[x,y]=out;}}
 else{let [d,t]=phase(x,y,a,d0[0]);for(let z=0;z<n;z++)[d,t]=physical(z%2,d,t,[a,b]);[x,y]=local(d,t,a,d0[0]);}
 }
 if(coords.length)paths.push(" \\draw[blue!65!black,only marks] plot[mark=*,mark size=.25pt] coordinates {"+coords.join(" ")+"};");
 }
 const guide3=kind===3?String.raw` \draw[black!55,densely dashed,line width=.75pt] (0,-.09)--(0,.09);
 \draw[black!55,densely dashed,line width=.75pt] plot[domain=-.09:.09,samples=61] (\x,{\x+\x*\x/2});
 \draw[black!55,densely dashed,line width=.75pt] plot[domain=-.09:.09,samples=61] (\x,{-\x-\x*\x/2});`:"";
 const guide4=kind===4?String.raw` \draw[orange,densely dashed,line width=1.05pt] (-.09,0)--(.09,0) (0,-.09)--(0,.09);`:"";
 const panel=String.raw`\begin{minipage}[t]{.48\linewidth}
\centering
\begin{tikzpicture}[x=22cm,y=22cm,>=Stealth]
 \path[use as bounding box] (-.12,-.12) rectangle (.125,.125);
 \draw[->,thin] (-.09,0)--(.103,0) node[right] {$\xi$};
 \draw[->,thin] (0,-.09)--(0,.103) node[above] {$\eta$};
 \begin{scope}
 \clip (-.09,-.09) rectangle (.09,.09);
`+paths.join("\n")+"\n"+guide3+"\n"+guide4+String.raw`
 \end{scope}
 \draw[thin] (-.09,-.09) rectangle (.09,.09);
 \foreach \j/\lab in {-.06/-0.06,.06/0.06}{
  \draw (\j,-.09)--++(0,-.002) node[below] {\scriptsize $\lab$};
  \draw (-.09,\j)--++(-.002,0) node[left] {\scriptsize $\lab$};
 }
 \fill (0,0) circle (1pt);
\end{tikzpicture}
\par `+title+String.raw`
\end{minipage}`;
 chunks.push({panel,count,escaped});
 }
 const stats={beta:beta/rad,K:K(60*rad,beta),physicalSteps,points,exits,maxMap,maxCycle,maxShear,maxArea,maxReverse,asymRays,panels:chunks.map(({count,escaped})=>({count,escaped}))};if(Math.max(maxMap,maxCycle,maxShear,maxArea,maxReverse)>1e-9)throw Error(JSON.stringify(stats));
 return {figure:"% Generated by research/scripts/verify_nonlinear_resonance.mjs --tikz\n"+[chunks.slice(0,2),chunks.slice(2)].map(row=>"\\noindent\\makebox[\\linewidth][s]{%\n"+row.map(x=>x.panel).join("\\hfill\n")+"%\n}").join("\\par\\medskip\n")+"\\par\n",stats};
}
const result=generate(); if(process.argv.includes('--tikz')) process.stdout.write(result.figure); else console.log(JSON.stringify(result.stats,null,2));
