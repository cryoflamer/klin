// Synthetic m=3 stationary-chain and normalized-action second jet test.
// Run: node test_chain_jet.js
function audit(){
 const add=(a,b)=>a.map((v,i)=>v+b[i]), scale=(a,s)=>a.map(v=>v*s), dot=(a,b)=>a.reduce((s,v,i)=>s+v*b[i],0), norm=a=>Math.hypot(...a);
 const mat=(n)=>Array.from({length:n},()=>Array(n).fill(0)), mul=(A,x)=>A.map(a=>dot(a,x)), sub=(a,b)=>add(a,scale(b,-1));
 function solve(A,b){A=A.map((a,i)=>[...a,b[i]]);for(let i=0;i<b.length;i++){let p=i;for(let j=i+1;j<b.length;j++)if(Math.abs(A[j][i])>Math.abs(A[p][i]))p=j;[A[i],A[p]]=[A[p],A[i]];for(let j=i+1;j<b.length;j++){let f=A[j][i]/A[i][i];for(let k=i;k<=b.length;k++)A[j][k]-=f*A[i][k]}}let x=b.map(()=>0);for(let i=b.length-1;i>=0;i--)x[i]=(A[i][b.length]-dot(A[i].slice(i+1,b.length),x.slice(i+1)))/A[i][i];return x}
 const A=[[[2,0,.6],[0,2,.6],[1,1,-1],[1,0,.13],[0,1,-.13],[4,0,.015],[0,4,.015],[2,2,.01]],[[1,0,.03],[0,1,-.03],[2,1,.02],[1,2,-.02],[1,1,.01]],[[2,0,.01],[0,2,.01],[1,1,.02]]];
 const B=[[[2,0,.7],[0,2,.7],[1,1,-.9],[1,0,-.34],[0,1,.34],[4,0,.02],[0,4,.02],[2,2,.02]],[[1,0,-.04],[0,1,.04],[3,0,.03],[0,3,-.03]],[[1,0,.02],[0,1,-.02],[2,2,.01]]];
 const seq=[A,B,A,A],N=5,I=[1,2,3], zeros=()=>Array(N).fill(0);
 function d(P,i,j,x,y){let s=0;for(const [a,b,c] of P){if(a<i||b<j)continue;let f=c;for(let k=0;k<i;k++)f*=a-k;for(let k=0;k<j;k++)f*=b-k;s+=f*x**(a-i)*y**(b-j)}return s}
 function partial(k,i,j,z,e=0){let x=z[k],y=z[k+1],p=seq[k];return d(p[0],i,j,x,y)+e*d(p[1],i,j,x,y)+e*e/2*d(p[2],i,j,x,y)}
 function evalAll(z,e){let f=0,g=zeros(),H=mat(N);for(let k=0;k<4;k++){f+=partial(k,0,0,z,e);g[k]+=partial(k,1,0,z,e);g[k+1]+=partial(k,0,1,z,e);for(let a=0;a<2;a++)for(let b=0;b<2;b++)H[k+a][k+b]+=partial(k,2-a-b,a+b,z,e)}return {f,g,H}}
 const inner=H=>I.map(i=>I.map(j=>H[i][j])), take=x=>I.map(i=>x[i]);
 function root(x,y,e){let z=[x,0,0,0,y];for(let i=0;i<30;i++){let {g,H}=evalAll(z,e);if(norm(take(g))<1e-14)return z;let w=solve(inner(H),take(g));I.forEach((j,k)=>z[j]-=w[k])}throw Error("root")}
 function jets(z,l,r){const {f,g,H}=evalAll(z,0),K=inner(H),u=[l[0],0,0,0,r[0]],v=[l[1],0,0,0,r[1]],Dg=zeros();
 for(let k=0;k<4;k++){let p=seq[k][1];Dg[k]+=d(p,1,0,z[k],z[k+1]);Dg[k+1]+=d(p,0,1,z[k],z[k+1])}
 let w=solve(K,scale(take(add(Dg,mul(H,u))),-1));I.forEach((j,k)=>u[j]=w[k]);
 function total(k,i,j,order){const x=z[k],y=z[k+1],a=u[k],b=u[k+1],c=v[k],h=v[k+1],p=seq[k],s=(i,j)=>d(p[0],i,j,x,y),t=(i,j)=>d(p[1],i,j,x,y),q=(i,j)=>d(p[2],i,j,x,y);
 if(order===1)return t(i,j)+s(i+1,j)*a+s(i,j+1)*b;
 return q(i,j)+2*(t(i+1,j)*a+t(i,j+1)*b)+s(i+2,j)*a*a+2*s(i+1,j+1)*a*b+s(i,j+2)*b*b+s(i+1,j)*c+s(i,j+1)*h}
 const gradient=order=>{let g=zeros();for(let k=0;k<4;k++){g[k]+=total(k,1,0,order);g[k+1]+=total(k,0,1,order)}return g};
 w=solve(K,scale(take(gradient(2)),-1));I.forEach((j,k)=>v[j]=w[k]);
 const Hess=order=>{let h=mat(N);for(let k=0;k<4;k++)for(let a=0;a<2;a++)for(let b=0;b<2;b++)h[k+a][k+b]+=total(k,2-a-b,a+b,order);return h};
 const L=[1,0,0,0,0],R=[0,0,0,0,1];for(const t of [L,R]){let w=solve(K,scale(take(mul(H,t)),-1));I.forEach((j,k)=>t[j]=w[k])}
 const H1=Hess(1),H2=Hess(2),L1=take(mul(H1,L)),R1=take(mul(H1,R));
 const C=[dot(L,mul(H,R)),dot(L,mul(H1,R)),dot(L,mul(H2,R))-2*dot(L1,solve(K,R1))],p1=gradient(1),p2=gradient(2);
 return {u,v,C,P:[(g[4]-g[0])/2,(p1[4]-p1[0])/2,(p2[4]-p2[0])/2],W:[f,...[1,2].map(order=>seq.reduce((s,_,k)=>s+total(k,0,0,order),0))]}}
 function base(x,y,e){let z=root(x,y,e),{f,g,H}=evalAll(z,e),K=inner(H),r=[0,0,0,0,1],w=solve(K,scale(take(mul(H,r)),-1));I.forEach((j,k)=>r[j]=w[k]);return {z,f,C:mul(H,r)[0],P:(g[4]-g[0])/2}}
 const b=base(0,0,0),j=jets(b.z,[0,0],[0,0]),r=[Math.abs(b.z[1]),Math.sign(b.z[1])*j.u[1],Math.sign(b.z[1])*j.v[1]];
 const product=(a,b)=>[a[0]*b[0],a[1]*b[0]+a[0]*b[1],a[2]*b[0]+2*a[1]*b[1]+a[0]*b[2]],area=product(product(r,r),scale(j.C,Math.sign(j.C[0]))),targets=[[-.7,.5],[.4,-.6],[.2,.3]];
 const exact=[...r,...j.C,...area];const out=[];
 for(const [X,Y] of targets){let t=jets(root(r[0]*X,r[0]*Y,0),[r[1]*X,r[2]*X],[r[1]*Y,r[2]*Y]),num=sub(sub(t.W,j.W),scale(product(j.P,r),Y-X));let w0=num[0]/area[0],w1=(num[1]-area[1]*w0)/area[0],w2=(num[2]-2*area[1]*w1-area[2]*w0)/area[0];out.push([w0,w1,w2])}
 function actual(e){let a=base(0,0,e),r=Math.abs(a.z[1]),area=r*r*Math.abs(a.C);return [r,a.C,area,...targets.map(([X,Y])=>(base(r*X,r*Y,e).f-a.f-a.P*r*(Y-X))/area)]}
 const zero=actual(0),v1=[r[1],j.C[1],area[1],...out.map(v=>v[1])],v2=[r[2],j.C[2],area[2],...out.map(v=>v[2])],rows=[];
 for(const h of [.02,.01,.005,.0025,.00125]){let p=actual(h),m=actual(-h),fd=scale(sub(p,m),1/(2*h)),sd=scale(sub(add(p,m),scale(zero,2)),1/h**2);rows.push([h,norm(sub(fd,v1))/norm(v1),norm(sub(sd,v2))/norm(v2)])}
 if(rows[3][1]>1e-5||rows[3][2]>1e-5||rows[1][2]>rows[0][2]/2)throw Error(JSON.stringify(rows));
 return {anchor:b.z,area,first:v1,second:v2,rows};
}
console.log(JSON.stringify(audit(),null,2));
