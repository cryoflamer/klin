#include <quadmath.h>
#include <cstdio>
#include <cstdlib>
#include <stdexcept>
#include <vector>
#include <initializer_list>
using Q=__float128;
Q parse(const char*s){return strtoflt128(s,nullptr);}void out(Q x){char b[100];quadmath_snprintf(b,sizeof b,"%.34Qg",x);printf(" %s",b);}
Q pi=acosq(-1),tw=2*pi,K;
struct V{Q p,y;};struct M{Q a,b,c,d;};
V init(Q x,int kind){if(kind==2)return {x,0};Q p=K*sinq(x)/2;return {p,x-asinq(p)};}
M step(V&z){Q t=asinq(z.p)+z.y,u=K*sinq(t)-z.p;if(fabsq(u)>=1||fabsq(z.p)>=1)throw std::runtime_error("range");Q r=1/sqrtq(1-z.p*z.p),s=1/sqrtq(1-u*u),b=K*cosq(t),a=b*r-1;z={u,asinq(u)-t};return {a,b,s*a-r,s*b-1};}
M mul(M a,M b){return {a.a*b.a+a.b*b.c,a.a*b.b+a.b*b.d,a.c*b.a+a.d*b.c,a.c*b.b+a.d*b.d};}
M inv(M A){Q d=A.a*A.d-A.b*A.c;return {A.d/d,-A.b/d,-A.c/d,A.a/d};}
V mv(M A,V v){return {A.a*v.p+A.b*v.y,A.c*v.p+A.d*v.y};}
V shot(Q x,int n,int kind){V z=init(x,kind),v={1,0};if(kind==1){v.p=K*cosq(x)/2;v.y=1-v.p/sqrtq(1-z.p*z.p);}for(int j=0;j<n/2;j++)v=mv(step(z),v);if(n%2==0&&kind==2)return {z.y,v.y};Q t=asinq(z.p)+z.y,c=K*cosq(t)/2;return {z.p-K*sinq(t)/2,(1-c/sqrtq(1-z.p*z.p))*v.p-c*v.y};}
Q solve(Q x,int n,int kind){for(int it=0;it<40;it++){auto s=shot(x,n,kind);if(fabsq(s.p)<parse("2e-28"))return x;Q dx=s.p/s.y;bool ok=false;for(int j=0;j<25;j++,dx/=2){try{if(fabsq(shot(x-dx,n,kind).p)<fabsq(s.p)){x-=dx;ok=true;break;}}catch(...){} }if(!ok)throw std::runtime_error("damping");}throw std::runtime_error("iterations");}
Q wrap(Q x){return x-floorq(x+0.5Q);}
struct Chart{Q tc,c;
 Chart(){V z=init(parse("1.4307729260619686"),1);M J;for(int i=0;i<20;i++){V w=z;J={1,0,0,1};for(int j=0;j<5;j++)J=mul(step(w),J);V f{w.p-z.p,w.y-z.y};if(hypotq(f.p,f.y)<parse("1e-31"))break;V dz=mv(inv({J.a-1,J.b,J.c,J.d-1}),f);z.p-=dz.p;z.y-=dz.y;}tc=asinq(z.p)+z.y;V w=z;J={1,0,0,1};for(int j=0;j<5;j++)J=mul(step(w),J);M B=tvjac(z);M L=mul(mul(B,J),inv(B));c=powq(fabsq(L.c/L.b),.25Q);printf("CHART");for(Q v:{tc,c,hypotq(w.p-z.p,w.y-z.y),z.p-K*sinq(tc)/2})out(v);puts("");if(hypotq(w.p-z.p,w.y-z.y)>parse("1e-26"))throw std::runtime_error("parent");}
 M tvjac(V z){Q t=asinq(z.p)+z.y,r=1/sqrtq(1-z.p*z.p),d=K*cosq(t)/2;return {r,1,1-d*r,-d};}
 V tv(V z){Q t=asinq(z.p)+z.y;return {t,z.p-K*sinq(t)/2};}
 V xy(V z){auto v=tv(z);Q a=-c*(v.p-tc),b=-v.y/c;return {atan2q(b,a)/tw,-pi*(a*a+b*b)};}
 V state(Q x,Q y){if(y>=0)throw std::runtime_error("radius");Q r=sqrtq(-y/pi),t=tc-r*cosq(tw*x)/c,v=-c*r*sinq(tw*x),p=v+K*sinq(t)/2;return {p,t-asinq(p)};}
 M jac(V z){auto v=tv(z);Q a=-c*(v.p-tc),b=-v.y/c,r=a*a+b*b;return mul({b*c/(tw*r),-a/(tw*r*c),2*pi*a*c,2*pi*b/c},tvjac(z));}
 Q primitive(V z){auto v=tv(z);return (v.p-tc)*v.y/2-K*cosq(v.p)/2;}
};
struct Ret{V end;M J;Q W,wind,h,f;};
Ret evolve(Chart&C,V z,int q){V start=z;Q W=0,wind=0,prev=C.xy(z).p,hmin=1,flight=2;M J{1,0,0,1};for(int i=0;i<5*q;i++){Q t=asinq(z.p)+z.y,Qn=sqrtq(1-z.p*z.p),vx=-cosq(t),vy=-sinq(t),wx=-K-z.p*vy-Qn*vx,wy=z.p*vx-Qn*vy,h=1-wx*wx-wy*wy,B=wx*vx+wy*vy;if(h<=0)throw std::runtime_error("disk");Q l=-B+sqrtq(B*B+h);if(l<=0||l>=2*Qn)throw std::runtime_error("flight");hmin=fminq(hmin,h);flight=fminq(flight,fminq(l,2*Qn-l));J=mul(step(z),J);Q t1=asinq(z.p)+z.y;W+=2*(1-cosq((t+t1)/2))-K*(1-cosq(t));if(i%5==4){Q x=C.xy(z).p;wind+=wrap(x-prev);prev=x;}}return {C.xy(z),mul(mul(C.jac(z),J),inv(C.jac(start))),W-C.primitive(z)+C.primitive(start),wind,hmin,flight};}
struct Orb{int q,p;Q g,A,y,W,R;M J;V z;};
Orb build(Chart&C,int q,int p,int kind,Q seed){Q x=solve(seed,5*q,kind);V z=init(x,kind),v=z;int idx=-1;Q best=1;for(int i=0;i<5*q;i++){auto a=C.xy(v);auto tv=C.tv(v);Q e=fabsq(a.p);if(fabsq(tv.p-C.tc)<.1Q&&e<best){best=e;idx=i;z=v;}step(v);}auto a=C.xy(z);auto r=evolve(C,z,q);std::vector<Q> hull(q);v=z;for(int i=0;i<q;i++){int j=(1LL*i*p)%q;Q a=C.xy(v).p;if(a<0)a+=1;if(i==0)a=0;hull[j]=a;for(int k=0;k<5;k++)step(v);}Q gap=1-hull.back();for(int j=1;j<q;j++)gap=fminq(gap,hull[j]-hull[j-1]);Q g=hull[1],A=g*g/fabsq(r.J.b),R=(2-r.J.a-r.J.d)/4;printf("ORBIT %d %d %d",q,kind,idx);for(Q w:{x,a.p,a.y,R,g,gap,r.J.b,A,r.wind,r.end.p-a.p,r.end.y-a.y,r.h,r.f})out(w);puts("");if(best>parse("1e-20")||gap<=0||fabsq(r.wind-p)>parse("1e-20")||r.J.b<=0||hypotq(r.end.p-a.p,r.end.y-a.y)>parse("1e-22"))throw std::runtime_error("anchor/order/twist");return {q,p,g,A,a.y,r.W,R,r.J,z};}
struct Surface{Chart&C;Orb&o;Q g,A,yref;Surface(Chart&c,Orb&orb,Orb&ref):C(c),o(orb),g(ref.g),A(ref.A),yref(ref.y){};
 std::vector<Q> eval(Q X,Q Z,Q seed=0){Q x=g*X,z=g*Z,y=seed!=0?seed:o.y+(z-o.J.a*x)/o.J.b;Ret r;Q err=1;int it=0;for(;it<30;it++){r=evolve(C,C.state(x,y),o.q);err=r.wind+x-o.p-z;if(fabsq(err)<parse("1e-24"))break;Q dy=err/r.J.b;bool ok=false;for(int j=0;j<20;j++,dy/=2){try{auto v=evolve(C,C.state(x,y-dy),o.q);if(fabsq(v.wind+x-o.p-z)<fabsq(err)){y-=dy;ok=true;break;}}catch(...){} }if(!ok)throw std::runtime_error("shoot damping");}if(it==30||r.J.b<=0)throw std::runtime_error("shoot iteration/twist");return {(r.W-o.W-yref*(z-x))/A,(-y+yref)*g/A,(r.end.y-yref)*g/A,r.J.a/r.J.b*g*g/A,-g*g/(A*r.J.b),r.J.d/r.J.b*g*g/A,r.h,r.f};}
};
int main(int argc,char**argv){int m=atoi(argv[1]),n=atoi(argv[2]);Q span=parse(argv[3]);K=parse(m==2?"1.499268":"1.48815722");Chart C;int q=atoi(argv[4]),p=atoi(argv[5]),kind=atoi(argv[6]);Q seed=parse(argv[7]);auto a=build(C,q,p,kind,seed);if(argc<=8)return 0;auto b=build(C,atoi(argv[8]),atoi(argv[9]),atoi(argv[10]),parse(argv[11]));Surface A(C,a,a),B(C,b,a);printf("META %d %d %d",m, m==2?(q==169?6:q==70?5:4):(q==360?5:q==109?4:3),q);for(Q v:{a.g,a.A,a.R,a.g,a.J.b})out(v);puts("");for(int i=argc>12?atoi(argv[12]):0;i<=(argc>13?atoi(argv[13]):n);i++)for(int j=(argc>14&&i==atoi(argv[12]))?atoi(argv[14]):0;j<=n-i && (argc<=15 || j<=atoi(argv[15]));j++){Q X=-span*cosq(pi*i/n),Z=-span*cosq(pi*j/n);try{auto r=A.eval(X,Z,argc>16?parse(argv[16]):0),s=B.eval(X,Z,argc>17?parse(argv[17]):0);printf("ROW %d %d %d",q,i,j);for(Q x:r)out(x);for(Q x:s)out(x);puts("");}catch(std::exception&e){printf("FAIL %d %d %d %s\n",q,i,j,e.what());}fflush(stdout);}}
