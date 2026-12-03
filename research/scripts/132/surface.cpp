#define main precise_main
#include "precise.cpp"
#undef main
#include <vector>
#include <algorithm>
Q pi=acosq(-1),tw=2*pi,K=parse("1.477985821294993");
M inv(M A){Q d=A.a*A.d-A.b*A.c;return {A.d/d,-A.b/d,-A.c/d,A.a/d};}
V mv(M A,V v){return {A.a*v.p+A.b*v.y,A.c*v.p+A.d*v.y};}
Q wrap(Q x){return x-floorq(x+0.5Q);}
struct Chart{
 Q tc,c;
 Chart(){V z=init(parse("1.4307729260619686"),K,1);M J;for(int i=0;i<10;i++){V w=z;J={1,0,0,1};for(int j=0;j<5;j++)J=mul(jacstep(w,K),J);V f{w.p-z.p,w.y-z.y};if(hypotq(f.p,f.y)<parse("1e-32"))break;V dz=mv(inv({J.a-1,J.b,J.c,J.d-1}),f);z.p-=dz.p;z.y-=dz.y;}tc=asinq(z.p)+z.y;V w=z;J={1,0,0,1};for(int j=0;j<5;j++)J=mul(jacstep(w,K),J);M B=tvjac(z);M L=mul(mul(B,J),inv(B));c=powq(fabsq(L.c/L.b),0.25Q);printf("CHART");for(Q v:{tc,c,hypotq(w.p-z.p,w.y-z.y),z.p-K*sinq(tc)/2})out(v);puts("");}
 M tvjac(V z){Q t=asinq(z.p)+z.y,r=1/sqrtq(1-z.p*z.p),d=K*cosq(t)/2;return {r,1,1-d*r,-d};}
 V tv(V z){Q t=asinq(z.p)+z.y;return {t,z.p-K*sinq(t)/2};}
 V xy(V z){auto v=tv(z);Q a=-c*(v.p-tc),b=-v.y/c;return {atan2q(b,a)/tw,-pi*(a*a+b*b)};}
 V state(Q x,Q y){if(y>=0)throw std::runtime_error("radius");Q r=sqrtq(-y/pi),t=tc-r*cosq(tw*x)/c,v=-c*r*sinq(tw*x),p=v+K*sinq(t)/2;return {p,t-asinq(p)};}
 M jac(V z){auto v=tv(z);Q a=-c*(v.p-tc),b=-v.y/c,r=a*a+b*b;return mul({b*c/(tw*r),-a/(tw*r*c),2*pi*a*c,2*pi*b/c},tvjac(z));}
 Q primitive(V z){auto v=tv(z);return (v.p-tc)*v.y/2-K*cosq(v.p)/2;}
};
struct Orbit{int q,p,kind;Q root,g,A,y,b,R,W;V z;M J;};
struct Ret{V end;M J;Q W,wind,margin,flight;};
Ret evolve(Chart &C,V z,int q){V start=z,xy0=C.xy(z);Q W=0,wind=0,prev=xy0.p,margin=1,flight=2;M J{1,0,0,1};for(int i=0;i<5*q;i++){Q t=asinq(z.p)+z.y,Qn=sqrtq(1-z.p*z.p),vx=-cosq(t),vy=-sinq(t),wx=-K-z.p*vy-Qn*vx,wy=z.p*vx-Qn*vy,h=1-wx*wx-wy*wy,B=wx*vx+wy*vy;if(h<=0)throw std::runtime_error("disk");Q l=-B+sqrtq(B*B+h);if(l<=0||l>=2*Qn)throw std::runtime_error("flight");margin=fminq(margin,h);flight=fminq(flight,fminq(l,2*Qn-l));J=mul(jacstep(z,K),J);Q t1=asinq(z.p)+z.y;W+=2*(1-cosq((t+t1)/2))-K*(1-cosq(t));if(i%5==4){Q x=C.xy(z).p;wind+=wrap(x-prev);prev=x;}}
 return {C.xy(z),mul(mul(C.jac(z),J),inv(C.jac(start))),W-C.primitive(z)+C.primitive(start),wind,margin,flight};}
Orbit build(Chart&C,int q,int p,int kind,const char*seed){Q x=solve(parse(seed),K,5*q,kind);V z=init(x,K,kind);int shift=kind==2?(5*q-1)/2:5*q/2;for(int i=0;i<shift;i++)jacstep(z,K);auto a=C.xy(z);auto ret=evolve(C,z,q);Q g=1;std::vector<Q> hull(q);V v=z;for(int i=0;i<q;i++){int j=(1LL*i*p)%q;Q ang=C.xy(v).p;if(ang<0)ang+=1;if(i==0)ang=0;hull[j]=ang;for(int k=0;k<5;k++)jacstep(v,K);}Q gap=1;for(int i=1;i<q;i++)gap=fminq(gap,hull[i]-hull[i-1]);gap=fminq(gap,1-hull.back());g=hull[1];Q A=g*g/fabsq(ret.J.b);printf("ORBIT %d",q);for(Q v:{a.p,a.y,g,gap,ret.J.b,A,(2-ret.J.a-ret.J.d)/4,ret.wind,ret.end.p-a.p,ret.end.y-a.y})out(v);puts("");if(fabsq(a.p)>parse("1e-20")||gap<=0||fabsq(ret.wind-p)>parse("1e-20"))throw std::runtime_error("anchor/order");return {q,p,kind,x,g,A,a.y,ret.J.b,(2-ret.J.a-ret.J.d)/4,ret.W,z,ret.J};}
struct Surface{Chart&C;Orbit&o;Q g,A,yref;Surface(Chart&c,Orbit&orb,Orbit&ref):C(c),o(orb),g(ref.g),A(ref.A),yref(ref.y){};
 std::vector<Q> eval(Q X,Q Z){Q x=g*X,z=g*Z,y=o.y+(z-o.J.a*x)/o.J.b;Ret r;Q err=1;int it=0;for(;it<30;it++){r=evolve(C,C.state(x,y),o.q);err=r.wind+x-o.p-z;if(fabsq(err)<parse("1e-24"))break;Q dy=err/r.J.b;bool ok=false;for(int j=0;j<20;j++,dy/=2){try{auto v=evolve(C,C.state(x,y-dy),o.q);if(fabsq(v.wind+x-o.p-z)<fabsq(err)){y-=dy;ok=true;break;}}catch(...){} }if(!ok)throw std::runtime_error("shoot damping");}if(it==30||r.J.b<=0)throw std::runtime_error("shoot iteration/twist");return {(r.W-o.W-yref*(z-x))/A,(-y+yref)*g/A,(r.end.y-yref)*g/A,r.J.a/r.J.b*g*g/A,-g*g/(A*r.J.b),r.J.d/r.J.b*g*g/A,r.margin,r.flight,fabsq(err),Q(it)};}
};
int main(int argc,char**argv){int n=atoi(argv[1]),maxq=atoi(argv[2]);Q span=parse(argv[3]);Chart C;std::vector<Orbit> v;v.push_back(build(C,17,4,2,"-.8763629719565631794027701212267661"));v.push_back(build(C,72,17,1,"1.488111960372786221555836478761848"));v.push_back(build(C,305,72,2,"-.876469156208719047703407635521411"));v.push_back(build(C,1292,305,1,"1.488143164292119178716746748032026"));for(int k=1;k<4;k++){auto&o=v[k];if(o.q>maxq)break;Surface a(C,o,o),b(C,v[k-1],o);for(int i=0;i<=n;i++)for(int j=0;j<=n;j++){Q X=span*(2*Q(i)/n-1),Z=span*(2*Q(j)/n-1);try{auto r=a.eval(X,Z),s=b.eval(X,Z);printf("ROW %d %d %d",o.q,i,j);for(Q x:r)out(x);for(Q x:s)out(x);puts("");}catch(std::exception&e){printf("FAIL %d %d %d %s\n",o.q,i,j,e.what());}}}}
