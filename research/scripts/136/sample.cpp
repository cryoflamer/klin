#define main precise_main
#include "../135/high.cpp"
#undef main
#include <vector>
Q tw=2*pi,K=parse("1.1813748223512412");
M inv(M A){Q d=A.a*A.d-A.b*A.c;return {A.d/d,-A.b/d,-A.c/d,A.a/d};}
Q wrap(Q x){return x-floorq(x+.5Q);}
struct Chart{
 Q c;
 Chart(){V z{0,0};auto J=step(z,K);M B=tvjac(z);auto L=mul(mul(B,J),inv(B));c=powq(fabsq(L.c/L.b),.25Q);printf("CHART");out(c);puts("");}
 M tvjac(V z){Q t=sqrtq(1+2*z.p)-1+z.y,r=1/sqrtq(1+2*z.p),d=K*(1+t)/2;return {r,1,1-d*r,-d};}
 V tv(V z){Q t=sqrtq(1+2*z.p)-1+z.y;return {t,z.p-K*(t+t*t/2)/2};}
 V xy(V z){auto v=tv(z);Q a=-c*v.p,b=-v.y/c;return {atan2q(b,a)/tw,pi*(a*a+b*b)};}
 V state(Q x,Q y){if(y<=0)throw std::runtime_error("radius");Q r=sqrtq(y/pi),t=-r*cosq(tw*x)/c,v=-c*r*sinq(tw*x),p=v+K*(t+t*t/2)/2;return {p,t+1-sqrtq(1+2*p)};}
 M jac(V z){auto v=tv(z);Q a=-c*v.p,b=-v.y/c,r=a*a+b*b;return mul({b*c/(tw*r),-a/(tw*r*c),-2*pi*a*c,-2*pi*b/c},tvjac(z));}
 Q primitive(V z){auto v=tv(z);return v.p*v.y/2+K*(v.p*v.p/4+v.p*v.p*v.p/12);}
};
struct Ret{V end;M J;Q W,wind,h,f,v;};
Ret evolve(Chart&C,V z,int q){V start=z;Q W=0,wind=0,prev=C.xy(z).p,hmin=1,flight=10,vmin=10;M J{1,0,0,1};Q c=(1-sqrtq(1+4*K))/2,sa=sqrtq((1-c)/2),ca=sqrtq((1+c)/2),ds=2/(2-c);for(int j=0;j<q;j++){Q r=sqrtq(1+2*z.p),d=ds*r*r,vt=-sqrtq(ds)*z.y*sa/ca,h=1-(d+vt*vt)/2,vx=vt*ca-sqrtq(d)*sa,vy=vt*sa+sqrtq(d)*ca,T1=2*sqrtq(d)/ca,b=sa*vx+ca*vy,disc=b*b+4*ca*ca*h;if(h<=0||vx>=0||disc<=0)throw std::runtime_error("physical");Q T2=(b+sqrtq(disc))/ca;if(T2<=0||T2>=T1)throw std::runtime_error("flight");hmin=fminq(hmin,h);flight=fminq(flight,fminq(T2,T1-T2));vmin=fminq(vmin,-vx);Q t=r-1+z.y;J=mul(step(z,K),J);Q t1=sqrtq(1+2*z.p)-1+z.y,s=t+t1;W+=s*s/4+s*s*s/24-K*(t*t/2+t*t*t/6);Q x=C.xy(z).p;wind+=wrap(x-prev);prev=x;}return {C.xy(z),mul(mul(C.jac(z),J),inv(C.jac(start))),-W+C.primitive(z)-C.primitive(start),wind,hmin,flight,vmin};}
struct Orbit{int q,p;Q g,A,y,W,R;M J;V z;};
Orbit build(Chart&C,int q,int p,int kind,const char*seed,int shift){Q x=solve(parse(seed),K,q,kind);V z=init(x,K,kind);for(int j=0;j<shift;j++)step(z,K);auto a=C.xy(z);auto ret=evolve(C,z,q);std::vector<Q> hull(q);V v=z;for(int i=0;i<q;i++){int j=(1LL*i*p)%q;Q ang=C.xy(v).p;if(ang<0)ang+=1;if(i==0)ang=0;hull[j]=ang;step(v,K);}Q gap=1;for(int i=1;i<q;i++)gap=fminq(gap,hull[i]-hull[i-1]);gap=fminq(gap,1-hull.back());Q g=hull[1],A=g*g/fabsq(ret.J.b);printf("ORBIT %d",q);for(Q w:{x,a.p,a.y,g,gap,ret.J.b,A,(2-ret.J.a-ret.J.d)/4,ret.wind,ret.end.p-a.p,ret.end.y-a.y})out(w);puts("");if(fabsq(a.p)>parse("1e-20")||gap<=0||fabsq(ret.wind-p)>parse("1e-20")||ret.J.b<=0)throw std::runtime_error("anchor/order/twist");return {q,p,g,A,a.y,ret.W,(2-ret.J.a-ret.J.d)/4,ret.J,z};}
struct Surface{Chart&C;Orbit&o;Q g,A,yref;Surface(Chart&c,Orbit&orb,Orbit&ref):C(c),o(orb),g(ref.g),A(ref.A),yref(ref.y){};
 std::vector<Q> eval(Q X,Q Z){Q x=g*X,z=g*Z,y=o.y+(z-o.J.a*x)/o.J.b;Ret r;Q err=1;int it=0;for(;it<30;it++){r=evolve(C,C.state(x,y),o.q);err=r.wind+x-o.p-z;if(fabsq(err)<parse("1e-24"))break;Q dy=err/r.J.b;bool ok=false;for(int j=0;j<20;j++,dy/=2){try{auto v=evolve(C,C.state(x,y-dy),o.q);if(fabsq(v.wind+x-o.p-z)<fabsq(err)){y-=dy;ok=true;break;}}catch(...){} }if(!ok)throw std::runtime_error("shoot damping");}if(it==30||r.J.b<=0)throw std::runtime_error("shoot iteration/twist");return {(r.W-o.W-yref*(z-x))/A,(-y+yref)*g/A,(r.end.y-yref)*g/A,r.J.a/r.J.b*g*g/A,-g*g/(A*r.J.b),r.J.d/r.J.b*g*g/A,r.h,r.f,fabsq(err),Q(it)};}
};
int main(int argc,char**argv){int n=atoi(argv[1]),start=atoi(argv[3]),end=atoi(argv[4]),q=atoi(argv[5]);Q span=parse(argv[2]);Chart C;auto b=build(C,72,17,1,".66915198932374385874",36);auto a=build(C,305,72,2,"-.358739414552512156286",152);if(q>=1292){b=a;a=build(C,1292,305,1,".668769847782515330511",646);}if(q>=5473){b=a;a=build(C,5473,1292,2,"-.358744356305505849784",2736);}if(q>=23184){b=a;a=build(C,23184,5473,1,".668768135515531972121",11592);}Surface A(C,a,a),B(C,b,a);for(int i=start;i<end;i++)for(int j=0;j<=n;j++){if(i+j>n)continue;Q X=n?-span*cosq(pi*Q(i)/n):0,Z=n?-span*cosq(pi*Q(j)/n):0;try{auto r=A.eval(X,Z),s=B.eval(X,Z);printf("ROW %d %d %d",a.q,i,j);for(Q x:r)out(x);for(Q x:s)out(x);puts("");fflush(stdout);}catch(std::exception&e){printf("FAIL %d %d %s\n",i,j,e.what());fflush(stdout);}}}
