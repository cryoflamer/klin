#include <quadmath.h>
#include <cstdio>
#include <cstdlib>
#include <stdexcept>
#include <initializer_list>
using Q=__float128;Q pi=acosq(-1);
Q parse(const char*s){return strtoflt128(s,nullptr);}void out(Q x){char b[100];quadmath_snprintf(b,sizeof b,"%.34Qg",x);printf(" %s",b);}
struct V{Q p,y;};struct M{Q a,b,c,d;};
V init(Q x,Q k,int kind){if(kind==2)return {x,0};Q p=k*(x+x*x/2)/2;return {p,x+1-sqrtq(1+2*p)};}
M step(V&z,Q k){if(z.p<=-.5Q)throw std::runtime_error("range");Q r=sqrtq(1+2*z.p),t=r-1+z.y,u=k*(t+t*t/2)-z.p;if(u<=-.5Q)throw std::runtime_error("range");Q s=sqrtq(1+2*u),b=k*(1+t),a=b/r-1;z={u,s-1-t};return {a,b,a/s-1/r,b/s-1};}
M mul(M a,M b){return {a.a*b.a+a.b*b.c,a.a*b.b+a.b*b.d,a.c*b.a+a.d*b.c,a.c*b.b+a.d*b.d};}
V shot(Q x,Q k,int q,int kind){V z=init(x,k,kind),v={1,0};if(kind==1){v.p=k*(1+x)/2;v.y=1-v.p/sqrtq(1+2*z.p);}for(int j=0;j<q/2;j++){auto m=step(z,k);v={m.a*v.p+m.b*v.y,m.c*v.p+m.d*v.y};}if(q%2==0&&kind==2)return {z.y,v.y};Q t=sqrtq(1+2*z.p)-1+z.y,c=k*(1+t)/2;return {z.p-k*(t+t*t/2)/2,(1-c/sqrtq(1+2*z.p))*v.p-c*v.y};}
Q solve(Q x,Q k,int q,int kind){for(int it=0;it<40;it++){auto s=shot(x,k,q,kind);if(fabsq(s.p)<parse("2e-26"))return x;Q dx=s.p/s.y;bool ok=false;for(int j=0;j<25;j++,dx/=2){try{if(fabsq(shot(x-dx,k,q,kind).p)<fabsq(s.p)){x-=dx;ok=true;break;}}catch(...){} }if(!ok)throw std::runtime_error("damping");}throw std::runtime_error("iterations");}
struct Result{Q R,err,margin,flight,vx,action,sep,wind;};
Result check(Q x,Q k,int q,int kind){V z=init(x,k,kind),z0=z;M J{1,0,0,1};Q hmin=1,flight=10,vmin=10,sep=10,W=0,wind=0,th=atan2q(z.y,z.p);Q c=(1-sqrtq(1+4*k))/2,sa=sqrtq((1-c)/2),ca=sqrtq((1+c)/2),ds=2/(2-c);for(int j=0;j<q;j++){Q r=sqrtq(1+2*z.p),d=ds*r*r,vt=-sqrtq(ds)*z.y*sa/ca,h=1-(d+vt*vt)/2,vx=vt*ca-sqrtq(d)*sa,vy=vt*sa+sqrtq(d)*ca,T1=2*sqrtq(d)/ca,b=sa*vx+ca*vy,disc=b*b+4*ca*ca*h;if(h<=0||vx>=0||disc<=0)throw std::runtime_error("physical");Q T2=(b+sqrtq(disc))/ca;if(T2<=0||T2>=T1)throw std::runtime_error("flight");hmin=fminq(hmin,h);flight=fminq(flight,fminq(T2,T1-T2));vmin=fminq(vmin,-vx);Q t=r-1+z.y;J=mul(step(z,k),J);Q t1=sqrtq(1+2*z.p)-1+z.y,s=t+t1;W+=s*s/4+s*s*s/24-k*(t*t/2+t*t*t/6);Q a=atan2q(z.y,z.p),da=(a-th)/(2*pi);wind+=da-floorq(da+.5Q);th=a;if(j+1<q)sep=fminq(sep,hypotq(z.p-z0.p,z.y-z0.y));}return {(2-J.a-J.d)/4,hypotq(z.p-z0.p,z.y-z0.y),hmin,flight,vmin,W,sep,wind};}
int main(int argc,char**argv){int p=atoi(argv[1]),q=atoi(argv[2]),kind=atoi(argv[3]);Q x=parse(argv[4]),k0=parse(argv[5]),k1=parse(argv[6]),dk=parse(argv[7]);Q last=x,slope=0;int i=0;for(Q k=k0;(dk>0?k<=k1+dk/10:k>=k1+dk/10);k+=dk,i++){try{x=solve(x+slope*dk,k,q,kind);if(i)slope=(x-last)/dk;last=x;auto r=check(x,k,q,kind);if(r.err>parse("1e-23")||r.sep<parse("1e-10")||fabsq(r.wind+p)>parse("1e-20"))throw std::runtime_error("closure/period/winding");printf("%d %d %d",p,q,kind);for(Q v:{k,x,r.R,r.err,r.margin,r.flight,r.vx,r.action,r.sep,r.wind})out(v);puts("");fflush(stdout);}catch(std::exception&e){printf("FAIL %d %d",q,kind);out(k);printf(" %s\n",e.what());break;}}}
