#include <quadmath.h>
#include <cstdio>
#include <cstdlib>
#include <stdexcept>
#include <initializer_list>
using Q=__float128;
Q parse(const char*s){return strtoflt128(s,nullptr);}void out(Q x){char b[100];quadmath_snprintf(b,sizeof b,"%.34Qg",x);printf(" %s",b);}
struct V{Q p,y;};struct M{Q a,b,c,d;};
V init(Q x,Q k,int kind){if(kind==2)return {x,0};Q p=k*sinq(x)/2;return {p,x-asinq(p)};}
M jacstep(V&z,Q k){Q t=asinq(z.p)+z.y,u=k*sinq(t)-z.p;if(fabsq(u)>=1||fabsq(z.p)>=1)throw std::runtime_error("range");Q r=1/sqrtq(1-z.p*z.p),s=1/sqrtq(1-u*u),b=k*cosq(t),a=b*r-1;z={u,asinq(u)-t};return {a,b,s*a-r,s*b-1};}
M mul(M a,M b){return {a.a*b.a+a.b*b.c,a.a*b.b+a.b*b.d,a.c*b.a+a.d*b.c,a.c*b.b+a.d*b.d};}
V shot(Q x,Q k,int n,int kind){V z=init(x,k,kind),v={1,0};if(kind==1){v.p=k*cosq(x)/2;v.y=1-v.p/sqrtq(1-z.p*z.p);}for(int j=0;j<n/2;j++){auto m=jacstep(z,k);v={m.a*v.p+m.b*v.y,m.c*v.p+m.d*v.y};}if(n%2==0&&kind==2)return {z.y,v.y};Q t=asinq(z.p)+z.y,c=k*cosq(t)/2;return {z.p-k*sinq(t)/2,(1-c/sqrtq(1-z.p*z.p))*v.p-c*v.y};}
Q solve(Q x,Q k,int n,int kind){for(int it=0;it<40;it++){auto s=shot(x,k,n,kind);if(fabsq(s.p)<parse("2e-28"))return x;Q dx=s.p/s.y;bool ok=false;for(int j=0;j<25;j++,dx/=2){try{if(fabsq(shot(x-dx,k,n,kind).p)<fabsq(s.p)){x-=dx;ok=true;break;}}catch(...){} }if(!ok)throw std::runtime_error("damping");}throw std::runtime_error("iterations");}
struct Result{Q R,err,margin,flight,action,sep;};
Result check(Q x,Q k,int q,int kind){V z=init(x,k,kind),z0=z;M J{1,0,0,1};Q hmin=1,flight=2,sep=10,W=0;for(int j=0;j<5*q;j++){Q t=asinq(z.p)+z.y,Qn=sqrtq(1-z.p*z.p),vx=-cosq(t),vy=-sinq(t),wx=-k-z.p*vy-Qn*vx,wy=z.p*vx-Qn*vy,h=1-wx*wx-wy*wy,B=wx*vx+wy*vy;if(h<=0)throw std::runtime_error("disk");Q l=-B+sqrtq(B*B+h);if(l<=0||l>=2*Qn)throw std::runtime_error("flight");hmin=fminq(hmin,h);flight=fminq(flight,fminq(l,2*Qn-l));J=mul(jacstep(z,k),J);Q t1=asinq(z.p)+z.y;W+=2*(1-cosq((t+t1)/2))-k*(1-cosq(t));if(j+1<5*q)sep=fminq(sep,hypotq(z.p-z0.p,z.y-z0.y));}return {(2-J.a-J.d)/4,hypotq(z.p-z0.p,z.y-z0.y),hmin,flight,W,sep};}
int main(int argc,char**argv){int q=atoi(argv[1]),kind=atoi(argv[2]);Q x=parse(argv[3]),k0=parse(argv[4]),k1=parse(argv[5]),dk=parse(argv[6]);Q last=x,slope=0;for(Q k=k0;k<=k1+dk/10;k+=dk){try{x=solve(x+slope*dk,k,5*q,kind);if(k>k0+dk/2)slope=(x-last)/dk;last=x;auto r=check(x,k,q,kind);if(r.err>parse("1e-23")||r.sep<parse("1e-10"))throw std::runtime_error("closure/period");printf("%d %d",q,kind);for(Q v:{k,x,r.R,r.err,r.margin,r.flight,r.action,r.sep})out(v);puts("");}catch(std::exception&e){printf("FAIL %d %d",q,kind);out(k);printf(" %s\n",e.what());break;}}}
