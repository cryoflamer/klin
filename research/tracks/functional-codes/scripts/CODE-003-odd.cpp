#include <quadmath.h>
#include <cstdio>
#include <cstdlib>
#include <algorithm>
using Q=__float128;
Q k, e, c;
Q f(Q x){return sinq(x)+e*x*x*x*x*x;}
Q df(Q x){return cosq(x)+5*e*x*x*x*x;}
Q inv(Q p){Q x=asinq(p);for(int i=0;i<6;i++)x-=(f(x)-p)/df(x);return x;}
struct V{Q t,p;};struct M{Q a,b,d,g;};
M prod(M A,M B){return {A.a*B.a+A.b*B.d,A.a*B.b+A.b*B.g,A.d*B.a+A.g*B.d,A.d*B.b+A.g*B.g};}
V step(V x,M &m){Q P=k*f(x.t)-x.p,z=inv(P),u=df(x.t),v=df(z);m=prod({2*k*u/v-1,-2/v,k*u,-1},m);return {2*z-x.t,P};}
struct Shot{Q r,dr;};
Shot shot(Q x,int n){V v={x,f(x)};M m={1,0,0,1};for(int j=0;j<n/2;j++)v=step(v,m);Q a=m.a+m.b*df(x),b=m.d+m.g*df(x);if(n%2){ // odd-period endpoint on the kick reversor fixed line
 return {v.p-k*f(v.t)/2,b-k*df(v.t)*a/2};
}return {v.p-f(v.t),b-df(v.t)*a};}
void pr(Q x){char b[128];quadmath_snprintf(b,sizeof b,"%.30Qg",x);printf("%s",b);}
Q solve(Q x,int n){for(int j=0;j<20;j++){auto s=shot(x,n);if(fabsq(s.r)<1e-30Q)return x;Q d=s.r/s.dr;x-=d;if(!finiteq(x)||fabsq(d)>0.001Q){fprintf(stderr,"bad step n=%d\n",n);exit(2);}}return x;}
int main(){k=strtoflt128("1.264325419549889518094256248903154",0);c=4*k/(3*(2*k-1));for(int n:{305,1292}){Q seed=strtoflt128(n==305?"-.7602214334585200729101016187248584":"-.7602215149060228767526219459241879",0);e=0;auto s=shot(seed,n);printf("seed %d ",n);pr(s.r);printf("\n");for(const char* ep:{"0","1e-9","-1e-9","1e-8","-1e-8","1e-7","-1e-7"}){e=strtoflt128(ep,0);Q x=solve(seed,n);V v={x,f(x)},v0=v;M m={1,0,0,1};Q mind=1,maxabs=0,winding=0,halferr=0,rhalf=0;for(int j=0;j<n;j++){V old=v;Q oldangle=atan2q(old.p-k*old.t/2,old.t);v=step(v,m);if(n%2==0 && j+1==n/2){halferr=fmaxq(fabsq(v.t+v0.t),fabsq(v.p+v0.p));rhalf=(2+m.a+m.g)/4;}Q newangle=atan2q(v.p-k*v.t/2,v.t);Q d=newangle-oldangle;while(d>M_PIq)d-=2*M_PIq;while(d< -M_PIq)d+=2*M_PIq;winding+=d;mind=fminq(mind,df((old.t+v.t)/2));maxabs=fmaxq(maxabs,fabsq(v.t));}printf("%d %s ",n,ep);pr(x);printf(" ");pr((2-m.a-m.g)/4);printf(" ");pr(fmaxq(fabsq(v.t-v0.t),fabsq(v.p-v0.p)));printf(" ");pr(fabsq(m.a*m.g-m.b*m.d-1));printf(" ");pr(winding/(2*M_PIq));printf(" ");pr(mind);printf(" ");pr(maxabs);printf(" ");pr(halferr);printf(" ");pr(rhalf);printf("\n");}}
}
