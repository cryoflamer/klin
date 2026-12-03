#include <quadmath.h>
#include <vector>
#include <cstdio>
#include <cstdlib>
#include <algorithm>
#include <stdexcept>
using Q=__float128;using V=std::vector<Q>;
const Q pi=acosq(-1),tw=2*pi;
Q parse(const char*s){return strtoflt128(s,nullptr);}void out(Q x){char b[100];quadmath_snprintf(b,100,"%.22Qg",x);printf(" %s",b);}
struct Obs{Q R,W,D,err,order;};
struct Orbit{int p,q,k,n,l,r;Q h,rho,ph,scale,L=0;V x,u;
 Orbit(int P,int N,int K,Q H,Q R):p(P),q(N),k(K),h(H),rho(R){int j=q/2,start; if(k==0||q%2){ph=k==0?0:Q(.5);start=1;n=q%2?j:j-1;l=0;r=q%2?-1:0;}else{ph=Q(p)/(2*q);start=0;n=j;l=r=-1;}scale=expq(h*(Q(p)/q-rho));x.resize(n);u.resize(n);for(int i=0;i<n;i++)x[i]=Q(((long long)(i+start)*p)%q)/q+ph;}
 Q calc(const V&v,Q T,V*g=nullptr,V*a=nullptr,V*b=nullptr){Q err=0;for(int i=0;i<n;i++){Q dm=v[i]-(i?v[i-1]:l*v[0]),dp=(i+1<n?v[i+1]:r*v[n-1])-v[i];Q am=expq(-h*dm),bp=expq(-h*dp),z=(expm1q(-h*dm)-expm1q(-h*dp))/h+T*scale/tw*sinq(tw*(x[i]+v[i]));err=fmaxq(err,fabsq(z));if(g){(*g)[i]=z;(*a)[i]=am;(*b)[i]=bp;}}return err;}
 void solve(Q T){V g(n),a(n),b(n),d(n),v(n);for(int j=0;j<45;j++){Q err=calc(u,T,&g,&a,&b);if(err<parse("2e-32")){L=T;return;}for(int i=0;i<n;i++){d[i]=-a[i]-b[i]+T*scale*cosq(tw*(x[i]+u[i]));g[i]=-g[i];}d[0]+=l*a[0];d[n-1]+=r*b[n-1];for(int i=1;i<n;i++){Q f=a[i]/d[i-1];d[i]-=f*b[i-1];g[i]-=f*g[i-1];}g[n-1]/=d[n-1];for(int i=n-2;i>=0;i--)g[i]=(g[i]-b[i]*g[i+1])/d[i];Q f=1;bool ok=false;for(int j=0;j<25;j++,f/=2){for(int i=0;i<n;i++)v[i]=u[i]+f*g[i];if(calc(v,T)<err){ok=true;break;}}if(!ok)throw std::runtime_error("Newton damping");u=v;}throw std::runtime_error("Newton iterations");}
 void move(Q T){int steps=std::max(1,(int)ceilq(fabsq(T-L)/parse(".005")));Q old=L;for(int i=1;i<=steps;i++)solve(old+(T-old)*i/steps);}
 Obs obs(){V U(q),X(q),rr(q);if(q%2){for(int i=0;i<n;i++){U[i+1]=u[i];U[q-i-1]=-u[i];}}else if(k==0){for(int i=0;i<n;i++){U[i+1]=u[i];U[q-i-1]=-u[i];}}else{for(int i=0;i<n;i++){U[i]=u[i];U[q-i-1]=-u[i];}}Q W=0,D=0,err=0,order=1,a=1,b=0,c=0,d=1;std::vector<std::pair<Q,Q>> hull;for(int i=0;i<q;i++){Q f=Q(((long long)i*p)%q)/q+ph;f-=floorq(f);X[i]=f+U[i];hull.push_back({f,X[i]});Q du=U[(i+1)%q]-U[i];rr[i]=expq(-h*du);W+=(expm1q(-h*du)+h*du)/(h*h*scale);}
 std::sort(hull.begin(),hull.end());for(int i=0;i<q;i++){Q co=cosq(tw*X[i]),si=sinq(tw*X[i]),v=-L*scale*co,z=1/rr[i];D+=co/(tw*tw);err=fmaxq(err,fabsq((rr[(i+q-1)%q]-rr[i])/h+L*scale/tw*si));Q na=(1+z*v)*a+z*c,nb=(1+z*v)*b+z*d;c=v*a+c;d=v*b+d;a=na;b=nb;order=fminq(order,hull[(i+1)%q].second-hull[i].second+(i==q-1?1:0));}return {(2-a-d)/4,W+L*D,D,err,order};}
};
struct Pair{Orbit a,b;Pair(int p,int q,Q h,Q rho):a(p,q,0,h,rho),b(p,q,1,h,rho){} void move(Q L){a.move(L);b.move(L);} V obs(){auto A=a.obs(),B=b.obs();Q w=A.W-B.W,dw=(w>0?1:-1)*(A.D-B.D);return {fmaxq(A.R,B.R),fabsq(w),dw,fmaxq(A.err,B.err),fminq(A.order,B.order),fminq(A.R,B.R)};}};
int main(int argc,char**argv){int m=atoi(argv[1]),p=atoi(argv[3]),q=atoi(argv[4]),P=atoi(argv[5]),N=atoi(argv[6]);Q h=parse(argv[2]),L=parse(argv[7]),rho=2/(m+sqrtq(Q(m*m+4))),eps=parse("1e-9");try{Pair a(p,q,h,rho),b(P,N,h,rho);auto eval=[&](Q t){a.move(t);b.move(t);return b.obs()[0]-a.obs()[0];};for(int j=0;j<12;j++){Q f=eval(L);if(fabsq(f)<parse("1e-17"))break;Q slope=(eval(L+eps)-eval(L-eps))/(2*eps);L-=f/slope;}Q f=eval(L);auto A=a.obs(),B=b.obs();eval(L-eps);auto Am=a.obs(),Bm=b.obs();eval(L+eps);auto Ap=a.obs(),Bp=b.obs();Q delta=(Bp[0]-Bm[0])/(Ap[0]-Am[0]),da=(B[2]/B[1])/(A[2]/A[1]),lam=A[1]/B[1];printf("%d %d %d",m,q,N);for(Q z:{h,L,A[0],B[0],f,delta,da,lam,logq(lam)/logq(da),A[1],B[1],A[2],B[2],fmaxq(A[3],B[3]),fminq(A[4],B[4]),A[5],B[5]})out(z);puts("");}catch(const std::exception&e){fprintf(stderr,"FAIL %d %d %d %s\n",m,q,N,e.what());return 1;}}
