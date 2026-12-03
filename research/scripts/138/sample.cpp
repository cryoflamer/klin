#include <quadmath.h>
#include <algorithm>
#include <iostream>
#include <vector>
#include <stdexcept>
#include <cstdlib>
using Q=__float128; using V=std::vector<Q>;
const Q tw=2*acosq(-1); Q dec(const char*s){return strtoflt128(s,nullptr);}
std::string fmt(Q x){char b[128];quadmath_snprintf(b,sizeof(b),"%.29Qg",x);return b;}
struct Orb{int p,q;V x,u;};
Orb make(int p,int q){Orb o{p,q};int n=(q-1)/2;o.x.resize(n);o.u.resize(n);for(int i=0;i<n;i++)o.x[i]=Q((1LL*(i+1)*p)%q)/q;return o;}
V full(const Orb&o){V u{0};u.insert(u.end(),o.u.begin(),o.u.end());if(o.q%2==0)u.push_back(0);for(auto i=o.u.rbegin();i!=o.u.rend();i++)u.push_back(-*i);return u;}
Q tri(V d,V&f){Q pv=d[0];for(int i=1;i<(int)d.size();i++){Q a=1/d[i-1];d[i]-=a;f[i]+=a*f[i-1];pv=fminq(pv,d[i]);}f.back()/=d.back();for(int i=(int)d.size()-2;i>=0;i--)f[i]=(f[i]+f[i+1])/d[i];return pv;}
Q grad(const Orb&o,const V&u,Q K,V&f,V*d=nullptr){Q e=0;int n=u.size();for(int i=0;i<n;i++){Q z=tw*(o.x[i]+u[i]);f[i]=2*u[i]-(i?u[i-1]:0)-(i+1<n?u[i+1]:(o.q%2?-u[i]:0))+K/tw*sinq(z);e=fmaxq(e,fabsq(f[i]));if(d)(*d)[i]=2+K*cosq(z)+(i==n-1&&o.q%2?1:0);}return e;}
void solve(Orb&o,Q K){int n=o.u.size();if(!n)return;V d(n),f(n),v(n),w(n);for(int it=0;it<80;it++){Q e=grad(o,o.u,K,f,&d);if(e<dec("2e-32"))return;for(auto&x:f)x=-x;tri(d,f);bool ok=false;for(Q s=1;s>dec("1e-9");s/=2){for(int i=0;i<n;i++)v[i]=o.u[i]+s*f[i];if(grad(o,v,K,w)<e){ok=true;break;}}if(!ok)throw std::runtime_error("orbit damping");o.u.swap(v);}throw std::runtime_error("orbit iterations");}
void seed(Orb&o,const Orb&old){V U=full(old),h(old.q);for(int i=0;i<old.q;i++)h[(1LL*i*old.p)%old.q]=U[i];for(int i=0;i<(int)o.u.size();i++){Q z=o.x[i]*old.q;int k=(int)floorq(z);Q r=z-k;o.u[i]=(1-r)*h[k]+r*h[(k+1)%old.q];}}
struct Scale{Q g,A,b,R,order,y;};
Scale measure(const Orb&o,Q K){V U=full(o),h(o.q);Q a=1,b=0,c=0,d=1;for(int i=0;i<o.q;i++){int j=(1LL*i*o.p)%o.q;h[j]=Q(j)/o.q+U[i];Q v=K*cosq(tw*h[j]);Q aa=(1+v)*a+c,bb=(1+v)*b+d;c=v*a+c;d=v*b+d;a=aa;b=bb;}Q g=h[1],order=1-h.back();for(int i=1;i<o.q;i++)order=fminq(order,h[i]-h[i-1]);return {g,g*g/fabsq(b),b,(2-a-d)/4,order,Q(o.p)/o.q+U[1]};}
struct Surface{int q,p;Q K,g,A,y;V x,u0,co,du,l0,r0;
 Surface(const Orb&o,Q k,Scale s):q(o.q),p(o.p),K(k),g(s.g),A(s.A),y(s.y),x(q),u0(full(o)),co(q),du(q),l0(q-1),r0(q-1){V d(q-1);for(int i=0;i<q;i++){x[i]=Q((1LL*i*p)%q)/q;co[i]=tw*(x[i]+u0[i]);du[i]=u0[(i+1)%q]-u0[i];if(i)d[i-1]=2+K*cosq(co[i]);}l0[0]=1;r0.back()=1;tri(d,l0);tri(d,r0);}
 Q residual(const V&u,V&f,V*d=nullptr){Q e=0;for(int i=1;i<q;i++){Q t=tw*(x[i]+u[i]);f[i-1]=2*u[i]-u[i-1]-u[i+1]+K/tw*sinq(t);e=fmaxq(e,fabsq(f[i-1]));if(d)(*d)[i-1]=2+K*cosq(t);}return e;}
 V eval(Q X,Q Z){Q a=g*X,b=g*Z;V u(q+1),v(q+1),f(q-1),d(q-1),w(q-1);u[0]=v[0]=a;u[q]=v[q]=b;for(int i=1;i<q;i++)u[i]=u0[i]+a*l0[i-1]+b*r0[i-1];Q er;int it=0;for(;it<80;it++){er=residual(u,f,&d);if(er<dec("2e-32"))break;for(auto&x:f)x=-x;tri(d,f);bool ok=false;for(Q s=1;s>dec("1e-9");s/=2){for(int i=1;i<q;i++)v[i]=u[i]+s*f[i-1];if(residual(v,w)<er){ok=true;break;}}if(!ok)throw std::runtime_error("endpoint damping");u.swap(v);}if(it==80)throw std::runtime_error("endpoint iterations");residual(u,f,&d);V l(q-1),r(q-1);l[0]=1;r.back()=1;Q pv=tri(d,l);tri(d,r);if(pv<=0||r[0]<=0)throw std::runtime_error("nonregular");Q W=0;for(int i=0;i<q;i++){Q d1=u[i+1]-u[i],dz=tw*(u[i]-u0[i]);W+=(d1-du[i])*(d1+du[i])/2+2*K/(tw*tw)*sinq(co[i]+dz/2)*sinq(dz/2);}Q shift=Q(p)/q-y;W+=shift*(b-a)+K/(tw*tw)*(sinq(tw*b/2)*sinq(tw*b/2)-sinq(tw*a/2)*sinq(tw*a/2));return {W/A,(a-u[1]-shift+K/(2*tw)*sinq(tw*a))*g/A,(b-u[q-1]+shift+K/(2*tw)*sinq(tw*b))*g/A,(1+K/2*cosq(tw*a)-l[0])*g*g/A,-r[0]*g*g/A,(1+K/2*cosq(tw*b)-r.back())*g*g/A,pv,er};}
};
int main(int argc,char**argv){int m=atoi(argv[1]),qmin=atoi(argv[2]),qmax=atoi(argv[3]),n=atoi(argv[4]);Q R=dec(argv[5]),K=dec(m==2?".957445408":".890863502");int p=1,q=m,pp=0,qq=1;Orb old;for(int gen=1;q<=qmax;gen++){Orb o=make(p,q);if(gen==1){for(int j=0;j<=200;j++)solve(o,K*j/200);}else{seed(o,old);solve(o,K);}auto s=measure(o,K);std::cout<<"META "<<m<<" "<<gen<<" "<<q;for(Q a:{s.g,s.A,s.R,s.order,s.b})std::cout<<" "<<fmt(a);std::cout<<std::endl;if(q>=qmin&&gen>=2){Surface a(o,K,s),b(old,K,s);for(int i=0;i<=n;i++)for(int j=0;j<=n-i;j++){Q X=-R*cosq(tw/2*i/n),Z=-R*cosq(tw/2*j/n);try{auto v=a.eval(X,Z),w=b.eval(X,Z);std::cout<<"ROW "<<q<<" "<<i<<" "<<j;for(Q z:v)std::cout<<" "<<fmt(z);for(Q z:w)std::cout<<" "<<fmt(z);std::cout<<"\n";}catch(std::exception&e){std::cout<<"FAIL "<<q<<" "<<i<<" "<<j<<" "<<e.what()<<"\n";}}}old=std::move(o);int pn=m*p+pp,qn=m*q+qq;pp=p;qq=q;p=pn;q=qn;}}
