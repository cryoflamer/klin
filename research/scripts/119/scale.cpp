#include <quadmath.h>
#include <algorithm>
#include <iostream>
#include <fstream>
#include <vector>
#include <string>
#include <stdexcept>
#include <cstdlib>
using Q=__float128; using V=std::vector<Q>;
const Q tw=2*acosq(-1); Q dec(const char*s){return strtoflt128(s,nullptr);} 
std::string fmt(Q x){char b[128];quadmath_snprintf(b,sizeof(b),"%.29Qg",x);return b;}
struct Orb{int p,q,j,l,r,start;Q ph;V x,u;};
Orb make(int p,int q,int j){Orb o;o.p=p;o.q=q;o.j=j;o.ph=j==0?0:q%2?Q(.5):Q(p)/(2*q);o.l=j==0||q%2?0:-1;o.r=q%2?-1:j==0?0:-1;o.start=j==0||q%2?1:0;int n=q/2-(q%2==0&&j==0);o.x.resize(n);o.u.resize(n);for(int i=0;i<n;i++)o.x[i]=Q((1LL*(i+o.start)*p)%q)/q+o.ph;return o;}
V full(const Orb&o){V U;if(o.q%2||o.j==0)U.push_back(0);U.insert(U.end(),o.u.begin(),o.u.end());if(o.q%2==0&&o.j==0)U.push_back(0);for(auto i=o.u.rbegin();i!=o.u.rend();i++)U.push_back(-*i);if((int)U.size()!=o.q)throw std::runtime_error("length");return U;}
Q grad(const Orb&o,const V&u,Q K,V&g,V*d=nullptr){int n=u.size();Q err=0;for(int i=0;i<n;i++){Q t=tw*(o.x[i]+u[i]);g[i]=(i?u[i-1]:o.l*u[0])-2*u[i]+(i+1<n?u[i+1]:o.r*u[n-1])-K/tw*sinq(t);err=fmaxq(err,fabsq(g[i]));if(d)(*d)[i]=-2-K*cosq(t);}return err;}
void solve(Orb&o,Q K){int n=o.u.size();V d(n),g(n),z(n),v(n);for(int it=0;it<80;it++){Q err=grad(o,o.u,K,g,&d);if(err<dec("2e-32"))return;d[0]+=o.l;d[n-1]+=o.r;for(auto &a:g)a=-a;for(int i=1;i<n;i++){Q f=1/d[i-1];d[i]-=f;g[i]-=f*g[i-1];}g[n-1]/=d[n-1];for(int i=n-2;i>=0;i--)g[i]=(g[i]-g[i+1])/d[i];bool ok=false;Q a=1;for(int k=0;k<30;k++,a/=2){for(int i=0;i<n;i++)v[i]=o.u[i]+a*g[i];if(grad(o,v,K,z)<err){ok=true;break;}}if(!ok)throw std::runtime_error("damping "+fmt(err));o.u.swap(v);}throw std::runtime_error("iterations");}
// Periodic interpolation of the displacement hull, keeping exact new reflection constraints.
void seed(Orb&o,const Orb&old){V U=full(old),h(old.q);int off=(int)floorq(old.q*old.ph);Q shift=old.q*old.ph-off;for(int i=0;i<old.q;i++)h[(1LL*i*old.p+off)%old.q]=U[i];for(int i=0;i<(int)o.u.size();i++){Q t=o.x[i]-floorq(o.x[i]);Q z=t*old.q-shift;int k=(int)floorq(z);Q r=z-k;int k0=(k+old.q)%old.q;o.u[i]=(1-r)*h[k0]+r*h[(k0+1)%old.q];}}
struct Res{Q W,R,b,g,A,res,order,det;};
Res measure(const Orb&o,Q K){int p=o.p,q=o.q;V U=full(o),h(q);std::vector<int> ids(q);Q W=0,err=0;int off=(int)floorq(q*o.ph);for(int i=0;i<q;i++){int k=(1LL*i*p)%q;Q ph=Q(k)/q+o.ph;Q t=tw*(ph+U[i]),du=U[(i+1)%q]-U[i];W+=du*du/2-K/(tw*tw)*cosq(t);err=fmaxq(err,fabsq(U[(i+q-1)%q]-2*U[i]+U[(i+1)%q]-K/tw*sinq(t)));int l=(k+off)%q;h[l]=ph-floorq(ph)+U[i];ids[l]=i;}
Q order=1+h[0]-h[q-1];for(int i=1;i<q;i++)order=fminq(order,h[i]-h[i-1]);Q gap=o.j==0?h[1]-h[0]:1+h[0]-h[q-1];int anchor=ids[0];Q a=1,b=0,c=0,d=1;for(int i=0;i<q;i++){int k=(i+anchor)%q;Q v=K*cosq(tw*(Q((1LL*k*p)%q)/q+o.ph+U[k]));Q aa=(1+v)*a+c,bb=(1+v)*b+d,cc=v*a+c,dd=v*b+d;a=aa;b=bb;c=cc;d=dd;}return {W,(2-a-d)/4,b,gap,gap*gap/fabsq(b),err,order,fabsq(a*d-b*c-1)};}
const char* KS[]={".804725446277794",".721016128065553",".647356321036747",".584791177298598",".532152919285599",".487794620108218",".450173079046931"};
int main(int argc,char**argv){int m=atoi(argv[1]),maxq=argc>2?atoi(argv[2]):110000;Q K=dec(KS[m-4]);int p=1,q=m,pp=0,qq=1;Orb old[2];for(int gen=1;q<=maxq;gen++){Orb os[2];try{for(int j=0;j<2;j++){os[j]=make(p,q,j);if(gen==1){for(int i=0;i<=200;i++)solve(os[j],K*i/200);}else{std::ifstream in("seed"+std::to_string(m)+"_"+std::to_string(q)+"_"+std::to_string(j)+".txt");if(in){std::string v;for(auto &z:os[j].u){if(!(in>>v))throw std::runtime_error("seed length");z=dec(v.c_str());}}else seed(os[j],old[j]);solve(os[j],K);}}auto a=measure(os[0],K),b=measure(os[1],K);std::cout<<m<<" "<<gen<<" "<<p<<" "<<q<<" "<<fmt(fabsq(a.W-b.W));for(auto r:{a,b})for(Q v:{r.R,r.b,r.g,r.A,r.res,r.order,r.det})std::cout<<" "<<fmt(v);std::cout<<std::endl;for(int j=0;j<2;j++)old[j]=std::move(os[j]);}catch(std::exception&e){std::cerr<<"FAIL "<<m<<" "<<gen<<" "<<q<<" "<<e.what()<<std::endl;break;}int pn=m*p+pp,qn=m*q+qq;pp=p;qq=q;p=pn;q=qn;}}
