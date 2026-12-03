#include <quadmath.h>
#include <iostream>
#include <fstream>
#include <vector>
#include <algorithm>
#include <string>
#include <stdexcept>
using Q=__float128; using V=std::vector<Q>;
const Q tw=2*acosq(-1);
Q dec(const char*s){return strtoflt128(s,nullptr);} Q rd(std::istream&f){std::string s;f>>s;return dec(s.c_str());}
std::string fmt(Q x){char b[128];quadmath_snprintf(b,sizeof(b),"%.26Qg",x);return b;}
struct Orb{int p,q,j;V x,u;int l,r;Q ph;};
struct Res{Q W,dW,R,res,order;};
Res eval(const Orb&o,Q K){V u=o.u;int n=u.size();V d(n),g(n);bool ok=false;
 for(int it=0;it<18;it++){
 Q err=0;for(int i=0;i<n;i++){Q t=tw*(o.x[i]+u[i]);g[i]=(i?u[i-1]:o.l*u[0])-2*u[i]+(i+1<n?u[i+1]:o.r*u[n-1])-K/tw*sinq(t);err=fmaxq(err,fabsq(g[i]));d[i]=-2-K*cosq(t);}
 if(err<dec("2e-32")){ok=true;break;}d[0]+=o.l;d[n-1]+=o.r;for(auto &v:g)v=-v;
 for(int i=1;i<n;i++){Q f=1/d[i-1];d[i]-=f;g[i]-=f*g[i-1];}g[n-1]/=d[n-1];for(int i=n-2;i>=0;i--)g[i]=(g[i]-g[i+1])/d[i];for(int i=0;i<n;i++)u[i]+=g[i];
 }if(!ok)throw std::runtime_error("quad Newton failed");
 V U;int q=o.q,p=o.p;if(q%2||o.j==0)U.push_back(0);U.insert(U.end(),u.begin(),u.end());if(q%2==0&&o.j==0)U.push_back(0);for(auto i=u.rbegin();i!=u.rend();i++)U.push_back(-*i);if((int)U.size()!=q)throw std::runtime_error("length");
 Q a=1,b=0,c=0,d0=1,W=0,dW=0,err=0,rho=Q(p)/q;V hull(q);
 // subtract common rho^2/2 term; periodic cross-term sums to zero.
 for(int i=0;i<q;i++){int idx=(i*p)%q;Q ph=Q(idx)/q+o.ph;Q t=tw*(ph+U[i]),co=cosq(t),si=sinq(t);Q du=U[(i+1)%q]-U[i];W+=du*du/2-K/(tw*tw)*co;dW-=co/(tw*tw);err=fmaxq(err,fabsq(U[(i+q-1)%q]-2*U[i]+U[(i+1)%q]-K/tw*si));Q v=K*co;Q aa=(1+v)*a+c,bb=(1+v)*b+d0,cc=v*a+c,dd=v*b+d0;a=aa;b=bb;c=cc;d0=dd;
 // sort by rational phase; index rotation by floor(q*phase_offset) is sufficient for odd and even offsets
 int k=(idx+(int)floorq(q*o.ph))%q;hull[k]=ph-floorq(ph)+U[i];}
 Q gap=1+hull[0]-hull[q-1];for(int i=1;i<q;i++)gap=fminq(gap,hull[i]-hull[i-1]);return {W,dW,(2-a-d0)/4,err,gap};}
struct Pair{Orb o[2];};
struct Result{Q w,dw,R,neg,res,order;int lower;};
Result both(const Pair&p,Q K){auto a=eval(p.o[0],K),b=eval(p.o[1],K);Q w=a.W-b.W;return {fabsq(w),(w<0?-1:1)*(a.dW-b.dW),fmaxq(a.R,b.R),fminq(a.R,b.R),fmaxq(a.res,b.res),fminq(a.order,b.order),w<0?0:1};}
int main(int argc,char**argv){for(int ii=1;ii<argc;ii++){int m=atoi(argv[ii]);std::ifstream in("seed"+std::to_string(m)+".txt"),ri("roots"+std::to_string(m)+".txt");int mm,N;in>>mm;Q ref=rd(in);in>>N;std::vector<Pair> ps(N);for(auto &p:ps){int a,q;in>>a>>q;for(int j=0;j<2;j++){auto&o=p.o[j];o.p=a;o.q=q;o.j=j;int n;in>>n;o.u.resize(n);o.x.resize(n);o.ph=j==0?0:q%2?Q(.5):Q(a)/(2*q);o.l=j==0||q%2?0:-1;o.r=q%2?-1:j==0?0:-1;int start=j==0||q%2?1:0;for(int i=0;i<n;i++){o.u[i]=rd(in);o.x[i]=Q(((i+start)*a)%q)/q+o.ph;}}}
 for(int i=0;i<N-1;i++){Q K=rd(ri);auto f=[&](Q k){return both(ps[i+1],k).R-both(ps[i],k).R;};Q h=dec("1e-10");for(int t=0;t<9;t++){Q v=f(K);if(fabsq(v)<dec("1e-16"))break;Q deriv=(f(K+h)-f(K-h))/(2*h);K-=v/deriv;}Q v=f(K);std::cout<<"cross "<<m<<" "<<ps[i].o[0].q<<" "<<ps[i+1].o[0].q<<" "<<fmt(K)<<" "<<fmt(both(ps[i+1],K).R)<<" "<<fmt(v)<<std::endl;ref=K;}
 std::cout<<"ref "<<m<<" "<<fmt(ref)<<std::endl;
 // sensitivity: a shift of 1e-8 around final crossing (not rigorous Kc interval)
 for(Q K:{ref,ref-dec("1e-8"),ref+dec("1e-8")})for(auto&p:ps){auto r=both(p,K);std::cout<<"data "<<m<<" "<<p.o[0].p<<" "<<p.o[0].q<<" "<<fmt(K)<<" "<<fmt(r.w)<<" "<<fmt(r.dw)<<" "<<fmt(r.R)<<" "<<fmt(r.neg)<<" "<<fmt(r.res)<<" "<<fmt(r.order)<<" "<<r.lower<<std::endl;}
 }}
