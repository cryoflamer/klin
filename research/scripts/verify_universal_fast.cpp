// Numerical truncated-jet recursion. Compile: g++ -O3 -std=c++17 ...
#include <iostream>
#include <iomanip>
#include <vector>
#include <cmath>
#include <string>
#include <chrono>
#include <fstream>
#include <algorithm>
#include <boost/multiprecision/cpp_bin_float.hpp>
#ifdef NATIVE_QUAD
#include <quadmath.h>
using R=__float128;
std::ostream& operator<<(std::ostream& os,R x){char s[128];quadmath_snprintf(s,sizeof(s),"%.36Qg",x);return os<<s;}
#elif defined(QUAD)
using R=boost::multiprecision::cpp_bin_float_quad;
#elif defined(HIGH)
using R=boost::multiprecision::number<boost::multiprecision::cpp_bin_float<180,boost::multiprecision::digit_base_2>>;
#else
using R=long double;
#endif
using namespace std;
int N,L;
struct Poly {
 vector<R> a;
 Poly():a(L*L){}
 R& at(int i,int j){return a[i*L+j];}
 const R& at(int i,int j)const{return a[i*L+j];}
};
Poly mon(int i,int j,R c=1){Poly p;p.at(i,j)=c;return p;}
void acc(Poly &p,const Poly&q,R c=1){if(c==0)return;for(int i=0;i<=N+1;i++)for(int j=0;j<=N+1-i;j++)if(q.at(i,j)!=0)p.at(i,j)+=c*q.at(i,j);}
Poly mul(const Poly&a,const Poly&b,int lim){Poly c;for(int i=0;i<=lim;i++)for(int j=0;j<=lim-i;j++)if(a.at(i,j)!=0)for(int k=0;k<=lim-i-j;k++)for(int l=0;l<=lim-i-j-k;l++)if(b.at(k,l)!=0)c.at(i+k,j+l)+=a.at(i,j)*b.at(k,l);return c;}
Poly compose(const vector<R>&f,const Poly&p){Poly r;for(int i=(int)f.size()-1;i>=0;i--){r=mul(r,p,N);r.at(0,0)+=f[i];}return r;}
vector<R> compose1(const vector<R>&f,const vector<R>&g){vector<R> out(N+1);for(int i=N;i>=0;i--){vector<R> b(N+1);for(int j=0;j<=N;j++)if(out[j]!=0)for(int k=1;k<=N-j;k++)if(g[k]!=0)b[j+k]+=out[j]*g[k];b[0]+=f[i];out.swap(b);}return out;}
Poly pois(const Poly&a,const Poly&b){Poly c;for(int i=0;i<=N+1;i++)for(int j=0;j<=N+1-i;j++)if(a.at(i,j)!=0)for(int k=0;k<=N+3-i-j && k<=N+1;k++)for(int l=0;l<=N+3-i-j-k && l<=N+1-k;l++)if(b.at(k,l)!=0 && i+k>=1 && j+l>=1 && i*l-j*k!=0)c.at(i+k-1,j+l-1)+=R(i*l-j*k)*a.at(i,j)*b.at(k,l);return c;}
R absr(R x){return x<0?-x:x;}
R maxabs(const Poly&p){R r=0;for(auto&x:p.a)r=max(r,absr(x));return r;}
vector<R> calc(int n,const vector<R>&h){N=n;L=N+2;vector<R> c(N),f(N+1),inv(N+1);c[0]=1;for(int i=1;i<N;i++)for(int j=1;j<=i;j++)c[i]-=h[j]*c[i-j];for(int i=1;i<=N;i++)f[i]=c[i-1]/i;inv[1]=1;for(int i=2;i<=N;i++)inv[i]=-compose1(f,inv)[i];
 Poly P=mon(1,0),Q=mon(0,1),p=P,q=Q;
 for(int step=0;step<4;step++){Poly x=compose(inv,p),v=x;acc(v,q);Poly pp=compose(f,v);acc(pp,p,-1);Poly qq=compose(inv,pp);acc(qq,x,-1);acc(qq,q,-1);p=move(pp);q=move(qq);}
 // The two axes are fixed exactly and the fourth iterate is tangent to identity. Enforce these identities, report residuals.
 R axis=0;for(int i=0;i<=N;i++){axis=max(axis,absr(p.at(i,0)-(i==1?R(1):R(0))));p.at(i,0)=i==1?1:0;axis=max(axis,absr(q.at(i,0)));q.at(i,0)=0;axis=max(axis,absr(p.at(0,i)));p.at(0,i)=0;axis=max(axis,absr(q.at(0,i)-(i==1?R(1):R(0))));q.at(0,i)=i==1?1:0;}
 axis=max(axis,absr(p.at(1,1)));axis=max(axis,absr(q.at(1,1)));p.at(1,1)=q.at(1,1)=0;
 vector<Poly> ps,qs;ps.push_back(mon(0,0));qs.push_back(mon(0,0));for(int i=1;i<=N;i++){ps.push_back(mul(ps.back(),p,N));qs.push_back(mul(qs.back(),q,N));}
 vector<Poly> cache;vector<int> idx(L*L,-1);
 auto delta=[&](const Poly&t){Poly o;for(int i=0;i<=N-2;i++)for(int j=0;j<=N-2-i;j++)if(t.at(i,j)!=0){int &k=idx[i*L+j];if(k<0){Poly v=mul(ps[i],qs[j],N);v.at(i,j)-=1;for(int a=0;a<=i+j+1;a++)for(int b=0;b<=i+j+1-a;b++)v.at(a,b)=0;k=cache.size();cache.push_back(move(v));}acc(o,cache[k],t.at(i,j));}return o;};
 auto log=[&](Poly t){Poly o;for(int k=1;k<=N/2;k++){t=delta(t);acc(o,t,R(k%2?1:-1)/k);}return o;};
 Poly v=log(P),w=log(Q),H;R grad=0;for(int i=0;i<=N;i++)for(int j=0;j<=N-i;j++){if(i>=2 && j+1>=2)H.at(i,j+1)=v.at(i,j)/(j+1);else grad=max(grad,absr(v.at(i,j)));}
 for(int i=0;i<=N;i++)for(int j=0;j<=N-i;j++)grad=max(grad,absr(w.at(i,j)+R(i+1)*H.at(i+1,j)));
 R A=H.at(2,2);for(int deg=5;deg<=N+1;deg++){Poly g;bool any=false;for(int i=2;i<=deg-2;i++){int j=deg-i;if(i!=j && H.at(i,j)!=0){g.at(i-1,j-1)=-H.at(i,j)/(2*A*(j-i));any=true;}}
 if(!any)continue;Poly t=H;for(int k=1;k<=(N-3)/(deg-4);k++){t=pois(t,g);for(R &x:t.a)x/=k;acc(H,t);}for(int i=2;i<=deg-2;i++)if(i!=deg-i)H.at(i,deg-i)=0;}
 vector<R> out;for(int m=1;4*m<=N+1;m++)out.push_back(H.at(2*m,2*m));cerr<<"diag "<<n<<" axis "<<axis<<" grad "<<grad<<"\n";return out;}
R binom(int n,int k){R r=1;for(int i=1;i<=k;i++)r=r*(n-i+1)/i;return r;}
int main(int argc,char**argv){int M=argc>1?stoi(argv[1]):8;string mode=argc>2?argv[2]:"mixed";R eps=R(argc>3?stold(argv[3]):0.01L);vector<R> base(4*M),h;for(int i=0;i<4*M;i++)base[i]=i%2?-1:1;h=base;h[1]+=eps;int start=2;if(argc>4){ifstream in(argv[4]);int m;string t,u,v;while(in>>m>>t){for(int i=0;i<4;i++){in>>u;
#ifdef NATIVE_QUAD
 h[4*m-5+i]+=strtoflt128(u.c_str(),nullptr);
#else
 h[4*m-5+i]+=R(stold(u));
#endif
 }getline(in,v);start=m+1;}}cout<<setprecision(20);cerr<<setprecision(5);for(int m=start;m<=M;m++){int d=4*m;auto t=chrono::steady_clock::now();auto target=calc(d-1,base);auto actual=calc(d-1,h);R E=target.back()-actual.back(),D=binom(d,d/2)/(m*(d-1)),S=D*h[1]*R(2*(m-1)*(m-1))/(2*m-1);vector<R> slopes={0,0,S,D},dh(4);if(mode=="four" && m>=3){for(int i=0;i<2;i++){auto ht=h;ht[d-5+i]+=1;slopes[i]=calc(d-1,ht).back()-actual.back();}}if(mode=="even")dh[3]=E/D;else if(mode=="odd")dh[2]=E/S;else{R den=0;for(auto a:slopes)den+=a*a;for(int i=0;i<4;i++)dh[i]=E*slopes[i]/den;}for(int i=0;i<4;i++)h[d-5+i]+=dh[i];R err=0;auto check=calc(d-1,h);for(int i=0;i<m;i++)err=max(err,absr(check[i]-target[i]));cout<<m<<" "<<target.back();for(auto a:dh)cout<<" "<<a;cout<<" residual "<<err<<" seconds "<<chrono::duration<double>(chrono::steady_clock::now()-t).count()<<endl;}}
