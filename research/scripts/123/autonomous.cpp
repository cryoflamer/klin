#include "surface.hpp"
struct Mat{Q a,b,c,d;};
Mat mul(Mat a,Mat b){return {a.a*b.a+a.b*b.c,a.a*b.b+a.b*b.d,a.c*b.a+a.d*b.c,a.c*b.b+a.d*b.d};}
Mat jac(const V&v){Q a=v[3],b=v[5],c=v[4];return {-a/c,-1/c,c-a*b/c,-b/c};}
struct Chain{
 Surface &A,&B;int m;V z;std::vector<V> values;Q extent=0,pivot=100;int iter=0;
 Chain(Surface&a,Surface&b,int mm):A(a),B(b),m(mm),z(m+2){}
 Q eval(const V&v,std::vector<V>&vals,V&f,V&d,V&e){vals.clear();for(int i=0;i<=m;i++){auto r=(i==m?B:A).eval(v[i],v[i+1]);if(r[6]<=0 || r[4]>=0)throw std::runtime_error("nonregular segment");vals.push_back(r);}Q err=0;for(int i=0;i<m;i++){f[i]=vals[i][2]+vals[i+1][1];d[i]=vals[i][5]+vals[i+1][3];if(i<m-1)e[i]=vals[i+1][4];err=fmaxq(err,fabsq(f[i]));}return err;}
 void solve(Q x,Q y,V initial){z=initial;z.front()=x;z.back()=y;V f(m),d(m),e(m-1),nf(m),nd(m),ne(m-1);std::vector<V> test;for(iter=0;iter<30;iter++){Q err=eval(z,values,f,d,e);if(err<dec("1e-22"))return;for(auto &v:f)v=-v;for(int i=1;i<m;i++){Q c=e[i-1]/d[i-1];d[i]-=c*e[i-1];f[i]-=c*f[i-1];}f.back()/=d.back();for(int i=m-2;i>=0;i--)f[i]=(f[i]-e[i]*f[i+1])/d[i];bool ok=false;for(Q a=1;a>dec("1e-6");a/=2){V w=z;for(int i=0;i<m;i++)w[i+1]+=a*f[i];try{if(eval(w,test,nf,nd,ne)<err){z=w;ok=true;break;}}catch(std::exception&){} }if(!ok)throw std::runtime_error("join damping "+fmt(err));}throw std::runtime_error("join iterations");}
 Mat J(){Mat t{1,0,0,1};for(auto&v:values)t=mul(jac(v),t);return t;}
 Q mismatch(){Q e=0;for(int i=0;i<m;i++)e=fmaxq(e,fabsq(values[i][2]+values[i+1][1]));return e;}
};
int main(int argc,char**argv){int m=atoi(argv[1]),maxq=atoi(argv[2]);Q K=dec(KS[m-4]);int p=1,q=m,pp=0,qq=1;Orb old,older;for(int gen=1;q<=maxq;gen++){try{V z0;Q r=0,t=0,dp=0;Mat J{0,0,0,0};std::vector<V> pred;Q err=0,ext=0;int it=0;std::string fail;
 if(gen>=3){auto sc=measure(old,K);Q y=Q(old.p)/old.q+full(old)[1];Surface A(old,K,sc.g,sc.A,y),B(older,K,sc.g,sc.A,y);Chain C(A,B,m);V z(m+2);Q sign=gen%2?1:-1;for(int i=1;i<=m;i++)z[i]=sign*Q(i)/m;try{C.solve(0,0,z);z0=C.z;J=C.J();r=fabsq(z0[1]);t=r/fabsq(J.b);dp=-C.values.front()[1];err=C.mismatch();it=C.iter;for(auto v:z0)ext=fmaxq(ext,fabsq(v));pred=C.values;}catch(std::exception&e){fail=e.what();std::cout<<"FAIL "<<m<<" "<<gen<<" "<<q<<" "<<fail<<std::endl;}}
 // Independent new orbit is calculated ONLY after composing old pair.
 Orb o=make(p,q,0);if(gen==1){for(int i=0;i<=200;i++)solve(o,K*i/200);}else{std::ifstream in("seed"+std::to_string(m)+"_"+std::to_string(q)+"_0.txt");if(in){std::string v;for(auto &z:o.u){if(!(in>>v))throw std::runtime_error("seed length");z=dec(v.c_str());}}else seed(o,old);solve(o,K);}
 if(gen>=3 && fail.empty()){auto a=measure(old,K),b=measure(o,K);Q y=Q(old.p)/old.q+full(old)[1],yn=Q(p)/q+full(o)[1],s=a.A/a.g;V U=full(o);Q zd=0;for(int i=0;i<=m;i++){int n=i*old.q;Q v=(Q(n)*p/q-i*old.p+U[n])/a.g;zd=fmaxq(zd,fabsq(z0[i]-v));}Q r0=b.g/a.g,t0=(b.A/b.g)/s;std::cout<<"OK "<<m<<" "<<gen<<" "<<q<<" "<<it;for(Q v:{r,t,r*t,dp,ext,err,zd,fabsq(r/r0-1),fabsq(t/t0-1),fabsq((r*t)/(r0*t0)-1),fabsq(dp-(yn-y)/s),fabsq((2-J.a-J.d)/4-b.R),fabsq(pred.front()[1]+pred.back()[2])})std::cout<<" "<<fmt(v);std::cout<<std::endl;}
 older=std::move(old);old=std::move(o);}catch(std::exception&e){std::cout<<"ORBIT_FAIL "<<m<<" "<<gen<<" "<<q<<" "<<e.what()<<std::endl;break;}int pn=m*p+pp,qn=m*q+qq;pp=p;qq=q;p=pn;q=qn;}}
