#define main scale_main
#include "../119/scale.cpp"
#undef main
struct D{Q R,g,b,A;};
D tangent(const Orb&o,Q K){
 int n=o.u.size(),q=o.q,p=o.p; V d(n),v(n);
 for(int i=0;i<n;i++){Q z=tw*(o.x[i]+o.u[i]);d[i]=-2-K*cosq(z);v[i]=sinq(z)/tw;}
 d[0]+=o.l;d[n-1]+=o.r;for(int i=1;i<n;i++){Q f=1/d[i-1];d[i]-=f;v[i]-=f*v[i-1];}v.back()/=d.back();for(int i=n-2;i>=0;i--)v[i]=(v[i]-v[i+1])/d[i];
 Orb od=o;od.u=v;V U=full(o),Vv=full(od);Q a=1,b=0,c=0,e=1,da=0,db=0,dc=0,de=0,gdot=0;
 for(int i=0;i<q;i++){int k=(1LL*i*p)%q;Q z=tw*(Q(k)/q+U[i]),v=K*cosq(z),dv=cosq(z)-K*tw*sinq(z)*Vv[i];if(k==1)gdot=Vv[i];Q aa=(1+v)*a+c,bb=(1+v)*b+e,cc=v*a+c,ee=v*b+e;Q daa=(1+v)*da+dc+dv*a,dbb=(1+v)*db+de+dv*b,dcc=v*da+dc+dv*a,dee=v*db+de+dv*b;a=aa;b=bb;c=cc;e=ee;da=daa;db=dbb;dc=dcc;de=dee;}
 auto r=measure(o,K);return {-(da+de)/4,gdot/r.g,db/b,2*gdot/r.g-db/b};
}
int main(int argc,char**argv){int m=atoi(argv[1]),maxq=atoi(argv[2]);Q K=dec(KS[m-4]),eps=dec("1e-9");int p=1,q=m,pp=0,qq=1;Orb old;for(int gen=1;q<=maxq;gen++){try{Orb o=make(p,q,0);if(gen==1){for(int i=0;i<=200;i++)solve(o,K*i/200);}else{std::ifstream in("seed"+std::to_string(m)+"_"+std::to_string(q)+"_0.txt");if(in){std::string v;for(auto &z:o.u){if(!(in>>v))throw std::runtime_error("seed length");z=dec(v.c_str());}}else seed(o,old);solve(o,K);}auto r=measure(o,K);auto t=tangent(o,K);Orb lo=o,hi=o;solve(lo,K-eps);solve(hi,K+eps);auto l=measure(lo,K-eps),h=measure(hi,K+eps);Q fdR=(h.R-l.R)/(2*eps),fdA=logq(h.A/l.A)/(2*eps);std::cout<<m<<" "<<gen<<" "<<q;for(Q z:{r.R,r.g,r.A,t.R,t.g,t.b,t.A,fdR,fdA,fabsq(fdR/t.R-1),fabsq(fdA/t.A-1)})std::cout<<" "<<fmt(z);std::cout<<std::endl;old=std::move(o);}catch(std::exception&e){std::cerr<<"FAIL "<<q<<" "<<e.what()<<std::endl;break;}int pn=m*p+pp,qn=m*q+qq;pp=p;qq=q;p=pn;q=qn;}}
