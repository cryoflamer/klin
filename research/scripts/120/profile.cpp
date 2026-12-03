#define main scale_main
#include "../119/scale.cpp"
#undef main

struct Sample{Q W,F,C,pivot,err,dist;};
struct Dirichlet {
 int p,q; Q K,area,gap; V x,U0,U1,u,co0,du0;
 Dirichlet(const Orb&a,const Orb&b,Q k):p(a.p),q(a.q),K(k),x(q),U0(full(a)),U1(q),u(U0),co0(q),du0(q){
   auto r=measure(a,K);area=r.A;gap=r.g;
   V B=full(b);int off=(int)floorq(q*b.ph),anchor=0;while((1LL*anchor*p+off)%q)anchor++;
   for(int i=0;i<q;i++){x[i]=Q((1LL*i*p)%q)/q;U1[i]=B[(i+anchor)%q]+1/(Q(2)*q);co0[i]=tw*(x[i]+U0[i]);du0[i]=U0[(i+1)%q]-U0[i];}
 }
 Q residual(const V&v,V&f,V*d=nullptr){Q err=0;for(int i=1;i<q;i++){Q z=tw*(x[i]+v[i]);f[i-1]=2*v[i]-v[i-1]-v[(i+1)%q]+K/tw*sinq(z);err=fmaxq(err,fabsq(f[i-1]));if(d)(*d)[i-1]=2+K*cosq(z);}return err;}
 Q thomas(V&d,V&f){Q pv=d[0];for(int i=1;i<q-1;i++){Q a=1/d[i-1];d[i]-=a;f[i]+=a*f[i-1];pv=fminq(pv,d[i]);}f.back()/=d.back();for(int i=q-3;i>=0;i--)f[i]=(f[i]+f[i+1])/d[i];return pv;}
 Sample eval(Q t,bool blend){Q a=t*U1[0];if(blend)for(int i=0;i<q;i++)u[i]=U0[i]+t*(U1[i]-U0[i]);u[0]=a;V f(q-1),d(q-1),z(q-1),v(q);Q err=0;bool ok=false;
 for(int it=0;it<80;it++){err=residual(u,f,&d);if(err<dec("2e-32")){ok=true;break;}for(auto&v:f)v=-v;thomas(d,f);bool accept=false;Q s=1;for(int j=0;j<30;j++,s/=2){v[0]=a;for(int i=1;i<q;i++)v[i]=u[i]+s*f[i-1];if(residual(v,z)<err){accept=true;break;}}if(!accept)throw std::runtime_error("dir damping "+fmt(err));u.swap(v);}
 if(!ok)throw std::runtime_error("dir iterations "+fmt(err));
 residual(u,f,&d);std::fill(f.begin(),f.end(),0);f.front()+=1;f.back()+=1;Q pivot=thomas(d,f);Q C=2+K*cosq(tw*a)-f.front()-f.back();Q force=2*a-u[1]-u[q-1]+K/tw*sinq(tw*a);Q W=0,dist=0;for(int i=0;i<q;i++){Q du=u[(i+1)%q]-u[i];Q dz=tw*(u[i]-U0[i]);W+=(du-du0[i])*(du+du0[i])/2+2*K/(tw*tw)*sinq(co0[i]+dz/2)*sinq(dz/2);dist=fmaxq(dist,fabsq(u[i]-U1[i]));}
 return {W/area,force*gap/area,C*gap*gap/area,pivot,err,dist};}
};
int main(int argc,char**argv){int m=atoi(argv[1]),maxq=atoi(argv[2]),N=atoi(argv[3]);Q K=dec(KS[m-4]);int p=1,q=m,pp=0,qq=1;Orb old[2];for(int gen=1;q<=maxq;gen++){Orb os[2];try{for(int j=0;j<2;j++){os[j]=make(p,q,j);if(gen==1){for(int i=0;i<=200;i++)solve(os[j],K*i/200);}else{std::ifstream in("seed"+std::to_string(m)+"_"+std::to_string(q)+"_"+std::to_string(j)+".txt");if(in){std::string v;for(auto &z:os[j].u){if(!(in>>v))throw std::runtime_error("seed length");z=dec(v.c_str());}}else seed(os[j],old[j]);solve(os[j],K);}}
 auto a=measure(os[0],K),b=measure(os[1],K);Dirichlet D(os[0],os[1],K);std::cout<<"META "<<m<<" "<<gen<<" "<<p<<" "<<q<<" "<<fmt(D.U1[0]/D.gap)<<" "<<fmt((b.W-a.W)/a.A)<<" "<<fmt(-4*a.R*(a.b>0?1:-1))<<" "<<fmt(-4*b.R/b.b*D.gap*D.gap/a.A)<<std::endl;
 for(int i=0;i<=N;i++){Q t=Q(i)/N;try{auto r=D.eval(t,true);std::cout<<"ROW "<<m<<" "<<gen<<" "<<q<<" "<<i<<" "<<N;for(Q v:{r.W,r.F,r.C,r.pivot,r.err,r.dist})std::cout<<" "<<fmt(v);std::cout<<std::endl;}catch(std::exception&e){std::cout<<"FAIL_PROFILE "<<m<<" "<<gen<<" "<<q<<" "<<i<<" "<<e.what()<<std::endl;}}
 for(int j=0;j<2;j++)old[j]=std::move(os[j]);}catch(std::exception&e){std::cout<<"FAIL_ORBIT "<<m<<" "<<gen<<" "<<q<<" "<<e.what()<<std::endl;break;}int pn=m*p+pp,qn=m*q+qq;pp=p;qq=q;p=pn;q=qn;}}
