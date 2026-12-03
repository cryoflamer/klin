#define main scale_main
#include "../119/scale.cpp"
#undef main
struct Surface{
 int q,p;Q K,g,A;V x,u0,u,co0,du0,vL,vR;
 Surface(const Orb&o,Q k):q(o.q),p(o.p),K(k),x(q),u0(full(o)),u(q+1),co0(q),du0(q),vL(q-1),vR(q-1){auto a=measure(o,K);g=a.g;A=a.A;V d(q-1);for(int i=0;i<q;i++){x[i]=Q((1LL*i*p)%q)/q;co0[i]=tw*(x[i]+u0[i]);du0[i]=u0[(i+1)%q]-u0[i];if(i) d[i-1]=2+K*cosq(co0[i]);}vL.front()=1;vR.back()=1;V d2=d;thomas(d,vL);thomas(d2,vR);}
 Q thomas(V&d,V&f){Q pv=d[0];for(int i=1;i<q-1;i++){Q a=1/d[i-1];d[i]-=a;f[i]+=a*f[i-1];pv=fminq(pv,d[i]);}f.back()/=d.back();for(int i=q-3;i>=0;i--)f[i]=(f[i]+f[i+1])/d[i];return pv;}
 Q residual(const V&v,V&f,V*d=nullptr){Q er=0;for(int i=1;i<q;i++){Q z=tw*(x[i]+v[i]);f[i-1]=2*v[i]-v[i-1]-v[i+1]+K/tw*sinq(z);er=fmaxq(er,fabsq(f[i-1]));if(d)(*d)[i-1]=2+K*cosq(z);}return er;}
 V eval(Q X,Q Z,bool reset=true){Q a=g*X,b=g*Z;u[0]=a;u[q]=b;if(reset)for(int i=1;i<q;i++)u[i]=u0[i]+a*vL[i-1]+b*vR[i-1];V f(q-1),d(q-1),z(q-1),v(q+1);Q er=0;int it=0;for(;it<80;it++){er=residual(u,f,&d);if(er<dec("2e-32"))break;for(auto&h:f)h=-h;thomas(d,f);bool ok=false;Q s=1;for(int j=0;j<30;j++,s/=2){v[0]=a;v[q]=b;for(int i=1;i<q;i++)v[i]=u[i]+s*f[i-1];if(residual(v,z)<er){ok=true;break;}}if(!ok)throw std::runtime_error("damping");u.swap(v);}if(it==80)throw std::runtime_error("iterations");
 residual(u,f,&d);V l(q-1),r(q-1),d2=d;l.front()=1;r.back()=1;Q pv=thomas(d,l);thomas(d2,r);Q W=0;for(int i=0;i<q;i++){Q du=u[i+1]-u[i],dz=tw*(u[i]-u0[i]);W+=(du-du0[i])*(du+du0[i])/2+2*K/(tw*tw)*sinq(co0[i]+dz/2)*sinq(dz/2);}
 // removed rho*(b-a) kinetic term, so anchor momentum shift is -u0[1] in G_a and +u0[1] in G_b. Symmetric potential gauge.
 Q ga=a-u[1]+u0[1]+K/(2*tw)*sinq(tw*a),gb=b-u[q-1]+u0[q-1]+K/(2*tw)*sinq(tw*b);
 W-=u0[1]*(b-a);W+=K/(tw*tw)*(sinq(tw*b/2)*sinq(tw*b/2)-sinq(tw*a/2)*sinq(tw*a/2));
 Q aa=1+K/2*cosq(tw*a)-l.front(),bb=1+K/2*cosq(tw*b)-r.back(),ab=-r.front();
 return {W/A,ga*g/A,gb*g/A,aa*g*g/A,ab*g*g/A,bb*g*g/A,pv,er,fabsq(l.back()-r.front())*g*g/A,Q(it)};
 }
};
int main(int argc,char**argv){int m=atoi(argv[1]),maxq=atoi(argv[2]),N=atoi(argv[3]);Q span=dec(argv[4]),K=dec(KS[m-4]);int p=1,q=m,pp=0,qq=1;Orb old;for(int gen=1;q<=maxq;gen++){try{Orb o=make(p,q,0);if(gen==1){for(int i=0;i<=200;i++)solve(o,K*i/200);}else{std::ifstream in("seed"+std::to_string(m)+"_"+std::to_string(q)+"_0.txt");if(in){std::string v;for(auto &z:o.u){if(!(in>>v))throw std::runtime_error("seed length");z=dec(v.c_str());}}else seed(o,old);solve(o,K);}Surface S(o,K);auto r=measure(o,K);std::cout<<"META "<<m<<" "<<gen<<" "<<q<<" "<<fmt(r.g)<<" "<<fmt(r.A)<<" "<<fmt(r.R)<<std::endl;
 for(int i=0;i<=N;i++)for(int j=0;j<=N;j++){Q X=span*(2*Q(i)/N-1),Z=span*(2*Q(j)/N-1);try{V r;try{r=S.eval(X,Z);}catch(std::exception&){S.eval(0,0);for(int k=1;k<=16;k++)r=S.eval(X*k/16,Z*k/16,false);}std::cout<<"ROW "<<m<<" "<<gen<<" "<<q<<" "<<i<<" "<<j<<" "<<N;for(Q v:r)std::cout<<" "<<fmt(v);std::cout<<std::endl;}catch(std::exception&e){std::cout<<"FAIL "<<m<<" "<<gen<<" "<<q<<" "<<i<<" "<<j<<" "<<e.what()<<std::endl;}}old=std::move(o);}catch(std::exception&e){std::cout<<"ORBIT_FAIL "<<m<<" "<<gen<<" "<<q<<" "<<e.what()<<std::endl;break;}int pn=m*p+pp,qn=m*q+qq;pp=p;qq=q;p=pn;q=qn;}}
