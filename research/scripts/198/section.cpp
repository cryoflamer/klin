#include <iostream>
#include <iomanip>
#include <cmath>
#include <array>
#include <vector>
#include <string>
#include <limits>
using namespace std;
#ifdef DOUBLE
using R=double;
#else
using R=long double;
#endif
struct Z{R q,p;};
Z map6(Z z,R l,R eta,R D,bool inverse){
 R x=2*l*z.q,y=l*(z.q+z.p/2);
 for(int j=0;j<6;j++){
  int i=inverse?5-j:j;R rad=i%2?eta:1,h=i%2?2:-2;
  if(!inverse){R b=y-D*sin(x)/2;x+=h*asin(b/rad);y=b-D*sin(x)/2;}
  else{R b=y+D*sin(x)/2;x-=h*asin(b/rad);y=b+D*sin(x)/2;}
 }
 return {x/(2*l),(2*y-x)/l};
}
int main(){cout<<setprecision(numeric_limits<R>::max_digits10);R l,xi,eta,D;while(cin>>l>>xi>>eta>>D){array<array<R,5>,2> a;for(auto& b:a)for(R& x:b)cin>>x;
 for(R seed:{R(1e-4),R(1e-5),R(1e-6)})for(int side=0;side<2;side++){
  auto v=a[side];Z z{v[0]+seed*v[2],v[1]+seed*v[3]};array<Z,4> hist{};hist[2]=z;bool found=false;
  for(int n=1;n<=3000000;n++){
   Z next=map6(z,l,eta,D,side==0); if(!isfinite(next.q)||!isfinite(next.p)||hypot(next.q,next.p)>3)break;
   hist[0]=hist[1];hist[1]=hist[2];hist[2]=next;
   if(n>=3&&z.q*next.q<=0){hist[3]=map6(next,l,eta,D,side==0);R p=0;for(int i=0;i<4;i++){R w=1;for(int j=0;j<4;j++)if(i!=j)w*= -hist[j].q/(hist[i].q-hist[j].q);p+=w*hist[i].p;}R lin=z.p-z.q*(next.p-z.p)/(next.q-z.q);cout<<xi<<' '<<seed<<' '<<side<<' '<<n<<' '<<p<<' '<<lin<<' '<<abs(p-lin)<<'\n';found=true;break;}
   z=next;
  }
  if(!found){cerr<<"no crossing "<<xi<<' '<<side<<' '<<seed<<'\n';return 1;}
 }
}}
