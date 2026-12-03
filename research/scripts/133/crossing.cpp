#define main precise_main
#include "precise.cpp"
#undef main
struct Pair{Q k,x,y,R,S;};
Pair eval(int q,int a,int n,int b,Q k,Q x,Q y){x=solve(x,k,5*q,a);y=solve(y,k,5*n,b);auto r=check(x,k,q,a),s=check(y,k,n,b);if(r.err>parse("1e-23")||s.err>parse("1e-23")||r.sep<parse("1e-10")||s.sep<parse("1e-10")||r.R<parse(".05")||s.R<parse(".05")||r.R>1||s.R>1)throw std::runtime_error("branch");printf("CROSS %d %d",q,n);for(Q z:{k,x,y,r.R,s.R,s.R-r.R,r.err,s.err})out(z);puts("");fflush(stdout);return {k,x,y,r.R,s.R};}
int main(int argc,char**argv){int q=atoi(argv[1]),a=atoi(argv[2]),n=atoi(argv[3]),b=atoi(argv[4]);Q k0=parse(argv[5]),k1=parse(argv[8]);auto l=eval(q,a,n,b,k0,parse(argv[6]),parse(argv[7])),r=eval(q,a,n,b,k1,parse(argv[9]),parse(argv[10]));for(int i=0;i<12;i++){Q f=l.S-l.R,g=r.S-r.R;if(f*g>0)throw std::runtime_error("bracket");Q t=-f/(g-f),k=l.k+t*(r.k-l.k);auto c=eval(q,a,n,b,k,l.x+t*(r.x-l.x),l.y+t*(r.y-l.y));if(fabsq(c.S-c.R)<parse("1e-16"))break;if((c.S-c.R)*f>0)l=c;else r=c;}}
