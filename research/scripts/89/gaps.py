import mpmath as mp
import json,sys
mp.mp.dps=42
# n, p, symmetry kind, two seeds at k=1.49746 from Research 80
CASES={275:(21,0,'-.904566236935618652091306','-.907830764736965749985893'),445:(34,0,'-.907821549775111849834977','-.904571989790735807795953'),720:(55,1,'1.508756721938388961376312','-.9045703083217199442008272'),1165:(89,0,'-.904570985887408168226970','-.907824718498728530238234'),1885:(144,0,'-.907825289052049255086501','-.904570657645118175168277'),3050:(233,1,'1.50875466878987410555785','-.9045707575112085160005113')}
CASES[4935]=(377,0,"-.9045707575112085160005113","-.907825289052049255086501")
CASES[7985]=(610,0,"-.907825289052049255086501","-.9045707575112085160005113")
def initial(x,k,kind):
 if kind==2:return x,mp.mpf(0),mp.mpf(1),mp.mpf(0)
 p=k*mp.sin(x)/2; a=k*mp.cos(x)/2;return p,x-mp.asin(p),a,1-a/mp.sqrt(1-p*p)
def shoot(x,k,n,kind,full=False):
 p,y,a,b=initial(x,k,kind);p0,y0=p,y; e=mp.sin(x)/2 if kind==1 else mp.mpf(0); f=-e/mp.sqrt(1-p*p);A,B,C,D=map(mp.mpf,[1,0,0,1]);ts=[];pts=[]
 for j in range(n if full else n//2):
  X=mp.asin(p);t=X+y;u=k*mp.sin(t)-p;v=k*mp.cos(t);r=1/mp.sqrt(1-p*p);s=1/mp.sqrt(1-u*u);aa=v*r-1;bb=v;cc=s*aa-r;dd=s*bb-1
  if full:
   A,B,C,D=aa*A+bb*C,aa*B+bb*D,cc*A+dd*C,cc*B+dd*D;ts.append(t);pts.append((p,y))
  else:
   a,b=aa*a+bb*b,cc*a+dd*b
   e,f=aa*e+bb*f+mp.sin(t),cc*e+dd*f+s*mp.sin(t)
  p,y=u,mp.asin(u)-t
 if full:
  S=mp.fsum(2*(1-mp.cos((t+t1)/2))-k*(1-mp.cos(t)) for t,t1 in zip(ts,ts[1:]+ts[:1]));dS=-mp.fsum(1-mp.cos(t) for t in ts);err=mp.sqrt((p-p0)**2+(y-y0)**2);sep=min(mp.sqrt((q-p0)**2+(z-y0)**2) for q,z in pts[1:]);return S,dS,(2-A-D)/4,err,sep
 if n%2==0 and kind==2:return y,b,f
 t=mp.asin(p)+y;v=k*mp.cos(t)/2;return p-k*mp.sin(t)/2,(1-v/mp.sqrt(1-p*p))*a-v*b,(1-v/mp.sqrt(1-p*p))*e-v*f-mp.sin(t)/2

def solve(x,k,n,kind):
 for j in range(22):
  g,d,dk=shoot(x,k,n,kind)
  if abs(g)<mp.mpf('1e-31'):break
  dx=g/d
  if abs(dx)>mp.mpf('.00005'):raise ValueError('large step '+str(dx))
  x-=dx
 else:raise ValueError('iterations')
 s=shoot(x,k,n,kind,True)
 if s[3]>mp.mpf('1e-25') or s[4]<mp.mpf('1e-9'):raise ValueError('closure or period '+str(s[3:]))
 return x,s,-dk/d

def run(n,ks):
 _,even,a,b=CASES[n];kold=mp.mpf('1.49746');xs=[mp.mpf(a),mp.mpf(b)];slopes=[mp.mpf('0'),mp.mpf('0')];kinds=[1,2] if even else [2,2]
 for kstr in ks:
  k=mp.mpf(kstr);dk=k-kold
  try:rs=[solve(x+dk*v,k,n,kind) for x,v,kind in zip(xs,slopes,kinds)]
  except Exception as e:print('FAIL',n,kstr,str(e),flush=True);break
  slopes=[r[2] for r in rs]
  xs=[r[0] for r in rs];kold=k
  a,b=[r[1] for r in rs];gap=a[0]-b[0];der=a[1]-b[1];record={'n':n,'k':kstr,'gap':mp.nstr(abs(gap),20),'dgap':mp.nstr(mp.sign(gap)*der,20),'R':[mp.nstr(a[2],15),mp.nstr(b[2],15)],'err':mp.nstr(max(a[3],b[3]),5),'sep':mp.nstr(min(a[4],b[4]),7),'roots':[mp.nstr(x,32) for x in xs]};print(json.dumps(record),flush=True)
if __name__=='__main__':run(int(sys.argv[1]),sys.argv[2:] or ['1.49746','1.497465','1.49747','1.497475','1.49748','1.497485','1.49749','1.497495','1.4975'])
