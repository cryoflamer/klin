from decimal import Decimal as D,getcontext
import subprocess
from scipy.optimize import brentq
from pathlib import Path
getcontext().prec=50
k0=D('1.1813714997082354')
def evaluate(q,s,k):
 a=Path(f'f{q}{s}.log').read_text().split();p,q,kind=map(int,a[:3]);x=D(a[4]);k=D(str(k));slope=D('-1.1098') if s=='p' else D('2.809') if kind==1 else D('1.86');x+=slope*(k-k0);o=subprocess.check_output(['./high',str(p),str(q),str(kind),str(x),str(k),str(k),'1e-8'],text=True);v=o.split();assert v[0]!='FAIL',o;return v,o
for q,r in [(5473,23184)]:
 def fun(k):
  a,_=evaluate(q,'p',k);b,_=evaluate(r,'p',k);f=D(b[5])-D(a[5]);print('CROSS',q,r,k,a[5],b[5],str(f),flush=True);return float(f)
 k=brentq(fun,float(k0),float(k0+D('.000005')),xtol=1e-15);print('ROOT',q,r,format(k,'.16f'),flush=True)
 if r==23184:
  w=[];dr=[];eps=D('1e-9')
  for n in (1292,5473,23184):
   a,ao=evaluate(n,'p',k);b,bo=evaluate(n,'n',k);Path(f'h{n}p.log').write_text(ao);Path(f'h{n}n.log').write_text(bo);print('FINAL',ao.strip(),bo.strip(),sep='\n',flush=True);w.append(abs(D(a[10])-D(b[10])));l,_=evaluate(n,'p',D(str(k))-eps);h,_=evaluate(n,'p',D(str(k))+eps);dr.append((D(h[5])-D(l[5]))/(2*eps));print('GAP',n,w[-1], 'DER',dr[-1],flush=True)
  print('SCALES',w[0]/w[1],w[1]/w[2],dr[1]/dr[0],dr[2]/dr[1],flush=True)
