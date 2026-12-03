import sys, pathlib
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parent.parent/'94'))
from standard import *
from precise import polish,mp
import json
Ks=['.804725446277794','.721016128065553','.647356321036747','.584791177298598','.532152919285599','.487794620108218','.450173079046931']
mp.mp.dps=45

def get(q,K,isolated=False):
 vals=[]
 for j in range(2):
  x,l,r=geom(1,q,j)
  if isolated:
   # q even. monotone kink centered q/2 or (q-1)/2 in full coordinates
   h=np.arccosh(1+float(K)/2);u=2/np.pi*np.arctan(np.exp(h*q*(x-.5)))-x
   u=solve(1,q,j,float(K),u)
  else:
   u=None
   for k in np.linspace(0,float(K),201):u=solve(1,q,j,k,u)
  vals.append(polish(1,q,j,mp.mpf(K),u))
 A,B=vals; base=mp.mpf(K)*q/(4*mp.pi**2);return min(A[0],B[0])+base,abs(A[0]-B[0]),max(A[3],B[3]),A[2],B[2]

if __name__=='__main__':
 for m,K in enumerate(Ks,4):
  d={q:get(q,K) for q in [m-1,m,m+1,m+2]} if m>=5 else {q:get(q,K) for q in [m,m+1,m+2]}
  d[100]=get(100,K,True);d[140]=get(140,K,True)
  h=mp.acosh(1+mp.mpf(K)/2); M=(m+mp.sqrt(m*m+4))/2; w=d[140][1];print('class',m,'h',float(h),'KM',float(mp.mpf(K)*M),'h2M',float(h*h*M),'w',mp.nstr(w,16),'isoerr',mp.nstr(abs(d[100][1]-w),5),'prefactor',float(w*mp.exp(mp.pi**2/h)),flush=True)
  for q,v in d.items():print('q',q,*[mp.nstr(z,18) for z in v],flush=True)
  if m>=5:
   stiff=d[m+1][0]+d[m-1][0]-2*d[m][0];eff=2*mp.pi**2*w/stiff; print('effective',m,'stiff',float(stiff),'Keff',float(eff),'ratio',float(eff/mp.mpf(K)),'tailcheck',float((d[m+1][0]-d[140][0])/(d[m][0]-d[140][0])),'exp',float(mp.exp(-h)),flush=True)
