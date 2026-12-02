from mpcritical import *
import numpy as np
def data(x,k,n,w):
 p.k=k;end,J,t,pts=p.iterate(mp.matrix([x,0]),n,True);q=n//5;v=[None]*q
 for j,z in enumerate(pts[::5]):v[(-w*j)%q]=z
 area=mp.fsum(a[0]*b[1]-a[1]*b[0] for a,b in zip(v,v[1:]+v[:1]))/2
 cen=np.mean(np.array(pts[::5],float),axis=0);xy=np.array(pts[::5],float)-cen;th=np.arctan2(xy[:,1],xy[:,0]);wind=np.sum(np.angle(np.exp(1j*(np.roll(th,-1)-th))))/(2*np.pi)
 # raw winding may alias; use checkwind.py for the normalized parent chart.
 sep=min(mp.norm(mp.matrix(z)-mp.matrix([x,0])) for z in pts[1:]);S=mp.fsum(2*(1-mp.cos((a+b)/2))-k*(1-mp.cos(a)) for a,b in zip(t,t[1:]+t[:1]));return area,S/q,wind,sep
if __name__=='__main__':
 for ks,ps in [('1.497',['-.9041787920604547','-.9070622436360486','-.9041830207303652','-.9070655420762214']),('1.49746',['-.904566236935618652091306','-.907821549775111849834977','-.90457098588740816822697','-.907825289052049255086501'])]:
  k=mp.mpf(ks);results=[]
  for n,w,x in zip([275,445,1165,1885],[21,34,89,144],ps):
   r=solve(mp.mpf(x),k,n);a,s,wind,sep=data(r[0],k,n,w);om=-mp.mpf(w)/(n//5);results.append((om,s,a));print(ks,n,'area',mp.nstr(a,16),'mean S',mp.nstr(s,25),'raw wind',wind,'sep',mp.nstr(sep,7),'res',mp.nstr(r[-1],6),flush=True)
  for (o,s,a),(O,S,A) in zip(results,results[1:]):print('secant',mp.nstr((S-s)/(O-o),16),'polygon avg',mp.nstr((a+A)/2,16),flush=True)
