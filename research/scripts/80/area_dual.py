from curve import *
def avg_action(z,k):
 val=np.zeros(len(z));zz=z.copy()
 for j in range(5):
  t=np.arcsin(zz[:,0])+zz[:,1];new=np.array([step(v,k,1)[0] for v in zz]);tt=np.arcsin(new[:,0])+new[:,1];val+=2*(1-np.cos((t+tt)/2))-k*(1-np.cos(t));zz=new
 return np.mean(val)
if __name__=='__main__':
 for k,path in [(1.497,'curve0.npy'),(1.4974,'curve_1.4974.npy')]:
  z=np.load(output/path);print('base',k,diag(z,k),avg_action(z,k),flush=True)
  for h in [.0002,.0001,.00005,.000025]:
   zz1,l1,e1,j1=fit(z,k,omega+h);zz2,l2,e2,j2=fit(z,k,omega-h);D1=diag(zz1,k,omega+h);D2=diag(zz2,k,omega-h);s1=avg_action(zz1,k);s2=avg_action(zz2,k);print(h,(s1-s2)/(2*h),'rel error',((s1-s2)/(2*h))/diag(z,k)[1]-1,'offgrid',D1[0],D2[0],'counter',l1,l2,flush=True)
