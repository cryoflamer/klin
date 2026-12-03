import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'83'))
from local import DATA,barrier,np,shapely
from shapely.affinity import translate

def run(m):
 records=[]
 for args in DATA:
  k,d,e,c,*_=barrier(*args,m=m)
  d=translate(d,xoff=c[0]+.9,yoff=c[1]);e=translate(e,xoff=c[0]+.9,yoff=c[1]);o=e.difference(d);i=d.difference(e)
  records.append((d.area,args[0],o,i))
 records.sort(key=lambda x:x[0]);A=np.array([r[0] for r in records]);S=np.diff(np.r_[0,A]);f=np.array([r[2].area for r in records]);g=np.array([r[3].area for r in records]);print('areas',A,'shell',S,'out',f,'in',g,flush=True)
 for a in range(4):
  for b in range(a+1,4):print('overlap',records[a][1],records[b][1],records[a][2].intersection(records[b][2]).area,records[a][3].intersection(records[b][3]).area,flush=True)
 # conditional ideal nearest-neighbor mixing model: symmetric flux by averaging the geometric in/out.
 f=(f+g)/2
 C=np.zeros((4,4))
 for j in range(3):C[j,j+1]=C[j+1,j]=f[j]
 for j in range(4):C[j,j]=S[j]-C[j].sum()-(f[-1] if j==3 else 0)
 Q=C/S[:,None]; B=(np.diag(S)-C)/np.sqrt(S[:,None]*S[None,:]); ev=np.linalg.eigvalsh(B);T=np.array([sum(A[j:]/f[j:]) for j in range(4)]); print('Q',Q,'gap eigenvalues',ev,'times',T,'series',1/sum(1/f),'single outer S/flux',A[-1]/f[-1],flush=True)
 print('weights resistance',(1/f)/sum(1/f),'weighted residence time',S@T/A[-1], 'equivalent action series',1/sum(1/f)/(2*np.pi),'equivalent action time',A[0]/T[0]/(2*np.pi),flush=True)
 for js in [[0,3],[0,1,3],[0,1,2,3]]:
  a=A[js]; ff=f[js];print('subset',js,'series',1/sum(1/ff),'mean inner exit',sum(a/ff),'equivalent area',a[0]/sum(a/ff),flush=True)
if __name__=='__main__':run(int(sys.argv[1]))
