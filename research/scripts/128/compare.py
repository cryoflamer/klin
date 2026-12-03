import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'125'))
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'126'))
sys.path.insert(0,'/tmp/klin125');sys.path.insert(0,'/tmp/klin126')
from check import *
import project as pr

def diag(A):
 v=A.eval(0.,0.);return (v[3]+2*v[4]+v[5])/(4*v[4])
if __name__=='__main__':
 n=int(sys.argv[1]);R=float(sys.argv[2]);A,B=load(sys.argv[3],n,R,True);mode=sys.argv[4]
 print('RESIDUE',0,diag(A),flush=True)
 for j in range(5):
  try:
   A,B=step(A,B,4,n,R,(-1)**j,True,True);print('RESIDUE',j+1,diag(A),flush=True)
   if mode=='project' and j<4:pr.project(A,B,6,.001);print('POST',j+1,diag(A),flush=True)
  except Exception as e:print('FAIL',j,repr(e),flush=True);break
