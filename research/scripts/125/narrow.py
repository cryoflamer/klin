from check import *
if __name__=='__main__':
    n=int(sys.argv[1]);R=float(sys.argv[2]);A,B=load(sys.argv[3],n,R,True);hold([A,B],sys.argv[4],13,R);comm(A,B)
    for j in range(5):
        try:A,B=step(A,B,4,n,R,(-1)**j,True,True);comm(A,B)
        except Exception as e:print('FAIL',j,repr(e),flush=True);break
