from phase import *
a=np.load(sys.argv[1]);n0=int(np.sqrt(a['c'].shape[1]/2))-1;n=int(sys.argv[2]);R=float(a['R']);sg=int(a['sign']);co=np.zeros((2,n+1,n+1));co[:,:n0+1,:n0+1]=a['c'][0].reshape(2,n0+1,n0+1);p=unpack(co.ravel(),n,R);C=Cycle(p,3,3,sg,n,R);print('CYCLE',n,np.linalg.norm(C.output-vec(p)),C.area,[res(a[0]) for a in C.pairs[:-1]],flush=True)
pts=[points(a,15,.79,.47) for a in C.pairs[:-1]];print('PHASE',list(map(len,pts)),[max(abs(evalpts(a,b)[0])) for a,b in zip(C.pairs,pts)],flush=True)
