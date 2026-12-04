import numpy as np
from spectral import F,I,embedding
from refine import cycle,R
from cycle import unpack
from scipy.optimize import root
np.set_printoptions(precision=16)
a=np.load('spectrum.npz',allow_pickle=False);v=a['c'];n=int(np.sqrt(len(v)/2))-1;s,t=cycle(v,n,int(a['sign']));A,B=s.pair;D=unpack(a['eigenvectors'][:,0].real,n,R);E0,E1=embedding(s),embedding(t)
def P(z):
 y,L=E1(z);w,M=E0(y);return w,M@L
sol=root(lambda z:P(z)[0]-z,[-.32532261,.30978561],jac=lambda z:P(z)[1]-np.eye(2),tol=1e-12);z=sol.x;w,M=P(z);print('P',z,w,M,np.linalg.eigvals(M),flush=True)
def inv(A,z):
 w,J=F(A,I@z);return I@w,I@J@I
def Jmap(z):
 w,L=F(B,I@z);y,N=F(A,w);return y,N@L@I
def h(A,D,z):
 w,L=inv(A,z);v=D.eval(w[0],z[0]);return -v[0],-(v[1]*L[0]+np.array([v[2],0]))
def chi(z):
 x,L=inv(A,z);y,N=inv(B,z);a,da=h(A,D[0],z);b,db=h(B,D[1],z);aa,daa=h(A,D[0],y);bb,dbb=h(B,D[1],x);return a+bb-aa-b,da+L.T@dbb-N.T@daa-db
try:
 j,J=Jmap(z);print('J',j,'error',j-z,'matrix',J,'commute defect',np.linalg.norm(M@J-J@M),flush=True)
except ValueError as e:print('J OUTSIDE',e,flush=True)
try:
 c,g=chi(z);print('CHI',c,g,'multiplier',np.dot(g,M.T@g)/(np.dot(g,g)*np.linalg.det(M)),'defect',np.linalg.norm(M.T@g/np.linalg.det(M)-a['eigenvalues'][0].real*g)/np.linalg.norm(g),flush=True)
except ValueError as e:print('CHI OUTSIDE',e,flush=True)
