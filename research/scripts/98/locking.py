import numpy as np
from scipy.optimize import brentq
from scipy.integrate import solve_ivp
import scipy
m,D,g,beta=1.7,.23,.04,.08
print('versions',np.__version__,scipy.__version__)
print('single: K I P/K bare phase-lock value')
for K in [1.,2.,4.,8.]:
 for I in [.2,1.,3.]:
  P=m*(D*K*K+beta*I-g/np.sqrt(2*I))/K
  Q=P+K*I
  f=lambda j:D*K*K+beta*j-g/np.sqrt(2*j)-K*(Q-K*j)/m
  root=brentq(f,1e-8,I+10,xtol=1e-13)
  assert abs(root-I)<1e-11
  print(K,I,P/K,m*D)
print('beat: Kc S detuning P/Kc mean phase ratio energy ratio')
for Kc in [1.,2.,4.,8.]:
 for S in [.2,1.,3.]:
  d=.1; Kp=Kc+d; Km=Kc-d; dk=2*d; dw=D*(Kp*Kp-Km*Km); Pstar=m*dw/dk; Q=Pstar+Kc*S
  def H(J,psi):return (Q-Kc*S-dk*J)**2/(2*m)+D*(Kp*Kp+Km*Km)*S/2+dw*J-2*g*np.sqrt(S*S/4-J*J)*np.cos(psi)
  def rhs(t,z):
   J,psi=z; a=np.sqrt(S*S/4-J*J);P=Q-Kc*S-dk*J
   return [-2*g*a*np.sin(psi),-dk*P/m+dw+2*g*J/a*np.cos(psi)]
  assert np.linalg.norm(rhs(0,[0,0]))<1e-12
  # fixed point is elliptic; nearby trajectories remain in locking island, no attraction
  freq=np.sqrt((dk*dk/m+4*g/S)*g*S); t=np.linspace(0,40*2*np.pi/freq,4001)
  z=solve_ivp(rhs,[0,t[-1]],[.03*S,.1],t_eval=t,method='DOP853',rtol=2e-11,atol=2e-13).y
  J,psi=z;P=Q-Kc*S-dk*J; a=np.sqrt(S*S/4-J*J); energy=H(J,psi); mean_phase=D*(Kc*Kc+d*d)-g*S/(2*a)*np.cos(psi)
  print(Kc,S,'h',Pstar/Kc,'E/w',(Pstar**2/(2*m))/(D*(Kc*Kc+d*d)-g),'period',2*np.pi/freq,'Jrange',min(J),max(J),'psimax',max(abs(psi)),'hrange',min(P/Kc),max(P/Kc),'hmean',np.trapezoid(P/Kc,t)/(t[-1]-t[0]),'Herror',max(abs(energy-energy[0])))
print('off-symmetry sector: Q-Qstar, Jstar, h')
for Kc in [1.,4.]:
 S=1.;d=.1;dk=2*d;dw=2*D*Kc*dk;Pstar=m*dw/dk;Qstar=Pstar+Kc*S
 for dq in [-.5,-.1,0.,.1,.5]:
  Q=Qstar+dq
  F=lambda J: -dk*(Q-Kc*S-dk*J)/m+dw+2*g*J/np.sqrt(S*S/4-J*J)
  J=brentq(F,-S/2+1e-12,S/2-1e-12,xtol=1e-14);P=Q-Kc*S-dk*J
  print(Kc,dq,J,P/Kc)
print('fixed sector energy sweep (one fixed Hamiltonian, Q, S and Kc)')
Kc=2.;d=.1;dk=2*d;dw=2*D*Kc*dk;S=1.;Pstar=m*dw/dk;Q=Pstar+Kc*S
freq=np.sqrt((dk*dk/m+4*g/S)*g*S)
def H(J,psi):return (Q-Kc*S-dk*J)**2/(2*m)+D*(Kc*Kc+d*d)*S+dw*J-2*g*np.sqrt(S*S/4-J*J)*np.cos(psi)
def rhs(t,z):
 J,psi=z;a=np.sqrt(S*S/4-J*J);return [-2*g*a*np.sin(psi),-dk*(Q-Kc*S-dk*J)/m+dw+2*g*J/a*np.cos(psi)]
for angle in [.05,.2,.5,1.,1.5,2.]:
 def crossing(t,z):return z[0]
 crossing.direction=1;crossing.terminal=False
 sol=solve_ivp(rhs,[0,10*2*np.pi/freq],[0.,angle],events=crossing,dense_output=True,method='DOP853',rtol=2e-11,atol=2e-13)
 assert len(sol.t_events[0])>=2
 a,b=sol.t_events[0][:2];t=np.linspace(a,b,4001);J,psi=sol.sol(t);P=Q-Kc*S-dk*J;energy=H(J,psi)
 print(angle,'energy excess',H(0,angle)-H(0,0),'h range',min(P/Kc),max(P/Kc),'period',b-a,'mean',np.trapezoid(P/Kc,t)/(b-a),'max H err',max(abs(energy-energy[0])))
