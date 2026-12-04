# 206. Alternating holographic maps of unequal-radius lenses and crescents

2026-12-04. PROVEN local coordinate identity for regular alternating circular branches near the central axial orbit. NUMERICAL independent physical first-hit audit. Extends 01, 181, 182, 185–186, 205. No global conjugacy, no single T_AB representation of the entire two-hit return, no priority claim. Overview draft not changed pending author discussion.

## Derivation

Use physical unit-speed oriented lines, v=(cos theta,sin theta), n=Jv, y=-n dot r. Centers c_i on horizontal axis, with c_2=-c_1. First collision on left boundary (incoming theta=pi+x), second on right boundary (incoming theta=x), local angular deviation x. Lens: c_1=D/2,c_2=-D/2, eta_1=eta_2=+1. Crescent (disk 1 minus disk 2): c_1=-D/2,c_2=D/2, eta_1=+1,eta_2=-1. Assume strictly intersecting circles, positive central flight, regular axial alternating orbit; each radius R_i>0. The formula does not cover self-returns or corners.

Set G(x)=c_1 sin x. The centered kick-drift-kick formula from 01/181 is b=y+G(x), X=x-2 eta_i asin(b/R_i), Y=b+G(X). This follows because the kick at the incoming central angle is G and at the outgoing angle is -G. The constant half-turn is removed on the next angular chart. The physical form is dx wedge dy.

On each incoming section let p_phys=G(x)-y, q_phys=x. Then dp_phys wedge dq_phys=dx wedge dy, and the centered step is p_phys,new=p_phys-2G(q_phys), q_phys,new=q_phys+2 eta_i asin(p_phys,new/R_i). Now multiply both coordinates by (-1)^j on the j-th section (j=0,1 mod 2). Because G and arcsin are odd, the step in these alternating canonical charts is exactly

p'=A(q)-p, q'=B_i(p')-q,
A(q)=2c_1 sin q, B_i(p)=2 eta_i asin(p/R_i).

Thus the physical two-hit return in the original section is T_(A,B2) T_(A,B1). For equal-radius lens the two maps coincide; dividing p and D by R recovers 03/205 (constant normalization of physical form). For unequal lens and crescent the two maps generally differ. This is stronger than merely a factorization into general involutions: each one-hit *transition between canonical section charts* is a T_AB. It does NOT show that the full return is a single T_AB, or that self-returns share this form. The 181 caveat about simultaneously reducing the two involutions of the full return to one T_AB remains valid.

## Independent physical audit

Executed deterministic float64 test below in the current container. For each geometry 49 starting states, two collisions each. Reconstruct actual outgoing point on previous circle, solve all candidate ray-circle intersections, choose smallest positive admissible distance, apply vector reflection, and compare transformed state to the analytic map.

Results (geometry, number of collisions, max component discrepancy, min flight):
- unequal lens: 98, 7.320533068622126e-16, 1.0988823211197722
- unequal crescent: 98, 8.049116928532385e-16, 1.0990909336288193
- equal crescent: 98, 7.355227538141662e-16, 0.8989026628873285

Not an interval-certified domain or comprehensive test. Local exactness follows from regularity and the analytic coordinate change, not from the numerical checks. Reproduce with Python and NumPy (no random seed):

```python
import numpy as np
for label,cs,rs,etas in [('lens',(.55,-.55),(1.2,1.0),(1,1)),('crescent',(-.45,.45),(1.2,1.0),(1,-1)),('crescent equal',(-.45,.45),(1.,1.),(1,-1))]:
 D=abs(cs[1]-cs[0]); a=2*cs[0]; err=0; ncheck=0; minflight=1e9
 for p in np.linspace(-.025,.025,7):
  for q in np.linspace(-.025,.025,7):
   pp,qq=p,q
   for i in range(2):
    sign=(-1)**i; x=sign*qq; pp_phys=sign*pp; theta=(np.pi if i==0 else 0)+x
    v=np.array([np.cos(theta),np.sin(theta)]); n=np.array([-v[1],v[0]])
    G=a/2*np.sin(x); y=G-pp_phys; impact=-y
    C=np.array([cs[i],0]); Cp=np.array([cs[1-i],0]); bprev=impact-n@Cp
    start=Cp+bprev*n-etas[1-i]*np.sqrt(rs[1-i]**2-bprev**2)*v
    hits=[]
    for j in range(2):
     Cj=np.array([cs[j],0]); bj=n@(start-Cj); rad=rs[j]**2-bj*bj
     if rad<0: continue
     for root in [-1,1]:
      l=(Cj-start)@v+root*np.sqrt(rad); r=start+l*v
      if l<=1e-10: continue
      other=np.linalg.norm(r-np.array([cs[1-j],0]))
      valid=other<=rs[1-j]+1e-10 if label=='lens' else (other>=rs[1]+-1e-10 if j==0 else other<=rs[0]+1e-10)
      if valid: hits.append((l,j,r))
    l,j,r=min(hits,key=lambda z:z[0]); assert j==i,(label,i,p,q,hits)
    nr=(r-C)/rs[i]; vo=v-2*(v@nr)*nr
    xo=np.arctan2(vo[1],vo[0])-(0 if i==0 else np.pi); xo=(xo+np.pi)%(2*np.pi)-np.pi
    no=np.array([-vo[1],vo[0]]); yo=-no@r
    actual=np.array([-sign*(G*0 + a/2*np.sin(xo)-yo),-sign*xo]); predp=a*np.sin(qq)-pp; predq=2*etas[i]*np.arcsin(predp/rs[i])-qq
    err=max(err,np.max(np.abs(actual-[predp,predq]))); minflight=min(minflight,l); ncheck+=1; pp,qq=predp,predq
 print(label,ncheck,err,minflight)
```

## Overview implication

Retain one-function table; after T_AB introduce a second example table of circular A,B_i, distinguish alternating transitions from the complete two-hit return. The fixed semicircle synthesis theorem 34 directly applies to each T_AB separately; a single autonomous fixed-boundary realization of the alternating composition is not established by that theorem. The multi-step class may motivate broader holographic definitions, but CHB terminology awaits author approval. No new large research task needed for overview.
