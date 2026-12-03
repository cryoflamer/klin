"""Second directional jet of a type-I generating-function map.

Each callback returns partial derivatives S_(i,j)(x,z). The generating
function along the direction is S + e*D + e**2*E/2 + O(e**3).
The base map's root z must be on the selected regular branch.
"""
import numpy as np
from numpy.polynomial import chebyshev as ch


def cheb_partials(c, R):
    c = np.asarray(c)
    derivatives = {(i,j): ch.chebder(ch.chebder(c,i,axis=0),j,axis=1)/R**(i+j)
                   for i in range(4) for j in range(4-i)}
    return lambda i,j,x,z: ch.chebval2d(x/R,z/R,derivatives[i,j])


def forward_jet(S, D, E, x, z, dx=0., dp=0., ddx=0., ddp=0.):
    """Return (z', q', z'', q'') with p=-S_x, q=S_z."""
    s = lambda i,j: S(i,j,x,z)
    d = lambda i,j: D(i,j,x,z)
    a = lambda i,j: E(i,j,x,z)
    twist = s(1,1)
    if twist == 0:
        raise ValueError('singular twist')
    dz = -(d(1,0)+s(2,0)*dx+dp)/twist
    dq = d(0,1)+twist*dx+s(0,2)*dz
    ddz = -(a(1,0)+2*(d(2,0)*dx+d(1,1)*dz)
            +s(3,0)*dx**2+2*s(2,1)*dx*dz+s(1,2)*dz**2
            +s(2,0)*ddx+ddp)/twist
    ddq = (a(0,1)+2*(d(1,1)*dx+d(0,2)*dz)
           +s(2,1)*dx**2+2*s(1,2)*dx*dz+s(0,3)*dz**2
           +twist*ddx+s(0,2)*ddz)
    return np.array([dz,dq,ddz,ddq])


def commutator_jet(A, B, data):
    """A,B=(S,D,E); data=(a,b,c,d) from phase.both, fixed input.

    Return first and second directional derivatives of AB-BA in the
    order used in phase.py (apply A then B, minus B then A).
    """
    a,b,c,d = data
    u = forward_jet(*A,*a[:2]); v = forward_jet(*B,*b[:2],*u)
    w = forward_jet(*B,*c[:2]); t = forward_jet(*A,*d[:2],*w)
    return v-t
