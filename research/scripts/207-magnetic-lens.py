import numpy as np
from math import atan2, acos, pi, sqrt
J = np.array([[0., -1.], [1., 0.]])
def rot(a):
    return np.array([[np.cos(a), -np.sin(a)], [np.sin(a), np.cos(a)]])
def delta(r, R, rho):
    return acos((r*r+R*R-rho*rho)/(2*R*r))
def step(u, R, D, rho):
    w = np.array([D, 0.])-u
    return rot(-2*delta(np.linalg.norm(w), R, rho))@w

def hits(C, O, R, rho):
    d = C-O
    r = np.linalg.norm(d)
    if not abs(R-rho) < r < R+rho:
        return []
    a = (r*r+R*R-rho*rho)/(2*r)
    n = d/r
    b = sqrt(R*R-a*a)
    return [O+a*n+b*J@n, O+a*n-b*J@n]

def physical(u, R, D, rho):
    Os = [np.array([0., 0.]), np.array([D, 0.])]
    C = u
    candidates = []
    for P in hits(C, Os[0], R, rho):
        v = J@(P-C)/rho
        if v@(P-Os[0]) < 0 and np.linalg.norm(P-Os[1]) < R:
            candidates.append(P)
    assert len(candidates) == 1, (u, candidates)
    P = candidates[0]
    a0 = atan2(*(P-C)[::-1])
    choices = []
    for i, O in enumerate(Os):
        for Q in hits(C, O, R, rho):
            a = (atan2(*(Q-C)[::-1])-a0)%(2*pi)
            if min(a, 2*pi-a) < 1e-9:
                continue
            v = J@(Q-C)/rho
            if v@(Q-O) > 0 and np.linalg.norm(Q-Os[1-i]) <= R+1e-12:
                choices.append((a, i, Q, v))
    a, i, Q, v = min(choices, key=lambda z:z[0])
    assert i == 1, (u, choices)
    n = (Q-Os[i])/R
    vo = v-2*(v@n)*n
    Co = Q+rho*J@vo
    return Os[1]-Co, a

for D in [.4, 1., 1.6]:
    R = 1.
    l = R-D/2
    for rho in [l*1.1, l*2, l*5, 10.]:
        h = sqrt(rho*rho-l*l)
        u0 = np.array([D/2, -h])
        assert np.max(np.abs(step(u0, R, D, rho)-u0)) < 1e-12
        eps = 1e-5
        M = np.column_stack([(step(u0+eps*e, R, D, rho)-step(u0-eps*e, R, D, rho))/(2*eps) for e in np.eye(2)])
        err = 0.
        min_a = 10.
        n = 0
        for x in np.linspace(-.005, .005, 7):
            for y in np.linspace(-.005, .005, 7):
                u = u0+np.array([x, y])*min(l, h, D)
                for _ in range(2):
                    v, a = physical(u, R, D, rho)
                    pred = step(u, R, D, rho)
                    err = max(err, np.max(np.abs(v-pred)))
                    min_a = min(min_a, a)
                    n += 1
                    u = pred
        print(f'D={D:.1f} rho={rho:.3f} n={n} error={err:.3g} trace={np.trace(M):.9f} det={np.linalg.det(M):.9f} minangle={min_a:.6g}')
