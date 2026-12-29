"""Tower impedance from the full shifted rotor state space."""
import numpy as np
from scipy import linalg as la


def polynomial(coeff, s):
    return coeff[0] + s*(coeff[1] + s*coeff[2])


def impedance(rotor, omega):
    triangular, blocks, feed = full_upper(rotor)
    feedback = upper_rows(triangular, blocks)
    return np.stack([feedback(s) + polynomial(feed, s) for s in 1j*omega])


def full_upper(g):
    """Three shifted first-order blocks with physical motion input q, qdot, qddot."""
    hub,nac=g['hub'],g['nac']
    feed=-hub@g['direct']@hub.T
    feed[:2]-=hub@g['control'][:2]@nac.T
    feed[0]+=g['extra']
    feed[2]+=g['mass']
    blocks=[]
    for k0,L,H in zip((-1,0,1),g['L'],g['H']):
        B=g['inputs']@(L@H).conj().T@hub.T
        if k0==0:B[:2]+=g['fixed']@nac.T
        blocks.append((k0*2j*np.pi*abs(g['freq']),hub@L,H@g['output'],np.hstack(B)))
    return g['A'],blocks,feed

def upper_rows(T,blocks):
    S=np.array(-T,order="F")
    poles=np.diag(T).copy()
    def solve(s):
        Z=np.zeros((6,6),complex)
        for shift,L,C,B in blocks:
            np.fill_diagonal(S,s-shift-poles)
            row=la.solve_triangular(S,C.T,trans='T',check_finite=False).T
            Z-=L@polynomial((row@B).reshape(2,3,6).transpose(1,0,2),s)
        return Z
    return solve
