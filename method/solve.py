"""Reproduce the support and line solve with frozen equivalent damping."""
ORDER=8
import sys
from motion import full_upper, upper_rows
import numpy as np
from scipy import sparse as sp, linalg as la
from time import perf_counter as clock
from pathlib import Path
folder = Path(__file__).resolve().parent
inputs = folder / "inputs"
results_dir = folder / "results"
results_dir.mkdir(exist_ok=True)
d = dict(np.load(inputs / "support.npz"))
g = dict(np.load(inputs / "rotor.npz"))
d["freq"] = g["freq"]
coarse="--coarse" in sys.argv
if coarse:
    mask=np.isclose(np.remainder(d['w']*600/(2*np.pi)+.25,1),.25)|np.any(d['periodic']!=0,axis=1)
    for key in d:
        if d[key].shape[:1]==mask.shape:d[key]=d[key][mask]
    assert len(d['w'])==452
J,P,w=d['J'],d['P'],d['w']
n,m=J.shape[1],len(d['ptr'])-1
k=int(d['wave'])
R=d['dry']+d['water']
F=d['force'].copy()
F[:,:,:k]+=d['wind']
F[:,:,-1]+=d["periodic"]@P
F[:,:,k:]+=J.T@d['line_b']
U=d['line']
a,b,c,h=[d[key] for key in ('bb','bf','fb','ff')]
top=J.T@a@J
up=J.T@b
lo=c@J
def poly(x,s):
    return x[0]+s*(x[1]+s*x[2])
def sparse(x):
    return sp.csc_matrix((x,d['idx'],d['ptr']),shape=(m,m))
def fullrhs(i):
    rhs=np.zeros((m+n,F.shape[-1]),complex)
    rhs[:n]=F[i]
    rhs[n:,k:]=U[i]
    return rhs
def direct():
    """Keep every line coordinate in the sparse dynamic stiffness."""
    blocks=[sp.bmat([[sp.csc_matrix(t),sp.csc_matrix(bi)],[sp.csc_matrix(ci),sparse(hi)]],format='csc') for t,bi,ci,hi in zip(top,up,lo,h)]
    # Use the union sparsity pattern including the complete support block.
    template=sum(abs(z) for z in blocks).tolil()
    template[:n,:n]=1
    template=template.tocsc()
    x=template.indices
    y=np.repeat(np.arange(n+m),np.diff(template.indptr))
    val=[np.asarray(z[x,y]).ravel() for z in blocks]
    mask=(x<n)&(y<n)
    def solve(i,s):
        z=poly(val,s)
        z[mask]+=R[i,x[mask],y[mask]]
        L=sp.csc_matrix((z,x,template.indptr),shape=template.shape)
        return sp.linalg.splu(L).solve(fullrhs(i))[:n]
    return solve
def condensed():
    """Eliminate line nodes for both fairlead motion and wave forcing."""
    x=d['idx']
    y=np.repeat(np.arange(m),np.diff(d['ptr']))
    l,r=max(x-y),max(y-x)
    bands=np.zeros((3,l+r+1,m))
    bands[:,r+x-y,y]=h
    def solve(i,s):
        rhs=np.column_stack((poly(c,s),U[i]))
        X=la.solve_banded((l,r),poly(bands,s),rhs,check_finite=False,overwrite_ab=True)
        Z=R[i]+J.T@(poly(a,s)-poly(b,s)@X[:,:len(J)])@J
        G=F[i].copy()
        G[:,k:]-=poly(up,s)@X[:,len(J):]
        return la.solve(Z,G,check_finite=False)
    return solve
def fitted():
    """Assemble the fitted state model and close the rotor feedback in six coordinates."""
    # Fit only hydrodynamics. Ordinary structural terms are polynomial.
    p=-np.geomspace(.025,10,ORDER)
    s=1j*w[:,None]
    V=np.column_stack((np.ones_like(s),s,s*s,1/(s-p)))
    weight=1/w**2
    X=V*weight[:,None]
    Y=d['water'].reshape(len(w),-1)*weight[:,None]
    coef=la.lstsq(np.vstack((X.real,X.imag)),np.vstack((Y.real,Y.imag)),cond=1e-10)[0].reshape(-1,n,n)
    T,blocks,feed=full_upper(g)
    rotor=upper_rows(T,blocks)
    dry=d['dry']-P.T@d['rotor']@P
    V=V[:,:3]
    structural=la.lstsq(np.vstack((V.real,V.imag)),np.vstack((dry.real,dry.imag)).reshape(-1,n*n))[0].reshape(3,n,n)
    coef[:3]+=structural+P.T@feed.real@P
    N=n+m
    K,C,M=[np.block([[t+g,bi],[ci,sparse(hi).toarray()]]) for t,g,bi,ci,hi in zip(top,coef,up,lo,h)]
    size=2*N+n*len(p)
    A=np.zeros((size,size))
    A[:N,N:2*N]=np.eye(N)
    A[N:2*N,:2*N]=-np.hstack((K,C))
    for j,rate in enumerate(p):
        z=slice(2*N+j*n,2*N+(j+1)*n)
        A[z,z]=rate*np.eye(n)
        A[z,:n]=np.eye(n)
        A[N:N+n,z]=-coef[3+j]
    lu=la.lu_factor(M)
    A[N:2*N]=la.lu_solve(lu,A[N:2*N])
    balanced,(scale,_)=la.matrix_balance(A,permute=False,separate=True)
    W,Q=la.schur(balanced,output='complex')
    L=scale[:n,None]*Q[:n]
    B=la.lu_solve(lu,(Q[N:2*N].conj()/scale[N:2*N,None]),trans=1).T
    coupling=B[:,:n]@P.T
    diag=W.diagonal().copy()
    W=-W
    print('full states',size+3*len(T),'support block',size,flush=True)
    def solve(i,s):
        # Solve the first-order blocks, closing all six feedback channels.
        Z=rotor(s)
        check[i]=Z+poly(feed,s)
        np.fill_diagonal(W,s-diag)
        rhs=B[:,:n]@F[i]
        rhs[:,k:]+=B[:,n:]@U[i]
        G=L@la.solve_triangular(W,np.column_stack((rhs,coupling)),check_finite=False)
        q0,H=G[:,:-6],G[:,-6:]
        return q0-H@la.solve(np.eye(6)+Z@P@H,Z@P@q0)
    return solve


def benchmark(repeats):
    """Time setup and sweep separately and compare complex responses."""
    results = {}
    for method in (direct, condensed, fitted):
        times = []
        for _ in range(repeats):
            start = clock()
            solve = method()
            ready = clock()
            q = np.array([solve(i, 1j * wi) for i, wi in enumerate(w)])
            end = clock()
            times.append([ready-start, end-ready, end-start])

        if method is direct:
            reference = q
        error = la.norm((q-reference).ravel()) / la.norm(reference.ravel())
        if method is condensed and error > 1e-7:
            raise ArithmeticError("Schur complement failed the direct-solve check")
        if method is fitted:
            np.testing.assert_allclose(check, d["rotor"], rtol=1e-6, atol=1e-3)
        name = method.__name__
        results[name] = np.sum(abs(q[:, :, :k+1])**2, axis=2)
        results[name+"_lines"] = q[:, :, -1]
        results[name+"_times"] = times
        print(name, "setup / sweep / total [s]", np.median(times, axis=0),
              "relative response error", error, flush=True)

    # Keep random PSDs separate from the two coherent harmonic amplitudes.
    target = results_dir / ("coarse.npz" if coarse else "comparison.npz")
    np.savez(target, w=w, **results)


check = np.zeros_like(d["rotor"])
if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("--coarse", action="store_true", help="450 continuous bins plus two lines")
    parser.add_argument("--repeat", type=int, default=1)
    args = parser.parse_args()
    if args.repeat < 1:
        parser.error("repeat must be positive")
    benchmark(args.repeat)
