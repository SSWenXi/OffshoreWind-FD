"""Teaching case for Sections 4–5. Two translations, one fairlead, SI units."""
import numpy as np

# Coordinate 0 is a floater and coordinate 1 is a submerged line node.
M = np.diag([1.5e7, 2.e5])
K = np.array([[8.e5,-3.e5],[-3.e5,5.e5]])
C = np.diag([1.8e5, 2.e4])
drag = np.array([7.e5, 8.e4])


def poles(damping):
    state = np.block([[np.zeros((2,2)), np.eye(2)],
                      [-np.linalg.solve(M,K), -np.linalg.solve(M,damping)]])
    return np.linalg.eigvals(state)


def response(f, damping):
    """Columns 0 and 1 are independent wind and wave spectral factors."""
    s = 2j*np.pi*f[:,None,None]
    impedance = K + s*damping + s*s*M
    water = np.zeros((len(f),2,2),complex)
    water[:,0,1] = 2.5*np.exp(-((f-.11)/.04)**2)
    water[:,1,1] = .6*np.exp(-.5j)*water[:,0,1]
    load = np.zeros_like(water)
    load[:,0,0] = 8e5/(1+50*f)
    load[:,0,1] = 2e5j*water[:,0,1]
    load += (damping-C) @ water

    # Condense the internal coordinate, including its direct wave input.
    ratio = impedance[:,0,1]/impedance[:,1,1]
    reduced = impedance[:,0,0] - ratio*impedance[:,1,0]
    q = np.empty_like(load)
    q[:,0] = (load[:,0]-ratio[:,None]*load[:,1])/reduced[:,None]
    q[:,1] = (load[:,1]-impedance[:,1,0,None]*q[:,0])/impedance[:,1,1,None]
    relative = water - s*q
    covariance = np.trapezoid((relative @ relative.conj().transpose(0,2,1)).real, f, axis=0)
    return q, covariance, impedance, load


def iterate(tol=1e-7):
    f = np.arange(1201)/1200
    damping = C.copy()
    if poles(damping).real.max() >= 0:
        raise ValueError("Unstable reference model")
    for step in range(1,101):
        q, covariance, impedance, load = response(f, damping)
        target = C + np.diag(drag*np.sqrt(8/np.pi*covariance.diagonal()))
        residual = np.max(abs(target.diagonal()/damping.diagonal()-1))
        if residual < tol:
            break
        damping = (damping+target)/2
    else:
        raise RuntimeError("Drag iteration did not converge")
    np.testing.assert_allclose(q, np.linalg.solve(impedance,load), rtol=1e-9, atol=1e-12)
    # Recover the spring force only at convergence.
    force = -K[0,1]*(q[:,0]-q[:,1])
    rms = np.sqrt(np.trapezoid(np.sum(abs(force)**2,axis=1), f))
    final = poles(damping)
    if final.real.max() >= 0:
        raise ValueError("Non-decaying final mode")
    print("Iterations, residual, spring force RMS [N]", step, residual, rms)
    for p in final[final.imag>0]:
        print("Damped frequency [Hz], damping ratio", p.imag/(2*np.pi), -p.real/abs(p))


if __name__ == "__main__":
    iterate()
