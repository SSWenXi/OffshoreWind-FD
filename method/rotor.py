"""One frequency of Eq. (25) and Eq. (35) using the 22 MW rotor export."""
from pathlib import Path
import numpy as np
from scipy.linalg import solve_triangular


def gain(rotor, frequency, order, left, right):
    """Map the 177 inputs at f-k*fr to six fixed-frame loads at f."""
    shift = 2j*np.pi*(frequency-order*abs(rotor["freq"]))
    system = -rotor["A"]
    ii = np.diag_indices(len(system))
    system[ii] += shift
    # Only two output rows survive each projection. Use ordinary transpose here.
    rows = solve_triangular(system, (right @ rotor["C"]).T, trans="T").T
    return left @ (rows @ rotor["B"] + right @ rotor["D"])


def load_spectrum(rotor, frequency, wind_factor):
    """wind_factor(nu) returns L with S_RR(nu) = L @ L.conj().T."""
    spectrum = np.zeros((6,6), complex)
    for k, left, right in zip(rotor["orders"], rotor["left"], rotor["right"]):
        transfer = gain(rotor, frequency, k, left, right)
        factor = transfer @ wind_factor(frequency-k*abs(rotor["freq"]))
        spectrum += factor @ factor.conj().T
    return spectrum


if __name__ == "__main__":
    rotor = dict(np.load(Path(__file__).resolve().parent / "inputs/rotor.npz"))
    assert not np.any(np.tril(rotor["A"], -1))
    # Test a spatially uniform random field, with equal phases at all stations.
    # This is a test input, not the preassembled design wind in support.npz.
    def coherent(f):
        wind_psd = 4*1.6**2*340.2/16 / (1+6*abs(f)*340.2/16)**(5/3)
        return np.full((rotor["B"].shape[1],1), np.sqrt(wind_psd))

    loads = load_spectrum(rotor, .1, coherent)
    np.testing.assert_allclose(loads, loads.conj().T, atol=1e-7)
    assert np.linalg.eigvalsh(loads).min() >= -1e-12*np.linalg.norm(loads)
    print("Coherent test input at 0.1 Hz. Load PSDs in SI units per Hz")
    print(loads.diagonal().real)
