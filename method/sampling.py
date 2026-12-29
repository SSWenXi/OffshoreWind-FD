"""Longitudinal rotating and fixed measurements, Eqs. (28)–(32) and (B.14)."""
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parent
OUTPUT = ROOT / "results"


def angular_spectrum(f, r1, r2, n, speed=16., intensity=.04, length=340.2):
    """Fourier coefficients of the spatial cross-spectrum on two circles."""
    beta = np.arange(512) * (2*np.pi/512)
    distance = np.sqrt((r1-r2)**2 + 4*r1*r2*np.sin(beta/2)**2)
    f = np.asarray(f)
    velocity_psd = 4*(speed*intensity)**2*length/speed / (1+6*abs(f)*length/speed)**(5/3)
    decay = 12*np.hypot(f/speed, .12/length)
    coherence = np.exp(-decay[..., None]*distance)
    return velocity_psd * np.mean(coherence*np.cos(np.asarray(n)[..., None]*beta), axis=-1)


def rotating(f, r1, r2, phase=0., spin=0.11774964902197106):
    """Spin in Hz. Phase is the initial azimuth difference in radians."""
    n = np.arange(-48, 49)
    modes = angular_spectrum(f[:, None] - n*spin, r1, r2, n)
    return modes @ np.exp(1j*n*phase)


def mixed(f, radius, tower_radius, phase, k):
    return np.exp(-1j*k*phase)*angular_spectrum(f, radius, tower_radius, -k)


def sampling():
    OUTPUT.mkdir(exist_ok=True)
    ref = np.load(ROOT / "inputs/sampling.npz")
    f = ref["f"]
    fd = np.array([rotating(f, 60, 60), rotating(f, 60, 80),
                   *[mixed(f, 60, 65, np.pi/2, k) for k in (0, 1, -1)]])
    print("Maximum absolute errors", np.max(abs(fd-ref["fd"]), axis=1))
    np.testing.assert_allclose(fd, ref["fd"], rtol=1e-7, atol=1e-10)

    # The controller sees the same wind samples as the blade elements.
    rr = np.array([[fd[0], fd[1]], [fd[1].conj(), rotating(f, 80, 80)]]).transpose(2,0,1)
    weights = np.array([.5, .5])
    cross = rr @ weights
    average = (cross @ weights).real
    assert np.min(np.linalg.eigvalsh(rr)) >= -1e-10
    np.savetxt(OUTPUT / "averaging.csv", np.c_[f, average, cross.real, cross.imag],
               delimiter=",", header="Hz,mean_PSD,Re_1,Re_2,Im_1,Im_2", comments="")

    import matplotlib.pyplot as plt
    td = ref["td"].mean(axis=0)
    fig, axes = plt.subplots(2, 2, figsize=(10, 6), layout="constrained")
    for j, label in enumerate(["Auto-spectrum", "Blade–blade co-spectrum",
                               "Blade–tower co-spectrum", "Blade–tower quadrature"]):
        ax = axes.flat[j]
        for i in ([3,4] if j==3 else [j]):
            y, z = (fd[i].imag, td[i].imag) if j==3 else (fd[i].real, td[i].real)
            suffix = {3:" +1",4:" −1"}.get(i,"")
            color = "#155480" if i!=4 else "#a94b22"
            ax.plot(f, y, color=color, label="Theory"+suffix)
            ax.plot(f, z, "o", ms=3, mfc="none", color=color, label="TD"+suffix)
        ax.set(xlabel="Frequency (Hz)", ylabel=label+"  [(m/s)²/Hz]")
        if j==0: ax.set_yscale("log")
        if j==2: ax.set_yscale("symlog", linthresh=.01)
        ax.legend(frameon=False, fontsize=8)
    fig.savefig(OUTPUT / "sampling.png", dpi=180)


if __name__ == "__main__":
    sampling()
