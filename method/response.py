"""Compare the independent benchmark solve with Appendix A and the TD ensemble."""
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "results"


def hann(x):
    return (np.sinc(x) + .5*(np.sinc(x-1) + np.sinc(x+1)))**2


def compare():
    result = np.load(OUT / "comparison.npz")
    check = np.load(ROOT / "inputs/check.npz")
    ref = np.genfromtxt(ROOT.parent / "supplement/appendix-A.csv", delimiter=",", names=True)
    f = ref["frequency_Hz"]
    source = result["w"] / (2*np.pi)
    bins = np.isin(source.round(8), check["f"].round(8))
    np.testing.assert_allclose(source[bins], check["f"])
    np.testing.assert_allclose(source[~bins], check["lines"])

    # Fold the negative frequencies. The 600 s Hann has 1.5-bin noise bandwidth.
    def window(freq):
        return hann(600*(f[:,None]-freq)) + hann(600*(f[:,None]+freq))

    continuous = window(source[bins])/3
    periodic = 200*window(source[~bins])
    fig, axes = plt.subplots(1, 2, figsize=(9, 3.6), layout="constrained")
    for ax, j, label, limits, unit in zip(axes, [4,2], ["Pitch","Heave"],
                                        [(.01,.06),(.06,.20)], ["deg","m"]):
        key = label+"_"
        ax.fill_between(f, ref[key+"TD_min"], ref[key+"TD_max"], color="#d7e2eb", label="TD range")
        ax.plot(f, ref[key+"TD_mean"], color="#af4620", label="TD mean")
        maxima = [ref[key+"TD_max"]]
        for method, style in zip(["direct","condensed","fitted"], ["k-","b--","g:"]):
            psd = result[method][bins]
            amp = result[method+"_lines"][~bins]
            if method != "fitted":
                np.testing.assert_allclose(psd[:,:6], check["psd"], rtol=1e-6, atol=1e-12)
                np.testing.assert_allclose(amp[:,:6], check["amp"], rtol=1e-6, atol=1e-11)
            y = (continuous @ psd[:,j] + periodic @ abs(amp[:,j])**2)
            if j == 4:
                y *= (180/np.pi)**2
            target = ref[key+method]
            err = np.linalg.norm(y-target)/np.linalg.norm(target)
            print(label, method, "relative PSD error against archived method", err)
            if err > 1e-5:
                raise ArithmeticError("Benchmark spectrum differs from archive")
            maxima.append(y)
            ax.plot(f, y, style, label=method.capitalize())
        mask = (f>=limits[0]) & (f<=limits[1])
        ax.set(xlim=limits, ylim=(0,1.12*np.max(np.array(maxima)[:,mask])),
               xlabel="Frequency (Hz)", ylabel=f"{label} PSD ({unit}²/Hz)")
        ax.legend(frameon=False, fontsize=8)
    fig.savefig(OUT / "appendix-A.png", dpi=180)


if __name__ == "__main__":
    compare()
