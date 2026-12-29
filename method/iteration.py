"""22 MW Appendix A. Coupled wind and wave response with iterated Morison drag."""
from pathlib import Path
import numpy as np
from scipy.linalg import solve_banded
from inflow import wind_input
from motion import impedance

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "results"


def drag_matrix(covariance, rotation, coefficient):
    """Zero mean current. Axis 0 is axial, axes 1 and 2 share transverse speed."""
    local = rotation @ covariance @ rotation.transpose(0,2,1)
    slope = np.zeros_like(local)
    slope[:,0,0] = np.sqrt(8/np.pi * local[:,0,0].clip(min=0))
    # Average the Jacobian of |v|v on a Gaussian ellipse. Integrate radius exactly.
    eig, axes = np.linalg.eigh(local[:,1:,1:])
    theta = np.arange(256)*2*np.pi/256
    circle = np.stack([np.cos(theta), np.sin(theta)])
    v = (axes * np.sqrt(eig.clip(min=0))[:,None,:]) @ circle
    speed = np.linalg.norm(v, axis=1)
    unit = np.divide(v, speed[:,None], out=np.zeros_like(v), where=speed[:,None]>0)
    gradient = speed.sum(axis=1)[:,None,None]*np.eye(2) + v @ unit.transpose(0,2,1)
    slope[:,1:,1:] = np.sqrt(np.pi/2)*gradient/len(theta)
    return rotation.transpose(0,2,1) @ (coefficient[:,:,None]*slope) @ rotation


def line_blocks(data, drag):
    """Insert node drag in the fairlead and internal velocity blocks only."""
    boundary = data["boundary"]
    free = data["free"]
    # Every moving node in this case has all three translations.
    np.testing.assert_array_equal(free.reshape(-1,3), free[::3,None]+np.arange(3))
    bb = data["bb"].copy()
    for j, node in enumerate(boundary[::3]//3):
        span = slice(3*j, 3*j+3)
        bb[1,span,span] += drag[node]
    rows = data["idx"]
    cols = np.repeat(np.arange(len(free)), np.diff(data["ptr"]))
    lower = max(2, int(max(rows-cols)))
    upper = max(2, int(max(cols-rows)))
    band = np.zeros((3,1+lower+upper,len(free)))
    band[:,upper+rows-cols,cols] = data["ff"]
    for j in range(3):
        for k in range(3):
            band[1,upper+j-k,k::3] += drag[free[::3]//3,j,k]
    return (lower, upper), band, bb


def add_variance(target, relative, scale):
    weighted = relative*scale
    target += (weighted @ weighted.conj().transpose(0,2,1)).real


def sweep(data, fixed, wind, member_cov, line_cov):
    """Solve one full grid. Recover local velocities for the next drag update."""
    members = drag_matrix(member_cov, data["member_R"],
                          data["member_c"]*data["member_wet"][:,None])
    lines = drag_matrix(line_cov, data["line_R"], data["line_c"])
    member_map = data["member_map"]
    gain = member_map.reshape(-1,16).T @ (members @ member_map).reshape(-1,16)
    water = data["member_water"]
    drag_force = (members @ water[...,None]).reshape(len(water),-1) @ member_map.reshape(-1,16)
    wave = data["wave"] + drag_force

    # The wave and the point motion share one complex excitation column.
    line_water = data["line_water"]
    local = lines + 1j*data["w"][:,None,None,None]*data["line_mass"]
    wave_line = (local @ line_water[...,None]).reshape(len(wave),-1)
    bandwidth, bands, bb = line_blocks(data, lines)
    J, bound, free = data["J"], data["boundary"], data["free"]
    nwind = wind.shape[-1]
    rhs = np.empty((16,nwind+2),complex)
    node = np.zeros((lines.shape[0]*3,nwind+2),complex)
    q = np.empty((len(wave),16,nwind+2),complex)
    variances = [np.zeros((16,16)),np.zeros_like(members),np.zeros_like(lines)]

    for i, s in enumerate(1j*data["w"]):
        def dynamic(block):
            return block[0]+s*(block[1]+s*block[2])

        # Eliminate free nodes once for nine boundary directions and one wave.
        applied = np.column_stack((-dynamic(data["fb"]),wave_line[i,free]))
        response = solve_banded(bandwidth,dynamic(bands),applied,check_finite=False,
                                overwrite_ab=True,overwrite_b=True)
        motion, direct = response[:,:9], response[:,9]
        coupling = dynamic(data["bf"])
        mooring = dynamic(bb) + coupling @ motion
        stiffness = fixed[i] + s*gain + J.T @ mooring @ J
        rhs[:,:nwind] = wind[i]
        rhs[:,-2] = wave[i] + J.T @ (wave_line[i,bound]-coupling @ direct)
        rhs[:,-1] = data["P"].T @ data["periodic"][i]
        q[i] = np.linalg.solve(stiffness,rhs)

        # Eqs. (42)–(45). Random columns integrate with df. Lines use peak amplitudes.
        weight = np.full(nwind+2,np.sqrt(data["df"][i]))
        weight[-1] = np.sqrt(.5)
        velocity = s*q[i]
        scaled = velocity*weight
        variances[0] += (scaled @ scaled.conj().T).real
        relative = -(member_map @ velocity)
        relative[:,:,-2] += water[i]
        add_variance(variances[1],relative,weight)
        node[bound] = J @ velocity
        node[free] = motion @ node[bound]
        node[free,-2] += s*direct
        relative = -node.reshape(-1,3,nwind+2)
        relative[:,:,-2] += line_water[i]
        add_variance(variances[2],relative,weight)
    platform = np.sum(abs(q[:,:6,:-1])**2,axis=-1)
    return q, (*variances,platform)


def change(a,b):
    return np.linalg.norm(a-b)/max(np.linalg.norm(a),np.linalg.norm(b),1e-30)


def iterate(data, rotor_z, wind):
    fixed = data["structure"] + data["P"].T @ rotor_z @ data["P"] + data["water"]
    member = np.zeros_like(data["member_R"])
    line = np.zeros_like(data["line_R"])
    history = []
    for step in range(101):
        q, current = sweep(data, fixed, wind, member, line)
        if step == 0:
            initial = current[-1]
        else:
            errors = [change(a,b) for a,b in zip(previous,current)]
            history.append([step,*errors])
            print("Update",step,"max relative change",max(errors),flush=True)
            if max(errors) <= .01:
                return q, initial, history
        previous = current
        member = .65*member + .35*current[1]
        line = .65*line + .35*current[2]
    raise RuntimeError("No convergence after 100 updates")


def relative_columns(actual, reference):
    return np.linalg.norm(actual-reference, axis=0)/np.linalg.norm(reference, axis=0)


def report(data, q, initial, history, tower_spectrum):
    """Apply the same spectral window as the TD reference after convergence."""
    import matplotlib.pyplot as plt
    from response import hann

    names = ["Surge", "Sway", "Heave", "Roll", "Pitch", "Yaw"]
    random = data["df"] > 0
    f = data["w"]/(2*np.pi)
    wind = np.sum(abs(q[random,:6,:-2])**2, axis=2)
    wave = abs(q[random,:6,-2])**2
    lines = q[~random,:6,-1]
    np.savetxt(OUT/"iteration.csv", history, delimiter=",", comments="",
               header="update,body,members,lines,platform")
    np.savez_compressed(OUT/"coupled.npz", f=f[random], wind=wind, wave=wave,
                        line_hz=f[~random], amplitudes=lines,
                        initial_continuous=initial[random], tower_psd=tower_spectrum[random])

    # Reference values enter only after all coupled sweeps have finished.
    check = np.load(ROOT/"inputs/check.npz")
    np.testing.assert_allclose(f[random], check["f"])
    np.testing.assert_allclose(f[~random], check["lines"])
    error = relative_columns(wind+wave, check["psd"])
    line_error = relative_columns(lines, check["amp"])
    print("Relative continuous PSD errors", error)
    print("Relative harmonic amplitude errors", line_error)
    if not np.all(np.r_[error,line_error] < 1e-6):
        raise ArithmeticError("The converged platform response differs from Appendix A")

    reference = np.genfromtxt(ROOT.parent/"supplement/appendix-A.csv", names=True, delimiter=",")
    freq = reference["frequency_Hz"]
    kernel = hann(600*(freq[:,None]-f)) + hann(600*(freq[:,None]+f))
    observed = kernel[:,random] @ (wind+wave)/3 + 200*kernel[:,~random] @ abs(lines)**2
    observed[:,3:] *= (180/np.pi)**2
    np.savetxt(OUT/"platform.csv", np.column_stack([freq,observed]), delimiter=",",
               header="frequency_Hz,"+",".join(names), comments="")

    fig, axes = plt.subplots(2,2, figsize=(10,6), layout="constrained")
    for j, ax, bounds, unit in [(4,axes[0,0],(.01,.06),"deg"),(2,axes[0,1],(.06,.20),"m")]:
        prefix = names[j]+"_"
        reference_psd = reference[prefix+"condensed"]
        ratio = change(observed[:,j], reference_psd)
        print(names[j], "windowed PSD relative difference", ratio)
        if not ratio < 1e-6:
            raise ArithmeticError("Windowed spectrum differs from the reference")
        ix = (freq >= bounds[0]) & (freq <= bounds[1])
        ax.fill_between(freq[ix], reference[prefix+"TD_min"][ix],
                        reference[prefix+"TD_max"][ix], color="#d7e2eb",label="TD range")
        ax.plot(freq[ix],reference[prefix+"TD_mean"][ix], color="#af4620",label="TD mean")
        ax.plot(freq[ix],observed[ix,j],"--",color="#114d7a",label="Iterated FD")
        ax.set(xlim=bounds,ylim=(0,None),xlabel="Frequency (Hz)",ylabel=f"{names[j]} PSD ({unit}²/Hz)")
    ax = axes[1,0]
    ix = random & (f <= .06)
    ax.semilogy(f[ix],initial[ix,4]*(180/np.pi)**2,color="#a64b25",label="Initial")
    ax.semilogy(f[ix],(wind+wave)[ix[random],4]*(180/np.pi)**2,color="#114d7a",label="Converged")
    ax.set(xlabel="Frequency (Hz)",ylabel="Continuous pitch PSD (deg²/Hz)")
    ax = axes[1,1]
    values = np.asarray(history)
    for j, label in enumerate(["Body","Members","Lines","Platform"]):
        ax.semilogy(values[:,0], values[:,1+j], label=label)
    ax.axhline(.01, ls=":", color="k")
    ax.set(xlabel="Damping update", ylabel="Relative change")
    for ax in axes.flat:
        ax.legend(frameon=False, fontsize=8)
    fig.savefig(OUT/"iteration.png",dpi=180)


def main():
    OUT.mkdir(exist_ok=True)
    data = dict(np.load(ROOT/"inputs/case22.npz"))
    rotor = dict(np.load(ROOT/"inputs/rotor.npz"))
    print("Computing the joint wind excitation", flush=True)
    wind, tower_spectrum = wind_input(data, rotor)
    print("Computing the tower-top motion impedance", flush=True)
    rotor_z = impedance(rotor, data["w"])
    q, initial, history = iterate(data, rotor_z, wind)
    report(data, q, initial, history, tower_spectrum)


if __name__ == "__main__":
    main()
