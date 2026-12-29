"""Appendix A. From longitudinal wind coherence to generalized force spectra."""
import numpy as np
from scipy.linalg import solve_triangular

# The design grid uses 96 azimuth samples and orders -12 through 12.
ORDERS = np.arange(-12, 13)


def kaimal(f):
    return 4 * 1.6**2 * 340.2 / 16 / (1 + 6 * abs(f) * 340.2 / 16)**(5/3)


def decay(f):
    return 12 * np.hypot(f/16, .12/340.2)


def frequencies_table(radius, other, rates, modes):
    """Radial Fourier integrals of coherence. Factor out the initial azimuth."""
    theta = np.pi * np.arange(49) / 48
    separation = np.abs(radius[:, None, None] - other[None, :, None]*np.exp(1j*theta))
    cosine = np.cos(theta[:, None] * modes) / 48
    cosine[[0, -1]] *= .5
    return np.stack([(np.exp(-a*separation) @ cosine).transpose(2,0,1) for a in rates])


def interpolate(table, rates, f, order):
    rate = decay(f)
    j = np.clip(np.searchsorted(rates, rate)-1, 0, len(rates)-2)
    t = (rate-rates[j])/(rates[j+1]-rates[j])
    first = table[j, abs(order)]
    second = table[j+1, abs(order)]
    return kaimal(f)[...,None,None] * (first + t[...,None,None]*(second-first))


def geometry(data, name):
    yz = (data[name]-data["center"])[:,1:]
    return np.linalg.norm(yz, axis=1), np.arctan2(yz[:,1], yz[:,0])


def joint_wind(data, rotor):
    """Compute S_FF, S_FT and S_TT before projecting to support coordinates."""
    f = data["w"]/(2*np.pi)
    spin = float(rotor["freq"])
    k = rotor["orders"]
    radii, phi = geometry(data, "rotor_pos")
    tower, angle = geometry(data, "tower")
    # One spanwise grid for three identical blades, with distinct azimuths.
    radius = radii.reshape(3,-1)[0].round(10)
    np.testing.assert_allclose(radii, np.tile(radius,3), atol=1e-8)
    rates = decay(0)*2**(np.arange(1+int(np.ceil(8*np.log2(decay(f.max()+13*spin)/decay(0)))))/8)
    rr = frequencies_table(radius, radius, rates, np.arange(13))
    rt = frequencies_table(radius, tower, rates, np.arange(2))
    phase = np.exp(1j*ORDERS[:,None]*phi)
    mixed = np.exp(-1j*k[:,None,None]*(phi[:,None]-angle))
    tower_distance = np.abs(np.subtract.outer(tower*np.exp(1j*angle), tower*np.exp(1j*angle)))
    # Project each shifted response on two output rows before back substitution.
    base = -rotor["A"]
    diagonal = np.diag_indices(len(base))
    output = rotor["H"] @ rotor["C"]
    direct = rotor["H"] @ rotor["D"]
    project = rotor["hub"] @ rotor["L"]
    joint = np.empty((len(f), 6+len(tower), 6+len(tower)),complex)
    for i, freq in enumerate(f):
        force = np.zeros((6,6),complex)
        cross = np.zeros((6,len(tower)),complex)
        for j, shift in enumerate(k):
            nu = freq - shift*spin
            base[diagonal] = 2j*np.pi*nu - rotor["A"].diagonal()
            rows = solve_triangular(base, output[j].T, trans="T", check_finite=False).T
            gain = project[j] @ (rows @ rotor["B"] + direct[j])
            # Sum the blade phases at each radius before applying the radial kernel.
            radial = interpolate(rr, rates, nu-ORDERS*spin, ORDERS)
            modal = (gain*phase[:,None,:]).reshape(len(ORDERS),6,3,-1).sum(axis=2)
            force += (modal @ radial @ modal.conj().transpose(0,2,1)).sum(axis=0)
            pair = interpolate(rt, rates, freq, shift)
            cross += gain @ (mixed[j]*np.tile(pair,(3,1)))
        fixed = kaimal(freq)*np.exp(-decay(freq)*tower_distance)
        joint[i] = np.block([[force,cross],[cross.conj().T,fixed]])
    return joint


def wind_input(data, rotor):
    """Factor the generalized load covariance. Factor columns need not match a QR basis."""
    joint = joint_wind(data, rotor)
    projection = np.column_stack((data["P"].T, data["tower_map"][:,:,0]))
    spectrum = projection @ joint @ projection.T
    scale = np.sqrt(np.maximum(spectrum.diagonal(axis1=1,axis2=2).real, 1e-30))
    correlation = spectrum/scale[:,:,None]/scale[:,None,:]
    values, vectors = np.linalg.eigh((correlation+correlation.conj().transpose(0,2,1))/2)
    if values.min() < -1e-7:
        raise ValueError("Non-positive wind covariance")
    return scale[:,:,None] * vectors * np.sqrt(values.clip(min=0))[:,None,:], joint[:,:6,:6]
