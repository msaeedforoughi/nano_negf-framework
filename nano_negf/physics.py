import numpy as np

def get_energies_and_weights(V, t, mu_L, mu_R, x, w):
    E_min = min(V[0], V[-1]) - 2*t + 0.001
    E_max = max(mu_L, mu_R) + 0.3
    
    energies = 0.5 * (E_max - E_min) * x + 0.5 * (E_max + E_min)
    weights  = 0.5 * (E_max - E_min) * w
    return energies, weights

def fermi_2d(E, mu, kT, t, dx):
    exponent = (mu - E) / kT
    log_term = np.logaddexp(0, exponent)
    prefactor = kT / (2 * np.pi * t * (dx**2))
    return prefactor * log_term

def self_energy(E, V_lead, t):
    z = E - V_lead
    if abs(z) <= 2*t:
        root = 1j * np.sqrt(4*t*t - z*z)
    else:
        root = np.sqrt(z*z - 4*t*t)
        if z < 0:
            root = -root
    return (z - root) / 2
