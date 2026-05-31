import numpy as np
from .constants import PhysicalConstants as Const
from .physics import self_energy, fermi_2d

def rgf_density_and_current(V, energies, weights, N, dx, t, mu_L, mu_R, kT_eV):
    nE = len(energies)
    n = np.zeros(N)
    current = 0.0

    for i in range(nE):
        E = energies[i]
        w = weights[i]
        Ec = E + 1e-4j 

        Sig_L = self_energy(E, V[0], t)
        Sig_R = self_energy(E, V[-1], t)

        Gam_L = np.real(1j * (Sig_L - np.conj(Sig_L)))
        Gam_R = np.real(1j * (Sig_R - np.conj(Sig_R)))

        gL = np.zeros(N, dtype=complex)
        gL[0] = 1.0 / (Ec - V[0] - Sig_L)
        for k in range(1, N):
            gL[k] = 1.0 / (Ec - V[k] - t*t*gL[k-1])

        gR = np.zeros(N, dtype=complex)
        gR[-1] = 1.0 / (Ec - V[-1] - Sig_R)
        for k in range(N-2, -1, -1):
            gR[k] = 1.0 / (Ec - V[k] - t*t*gR[k+1])

        G_diag = np.zeros(N, dtype=complex)
        for k in range(N):
            left_effect  = t*t * gL[k-1] if k > 0 else Sig_L
            right_effect = t*t * gR[k+1] if k < N-1 else Sig_R
            G_diag[k] = 1.0 / (Ec - V[k] - left_effect - right_effect)

        G_col0 = np.zeros(N, dtype=complex)
        G_col0[0] = G_diag[0]
        for k in range(1, N):
            G_col0[k] = G_col0[k-1] * t * gR[k] 

        G_colN = np.zeros(N, dtype=complex)
        G_colN[-1] = G_diag[-1]
        for k in range(N-2, -1, -1):
            G_colN[k] = G_colN[k+1] * t * gL[k]

        fL = fermi_2d(E, mu_L, kT_eV, t, dx)
        fR = fermi_2d(E, mu_R, kT_eV, t, dx)

        Gn_ii = (np.abs(G_col0)**2) * Gam_L * fL + (np.abs(G_colN)**2) * Gam_R * fR
        n += np.real(Gn_ii) * (w / (2 * np.pi))

        G_1N = G_col0[-1] 
        T_E = Gam_L * Gam_R * np.abs(G_1N)**2
        current += T_E * (fL - fR) * w 

    n_3D = (2.0 * n) / dx
    I = (Const.q**2 / (np.pi * Const.hbar)) * current * dx * dx

    return n_3D, I
