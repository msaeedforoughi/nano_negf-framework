import numpy as np
import matplotlib.pyplot as plt
from .constants import PhysicalConstants as Const
from .physics import get_energies_and_weights
from .poisson import PoissonSolver
from .negf import rgf_density_and_current

class SelfConsistentSolver:
    def __init__(self, N=100, dx=1e-9, m_eff_ratio=0.25, eps_r=11.7, T=300, 
                 Nd=1e24, mu_L=0.1, mu_R=0.0, nE=250):
        self.N = N
        self.dx = dx
        self.m_eff = m_eff_ratio * Const.m0
        
        # Calculate t in eV
        t_J = (Const.hbar**2) / (2 * self.m_eff * (dx**2))
        self.t = t_J / Const.q
        
        self.Nd = Nd
        self.mu_L = mu_L
        self.mu_R = mu_R
        self.nE = nE
        self.T = T
        self.kT_eV = (Const.kB * T) / Const.q
        
        self.x_gauss, self.w_gauss = np.polynomial.legendre.leggauss(nE)
        self.poisson = PoissonSolver(N, dx, eps_r, T, Nd)
        
        self.V = np.linspace(mu_L, mu_R, N)
        self.n = np.zeros(N)

    def run(self, max_iter=800, mix=0.1, tol=1e-4):
        for it in range(max_iter):
            energies, weights = get_energies_and_weights(
                self.V, self.t, self.mu_L, self.mu_R, self.x_gauss, self.w_gauss
            )
            
            self.n, I = rgf_density_and_current(
                self.V, energies, weights, self.N, self.dx, self.t, 
                self.mu_L, self.mu_R, self.kT_eV
            )
            
            V_new = self.poisson.solve(self.n, self.V)
            error = np.max(np.abs(V_new - self.V))
            self.V = mix * V_new + (1 - mix) * self.V
            
            print(f"Iteration {it+1:3d} | Current = {I:e} A | Error = {error:.6f}")
            if error < tol:
                print("\n=> Converged successfully!")
                break
                
    def plot_results(self):
        x_nm = np.arange(self.N) * self.dx * 1e9 

        plt.figure(figsize=(10,4))
        plt.subplot(1,2,1)
        plt.plot(x_nm, self.V, lw=2, color='blue', label="Conduction Band ($V$)")
        plt.axhline(self.mu_L, color='red', linestyle='--', label="$\mu_L$")
        plt.axhline(self.mu_R, color='green', linestyle='--', label="$\mu_R$")
        plt.xlabel("Position (nm)")
        plt.ylabel("Energy (eV)")
        plt.title("Energy Band Diagram")
        plt.legend()
        plt.grid(True)

        plt.subplot(1,2,2)
        plt.plot(x_nm, self.n, lw=2, color='red', label="Electron Density ($n$)")
        plt.axhline(self.Nd, color='black', linestyle='--', label="Doping ($N_d$)")
        plt.yscale('log')
        plt.xlabel("Position (nm)")
        plt.ylabel("Density ($m^{-3}$)")
        plt.title("Carrier Density")
        plt.legend()
        plt.grid(True)

        plt.tight_layout()
        plt.show()
