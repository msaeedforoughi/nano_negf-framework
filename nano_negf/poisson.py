import numpy as np
from .constants import PhysicalConstants as Const

class PoissonSolver:
    def __init__(self, N, dx, eps_r, T, Nd):
        self.N = N
        self.dx = dx
        self.eps = Const.eps0 * eps_r
        self.T = T
        self.Nd = Nd

    def build_matrix_and_rhs(self, alpha, n_current, V_old):
        A = np.zeros((self.N, self.N))
        b = np.zeros(self.N)
        dx2 = self.dx**2
        
        for i in range(1, self.N-1):
            A[i, i-1] = 1/dx2
            A[i, i]   = -2/dx2 - alpha[i]  
            A[i, i+1] = 1/dx2
            
            rho = Const.q * (self.Nd - n_current[i])
            b[i] = rho / self.eps - alpha[i] * V_old[i]
            
        return A, b

    def apply_neumann_bc(self, A, b, alpha, n_current, V_old):
        dx2 = self.dx**2
        A[0, 0] = -1/dx2 - alpha[0]/2
        A[0, 1] = 1/dx2
        b[0]    = (Const.q*(self.Nd - n_current[0])/self.eps)/2 - (alpha[0]/2)*V_old[0]

        A[-1, -1] = -1/dx2 - alpha[-1]/2
        A[-1, -2] = 1/dx2
        b[-1]     = (Const.q*(self.Nd - n_current[-1])/self.eps)/2 - (alpha[-1]/2)*V_old[-1]
        
        return A, b

    def solve(self, n_current, V_old):
        n_safe = np.clip(n_current, 1e10, 1e26)
        alpha = (Const.q * Const.q * n_safe) / (self.eps * Const.kB * self.T) 
        
        A, b = self.build_matrix_and_rhs(alpha, n_current, V_old)
        A, b = self.apply_neumann_bc(A, b, alpha, n_current, V_old)
        
        V_new = np.linalg.solve(A, b)
        return np.clip(V_new, V_old - 0.05, V_old + 0.05)
