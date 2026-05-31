from nano_negf import SelfConsistentSolver


sim = SelfConsistentSolver(
    N=100,
    dx=1e-9,
    m_eff_ratio=0.25,
    mu_L=0.1,
    mu_R=0.0,
    Nd=1e24
)


sim.run(max_iter=800, mix=0.05, tol=1e-4)


sim.plot_results()
