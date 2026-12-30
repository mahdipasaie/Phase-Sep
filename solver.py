"""Serial periodic P1 mixed Cahn-Hilliard scheme with lumped mass."""
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu
from mpi4py import MPI
from dolfinx import mesh, fem
import ufl
import config as cfg


def periodic_operators():
    if MPI.COMM_WORLD.size != 1:
        raise RuntimeError("Run with one MPI rank")
    n = cfg.N
    # Unit square coordinates. Restore physical area in the mass matrix.
    domain = mesh.create_unit_square(MPI.COMM_SELF, n, n)
    V = fem.functionspace(domain, ("Lagrange", 1))
    u, v = ufl.TrialFunction(V), ufl.TestFunction(V)
    ij = np.rint(V.tabulate_dof_coordinates()[:, :2] * n).astype(int) % n
    ids = ij[:, 0] + n * ij[:, 1]
    P = sp.csr_matrix((np.ones(ids.size), (np.arange(ids.size), ids)),
                      shape=(ids.size, n*n))

    def assemble(form):
        A = fem.assemble_matrix(fem.form(form))
        return P.T @ A.to_scipy() @ P

    mass = assemble(u*v*ufl.dx)
    stiffness = assemble(ufl.inner(ufl.grad(u), ufl.grad(v))*ufl.dx)
    weights = np.asarray(mass.sum(axis=1)).ravel() * cfg.L**2
    return weights, stiffness, V, ids


class Solver:
    def __init__(self):
        w, K, self.V, self.ids = periodic_operators()
        self.weights = w / w.sum()
        self.lap = sp.diags(1/w) @ K  # negative Laplacian
        z = np.random.default_rng(cfg.SEED).standard_normal(w.size)
        z -= self.weights @ z
        self.c = .5 + cfg.NOISE*z/np.sqrt(self.weights @ (z*z))
        self.last_T = None

    def statistics(self):
        mean = self.weights @ self.c
        return mean, self.weights @ ((self.c - mean)**2)

    def step(self, T):
        if not 0 < cfg.T_MIN <= T <= cfg.T_MAX < cfg.TC:
            raise ValueError("Require 0 < Tmin <= T <= Tmax < Tc")
        c = self.c
        # Treat gradient energy implicitly and stabilize explicit f' with S*delta_c.
        S = cfg.OMEGA
        if T != self.last_T:
            M = cfg.M0*np.exp(-cfg.Q/(cfg.R*T))
            I = sp.eye(c.size)
            # Unknowns are delta_c and mu/OMEGA.
            B = cfg.DT*M*cfg.OMEGA*self.lap
            C = (S*I + cfg.KAPPA*self.lap)/cfg.OMEGA
            self.factor = splu(sp.bmat([[I, B], [-C, I]], format="csc"))
            self.last_T = T
        df = cfg.R*T*np.log(c/(1-c)) + cfg.OMEGA*(1-2*c)
        rhs = (df + cfg.KAPPA*(self.lap @ c))/cfg.OMEGA
        dc = self.factor.solve(np.concatenate((np.zeros_like(c), rhs)))[:c.size]
        if not np.all((0 < c+dc) & (c+dc < 1)):
            raise ArithmeticError("Concentration outside (0,1). Reduce DT.")
        self.c = c + dc
