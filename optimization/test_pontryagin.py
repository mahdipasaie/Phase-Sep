import unittest
import numpy as np
from analysis.hamiltonian import minimum, mobility
from .pontryagin import step, reverse, cfg


class HamiltonianTests(unittest.TestCase):
    def test_minimum(self):
        grid = np.linspace(cfg.T_MIN,cfg.T_MAX,10001)
        for a,b in [(-880,1),(880,-1),(1,0),(-1,0),(0,0)]:
            t = minimum(a,b)
            self.assertLessEqual(mobility(t)*(a+b*t),np.min(mobility(grid)*(a+b*grid))+1e-28)

    def test_adjoint(self):
        rng = np.random.default_rng(42)
        n = 32
        u,p,v = rng.normal(size=(3,n,n))
        u *= .06
        d = (2*n/cfg.L*np.sin(np.pi*np.arange(n)/n))**2
        q = d[:,None]+d[None,:n//2+1]
        def advance(x):
            return step(x,810,.004,q)
        eps = 1e-6
        diff = (advance(u+eps*v)[0]-advance(u-eps*v)[0])/(2*eps)
        adj = reverse(p,u,advance(u)[1])
        np.testing.assert_allclose(np.sum(p*diff),np.sum(adj*v),rtol=1e-7)
