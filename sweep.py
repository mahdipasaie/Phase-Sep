"""Constant-temperature sweep on the periodic mass-lumped P1 grid."""
from pathlib import Path
import csv
import numpy as np
from scipy.fft import rfft2, irfft2
from scipy.signal import resample
import config as p

out = Path(__file__).resolve().parent / 'results' / 'sweep'
out.mkdir(parents=True, exist_ok=True)
z = np.random.default_rng(p.SEED).standard_normal((p.N,p.N))
initial = .5 + p.NOISE*(z-z.mean())/z.std()


def simulate(T, n, level, fixed=None):
    c = initial.copy() if n == p.N else resample(resample(initial,n,axis=0),n,axis=1)
    # Eigenvalues of the periodic negative Laplacian on this triangular grid.
    d = (2*n/p.L*np.sin(np.pi*np.arange(n)/n))**2
    q = d[:,None]+d[None,:n//2+1]
    M = p.M0*np.exp(-p.Q/(p.R*T))
    a = 2*p.OMEGA-4*p.R*T
    dt = fixed or .04/level/(M*a/(2*p.KAPPA)*(p.OMEGA+a/2))
    b = dt*M*q/(1+dt*M*q*(p.OMEGA+p.KAPPA*q))
    # Stable evaluation of 1-b*kappa*q at high wave numbers.
    linear = (1+dt*M*q*p.OMEGA)/(1+dt*M*q*(p.OMEGA+p.KAPPA*q))
    v = c.var()
    for i in range(100000):
        df = p.R*T*np.log(c/(1-c))+p.OMEGA*(1-2*c)
        c = irfft2(linear*rfft2(c)-b*rfft2(df),s=c.shape)
        if not (0<c.min() and c.max()<1):
            raise ArithmeticError(T)
        prev,v = v, np.mean((c-.5)**2)
        if v >= p.TARGET:
            assert abs(c.mean()-.5)<1e-10
            return [T,n,level,dt*1e9,i+1,(i+1)*dt*1e6,
                    (i+(p.TARGET-prev)/(v-prev))*dt*1e6]
    raise RuntimeError(f'No crossing at {T} K')


def scan():
    with (out/'sweep.csv').open('w',newline='') as f:
        w = csv.writer(f)
        w.writerow('T_K N refinement dt_ns steps sampled_us interpolated_us'.split())
        def batch(temps,n,level):
            rows = [simulate(t,n,level) for t in temps]
            w.writerows(rows)
            f.flush()
            best = min(rows,key=lambda r:r[-1])
            print('Best',best,flush=True)
            return best[0]
        center = batch(range(500,901,20),64,1)
        center = batch(range(center-20,center+21,4),64,2)
        center = batch(range(center-6,center+7),64,4)
        batch(range(center-3,center+4),64,8)
        batch(range(center-8,center+9,2),96,4)


if __name__ == '__main__':
    scan()
