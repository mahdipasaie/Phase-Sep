"""Constant-temperature numerical checks. Run as a separate serial process."""
from pathlib import Path
import csv
import numpy as np
from scipy.signal import resample
from solver import Solver
import config as p

T = 700.
out = Path(__file__).resolve().parent / 'results' / 'validation'
out.mkdir(parents=True, exist_ok=True)


def energy(s):
    c = s.c
    f = p.R*T*(c*np.log(c)+(1-c)*np.log1p(-c))+p.OMEGA*c*(1-c)
    return s.weights @ (f + .5*p.KAPPA*c*(s.lap @ c))


def run(n, ns, initial):
    p.N, p.DT = n, ns*1e-9
    s = Solver()
    if n != 64:
        # Sample a single periodic trigonometric interpolant without renormalizing.
        s.c = resample(resample(initial, n, axis=0), n, axis=1).ravel()
    else:
        s.c = initial.ravel().copy()
    history = []
    for i in range(int(15e-6/p.DT)+1):
        mean, v = s.statistics()
        history.append((i*ns/1000, mean, v, energy(s)))
        if v >= p.TARGET:
            break
        s.step(T)
    else:
        raise RuntimeError("Target missed within 15 microseconds")
    t, m, v, e = np.array(history).T
    np.savetxt(out/f'n{n}_{ns:g}ns.csv', history, delimiter=',',
               header='time_us,mean,variance,energy_J_per_mol', comments='')
    hit = np.interp(p.TARGET, v[-2:], t[-2:])
    row = [n, ns, t[-1], hit, max(abs(m-.5)), e[0], e[-1], max(np.diff(e))]
    print(row, flush=True)
    return row


def modes(n):
    p.N, p.DT = n, 2.5e-9
    s = Solver()
    M = p.M0*np.exp(-p.Q/(p.R*T))
    for j in (4, 7, 12):
        wave = np.tile(np.cos(2*np.pi*j*np.arange(n)/n), n)
        s.c = .5 + 1e-6*wave
        def amplitude():
            return wave @ (s.c-.5)
        a = amplitude()
        for _ in range(80):
            s.step(T)
        measured = np.log(amplitude()/a)/(80*p.DT)
        k = 2*np.pi*j/p.L
        def rate(q):
            return M*q*(2*p.OMEGA-4*p.R*T-p.KAPPA*q)
        exact = rate(k*k)
        q = (2*n/p.L*np.sin(np.pi*j/n))**2
        discrete = np.log1p(p.DT*rate(q)/(1+p.DT*M*q*(p.OMEGA+p.KAPPA*q)))/p.DT
        yield [n,j,exact,measured,100*abs(measured/exact-1),discrete,abs(measured/discrete-1)]


def save(name, header, rows):
    with (out/name).open('w',newline='') as f:
        w = csv.writer(f)
        w.writerow(header.split())
        w.writerows(rows)


if __name__ == '__main__':
    p.N = 64
    initial = Solver().c.reshape(64,64)
    cases = [(64,5),(64,2.5),(64,1.25),(96,2.5),(128,2.5)]
    save('convergence.csv','N dt_ns first_us interpolated_us mass_drift initial_Jmol final_Jmol max_delta_Jmol',
         (run(n,dt,initial) for n,dt in cases))
    save('modes.csv','N cycles continuum_per_s measured_per_s error_pct discrete_per_s discrete_rel_error',
         (row for n in (64,128) for row in modes(n)))
