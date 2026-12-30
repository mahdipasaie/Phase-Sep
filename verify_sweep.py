"""Compare the fast implementation with the assembled solver at identical dt."""
from sweep import simulate, out, p
from solver import Solver
import csv

with (out/'verification.csv').open('w',newline='') as f:
    w = csv.writer(f)
    w.writerow(['T_K','dt_ns','FEniCSx_us','FFT_us','difference_us'])
    for T in (700,815):
        s = Solver()
        v = s.statistics()[1]
        for i in range(p.STEPS):
            s.step(T)
            old,v = v,s.statistics()[1]
            if v>=p.TARGET:
                break
        else:
            raise RuntimeError('No crossing')
        hit = (i+(p.TARGET-old)/(v-old))*p.DT*1e6
        fast = simulate(T,p.N,1,p.DT)[-1]
        w.writerow([T,p.DT*1e9,hit,fast,abs(hit-fast)])
        assert abs(hit-fast)<1e-7
