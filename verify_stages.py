"""Independent check using the original FEniCSx time update."""
from two_stage import folder,p,np
from solver import Solver

r = np.loadtxt(folder/'comparison.csv',delimiter=',',skiprows=1,ndmin=2)[0]
p.DT = .5e-9
for first,last,switch in [(r[3],r[3],0),tuple(r[5:8])]:
    s = Solver()
    v = s.statistics()[1]
    for i in range(6000):
        s.step(first if i*p.DT*1e6 < switch else last)
        old,v = v,s.statistics()[1]
        if v >= p.TARGET:
            print(first,last,(i+(p.TARGET-old)/(v-old))*p.DT*1e6,flush=True)
            break
    else:
        raise RuntimeError('No crossing')
