"""Run after validate.py."""
from pathlib import Path
import numpy as np
from matplotlib.figure import Figure
import config as p

out = Path(__file__).resolve().parent / 'results' / 'validation'
fig = Figure(figsize=(10,7),layout='constrained')
(a,b),(c,d) = fig.subplots(2,2)
fig.suptitle('Spinodal decomposition at 700 K',fontsize=16)
colors = ['#294b82','#008478','#be5521']
for n,col in zip((64,96,128),colors):
    t,m,v,e = np.loadtxt(out/f'n{n}_2.5ns.csv',delimiter=',',skiprows=1).T
    a.semilogy(t,v,color=col,label=f'N = {n}')
    b.plot(t,e,color=col)
a.axhline(p.TARGET,color='gray',ls=':')
a.legend(frameon=False)
a.set(title='Concentration variance',xlabel='Time (µs)',ylabel='Variance')
b.set(title='Mean free energy',xlabel='Time (µs)',ylabel='J/mol')
r = np.loadtxt(out/'convergence.csv',delimiter=',',skiprows=1)
c.plot(r[:3,1],r[:3,3],'o-',color=colors[0])
c.set(title='Time refinement at N = 64',xlabel='Time step (ns)',ylabel='Target time (µs)')
d.plot(r[1:,0][[0,2,3]],r[[1,3,4],3],'o-',color=colors[1])
d.set(title='Mesh refinement at Δt = 2.5 ns',xlabel='Subdivisions per side',ylabel='Target time (µs)',xticks=[64,96,128])
for ax in (a,b,c,d):
    ax.spines[['right','top']].set_visible(False)
    ax.grid(axis='y',alpha=.2)
fig.savefig(out/'validation.png',dpi=160)
