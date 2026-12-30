from sweep import out, np, p
from matplotlib.figure import Figure
r = np.loadtxt(out/'sweep.csv',delimiter=',',skiprows=1)
fig = Figure(figsize=(11,4.8),layout='constrained')
a,b = fig.subplots(1,2)
fig.suptitle('Constant-temperature phase separation   |   50:50 alloy',fontsize=16)
x = r[r[:,2]==1]
a.semilogy(x[:,0],x[:,-1],'o-',color='#176677',ms=4)
a.set(title='Screening sweep · 20 K spacing',ylabel='Time to variance 0.01 (µs, log scale)',xlabel='Temperature (K)')
for n,l,color in [(64,4,'#176677'),(96,4,'#ac531f'),(64,8,'#5546a1')]:
    x = r[(r[:,1]==n)&(r[:,2]==l)]
    b.plot(x[:,0],x[:,-1],'o-',label=f'N = {n}, refinement {l}',color=color,ms=4)
b.set(title='Refinement near the minimum',xlabel='Temperature (K)',ylabel='Time to variance 0.01 (µs)')
b.axvline(815,color='gray',ls=':',lw=1)
b.legend(frameon=False,fontsize=9,loc='lower center',bbox_to_anchor=(.5,-.38),ncol=2)
for ax in (a,b):
    ax.grid(axis='y',alpha=.22)
    ax.spines[['top','right']].set_visible(False)
fig.savefig(out/'sweep.png',dpi=160)
print((np.sqrt(p.Q**2+8*p.R*p.Q*p.TC)-p.Q)/(4*p.R))
