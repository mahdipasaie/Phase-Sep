from continuous import solve, np, p, dest, model, csv
from matplotlib.figure import Figure

rows = np.loadtxt(dest.parent/'two_stage'/'comparison.csv',delimiter=',',skiprows=1)
profiles = [np.loadtxt(dest/f'profile_{k}.csv',delimiter=',',skiprows=1) for k in (5,10,20)]
with (dest/'comparison.csv').open('w',newline='') as f:
    writer = csv.writer(f)
    writer.writerow('seed N dt_ns constant_us two_stage_us linear5_us linear10_us linear20_us saving_vs_constant_pct'.split())
    for seed,n,h,T,base,T1,T2,ts,staged,_ in rows:
        seed,n = int(seed),int(n)
        z = np.random.default_rng(seed).standard_normal((64,64))
        field = .5+p.NOISE*(z-z.mean())/z.std()
        dt = h/1000
        np.testing.assert_allclose(solve([T,T],dt,n,field),base,atol=1e-10,rtol=0)
        times = [solve(profile[:,1],dt,n,field) for profile in profiles]
        row = [seed,n,h,base,staged,*times,100*(1-times[-1]/base)]
        print(row,flush=True)
        writer.writerow(row)
fig = Figure(figsize=(8,4),layout='constrained')
ax = fig.subplots()
ax.axhline(rows[2,3],color='#606675',ls=':',label='Constant')
ax.step([0,rows[2,7],rows[2,8]],rows[2,[5,6,6]],where='post',color='#bd5c24',label='Two stages')
for profile,color in zip(profiles,['#91b8ce','#4889ab','#004959']):
    ax.plot(*profile.T,'o-',ms=3,color=color,label=f'{len(profile)} points')
ax.set(xlabel='Time (µs)',ylabel='Temperature (K)',title='Temperature schedules for the 50:50 alloy',xlim=(0,2.38))
ax.spines[['top','right']].set_visible(False)
ax.legend(frameon=False,loc='lower left')
fig.savefig(dest/'profiles.png',dpi=160)
