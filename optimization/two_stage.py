"""Two-stage search. Times in microseconds, temperatures in kelvin."""
import csv
from functools import lru_cache
from scipy.optimize import minimize, minimize_scalar
from sweep import np, p, initial, resample, rfft2, irfft2, out

folder = out.parent / 'two_stage'
folder.mkdir(exist_ok=True)


def model(n, dt, field):
    u0 = resample(resample(field,n,axis=0),n,axis=1)-.5
    d = (2*n/p.L*np.sin(np.pi*np.arange(n)/n))**2
    q = d[:,None]+d[None,:n//2+1]

    @lru_cache(32)
    def coeff(T,h):
        m = -p.M0*np.exp(-p.Q/(p.R*T))*q*h*1e-6
        z = m*(4*p.R*T-2*p.OMEGA+p.KAPPA*q)
        b = np.expm1(z)
        phi = np.divide(b,z,out=np.ones_like(z),where=z!=0)
        psi = np.divide(phi-1,z,out=np.full_like(z,.5),where=z!=0)
        return 1+b,m*p.R*T*phi,m*p.R*T*psi

    def nonlinear(u):
        return rfft2(2*np.arctanh(2*u)-4*u)

    def hit(x):
        T1,T2,ts = x
        u = u0
        U,F = rfft2(u),nonlinear(u)
        v,t = np.mean(u*u),0.
        for T,end in ((T1,ts),(T2,4.)):
            while end-t>1e-12:
                h = min(dt,end-t)
                E,B,C = coeff(T,h)
                A = E*U+B*F
                U = A+C*(nonlinear(irfft2(A))-F)
                u = irfft2(U)
                old,v = v,np.mean(u*u)
                if not np.isfinite(v):
                    raise ArithmeticError('Check time step')
                if v>=p.TARGET:
                    return t+h*(p.TARGET-old)/(v-old)
                F = nonlinear(u)
                t += h
            t = end
        return 4.+(p.TARGET-v)
    return hit


def main():
    hit = model(64,.01,initial)
    def optimize(f,start,scale):
        simplex = np.vstack([start,start+np.diag(scale)])
        return minimize(f,start,method='Nelder-Mead',bounds=[(500,900),(500,900),(0,3)],
                        options=dict(initial_simplex=simplex,xatol=.03,fatol=1e-9,maxiter=110))
    trials = [optimize(hit,np.array(s),[12,12,.18]) for s in
              [(825,790,1.9),(790,835,.55),(850,785,1.25)]]
    for r in trials:
        print(r.x,r.fun,flush=True)
    fine = model(64,.004,initial)
    best = optimize(fine,min(trials,key=lambda r:r.fun).x,[2,2,.04])
    print('Refined',best.x,best.fun,flush=True)
    with (folder/'comparison.csv').open('w',newline='') as stream:
        writer = csv.writer(stream)
        writer.writerow('seed N dt_ns constant_K constant_us T1_K T2_K switch_us staged_us saving_pct'.split())
        for seed,n,dt in [(42,64,.01),(42,64,.004),(42,64,.002),(42,96,.002),
                          (43,64,.004),(44,64,.004)]:
            z = np.random.default_rng(seed).standard_normal((64,64))
            f = model(n,dt,.5+p.NOISE*(z-z.mean())/z.std())
            base = minimize_scalar(lambda T:f((T,T,0)),bounds=(780,850),method='bounded',
                                   options={'xatol':.01})
            time = f(best.x)
            row = [seed,n,dt*1000,base.x,base.fun,*best.x,time,100*(1-time/base.fun)]
            print(row,flush=True)
            writer.writerow(row)
            stream.flush()


if __name__ == '__main__':
    main()
