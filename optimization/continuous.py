"""Piecewise-linear temperature control, ETD2 and discrete adjoint. Times in µs."""
from .two_stage import np,p,initial,resample,rfft2,irfft2,model,minimize,out,csv

dest = out.parent/'continuous'
dest.mkdir(exist_ok=True)
horizon = 2.38


def solve(x,dt=.01,n=64,field=initial,grad=False):
    u = resample(resample(field,n,axis=0),n,axis=1)-.5
    d = (2*n/p.L*np.sin(np.pi*np.arange(n)/n))**2
    q = d[:,None]+d[None,:n//2+1]
    def coef(T):
        m = -p.M0*np.exp(-p.Q/(p.R*T))*q*dt*1e-6
        z = m*(4*p.R*T-2*p.OMEGA+p.KAPPA*q)
        b = np.expm1(z)
        f = np.divide(b,z,out=np.ones_like(z),where=z!=0)
        g = np.divide(f-1,z,out=np.full_like(z,.5),where=z!=0)
        return np.array([1+b,m*p.R*T*(f-g),m*p.R*T*g])
    def F(u):
        return rfft2(2*np.arctanh(2*u)-4*u)
    def D(u):
        return 16*u*u/(1-4*u*u)
    tape = []
    v = np.mean(u*u)
    for i in range(round(4/dt)):
        j = min((i+.5)*dt/horizon,1)*(len(x)-1)
        k = min(int(j),len(x)-2)
        w = j-k
        T = x[k]*(1-w)+x[k+1]*w
        E,B,C = coef(T)
        U,H = rfft2(u),F(u)
        a = irfft2(E*U+(B+C)*H)
        G = F(a)
        y = irfft2(E*U+B*H+C*G)
        if grad:
            tape.append((u,a,k,w,T))
        prev,v = v,np.mean(y*y)
        if not np.isfinite(v):
            raise ArithmeticError('Invalid concentration')
        if v >= p.TARGET:
            break
        u = y
    else:
        raise RuntimeError('Target missed')
    frac = (p.TARGET-prev)/(v-prev)
    time = (i+frac)*dt
    if not grad:
        return time
    # Differentiate the interpolated crossing, then reverse both ETD2 stages.
    scale = -2*dt/((v-prev)*n*n)
    lam = scale*frac*y
    dx = np.zeros(len(x))
    for idx,(u,a,k,w,T) in enumerate(reversed(tape)):
        E,B,C = coef(T)
        de,db,dc = (coef(T+.001)-coef(T-.001))/.002
        U,H,G = rfft2(u),F(u),F(a)
        L = rfft2(lam)
        la = D(a)*irfft2(C*L)
        da = irfft2(de*U+(db+dc)*H)
        dy = irfft2(de*U+db*H+dc*G)
        g = np.sum(lam*dy+la*da)
        dx[k] += (1-w)*g
        dx[k+1] += w*g
        P = rfft2(la)
        lam = irfft2(E*(L+P))+D(u)*irfft2(B*L+(B+C)*P)
        if idx==0:
            lam += scale*(1-frac)*u
    return time,dx


def optimize():
    x = np.full(5,815.)
    direction = np.arange(1.,6.)
    fd = (solve(x+.001*direction)-solve(x-.001*direction))/.002
    np.testing.assert_allclose(fd,solve(x,grad=True)[1]@direction,rtol=1e-4)
    profiles = {}
    for count in [5,10,20]:
        x = np.interp(np.linspace(0,1,count),np.linspace(0,1,len(x)),x)
        def objective(z):
            t,g = solve(z,grad=True)
            return (t-2.38)*1e5,g*1e5
        r = minimize(objective,x,jac=True,method='L-BFGS-B',bounds=[(500,900)]*count,
                     options={'ftol':1e-10,'gtol':1e-5,'maxiter':60})
        print(count,r.message,r.nit,r.x,flush=True)
        if not r.success:
            raise RuntimeError(r.message)
        x = profiles[count] = r.x
        np.savetxt(dest/f'profile_{count}.csv',np.c_[np.linspace(0,horizon,count),x],
                   delimiter=',',header='time_us,temperature_K',comments='')
    return profiles


if __name__=='__main__':
    optimize()
