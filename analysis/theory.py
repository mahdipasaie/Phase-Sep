"""Analytical bound and linearized periodic grid comparison. SI internally."""
from pathlib import Path
import numpy as np
from scipy.optimize import brentq, minimize_scalar
import config as p

root = Path(__file__).resolve().parents[1] / 'results' / 'continuous'
profile = np.loadtxt(root/'profile_20.csv',delimiter=',',skiprows=1)
R,Q,K = p.R,p.Q,p.KAPPA
def mobility(T):
    return p.M0*np.exp(-Q/(R*T))

def curvature(T):
    return 2*p.OMEGA-4*R*T

Tstar = np.clip(2*p.TC/(1+np.sqrt(1+8*R*p.TC/Q)),p.T_MIN,p.T_MAX)
rate = mobility(Tstar)*curvature(Tstar)**2/(4*K)
bound = np.log(p.TARGET/p.NOISE**2)/(2*rate)
print('T (K), wavelength (nm), rate (/s), bound (us):',Tstar,
      2*np.pi*np.sqrt(2*K/curvature(Tstar))*1e9,rate,bound*1e6)

n = p.N
z = np.random.default_rng(p.SEED).standard_normal((n,n))
u = p.NOISE*(z-z.mean())/z.std()
weights = abs(np.fft.fft2(u)/n**2)**2
d = (2*n/p.L*np.sin(np.pi*np.arange(n)/n))**2
q = d[:,None]+d[None,:]
def variance(t,T):
    return np.sum(weights*np.exp(2*t*mobility(T)*q*(curvature(T)-K*q)))

def crossing(T):
    # Convex in time, starts below target. Infinite if no growing mode.
    hi = 1e-6
    if not np.any((q>0)&(K*q<curvature(T))&(weights>0)):
        return np.inf
    while variance(hi,T)<p.TARGET:
        hi *= 2
    return brentq(lambda t: variance(t,T)-p.TARGET,0,hi,xtol=1e-16)*1e6

temps = np.linspace(p.T_MIN,p.T_MAX,401)
i = np.argmin([crossing(t) for t in temps])
best = minimize_scalar(crossing,bounds=(temps[i-1],temps[i+1]),method='bounded')
print('Linear optimum (K, us):',best.x,best.fun)
assert best.fun>bound*1e6

# Exact modal propagation with interval-midpoint temperature quadrature.
def replay(dt):
    spectrum = weights.copy()
    v = spectrum.sum()
    for i in range(round(5/dt)):
        T = np.interp((i+.5)*dt,*profile.T)
        spectrum *= np.exp(2e-6*dt*mobility(T)*q*(curvature(T)-K*q))
        prev,v = v,spectrum.sum()
        if v>=p.TARGET:
            return dt*(i+(p.TARGET-prev)/(v-prev))
    raise RuntimeError('No crossing')

for dt in (.002,.001,.0005):
    print('Linear replay (step ns, time us):',dt*1000,replay(dt))
print('Linear time at 815.1764 K:',crossing(815.1764))

# Replay nonlinear ETD2. Separate the two temperature-dependent contributions
# to instantaneous variance growth along the optimized trajectory.
def diagnose(dt=.002):
    U = np.fft.fft2(u)
    def nonlinear(A):
        x = np.fft.ifft2(A).real
        return np.fft.fft2(2*np.arctanh(2*x)-4*x)
    for i in range(round(4/dt)):
        H = nonlinear(U)
        T = np.interp((i+.5)*dt,*profile.T)
        v = np.sum(abs(U)**2)/n**4
        if i in (0,500,900,1100,1188):
            def growth(temp,full):
                rhs = q*((curvature(temp)-K*q)*U-full*R*temp*H)
                return 2*mobility(temp)*np.vdot(U,rhs).real/n**4
            print('Time us, variance, cooling 815.1764 to 795 K: change in dV/dt linear, full (/s)',
                  i*dt,v,*[growth(795,b)-growth(815.1764,b) for b in (0,1)])
        if v>=p.TARGET:
            assert abs(i*dt-2.3772993)<dt
            return
        m = -mobility(T)*q*dt*1e-6
        a = m*(K*q-curvature(T))
        phi = np.divide(np.expm1(a),a,out=np.ones_like(a),where=a!=0)
        psi = np.divide(phi-1,a,out=np.full_like(a,.5),where=a!=0)
        A = np.exp(a)*U+m*R*T*phi*H
        U = A+m*R*T*psi*(nonlinear(A)-H)
    raise RuntimeError('No crossing')

diagnose()
