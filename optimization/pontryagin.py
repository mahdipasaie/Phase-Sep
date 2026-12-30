"""Forward state / backward adjoint sweeps for the free-time target."""
from pathlib import Path
import numpy as np
from scipy.fft import rfft2, irfft2
from scipy.optimize import brentq
from scipy.signal import resample
import config as cfg
from sweep import initial
from analysis.hamiltonian import coefficients, minimum, mobility

results = Path(__file__).resolve().parents[1]/'results'


def slope(u):
    return 16*u*u/(1-4*u*u)


def nonlinear(u):
    if np.max(abs(u)) >= .5:
        raise ArithmeticError('Concentration outside (0, 1)')
    return rfft2(2*np.arctanh(2*u)-4*u)


def step(u, T, h, q):
    """Same ETD2 stages as continuous.py, recording predictor for the adjoint."""
    m = -mobility(T)*q*h
    z = m*(4*cfg.R*T-2*cfg.OMEGA+cfg.KAPPA*q)
    phi = np.divide(np.expm1(z),z,out=np.ones_like(z),where=z!=0)
    psi = np.divide(phi-1,z,out=np.full_like(z,.5),where=z!=0)
    E, B, C = np.exp(z), m*cfg.R*T*phi, m*cfg.R*T*psi
    F = nonlinear(u)
    a = E*rfft2(u)+B*F
    pred = irfft2(a)
    return irfft2(a+C*(nonlinear(pred)-F)), (pred,E,B,C)


def reverse(p,u,stage):
    """Transpose of the two-stage update at fixed step duration."""
    a,E,B,C = stage
    P = rfft2(p)
    L = rfft2(slope(a)*irfft2(C*P))
    return irfft2(E*(P+L))+slope(u)*irfft2(B*(P+L)-C*P)


def trajectory(profile,dt,n=64,adjoint=True):
    d = (2*n/cfg.L*np.sin(np.pi*np.arange(n)/n))**2
    q = d[:,None]+d[None,:n//2+1]
    u = resample(resample(initial,n,axis=0),n,axis=1)-.5
    def T(t):
        return np.interp(t,*profile.T)
    tape = []
    for i in range(round(4/dt)):
        t = i*dt
        def advance(h):
            return step(u,T(t+h/2),h,q)
        y,stage = advance(dt)
        if np.mean(y*y)>=cfg.TARGET:
            h = brentq(lambda s: np.mean(advance(s)[0]**2)-cfg.TARGET,0,dt)
            y,stage = advance(h)
            tape.append((t,u,stage))
            tf = t+h
            break
        if adjoint:
            tape.append((t,u,stage))
        u = y
    else:
        raise RuntimeError('No target crossing within 4 µs')
    if not adjoint:
        return tf
    # Normalize terminal multiplier so H(tf) = 0.
    A,B = coefficients(y,y,q)
    rate = mobility(T(tf))*(A+B*T(tf))
    if rate <= 0:
        raise ArithmeticError('Non-transverse crossing')
    p = -y/rate
    rows = []
    def record(time,state,costate):
        A,B = coefficients(state,costate,q)
        temp = T(time)
        rows.append((time,temp,minimum(A,B),1+mobility(temp)*(A+B*temp)))
    record(tf,y,p)
    for t,u,stage in reversed(tape):
        p = reverse(p,u,stage)
        record(t,u,p)
    return np.array(rows[::-1])


def optimize(dt):
    profile = np.array([[0.,815.],[4.,815.]])
    for iteration in range(30):
        data = trajectory(profile,dt)
        residual = np.max(abs(data[:,1]-data[:,2]))
        print(dt,iteration,data[-1,0],residual,flush=True)
        if residual < .001:
            return data
        profile = data[:,[0,2]]
    raise RuntimeError('Hamiltonian update failed to converge')


def main():
    folder = results/'hamiltonian'
    folder.mkdir(exist_ok=True)
    ref = np.loadtxt(results/'continuous'/'profile_20.csv',delimiter=',',skiprows=1)
    rows = []
    for dt in (.008,.004,.002):
        data = optimize(dt)
        rows.append([64,dt*1000,trajectory(ref,dt,64,False),data[-1,0],
                     np.max(abs(data[:,3]))])
    np.savetxt(folder/'profile.csv',data,delimiter=',',header='time_us,T_K,minimizer_K,H',comments='')
    rows.append([96,2,trajectory(ref,.002,96,False),trajectory(data[:,:2],.002,96,False),np.nan])
    np.savetxt(folder/'comparison.csv',rows,delimiter=',',
               header='N,dt_ns,profile20_us,PMP_us,max_abs_H',comments='')
    print(rows)


if __name__ == '__main__':
    main()
