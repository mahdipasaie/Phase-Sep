"""Minimum-time Hamiltonian, normalized spatial mean and time in µs."""
import numpy as np
from scipy.fft import rfft2, irfft2
import config as cfg


def mobility(T):
    return 1e-6*cfg.M0*np.exp(-cfg.Q/(cfg.R*T))


def coefficients(u, p, q):
    """H = 1 + mobility(T) * (A + B*T), with u = c - 1/2."""
    lap_p = irfft2(-q*rfft2(p))
    A = np.mean(lap_p*(cfg.KAPPA*irfft2(q*rfft2(u))-2*cfg.OMEGA*u))
    B = np.mean(lap_p*2*cfg.R*np.arctanh(2*u))
    return A, B


def minimum(A, B):
    """Check both bounds and every positive stationary root."""
    temps = [cfg.T_MIN, cfg.T_MAX]
    if B != 0:
        b = cfg.Q/cfg.R
        disc = b*b-4*b*A/B
        if disc >= 0:
            root = (np.sqrt(disc)-b)/2
            if cfg.T_MIN < root < cfg.T_MAX:
                temps.append(root)
    return min(temps, key=lambda t: mobility(t)*(A+B*t))
