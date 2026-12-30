"""Illustrative molar model. Replace with calibrated data before interpreting times."""
R = 8.314462618  # J/(mol K)
OMEGA = 16000.0  # J/mol
TC = OMEGA / (2 * R)
KAPPA = 2e-14  # J m^2/mol
M0 = 1e-9  # mol m^2/(J s)
Q = 80000.0  # J/mol
T_MIN, T_MAX = 500., 900.  # K
L = 100e-9  # square side, m
N = 64
SEED = 42
NOISE = 0.005  # initial standard deviation
DT = 2.5e-9  # s
STEPS = 5000
TARGET = 0.01  # dimensionless variance

def temperature(t):
    return 700.0  # K, held over [t, t + DT)
OUTPUT_EVERY = 50  # steps between ParaView frames
