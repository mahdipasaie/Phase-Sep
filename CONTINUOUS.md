# Continuous temperature control

**Ten points captured essentially all the observed benefit.** Hold near 819 K early, then cool progressively toward 795 K. The 20-point profile saved 10.69 ns versus constant temperature and 1.84 ns versus one switch.

| Control | Time to variance 0.01 (µs) |
|---|---:|
| Constant, 815.18 K | 2.387993 |
| Two stages | 2.379143 |
| 5 points | 2.377459 |
| 10 points | 2.377304 |
| 20 points | 2.377299 |

![Temperature profiles](results/continuous/profiles.png)

Seed 42, 64 × 64 grid, 2 ns evaluation step. The 10-to-20-point difference was just 5 ps and reversed for seed 44. Across three seeds, 20 points saved 0.41–0.45% versus the corresponding constant benchmark. The saving remained 0.45% on the 96 × 96 grid for seed 42.

L-BFGS-B optimized equally spaced temperatures from 0 to 2.38 µs within 500–900 K. We interpolated linearly and held the last value afterward. The search used seed 42, a 10 ns ETD2 step, midpoint temperatures and discrete adjoint gradients. Each finer search started from the previous solution. These are local numerical results with no cooling-rate constraint or proof of global optimality.

Run `python continuous.py` then `python check_profiles.py`. The checks reuse `results/two_stage/comparison.csv` from `two_stage.py`. Profiles and matched results are in `results/continuous/`.
