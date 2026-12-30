# A lower bound on separation time and the effect of late cooling

For the configured alloy, every admissible schedule needs **at least 1.337 µs** to reach variance 0.01 from 0.000025. The fastest numerical trajectory found took **2.3773 µs**. The gap is unresolved. The bound is necessary and does not establish attainability.

## 1. Fastest linear mode

Write $u=c-1/2$, $V=\langle u^2\rangle$ and $a(T)=2\Omega-4RT$. A Fourier amplitude with squared wave number $q$ grows at rate

$$
\sigma(q,T)=M(T)q[a(T)-\kappa q].
$$

Maximizing this parabola gives $q_*=a/(2\kappa)$ and $s(T)=M(T)a^2/(4\kappa)$. With Arrhenius mobility the stationary condition is $Q(T_c-T)=2RT^2$. Clip the positive root to the allowed temperature interval.

$$
T_* = \frac{2T_c}{1+\sqrt{1+8RT_c/Q}}.
$$

This gives 821.80 K, wavelength 18.39 nm and amplitude growth rate 2.2413 million per second. The optimum is for one freely chosen wave number. The periodic grid and seed-42 spectrum shift the best linear constant to 817.72 K. Nonlinear evolution shifts the numerical benchmark to 815.18 K.

## 2. A bound for the full nonlinear equation

For a regular periodic solution with $0<c<1$, integration by parts gives

$$
\frac{1}{2}\dot V=-M\left\langle f''(c,T)|\nabla u|^2+\kappa(\Delta u)^2\right\rangle.
$$

Since $f''=RT/[c(1-c)]-2\Omega\ge -a(T)$, each Fourier contribution to the upper bound is at most $s(T)$ times its squared amplitude. Thus $\dot V\le 2s(T_*)V$. Integrating yields

$$
t_f\ge\frac{2\kappa}{M(T_*)a(T_*)^2}\ln\frac{V_{target}}{V(0)}.
$$

The same inequality holds in continuous time on the project's periodic grid by applying the curvature bound to each neighboring concentration difference and diagonalizing the symmetric negative Laplacian. It is not a numerical error bound for finite time steps. Broadband noise and nonlinear saturation both make the estimate loose.

## 3. Why scheduling helps only beyond linear theory

In the linearized equation the Fourier modes evolve independently. At fixed time $t$, let $w_q$ denote their initial variance contributions and let an overbar denote the time average. Convexity of the exponential gives

$$
V_{schedule}(t)=\sum_q w_q e^{2t\overline{\sigma(q,T)}}\le
\overline{\sum_q w_q e^{2t\sigma(q,T)}}\le
\max_{T} V_{constant}(t;T).
$$

At the schedule's first crossing, some constant temperature has already reached the target or reaches it then. Hence **constant control is optimal for this linear variance objective**, regardless of the initial spectrum. This relies on spatially uniform control, fixed modes and no ongoing noise.

| Model, seed 42 | Best constant found (µs) | Same 20-point schedule (µs) |
|---|---:|---:|
| Linearized, 64 × 64 | 2.27301 | 2.27741 |
| Nonlinear, 64 × 64 | 2.38799 | 2.37730 |

The schedule optimized for the nonlinear model loses 4.41 ns in the linear replay and saves 10.69 ns in the nonlinear simulation. The linear replay is a diagnostic extrapolation to the same threshold.

## 4. Why cool late?

The exact chemical potential contains a correction $RT[2\operatorname{atanh}(2u)-4u]$ beginning at cubic order. It opposes variance growth, increasingly so as concentration contrast builds. Cooling weakens this term while also reducing mobility.

At selected snapshots of the nonlinear profile, hold the field fixed and change temperature from 815.18 to 795 K. The table shows the change in instantaneous variance growth per second. Positive values favor cooling.

| Time (µs) | Linear terms alone | Full equation |
|---:|---:|---:|
| 1.800 | −266 | −189 |
| 2.200 | −1,152 | +186 |
| 2.376 | −1,752 | +2,009 |

The nonlinear contribution reverses the sign late in this run. This helps explain the modest saving. It does not prove that 0.45% is the maximum possible gain or that other alloys will behave identically.

Run `python theory.py` using the original config.py and results/continuous/profile_20.csv. The script checks the analytical values, linear crossing times and nonlinear snapshots. The matched nonlinear benchmarks are in results/continuous/comparison.csv.
