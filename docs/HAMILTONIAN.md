# Minimum-time control with Pontryagin’s principle

The forward–backward solution cools from **818.81 K to 794.45 K** and reaches variance 0.01 in **2.37730 µs**. It agrees with the earlier 20-point schedule. This is a numerical check of necessary conditions, not a proof of global optimality.

## Derivation

Use the spatial mean as the inner product. Let $u=c-1/2$, $g=R\log(c/(1-c))$, $b=-2\Omega u-\kappa\Delta c$. In seconds the state satisfies $c_t=M(T)\Delta(b+Tg)$. For a normal extremal, minimize

$$
H=1+M(T)(A+BT),\quad A=\langle b\Delta p\rangle,\quad B=\langle g\Delta p\rangle.
$$

Periodic integration by parts gives the adjoint

$$
-p_t=M(T)\left[\left(\frac{RT}{c(1-c)}-2\Omega\right)\Delta p-\kappa\Delta^2p\right].
$$

For a transverse first crossing, $p_f=-u_f/\langle u_f c_t(t_f)\rangle$ enforces the variance constraint's normal direction and free-time condition $H(t_f)=0$. The autonomous Hamiltonian should remain zero. Pointwise minimization checks both temperature bounds and any admissible root of

$$
RB T^2+QB T+QA=0.
$$

The adjoint weights how a concentration change affects future separation time. The coefficients therefore account for later dynamics as well as the current field.

## Numerical check

Run `python -m optimization.pontryagin` from the project root. Starting at 815 K, advance the ETD2 state to the target, solve for the fractional last step, propagate the transposed step backward, then update temperatures at all nodes. Stop when the largest change is below 0.001 K. The code scales mobility to microseconds.

| Step (ns) | 20 points (µs) | Hamiltonian (µs) | Maximum absolute H |
|---:|---:|---:|---:|
| 8 | 2.37732917 | 2.37732894 | 0.00336 |
| 4 | 2.37730619 | 2.37730594 | 0.00136 |
| 2 | 2.37730017 | 2.37729991 | 0.00047 |

Seed 42, 64 × 64 grid. Both controls use the same final-step solve here. The 0.26 ps difference is smaller than the 6 ps change under time refinement. Replaying both on the 96 × 96 grid gave 2.38175 µs each to five decimal places. The finer grid was a replay only, so its Hamiltonian residual is omitted.

[Temperature history](../results/hamiltonian/profile.csv) · [Comparison](../results/hamiltonian/comparison.csv)
