# Fastest constant temperature for spinodal decomposition

**About 815 K** gave the shortest time to variance 0.01 for seed 42. The finest time scan on the 64 × 64 grid reached the target in 2.4001 µs. Temperatures from 812 to 818 K differed by less than 0.07% in that scan. The evidence supports a neighborhood, not a unique optimum to the nearest kelvin.

![Sweep and local refinement](results/sweep/sweep.png)

## Comparison with the original run

With the original 2.5 ns step and the assembled FEniCSx solver, 700 K took 4.8312 µs and 815 K took 2.4888 µs. This is a **48.5% reduction in time** at matched settings. The original 4.8325 µs value was the first sampled crossing. Here we interpolate linearly between the last two samples to reduce rounding effects.

## Search and verification

All runs used the same periodic 100 nm square, mean 0.5, initial standard deviation 0.005 on the base grid, and material parameters in config.py. Each temperature starts from the same initial field. Periodic Fourier interpolation transfers it to the finer grid. Every temperature reached the target.

| Search interval (K) | Spacing (K) | Grid | Refinement | Fastest sampled K | Time (µs) |
|---|---:|---:|---:|---:|---:|
|500–900|20|64 × 64|1|820|2.4872|
|800–840|4|64 × 64|2|816|2.4362|
|810–822|1|64 × 64|4|815|2.4121|
|812–818|1|64 × 64|8|815|2.4001|
|807–823|2|96 × 96|4|815|2.4166|

The time step is constant during each run. For a = 2Ω − 4RT and refinement r, the step is 0.04 / [r M(T) (a / (2κ)) (Ω + a/2)]. This scales the step with the kinetics to avoid excessive work at low temperatures. Compare temperatures within a row of the table. At 815 K the last step halving changed the time by 0.50%, and refining the grid at r = 4 changed it by 0.19%.

The fast solver diagonalizes the same periodic mass-lumped P1 operator with discrete Fourier transforms. It retains the original stabilized time update. Its interpolated times agreed with the assembled solver within 2 × 10⁻¹³ µs at both verification temperatures using identical time steps.

## Why an intermediate temperature?

Linearizing around 0.5 and maximizing over continuous wave numbers gives a peak growth rate M(T) a² / (4κ). Its temperature maximum satisfies Q(Tc − T) = 2RT², or **821.8 K**. This prediction describes infinitesimal growth. The simulation follows a finite set of wavelengths through nonlinear growth to a finite variance threshold.

## Reproduction

From the project directory, run on one rank.

~~~sh
python sweep.py
python verify_sweep.py
python plot_sweep.py
~~~

In results/sweep/, sweep.csv records all 61 cases, including step sizes, first sampled times and interpolated times. verification.csv contains the two matched checks. The scripts replace their own outputs and leave the baseline simulation intact.

## Scope

This is a numerical benchmark for one initial field and illustrative parameters. The finite search cannot prove a global optimum or a physical speed limit. Before claiming a benefit from variable temperature, compare paired runs across seeds and refine both controls at matched accuracy. The changing-temperature solver should use a consistent time-step rule to avoid giving either control a numerical advantage.
