# Numerical validation at 700 K

The time to reach variance 0.01 is suitable for exploratory comparisons at 700 K. Short-wavelength decay remains under-resolved. These tests use illustrative parameters and one seed (42). They do not validate an alloy against experiments or establish a minimum time.

## Reproduce

Run `python validate.py` followed by `python plot_validation.py` in the same environment as the solver. Outputs are written under `results/validation/`. The test uses the original 64 × 64 initial field and periodic Fourier interpolation onto finer grids. The initial field is sampled without rescaling, so its nodal variance may differ slightly. Changing N in main.py alone would generate different random noise.

## First passage

| Subdivisions per side | Step (ns) | First sampled crossing (µs) | Linear interpolation (µs) |
|---:|---:|---:|---:|
|64|5|4.89500|4.89239|
|64|2.5|4.83250|4.83118|
|64|1.25|4.80125|4.80042|
|96|2.5|4.85000|4.84983|
|128|2.5|4.85750|4.85618|

At fixed mesh, the change on halving the step fell from 0.06121 to 0.03076 µs, consistent with first-order time accuracy. The last change is 0.64% of the finer result. At 2.5 ns the change from 96 to 128 subdivisions was 0.13%. These are refinement differences, not rigorous error bounds. The two refinements shift crossing times in opposite directions.

## Conservation and dissipation

Across all five runs the largest absolute change from mean concentration 0.5 was 3.33 × 10⁻¹⁶. The mass-lumped spatial mean of f(c,T) + κ c (−Δₕ c)/2 decreased at every step. At baseline it fell from −33.905 to −54.342 J/mol. A changing imposed temperature can also change the free energy directly, so this monotonicity check applies at fixed temperature.

## Linear stability

For an axial cosine with j periods across side L, k = 2πj/L. Linearizing at c = 0.5 gives growth rate σ = M k² (2Ω − 4RT − κk²). We measured the logarithmic amplitude change over 80 steps of 2.5 ns starting at amplitude 10⁻⁶.

| Periods | Continuum rate (1/s) | Relative error, N = 64 | Relative error, N = 128 |
|---:|---:|---:|---:|
|4|505,173|1.41%|0.62%|
|7|1,006,460|1.99%|1.33%|
|12|−1,616,059|54.75%|17.92%|

All six tests reproduced the direction of growth or decay. Relative differences from the linearized discrete scheme were below 10⁻⁹. This points to discretization error in the short-wave decay rate. Repeat refinement near candidate optima and across seeds before ranking close schedules. Resolve shorter waves with finer grids and smaller steps if their rates matter.
