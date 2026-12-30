# Can one temperature switch accelerate separation?

**Yes, by 0.37% in the baseline simulation.** Hold 817.69 K for 2.037 µs, then cool to 803.26 K until concentration variance reaches 0.01. This saved 8.85 ns compared with the best constant temperature found for seed 42.

| Seed | Grid | Step (ns) | Best constant (K) | Constant (µs) | Two stages (µs) | Saving |
|---|---|---:|---:|---:|---:|---:|
|42|64 × 64|2|815.18|2.38799|2.37914|0.371%|
|42|96 × 96|2|815.41|2.39245|2.38359|0.370%|
|43|64 × 64|4|813.29|2.43473|2.42657|0.335%|
|44|64 × 64|4|816.75|2.45661|2.44779|0.359%|

Three Nelder–Mead searches from different starting schedules converged near the same solution within 500–900 K. We refined the schedule on seed 42 and kept it fixed for every check. Each comparison reoptimized the constant temperature over 780–850 K around the previous sweep minimum.

Both controls used the same periodic spatial discretization and second-order exponential time integration (ETD2), with linear interpolation at first crossing. This changes absolute times from the earlier stabilized sweep. The original FEniCSx solver independently gave 2.40836 versus 2.39964 µs at a matched 0.5 ns step, a 0.36% saving for the selected controls.

This is a small numerical advantage under instantaneous cooling and illustrative parameters. A finite cooling rate could change it. Global optimality remains open.

Run `python two_stage.py` then `python verify_stages.py`. The full comparison is in `results/two_stage/comparison.csv`.
