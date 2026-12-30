# Temperature control in binary alloy phase separation

Can a change in temperature speed up spinodal decomposition? This project compares constant, two-stage and continuous temperature schedules in a 2D Cahn–Hilliard simulation of a 50:50 alloy.

## Result

In the reference run, cooling from about 819 K to 795 K reduced the time to reach a concentration variance of 0.01 by **0.45%** compared with the best constant temperature found.

| Temperature schedule | Time to target |
| --- | ---: |
| Constant at 815.18 K | 2.3880 µs |
| One temperature change | 2.3791 µs |
| Continuous, 20 control points | 2.3773 µs |

![Temperature schedules compared on the same initial concentration field](results/continuous/profiles.png)

These are [paired numerical results](results/continuous/comparison.csv) for seed 42 on a 64 × 64 grid with a 2 ns evaluation step. The model uses illustrative material parameters, periodic boundaries and a spatially uniform temperature between 500 and 900 K with no ramp-rate limit. Variance measures composition contrast. It does not specify domain size or shape. Global optimality and experimental performance remain open.

## Run the simulation

Use Python with FEniCSx (DOLFINx 0.10), UFL, mpi4py, NumPy, SciPy and Matplotlib. From the repository root, run on one MPI rank.

```sh
python main.py
```

The default [configuration](config.py) runs a separate 700 K baseline on a 100 nm square. Each run replaces the baseline files in `results/`. Open `results/phase.png` for a preview or load `results/paraview/phase.pvd` in ParaView and select `concentration`.

## Methods and reproduction

- [Numerical validation](VALIDATION.md) and [constant-temperature sweep](SWEEP.md)
- [Two-stage control](TWO_STAGE.md) and [continuous optimization](CONTINUOUS.md)
- [Analytical lower bound](docs/THEORY.md) and [Hamiltonian optimality conditions](docs/HAMILTONIAN.md)
