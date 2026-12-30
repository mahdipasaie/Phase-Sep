import csv
from pathlib import Path
import numpy as np
import config as cfg
from solver import Solver
from visualization import Visualization


def main():
    sim = Solver()
    out = Path(__file__).resolve().parent / "results"
    out.mkdir(exist_ok=True)
    initial = sim.c.copy()
    drift = 0.
    T = None
    with Visualization(sim, out) as viz, (out / "history.csv").open("w", newline="") as stream:
        log = csv.writer(stream)
        log.writerow(["time_s", "previous_step_K", "mean", "variance"])
        for i in range(cfg.STEPS+1):
            t = i*cfg.DT
            mean, var = sim.statistics()
            log.writerow([t, T, mean, var])
            drift = max(drift, abs(mean-.5))
            if drift > 1e-10:
                raise ArithmeticError("Mass conservation failed")
            if i % cfg.OUTPUT_EVERY == 0 or var >= cfg.TARGET or i == cfg.STEPS:
                viz.write(t)
            if var >= cfg.TARGET or i == cfg.STEPS:
                break
            T = cfg.temperature(t)
            sim.step(T)
    shape = (cfg.N, cfg.N)
    np.savez(out / "fields.npz", initial=initial.reshape(shape),
             final=sim.c.reshape(shape), time_s=t, side_m=cfg.L)
    print("Target reached" if var >= cfg.TARGET else "Target missed",
          f"at {t:.6g} s, variance {var:.7g}, max mean drift {drift:.2g}")


if __name__ == "__main__":
    main()
