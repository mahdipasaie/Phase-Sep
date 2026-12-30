"""Export the actual P1 mesh and restore periodic edge values for display."""
import numpy as np
from dolfinx import fem, io
import config as cfg


class Visualization:
    def __init__(self, sim, out):
        self.sim, self.out = sim, out
        self.field = fem.Function(sim.V, name="concentration")
        domain = sim.V.mesh
        # Operators have already been assembled. Display coordinates in nm.
        domain.geometry.x[:] *= cfg.L * 1e9
        folder = out / "paraview"
        folder.mkdir(exist_ok=True)
        with io.VTKFile(domain.comm, str(folder / "mesh.pvd"), "w") as mesh_file:
            mesh_file.write_mesh(domain)
        self.series = io.VTKFile(domain.comm, str(folder / "phase.pvd"), "w")
        self.initial = sim.c.copy()

    def __enter__(self):
        return self

    def write(self, t):
        self.field.x.array[:] = self.sim.c[self.sim.ids]
        self.series.write_function(self.field, t)
        self.time = t

    def __exit__(self, kind, value, traceback):
        self.series.close()
        if kind is None:
            self.preview()

    def preview(self):
        from matplotlib.figure import Figure
        V = self.sim.V
        x, y = V.tabulate_dof_coordinates()[:, :2].T
        cells = V.dofmap.list
        fig = Figure(figsize=(8, 8), layout="constrained")
        ax = fig.subplots()
        ax.triplot(x, y, cells, lw=.35, color="#214565")
        ax.set(aspect="equal", xlabel="x (nm)", ylabel="y (nm)",
               title=f"Periodic mesh · {len(cells):,} triangles")
        fig.savefig(self.out / "mesh.png", dpi=180)
        fig = Figure(figsize=(10, 4.8), layout="constrained")
        axes = fig.subplots(1, 2)
        span = max(np.max(abs(a-.5)) for a in (self.initial, self.sim.c))
        for ax, a, t in zip(axes, (self.initial, self.sim.c), (0, self.time)):
            im = ax.tripcolor(x, y, cells, a[self.sim.ids], shading="gouraud",
                              cmap="RdBu_r", vmin=.5-span, vmax=.5+span)
            ax.set(aspect="equal", xlabel="x (nm)", ylabel="y (nm)",
                   title=f"t = {t*1e6:g} µs")
        fig.colorbar(im, ax=axes, shrink=.8, label="Mole fraction of B")
        fig.savefig(self.out / "phase.png", dpi=160)
