import numpy as np
import copy

class UnitCell:
    def __init__(self, a, b, sites):
        self.a = a
        self.b = b
        self.sites = sites


class Surface2D:
    def __init__(self, unitcell, Nx, Ny):
        self.uc = unitcell
        self.Nx = Nx
        self.Ny = Ny

        self.Lx = Nx * unitcell.a
        self.Ly = Ny * unitcell.b

        self.sites = self._build_surface()

    def _build_surface(self):
        surface = []
        for i in range(self.Nx):
            for j in range(self.Ny):
                for x0, y0, E in self.uc.sites:
                    x = x0 + i * self.uc.a
                    y = y0 + j * self.uc.b
                    surface.append([x, y, E])
        return np.array(surface)

    # -------- PBC utilities --------
    def wrap_point(self, x, y):
        return x % self.Lx, y % self.Ly

    def wrap_molecule_for_plot(self, mol):
        """
        ONLY for visualization.
        Do NOT use for physics or overlap checking.
        """
        mol2 = copy.deepcopy(mol)
        for a in mol2.atoms:
            a.x %= self.Lx
            a.y %= self.Ly
        return mol2
