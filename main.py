import matplotlib.pyplot as plt
import matplotlib.patches as patches

from surface_2D import UnitCell, Surface2D
from phan_tu import file_molecule, compute_envelope
from adsorption import rsa_adsorption


# UNIT CELL
sites = [
    (0.0, 5.53, -1.0),
    (2.4, 1.39, -1.0),
    (4.81, 5.55, -1.0),
]

uc = UnitCell(
    a=4.80503,
    b=8.32255,
    sites=sites
)

surface = Surface2D(uc, Nx=3, Ny=3)


# LOAD MOLECULE
molecule = file_molecule(
"/Users/nguyentrieuvi/Downloads/Structure2D_COMPOUND_CID_31261.sdf"
)


# MOLECULE AREA
shape, envelope = compute_envelope(
    molecule,
    resolution=50
)

mol_area = shape.area


# RSA ADSORPTION
ads, coverage, time = rsa_adsorption(
    surface,
    molecule,
    n_angles=30,
    max_fail=500,
    flux=1.0
)


# VISUALIZATION
fig, ax = plt.subplots(figsize=(9,6))

ax.add_patch(
    patches.Rectangle(
        (0,0),
        surface.Lx,
        surface.Ly,
        edgecolor="none",
        facecolor="none",
        linewidth=2
    )
)

ax.scatter(
    surface.sites[:,0],
    surface.sites[:,1],
    s=10,
    color="black",
    alpha=0.3
)


for mol in ads:

    mol_plot = surface.wrap_molecule_for_plot(mol)

    for a in mol_plot.atoms:
        ax.add_patch(
            plt.Circle(
                (a.x,a.y),
                a.radius,
                color="blue",
                alpha=0.3
            )
        )

    shape, coords = compute_envelope(mol_plot,resolution=30)

    ax.plot(coords[:,0],coords[:,1],"b-",lw=1.2)


ax.set_aspect("equal")
ax.set_xlim(0,surface.Lx)
ax.set_ylim(0,surface.Ly)

ax.set_xticks([])
ax.set_yticks([])

ax.set_title("2D Molecular Adsorption (RSA + PBC)")

plt.tight_layout()
plt.show()


# PRINT RESULT
surface_area = surface.Lx * surface.Ly

theta = len(ads) * mol_area / surface_area

print("Tổng số site       :", len(surface.sites))
print("Số phân tử hấp phụ :", len(ads))
print("Coverage (%)       :", theta*100)


# COVERAGE VS TIME
plt.figure(figsize=(6,5))

plt.plot(time,coverage,lw=2)

plt.xlabel("Time")
plt.ylabel("Coverage θ")
plt.title("Coverage vs Time (RSA)")

plt.grid(True)

plt.tight_layout()
plt.show()