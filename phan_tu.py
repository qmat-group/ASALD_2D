import numpy as np
import matplotlib.pyplot as plt
from rdkit import Chem
from ase.data import vdw_radii, atomic_numbers
from shapely.geometry import Point, Polygon, MultiPolygon
from shapely.ops import unary_union

class Atom:
    def __init__(self, element, x, y, radius):
        self.element = element
        self.x = x
        self.y = y
        self.radius = radius


class Molecule:
    def __init__(self, atoms):
        self.atoms = atoms


# READ MOLECULE FROM SDF
def file_molecule(sdf_file):
    suppl = Chem.SDMolSupplier(sdf_file, removeHs=False)
    mol = suppl[0]

    if mol is None:
        raise ValueError("Không đọc được file SDF")

    conf = mol.GetConformer()
    atoms = []

    for atom in mol.GetAtoms():
        idx = atom.GetIdx()
        pos = conf.GetAtomPosition(idx)

        Z = atomic_numbers[atom.GetSymbol()]
        radius = vdw_radii[Z]

        atoms.append(
            Atom(atom.GetSymbol(), pos.x, pos.y, radius)
        )

    return Molecule(atoms)


# EXACT VDW ENVELOPE (UNION OF CIRCLES)
def compute_envelope(molecule, resolution):
    """
    Envelope chính xác = union hình học các vòng tròn vdW
    """
    circles = []

    for atom in molecule.atoms:
        circle = Point(atom.x, atom.y).buffer(
            atom.radius,
            resolution=resolution
        )
        circles.append(circle)

    union_shape = unary_union(circles)

    if isinstance(union_shape, Polygon):
        return union_shape, np.array(union_shape.exterior.coords)

    elif isinstance(union_shape, MultiPolygon):
        largest = max(union_shape.geoms, key=lambda g: g.area)
        return largest, np.array(largest.exterior.coords)

    else:
        raise RuntimeError("Không tạo được envelope")


# MAIN
if __name__ == "__main__":

    sdf_path = "/Users/nguyentrieuvi/Downloads/Structure2D_COMPOUND_CID_702.sdf"

    molecule = file_molecule(sdf_path)

    shape, envelope = compute_envelope(
        molecule,
        resolution = 50 #chỉnh mượt đường bao
    )

    # VẼ
    fig, ax = plt.subplots(figsize=(6, 6))

    # Vẽ atom vdW
    for atom in molecule.atoms:
        circle = plt.Circle(
            (atom.x, atom.y),
            atom.radius,
            alpha=0.2,
            edgecolor="black"
        )
        ax.add_patch(circle)
        ax.scatter(atom.x, atom.y, color="black", s=20)
        ax.text(atom.x, atom.y, atom.element,
                ha="center", va="center", fontsize=9)

    # Vẽ envelope
    ax.plot(
        envelope[:, 0],
        envelope[:, 1],
        color="red",
        linewidth=2.5,
        label="vdW envelope"
    )

    ax.set_aspect("equal")
    ax.set_title("Envelope 2D")
    ax.legend()
    plt.tight_layout()
    plt.show()

    S = shape.area
    print(f"Diện tích phân tử (vdW envelope) = {S:.3f} angstrom^2")
# MAIN
if __name__ == "__main__":

    sdf_path = "/Users/nguyentrieuvi/Downloads/Structure2D_COMPOUND_CID_31261.sdf"

    molecule = file_molecule(sdf_path)

    shape, envelope = compute_envelope(
        molecule,
        resolution=50  # chỉnh mượt đường bao
    )

    # ====== VẼ ======
    fig, ax = plt.subplots(figsize=(6, 6))

    for atom in molecule.atoms:
        circle = plt.Circle(
            (atom.x, atom.y),
            atom.radius,
            alpha=0.2,
            edgecolor="black"
        )
        ax.add_patch(circle)
        ax.scatter(atom.x, atom.y, color="black", s=20)
        ax.text(atom.x, atom.y, atom.element,
                ha="center", va="center", fontsize=9)

    ax.plot(
        envelope[:, 0],
        envelope[:, 1],
        color="red",
        linewidth=2.5,
        label="vdW envelope"
    )

    ax.set_aspect("equal")
    ax.set_title("Envelope 2D")
    ax.legend()
    plt.tight_layout()
    plt.show()

    # ====== TÍNH TOÁN ======
    S = shape.area
    P = shape.length
    S_atoms = sum(np.pi * atom.radius**2 for atom in molecule.atoms)

    print("="*40)
    print(f"Diện tích vdW envelope = {S:.3f} Å^2")
    print(f"Chu vi vdW envelope    = {P:.3f} Å")
    print(f"Tổng diện tích atom    = {S_atoms:.3f} Å^2")
    print(f"Diện tích overlap      = {S_atoms - S:.3f} Å^2")
    print("="*40)