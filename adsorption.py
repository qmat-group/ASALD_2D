import random
import math
import copy
import numpy as np

from phan_tu import compute_envelope


# =========================
# Geometry utilities
# =========================

def translate_molecule(mol, dx, dy):
    for a in mol.atoms:
        a.x += dx
        a.y += dy


def rotate_molecule(mol, angle):

    c = math.cos(angle)
    s = math.sin(angle)

    for a in mol.atoms:
        x = a.x
        y = a.y

        a.x = c*x - s*y
        a.y = s*x + c*y


def center_molecule(mol):

    cx = np.mean([a.x for a in mol.atoms])
    cy = np.mean([a.y for a in mol.atoms])

    translate_molecule(mol, -cx, -cy)


# =========================
# Periodic Boundary
# =========================

def pbc_shift(dx, L):
    return dx - L * round(dx / L)


def atom_distance_pbc(a1, a2, Lx, Ly):

    dx = pbc_shift(a1.x - a2.x, Lx)
    dy = pbc_shift(a1.y - a2.y, Ly)

    return math.sqrt(dx*dx + dy*dy)


def check_overlap_pbc(m1, m2, Lx, Ly):

    for a1 in m1.atoms:
        for a2 in m2.atoms:

            d = atom_distance_pbc(a1, a2, Lx, Ly)

            if d < (a1.radius + a2.radius):
                return True

    return False


# =========================
# RSA adsorption
# =========================

def rsa_adsorption(surface, 
                   molecule, 
                   n_angles, 
                   max_fail, 
                   flux):

    adsorbed = []

    coverage_history = []
    time_history = []

    surface_area = surface.Lx * surface.Ly

    mol_shape, _ = compute_envelope(molecule, resolution=50)
    mol_area = mol_shape.area

    dt = 1.0 / (flux * surface_area)

    time = 0.0
    fail_count = 0

    angles = np.linspace(0, 2*np.pi, n_angles, endpoint=False)

    molecule0 = copy.deepcopy(molecule)
    center_molecule(molecule0)

    while fail_count < max_fail:

        time += dt

        x0 = random.uniform(0, surface.Lx)
        y0 = random.uniform(0, surface.Ly)

        success = False

        for angle in angles:

            mol = copy.deepcopy(molecule0)

            rotate_molecule(mol, angle)

            translate_molecule(mol, x0, y0)

            overlap = False

            for old in adsorbed:

                if check_overlap_pbc(mol, old, surface.Lx, surface.Ly):
                    overlap = True
                    break

            if not overlap:

                adsorbed.append(mol)

                success = True
                break

        if not success:
            fail_count += 1
        else:
            fail_count = 0

        theta = len(adsorbed) * mol_area / surface_area

        coverage_history.append(theta)
        time_history.append(time)

    return adsorbed, coverage_history, time_history