"""Build a 3C-SiC(111) / diamond(111) model. Usage: python build.py [length_per_side_in_Angstrom]"""
import sys, math

L_side = float(sys.argv[1]) if len(sys.argv) > 1 else 250.0
A_SIC, A_DIA = 4.36, 3.567          # lattice constants (Angstrom)

def cell(a):
    """Orthogonal (111) cell: x = d*sqrt(3), y = d, d = nearest FCC neighbour."""
    d = a / math.sqrt(2)
    return d * math.sqrt(3), d

# 9x9 SiC cells match 11x11 diamond cells to within about 0.3 %
sx, sy = cell(A_SIC)
dx, dy = cell(A_DIA)
Lx = (9 * sx + 11 * dx) / 2
Ly = (9 * sy + 11 * dy) / 2
atoms = []
layer = 0

def slab(a, n, types, z0):
    global layer
    h = a / math.sqrt(3)             # spacing between (111) bilayers
    cx, cy = Lx / n, Ly / n
    nl = int(round(L_side / h / 3)) * 3   # keep ABC stacking complete
    for k in range(nl):
        shift = (layer % 3) / 3.0
        for i in range(n):
            for j in range(n):
                for bx, by in ((0.0, 0.0), (0.5, 0.5)):
                    x = ((i + bx + shift) * cx) % Lx
                    y = (j + by) * cy
                    atoms.append((types[0], x, y, z0 + k * h))
                    atoms.append((types[1], x, y, z0 + k * h + math.sqrt(3) * a / 4))
        layer += 1
    return z0 + nl * h

z_int = slab(A_SIC, 9, (1, 2), 0.0)  # type 1 = Si, type 2 = C
# first diamond atom sits one C-C bond (1.545 A) above the top SiC carbon
z_top_c = max(at[3] for at in atoms)
z_end = slab(A_DIA, 11, (2, 2), z_top_c + A_DIA * math.sqrt(3) / 4)
zmax = max(at[3] for at in atoms)

with open("model.data", "w") as f:
    f.write(f"SiC/diamond interface\n\n{len(atoms)} atoms\n2 atom types\n\n")
    f.write(f"0.0 {Lx} xlo xhi\n0.0 {Ly} ylo yhi\n-5.0 {zmax + 5} zlo zhi\n\n")
    f.write("Masses\n\n1 28.0855\n2 12.011\n\nAtoms # atomic\n\n")
    for i, (t, x, y, z) in enumerate(atoms, 1):
        f.write(f"{i} {t} {x:.5f} {y:.5f} {z:.5f}\n")

with open("geometry.lmp", "w") as f:
    f.write(f"variable zint equal {z_top_c + 0.77}\nvariable zmax equal {zmax}\n"
            f"variable area equal {Lx * Ly}\n")
print(len(atoms), "atoms; Lx, Ly =", round(Lx, 2), round(Ly, 2))
