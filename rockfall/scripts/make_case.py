#!/usr/bin/env python3
"""Write the particles and the grid of a block resting on a flat layer.

The layer follows the grid and gravity is tilted by the slope angle, which is the same physics as
a block on an incline. Every particle carries the integer field "body": 0 for the layer, 1 for the
block. Only the Python standard library is needed.

Example: python3 rockfall/scripts/make_case.py rockfall/cases/no_contact_baseline --angle 30
"""
import argparse
import gzip
import json
import math
from pathlib import Path

parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
parser.add_argument("case", type=Path, help="folder that receives DATA.json.gz")
parser.add_argument("--angle", type=float, default=30.0, help="slope angle [degrees]")
parser.add_argument("--h", type=float, default=0.025, help="grid spacing [m]")
parser.add_argument("--ppc", type=int, default=2, help="particles per cell in each direction")
parser.add_argument("--young", type=float, default=5.0e7, help="Young's modulus [Pa]")
args = parser.parse_args()

# Geometry [m] and material (SI units). Lengths must be multiples of h.
DOMAIN = (4.0, 1.5)
LAYER_HEIGHT = 0.5
BLOCK = (0.5, 1.0, 0.5)  # left edge, width, height; it starts in contact with the layer
RHO, NU, G = 2500.0, 0.3, 9.81

h, ppc = args.h, args.ppc
for length in (*DOMAIN, LAYER_HEIGHT, *BLOCK):
    if abs(length / h - round(length / h)) > 1e-9:
        parser.error(f"--h must divide {length} m exactly")
nx, ny = round(DOMAIN[0] / h), round(DOMAIN[1] / h)


def fill(x0, y0, width, height):
    """Regular particles that fill a rectangle, ppc x ppc in every cell."""
    d = h / ppc
    return [(x0 + (i + 0.5) * d, y0 + (j + 0.5) * d)
            for i in range(round(width / d)) for j in range(round(height / d))]


layer = fill(0.0, 0.0, DOMAIN[0], LAYER_HEIGHT)
block = fill(BLOCK[0], LAYER_HEIGHT, BLOCK[1], BLOCK[2])
points = layer + block
n = len(points)
volume = (h / ppc) ** 2  # per unit thickness

# The solver expects every field below, also those of the fracture model, which stays switched off
# (ph_field_p = 1 means intact material).
values = {
    "rho_p": RHO, "V_p": volume, "M_p": RHO * volume, "Young_p": args.young, "Poisson_p": NU,
    "b_x_p": G * math.sin(math.radians(args.angle)),
    "b_y_p": -G * math.cos(math.radians(args.angle)),
    "ph_field_p": 1.0, "ell0_p": 3 * h, "Gc_p": 1.0, "Gc_II_p": 1.0, "sigmac_p": 1.0,
}
zeros = """t_x_p t_y_p f_ext_x_p f_ext_y_p k_p H_p H_I_p H_II_p ux_p uy_p vx_p vy_p mom_x_p mom_y_p
    Dux_p Duy_p eps_xx_p eps_yy_p gamma_xy_p sigma_xx_p sigma_yy_p sigma_xy_p f_ext_penalty_x_p
    f_ext_penalty_y_p f_int_penalty_x_p f_int_penalty_y_p f_int_x_p f_int_y_p weak_bc_x_val
    weak_bc_x_penalty_param weak_bc_y_val weak_bc_y_penalty_param""".split()

# Grid nodes are numbered column by column, from the bottom up.
nodes = [(i * h, j * h) for i in range(nx + 1) for j in range(ny + 1)]
node_fields = """Dux Duy ux uy vx_g vy_g mom_x_g mom_y_g f_ext_x_g f_ext_y_g f_int_x_g f_int_y_g f_ph_g
    ph_field_g M_g f_ext_penalty_x_g f_ext_penalty_y_g f_int_penalty_x_g f_int_penalty_y_g""".split()

# The layer is fixed at the bottom, and its two sides cannot move horizontally.
tol = 1e-9
bottom = [y < tol for _, y in nodes]
sides = [(x < tol or x > DOMAIN[0] - tol) and y < LAYER_HEIGHT + tol for x, y in nodes]

data = {
    "num_particles": n,
    "x": [p[0] for p in points],
    "y": [p[1] for p in points],
    "dprops": {**{k: [v] * n for k, v in values.items()}, **{k: [0.0] * n for k in zeros}},
    "iprops": {"labels": list(range(n)), "body": [0] * len(layer) + [1] * len(block),
               "weak_bc_x": [0] * n, "weak_bc_y": [0] * n},
    "grid_properties": {"nx": nx, "ny": ny, "hx": h, "hy": h},
    "node_info": {"bc_x": [int(b or s) for b, s in zip(bottom, sides)],
                  "bc_y": [int(b) for b in bottom]},
    "grid_vars": {"x_g": [p[0] for p in nodes], "y_g": [p[1] for p in nodes],
                  **{k: [0.0] * len(nodes) for k in node_fields}},
}

args.case.mkdir(parents=True, exist_ok=True)
with gzip.open(args.case / "DATA.json.gz", "wt") as f:
    json.dump(data, f)
print(f"{n} particles ({len(block)} in the block), {nx} x {ny} cells -> {args.case}/DATA.json.gz")
