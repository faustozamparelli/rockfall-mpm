#!/usr/bin/env python3
"""Write the input of a simulation: a block on a layer (flat surface) or on a slope.

On a flat surface gravity is tilted by the slope angle, which is the same physics as a block on an
incline. Every particle carries the integer field "body": 0 for the layer or slope, 1 for the block.
Only the Python standard library is needed.

Examples:
  python3 rockfall/scripts/make_case.py rockfall/cases/no_contact_baseline
  python3 rockfall/scripts/make_case.py rockfall/cases/V5 --test V5
  python3 rockfall/scripts/make_case.py rockfall/cases/V5_fine --test V5 --h 0.0125
"""
import argparse
import gzip
import json
import math
import re
from pathlib import Path

# The tests of doc/specification.md, section 8:
#   angle [degrees], friction mu, gap under the block [m], end time [s], gravity ramp [s], real slope
# The ramp brings gravity in slowly, so that the bodies settle. In V6 the angle
# is the difference from arctan(mu), where sliding starts. Tests that start with a fall have no
# ramp, because their exact solution and their energy balance need constant gravity.
TESTS = {
    "V1": (0.0, 0.0, 0.25, 0.2, 0.0, False),
    "V2": (0.0, 0.3, 0.0, 0.3, 0.1, False),
    "V3": (0.0, 0.0, 0.1, 0.4, 0.0, False),
    "V3b": (30.0, 0.0, 0.0, 0.5, 0.1, False),
    "V4": (20.0, 0.5, 0.0, 0.5, 0.1, False),
    "V5": (30.0, 0.3, 0.0, 0.5, 0.1, False),
    **{f"V6_{d:+d}": (d, 0.5, 0.0, 0.5, 0.1, False) for d in (-2, -1, 1, 2)},
    "V7_stick": (20.0, 0.5, 0.0, 0.5, 0.1, True),
    "V7_slide": (30.0, 0.3, 0.0, 0.5, 0.1, True),
    "V8": (30.0, 0.3, 0.2, 0.8, 0.0, True),
}

parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
parser.add_argument("case", type=Path, help="folder that receives DATA.json.gz")
parser.add_argument("--test", choices=TESTS, metavar="NAME",
                    help="test to set up, which also writes config.json: " + ", ".join(TESTS))
parser.add_argument("--angle", type=float, help="slope angle [degrees], instead of that of the test")
parser.add_argument("--mu", type=float, help="friction coefficient, instead of that of the test")
parser.add_argument("--h", type=float, default=0.025, help="grid spacing [m]")
parser.add_argument("--ppc", type=int, default=2, help="particles per cell in each direction")
parser.add_argument("--young", type=float, default=5.0e7, help="Young's modulus [Pa]")
args = parser.parse_args()
if args.mu is not None and not args.test:
    parser.error("--mu goes in config.json, which is written only with --test")

angle, mu, gap, end_time, ramp, real_slope = TESTS[args.test or "V3b"]
mu = mu if args.mu is None else args.mu
if args.angle is not None:
    angle = args.angle
elif (args.test or "").startswith("V6"):
    angle += math.degrees(math.atan(mu))
angle = math.radians(angle)

# Geometry [m] and material (SI units). Lengths must be multiples of h.
WIDTH, HEIGHT = 4.0, 1.5
LAYER_HEIGHT = 0.5  # of the flat layer, and of the slope at its lower end
BLOCK = (0.5, 1.0, 0.5)  # distance from the upper end, width, height
RHO, NU, G = 2500.0, 0.3, 9.81

h, ppc = args.h, args.ppc
d = h / ppc  # distance between particles
for length in (WIDTH, HEIGHT, LAYER_HEIGHT, gap, *BLOCK):
    if abs(length / h - round(length / h)) > 1e-9:
        parser.error(f"--h must divide {length} m exactly")

# A real slope goes down to the right, with vertical gravity. Otherwise the surface is flat.
turn, tilt = (angle, 0.0) if real_slope else (0.0, angle)
top = LAYER_HEIGHT + WIDTH * math.tan(turn)  # height of the surface at the left side
nx = round(WIDTH / h)
ny = math.ceil((top + HEIGHT - LAYER_HEIGHT) / h - 1e-9)


def surface(x):
    return top - x * math.tan(turn)


# The layer, column by column: particles are spread evenly between the bottom and the surface, so that
# they follow the slope and fill the grid up to its sides. Volumes are per unit thickness.
layer, volumes = [], []
for i in range(round(WIDTH / d)):
    x = (i + 0.5) * d
    rows = round(surface(x) / d)
    spacing = surface(x) / rows
    layer += [(x, (j + 0.5) * spacing) for j in range(rows)]
    volumes += [d * spacing] * rows

# The block, turned with the surface: s is the distance along it from the left side, n the height above
block = []
for i in range(round(BLOCK[1] / d)):
    for j in range(round(BLOCK[2] / d)):
        s, n = BLOCK[0] + (i + 0.5) * d, gap + (j + 0.5) * d
        block.append((s * math.cos(turn) + n * math.sin(turn),
                      top - s * math.sin(turn) + n * math.cos(turn)))
volumes += [d * d] * len(block)

points = layer + block
n = len(points)

# The solver expects every field below, also those of the fracture model, which stays switched off
# (ph_field_p = 1 means intact material).
values = {
    "rho_p": RHO, "Young_p": args.young, "Poisson_p": NU,
    "b_x_p": G * math.sin(tilt),
    "b_y_p": -G * math.cos(tilt),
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

# The layer is fixed at the bottom, and its two sides cannot move horizontally. A real slope crosses
# the cells, so in the cells along the sides it also reaches nodes above its surface.
tol = 1e-9
reach = h * (1.0 + math.tan(turn)) if real_slope else tol
bottom = [y < tol for _, y in nodes]
sides = [(x < tol or x > WIDTH - tol) and y < surface(x) + reach for x, y in nodes]

data = {
    "num_particles": n,
    "x": [p[0] for p in points],
    "y": [p[1] for p in points],
    "dprops": {**{k: [v] * n for k, v in values.items()}, **{k: [0.0] * n for k in zeros},
               "V_p": volumes, "M_p": [RHO * v for v in volumes]},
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
if args.test:
    # Settings of the baseline case, with those of the test. The original solver ignores "mu".
    baseline = Path(__file__).resolve().parent.parent / "cases/no_contact_baseline/config.json"
    config = json.loads(re.sub(r"//.*", "", baseline.read_text()))
    # The largest stable step falls with the grid spacing and the speed of sound
    dt = config["dt"] * (h / 0.025) * math.sqrt(5.0e7 / args.young)
    steps = round(end_time / dt)
    config.update(dt=dt, n_time_it=steps, gravity_ramp_steps=round(ramp / dt),
                  export_every_steps=max(1, steps // 50), mu=mu)
    (args.case / "config.json").write_text(json.dumps(config, indent=2) + "\n")

print(f"{n} particles ({len(block)} in the block), {nx} x {ny} cells -> {args.case}/DATA.json.gz")
