"""Quick CAD of one printed holder plate: magnet pockets open on the top face, flat bottom face with
built-in washer pads around 6 M5 rod holes (rods cut straight through, ignoring the magnets).

python utilities/ring_plate_cad.py designs/12cm_bore200/placements.csv --z 166.2
Writes plate_z<z>.stl / .step next to the placements file (in cad/).
"""
import argparse
import os

import cadquery as cq
import numpy as np
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("placements")
ap.add_argument("--z", type=float, default=166.2, help="slice z (mm) to model")
ap.add_argument("--id", type=float, default=201.1, help="plate ID (mm)")
ap.add_argument("--od", type=float, default=325.0, help="plate OD (mm)")
ap.add_argument("--pitch", type=float, default=30.0, help="stack pitch: plate body + pad height (mm)")
ap.add_argument("--pad-h", type=float, default=1.0, help="washer pad height below the bottom face (mm)")
ap.add_argument("--pad-od", type=float, default=20.0, help="washer pad OD (mm)")
ap.add_argument("--hole", type=float, default=5.5, help="rod hole diameter (mm)")
ap.add_argument("--rods", type=int, default=6)
ap.add_argument("--rod-r", type=float, default=None, help="rod circle radius (default: mid wall)")
ap.add_argument("--block", type=float, default=12.7)
ap.add_argument("--block-len", type=float, default=25.4)
ap.add_argument("--clear", type=float, default=0.2, help="pocket clearance per side (mm)")
ap.add_argument("--vent", type=float, default=3.0, help="air vent hole diameter through each pocket floor (0 = none)")
a = ap.parse_args()

d = pd.read_csv(a.placements)
s = d[np.isclose(d.z, a.z, atol=0.05)]
assert len(s), f"no blocks at z={a.z}; slices: {sorted(d.z.unique())}"

body_t = a.pitch - a.pad_h
depth = a.block_len + a.clear
floor = body_t - depth
rod_r = a.rod_r if a.rod_r is not None else (a.id / 2 + a.od / 2) / 2
print(f"{len(s)} pockets, body {body_t:.2f} mm, floor {floor:.2f} mm, rods {a.rods} x d{a.hole} @ r{rod_r:.1f}")

# Body: bottom face at z=0, top (pocket side) at z=body_t
plate = cq.Workplane("XY").circle(a.od / 2).circle(a.id / 2).extrude(body_t)

# Washer pads below the bottom face
rod_pts = [(rod_r * np.cos(t), rod_r * np.sin(t)) for t in np.arange(a.rods) * 2 * np.pi / a.rods]
# 45 deg chamfer the full pad height: contact face is pad_od, flaring to pad_od + 2*pad_h where it meets the plate
for px, py in rod_pts:
    cone = cq.Solid.makeCone(a.pad_od / 2, a.pad_od / 2 + a.pad_h, a.pad_h,
                             cq.Vector(px, py, -a.pad_h), cq.Vector(0, 0, 1))
    plate = plate.union(cq.Workplane("XY").add(cone))

# Pockets, open on top
w = a.block + 2 * a.clear
cut = None
for x, y, r in zip(s.x, s.y, s.rot_z_deg):
    b = (cq.Workplane("XY").box(w, w, depth + 1, centered=(True, True, False))
         .rotate((0, 0, 0), (0, 0, 1), r).translate((x, y, floor)))
    cut = b if cut is None else cut.union(b)
plate = plate.cut(cut)

# Air vent through each pocket floor
if a.vent > 0:
    vents = (cq.Workplane("XY").workplane(offset=-a.pad_h - 1).pushPoints(list(zip(s.x, s.y)))
             .circle(a.vent / 2).extrude(floor + a.pad_h + 2))
    plate = plate.cut(vents)

# Rod holes straight through everything
holes = (cq.Workplane("XY").workplane(offset=-a.pad_h - 1).pushPoints(rod_pts)
         .circle(a.hole / 2).extrude(a.pitch + 2))
plate = plate.cut(holes)

out = os.path.join(os.path.dirname(a.placements), "cad")
os.makedirs(out, exist_ok=True)
stem = os.path.join(out, f"plate_z{a.z:+.1f}")
cq.exporters.export(plate, stem + ".stl", tolerance=0.02, angularTolerance=0.1)
cq.exporters.export(plate, stem + ".step")
print("wrote", stem + ".stl", stem + ".step")
