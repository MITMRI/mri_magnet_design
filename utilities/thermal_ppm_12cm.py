"""Homogeneity change of designs/12cm_72mT when the magnets warm unevenly (Br -0.12 %/K, main blocks and shim cubes).

For each temperature pattern: the B0 shift, the added peak-to-peak of Bx over the 120 mm sphere surface, and what is
left after removing the parts that can be cancelled live (B0 by re-tuning the frequency, the linear terms by DC offsets
on the gradient coils). Patterns are functions of position, so the shim cubes (r 96.5, inside the main rings) get the
value the pattern gives at their radius: they are the warmest magnets.

    python utilities/thermal_ppm_12cm.py [--build 0 1 2]
"""
import argparse
import os
import sys

import magpylib as magpy
import numpy as np
from scipy.spatial.transform import Rotation

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from field_design_12cm import sphere_points  # noqa: E402

DESIGN = os.path.join(ROOT, 'designs/12cm_72mT')
TC = -0.0012           # Br per K: N42SH and N42 are both about -0.11 to -0.12 %/K
BR = 1300              # mT, main blocks and shim cubes


def each_bx(pos, rot_deg, dim, S):
    """Bx (mT) at S of each magnet separately, magnetized along its local x, rotated about z."""
    out = np.empty((len(pos), len(S)))
    for i, (p, a) in enumerate(zip(pos, rot_deg)):          # one at a time: low memory
        out[i] = magpy.getB('Cuboid', observers=S, position=p, orientation=Rotation.from_euler('z', a, degrees=True),
                            magnetization=(BR, 0, 0), dimension=dim)[:, 0]
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--build', type=int, nargs='+', default=[0, 1, 2], help='shim layouts (shim_3.175mm/b<i>_cubes.csv)')
    ap.add_argument('--points', type=int, default=4000)
    a = ap.parse_args()

    S = sphere_points(a.points, 60.0)
    X = np.c_[np.ones(len(S)), S]                           # constant + linear: what B0 re-tuning and gradient offsets cancel
    P = np.loadtxt(os.path.join(DESIGN, 'placements.csv'), delimiter=',', skiprows=1)
    Gm = each_bx(P[:, :3], P[:, 3], (12.7, 12.7, 25.4), S)
    pm = P[:, :3]
    rm = np.hypot(pm[:, 0], pm[:, 1])
    r_in, r_out = rm.min(), rm.max()
    z_lo, z_hi = pm[:, 2].min(), pm[:, 2].max()
    y_lo, y_hi = pm[:, 1].min(), pm[:, 1].max()             # +y points down (mri_cad orientation)

    # temperature patterns, K, as functions of (x, y, z) in mm
    radial = lambda p: (r_out - np.hypot(p[:, 0], p[:, 1])) / (r_out - r_in)
    axial = lambda p: (p[:, 2] - z_lo) / (z_hi - z_lo)
    even = lambda p: (p[:, 2] / z_hi) ** 2
    vert = lambda p: (y_hi - p[:, 1]) / (y_hi - y_lo)       # top (y = y_lo) warmest
    one = lambda p: np.ones(len(p))
    # a guess at steady state with the fan on: inner ring +2 K, outer ring +0.6 K, +0.5 K toward one end, 0.3 K top-bottom
    guess = lambda p: 0.6 + 1.4 * radial(p) + 0.5 * axial(p) + 0.3 * vert(p)
    patterns = [
        ('uniform +1 K', one, one),
        ('radial: inner block ring +1 K, outer 0', radial, radial),
        ('axial: 1 K end to end', axial, axial),
        ('axial even: ends +1 K, centre 0', even, even),
        ('vertical: 1 K top to bottom', vert, vert),
        ('shim cubes only +1 K', lambda p: np.zeros(len(p)), one),
        ('guess, fan on', guess, guess),
        ('guess x2, weak fan', lambda p: 2 * guess(p), lambda p: 2 * guess(p)),
    ]

    for b in a.build:
        C = np.genfromtxt(os.path.join(DESIGN, f'shim_3.175mm/b{b}_cubes.csv'), delimiter=',', names=True)
        pc = np.c_[C['x'], C['y'], C['z']]
        Gc = each_bx(pc, C['psi_deg'], (3.175, 3.175, 3.175), S)
        b0 = Gm.sum(0).mean()
        print(f'\nbuild {b}: {len(pc)} shim cubes at r {np.hypot(pc[:, 0], pc[:, 1]).mean():.1f} mm, '
              f'their own Bx over the sphere {1e6 * np.ptp(Gc.sum(0)) / b0:.0f} ppm p-p; B0 {b0:.2f} mT')
        print(f'{"pattern":42s} {"B0 shift":>9s} {"added p-p":>10s} {"of it cubes":>12s} {"after B0+lin":>13s}  [ppm]')
        for name, fm, fc in patterns:
            dm = TC * (Gm * fm(pm)[:, None]).sum(0)
            dc = TC * (Gc * fc(pc)[:, None]).sum(0)
            d = dm + dc
            res = d - X @ np.linalg.lstsq(X, d, rcond=None)[0]
            f = 1e6 / b0
            print(f'{name:42s} {f * d.mean():9.0f} {f * np.ptp(d):10.1f} {f * np.ptp(dc):12.1f} {f * np.ptp(res):13.1f}')


if __name__ == '__main__':
    main()
