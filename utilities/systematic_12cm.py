"""
Systematic (correlated) build errors that the per-block Monte Carlo in tolerance_12cm.py does not cover: a printed
plate that is uniformly scaled (FDM shrinkage), every ring radius off by the same amount, one ring's radius off, plate
z positions off. Exact magpylib field of ideal blocks, ppm peak-to-peak of Bx on the 120 mm sphere (20,000 points).
Shimming removes these errors along with the random ones; this shows how much each costs before the shim.

    python utilities/systematic_12cm.py designs/12cm_fdm_72mT/placements.csv
"""

import argparse
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
import field_design_12cm as fd  # noqa: E402
from types import SimpleNamespace  # noqa: E402


def load(csv):
    df = pd.read_csv(csv)
    df['r'] = np.hypot(df.x, df.y); df['rr'] = df.r.round(3); df['zz'] = df.z.round(4)
    zm = df.groupby('zz').z.mean()
    return [dict(r=g.r.mean(), z=float(zm[k[0]]), n=len(g)) for k, g in df[df.z > -1e-9].groupby(['zz', 'rr'])]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('placements')
    ap.add_argument('--sphere-d', type=float, default=120)
    a = ap.parse_args()
    geo = SimpleNamespace(a=12.7, h=25.4, br=1300)
    rings = load(a.placements)
    P = fd.sphere_points(20000, a.sphere_d / 2)

    def ev(rs):                                                         # ring_field adds each ring's mirror at -z
        B = sum(fd.ring_field(geo, q['r'], q['z'], q['n'], P) for q in rs)
        return B.mean(), fd.ppm(B)

    b0, p0 = ev(rings)
    print(f'ideal: {b0:.3f} mT, {p0:.1f} ppm ({sum(q["n"] * (2 if q["z"] > 1e-9 else 1) for q in rings)} blocks)\n')
    print('Uniform scale of every plate (x, y; z positions kept), e.g. FDM shrinkage not compensated:')
    for s in (-0.5, -0.3, -0.2, -0.1, 0.1, 0.2, 0.3, 0.5):
        b, p = ev([dict(q, r=q['r'] * (1 + s / 100)) for q in rings])
        print(f'  {s:+.1f}% ({s / 100 * 140:+.2f} mm at r 140): {b:.3f} mT ({(b / b0 - 1) * 100:+.2f}%), {p:7.1f} ppm')
    print('\nEvery ring radius off by the same amount:')
    for dr in (-0.2, -0.1, -0.05, 0.05, 0.1, 0.2):
        b, p = ev([dict(q, r=q['r'] + dr) for q in rings])
        print(f'  {dr:+.2f} mm: {b:.3f} mT, {p:7.1f} ppm')
    print('\nOne ring (both mirrored plates) radius +0.1 mm / -0.1 mm:')
    for i, q in enumerate(rings):
        res = []
        for dr in (0.1, -0.1):
            rs = [dict(x) for x in rings]; rs[i]['r'] += dr
            res.append(ev(rs)[1])
        print(f'  z {q["z"]:+7.2f}, {q["n"]:2d} @ r {q["r"]:6.2f}: {res[0]:7.1f} / {res[1]:7.1f} ppm')
    print('\nPlate stack z positions scaled (stack of plates printed long/short), and one plate pair +-0.1 mm:')
    for s in (-0.3, -0.1, 0.1, 0.3):
        b, p = ev([dict(q, z=q['z'] * (1 + s / 100)) for q in rings])
        print(f'  stack {s:+.1f}%: {b:.3f} mT, {p:7.1f} ppm')
    for z in sorted({q['z'] for q in rings if q['z'] > 1e-9}):
        res = []
        for dz in (0.1, -0.1):
            res.append(ev([dict(q, z=q['z'] + dz) if abs(q['z'] - z) < 1e-6 else q for q in rings])[1])
        print(f'  plates +-{z:.2f} moved outward/inward 0.1 mm: {res[0]:7.1f} / {res[1]:7.1f} ppm')


if __name__ == '__main__':
    main()
