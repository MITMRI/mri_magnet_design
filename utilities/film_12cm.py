"""
What magnet viewing film shows on a filled plate, and whether a wrongly turned block is visible on it.

The film (nickel flakes in capsules) aligns with the field direction but not its sign: flakes lying flat (field
in the film plane) look bright, flakes on edge (field through the film) look dark. Modelled as
brightness = 1 - (Bn/|B|)^2. Pockets are open on the top face with blocks flush, so the film lies on the blocks'
top faces; the plate is checked alone right after filling (no other plates near).

For one plate it draws the film for the correct fill and with one block turned 90 and 180 deg about its long
axis (the only mistakes a square pocket allows), whole plate and a close-up of the wrong block.

    python utilities/film_12cm.py designs/12cm_bore200/placements.csv [--z 166.2] [--gap 0.3]
"""
import argparse

import magpylib as magpy
import matplotlib
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Polygon
from scipy.spatial.transform import Rotation as R

matplotlib.use('Agg')
DIM = np.array([12.7, 12.7, 25.4])
BR = 1300.0

ap = argparse.ArgumentParser()
ap.add_argument('csv')
ap.add_argument('--z', type=float)
ap.add_argument('--gap', type=float, default=0.3, help='film height above the block top faces, mm')
ap.add_argument('--block', type=int, default=None, help='index (within the plate) of the block to turn; default random')
ap.add_argument('--seed', type=int, default=None)
ap.add_argument('--ring', type=int, default=None, help='pick the random block on this ring (0 = innermost)')
a = ap.parse_args()

df = pd.read_csv(a.csv)
df['zk'] = df.z.round(1)
z = df.zk.value_counts().idxmax() if a.z is None else a.z
s = df[df.zk == round(z, 1)].reset_index(drop=True)
s['r'] = np.hypot(s.x, s.y)
if a.block is None:
    pool = s.index.values
    if a.ring is not None:
        pool = s.index[s.r.round(1) == np.sort(s.r.round(1).unique())[a.ring]].values
    a.block = int(np.random.default_rng(a.seed).choice(pool))
k = a.block
print(f'turning block {k} at r = {s.r[k]:.1f} mm, angle {np.degrees(np.arctan2(s.y[k], s.x[k])):.1f} deg')
zf = DIM[2] / 2 + a.gap          # film plane relative to the block centres


def film(rots, X, Y):
    pts = np.c_[X.ravel(), Y.ravel(), np.full(X.size, zf)]
    B = np.zeros_like(pts)
    for c in range(0, len(pts), 30_000):
        p = pts[c:c + 30_000]
        B[c:c + 30_000] = magpy.getB('Cuboid', observers=np.tile(p, (len(s), 1)),
                                     position=np.repeat(np.c_[s.x, s.y, np.zeros(len(s))], len(p), 0),
                                     orientation=R.from_euler('z', np.repeat(rots, len(p))[:, None], degrees=True),
                                     magnetization=(BR, 0, 0), dimension=DIM).reshape(len(s), len(p), 3).sum(0)
    n = B[:, 2] / np.linalg.norm(B, axis=1)
    return (1 - n ** 2).reshape(X.shape)


cases = [('correct', s.rot_z_deg.values.copy())]
for d in (90, 180):
    r = s.rot_z_deg.values.copy()
    r[k] += d
    cases.append((f'block turned {d} deg', r))

L = 170
xs = np.arange(-L, L, 0.6)
XW, YW = np.meshgrid(xs, xs)
cx, cy = s.x[k], s.y[k]
h = 32
zs = np.arange(-h, h, 0.15)
XZ, YZ = np.meshgrid(cx + zs, cy + zs)

cmap = matplotlib.colors.LinearSegmentedColormap.from_list('film', ['#0b2a12', '#bfe8a0'])
fig, ax = plt.subplots(2, 3, figsize=(16, 11), dpi=130)
for j, (name, rots) in enumerate(cases):
    for i, (X, Y) in enumerate(((XW, YW), (XZ, YZ))):
        F = film(rots, X, Y)
        A = ax[i, j]
        A.imshow(F, origin='lower', extent=(X.min(), X.max(), Y.min(), Y.max()), cmap=cmap, vmin=0, vmax=1)
        for b in range(len(s)):
            t = np.deg2rad(rots[b])
            M = np.array([[np.cos(t), -np.sin(t)], [np.sin(t), np.cos(t)]])
            sq = (M @ (np.array([[-1, -1], [1, -1], [1, 1], [-1, 1]]) * DIM[0] / 2).T).T + [s.x[b], s.y[b]]
            A.add_patch(Polygon(sq, fill=False, ec='white', lw=0.3 if i == 0 else 0.8, alpha=0.5,
                                ls='-' if b != k or j == 0 else '--'))
            if i == 1 and abs(s.x[b] - cx) < h and abs(s.y[b] - cy) < h:
                d = M @ [4, 0]
                A.annotate('', xy=(s.x[b] + d[0], s.y[b] + d[1]), xytext=(s.x[b] - d[0], s.y[b] - d[1]),
                           arrowprops=dict(arrowstyle='-|>', lw=1, color='#ff5a5a' if b == k and j else 'white'))
        if i == 0:
            A.add_patch(Polygon([[cx - h, cy - h], [cx + h, cy - h], [cx + h, cy + h], [cx - h, cy + h]],
                                fill=False, ec='#ffcc33', lw=1))
            A.set_title(f'{name}: whole plate', fontsize=11)
        else:
            A.set_xlim(cx - h, cx + h)
            A.set_ylim(cy - h, cy + h)
            A.set_title(f'{name}: close-up (arrows = magnetization)', fontsize=11)
        A.set_xticks([])
        A.set_yticks([])
fig.suptitle(f'Magnet viewing film on plate z = {z:+g} mm ({len(s)} blocks), {a.gap:g} mm above the block faces. '
             f'Bright = field along the film, dark = field through it. Dashed = the wrong block.', fontsize=12)
fig.tight_layout()
out = a.csv.rsplit('/', 1)[0] + f'/film_z{z:+g}_block{k}.png'
fig.savefig(out, facecolor='white')
print(out)
