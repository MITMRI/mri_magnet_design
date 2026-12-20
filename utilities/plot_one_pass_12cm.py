#!/usr/bin/env python3
"""Pictures of a one-pass shim from shim_one_pass_12cm.py:

  layout png  every ring at true size: 1/8" and 1/16" cubes, magnetization arrows, rod holes (any layout)
  field png   Bx over the DSV surface (ppm, equal-area map) unshimmed and shimmed, real cubes, one installation
              (simulated builds only)

  python utilities/plot_one_pass_12cm.py designs/12cm_fdm_72mT/placements.csv LAYOUT.csv --layout-png layout.png
  python utilities/plot_one_pass_12cm.py designs/12cm_fdm_72mT/placements.csv LAYOUT.csv --build 2 --build-seed 2 \
      --field-png field.png --layout-png layout.png
"""
import argparse, os, sys
import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Circle

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import shim_12cm as sh
import shim_two_pass_12cm as tp
import shim_one_pass_12cm as op

INK, MUTED, BIG, SMALL = '#1f2328', '#6e7781', '#57606a', '#c4314b'

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument('csv')
ap.add_argument('layout')
ap.add_argument('--build', type=int, default=0)
ap.add_argument('--build-seed', type=int, default=1)
ap.add_argument('--seed', type=int, default=7, help='error draw for the cubes')
ap.add_argument('--field-png', help='field picture (simulated builds only; omit for a layout from a measured map)')
ap.add_argument('--layout-png', required=True)
a = ap.parse_args()
tag = f'b{a.build}' + (f's{a.build_seed}' if a.build_seed != 1 else '')
lay = pd.read_csv(a.layout)
rings = tp.Rings(a.csv)
nb, ns = int((lay.size_mm > 2).sum()), int((lay.size_mm < 2).sum())

nu, nv = 90, 180
u = (np.arange(nu) + 0.5) / nu * 2 - 1
v = (np.arange(nv) + 0.5) / nv * 2 * np.pi - np.pi
U, V = np.meshgrid(u, v, indexing='ij')
s_ = np.sqrt(1 - U ** 2)
P = 60 * np.c_[s_.ravel() * np.cos(V.ravel()), s_.ravel() * np.sin(V.ravel()), U.ravel()]
if a.field_png:
    _, _, _, builds = sh.as_built(a.csv, 1300, 3.0, 1.5, 0.1, [P], a.build_seed, a.build + 1)
    (B,), _, _ = builds[a.build]
    B1 = B + op.bx_real(rings, lay.ring.to_numpy(), np.deg2rad(lay.phi_deg.to_numpy()), np.deg2rad(lay.psi_deg.to_numpy()),
                        lay.size_mm.to_numpy(float), P, np.random.default_rng(a.seed))

    fig, axs = plt.subplots(1, 2, figsize=(11.5, 4.6), constrained_layout=True)
    for ax, F, name in zip(axs, (B, B1), ('unshimmed', f'shimmed, one pass ({nb} x 1/8" + {ns} x 1/16")')):
        d = 1e6 * (F - F.mean()) / F.mean()
        lim = np.abs(d).max()
        im = ax.imshow(d.reshape(nu, nv), origin='lower', extent=(-180, 180, -60, 60), aspect='auto', cmap='RdBu_r',
                       vmin=-lim, vmax=lim)
        ax.set_title(f'{name}: {d.max() - d.min():.0f} ppm peak to peak', fontsize=10, color=INK)
        ax.set_xlabel('angle around the bore from +x (= B0), deg', fontsize=8.5)
        ax.set_ylabel('z on the sphere, mm (equal area)', fontsize=8.5)
        fig.colorbar(im, ax=ax, shrink=0.85, label='ppm')
    fig.suptitle(f'Bx over the 120 mm DSV surface, as-built build {tag} (blocks +-3% Br, +-1.5 deg, +-0.1 mm; real shim '
                 f'cubes, one installation; each panel on its own colour scale)', fontsize=10, color=INK)
    fig.savefig(a.field_png, dpi=130)

n = rings.n
fig, axs = plt.subplots(2, (n + 1) // 2, figsize=(3.3 * ((n + 1) // 2), 7.4), constrained_layout=True)
for k, ax in enumerate(axs.ravel()):
    if k >= n:
        ax.axis('off'); continue
    for rr in (tp.RING_OD / 2, tp.RING_ID / 2):
        ax.add_patch(Circle((0, 0), rr, fill=False, lw=0.6, color=MUTED))
    for rp in np.arange(tp.N_RODS) * 2 * np.pi / tp.N_RODS:
        ax.add_patch(Circle((tp.RR * np.cos(rp), tp.RR * np.sin(rp)), tp.ROD_D / 2, color=MUTED))
    q = lay[lay.ring == k]
    for _, c in q.iterrows():
        ph, ps, s = np.deg2rad(c.phi_deg), np.deg2rad(c.psi_deg), c.size_mm
        cx, cy = tp.RR * np.cos(ph), tp.RR * np.sin(ph)
        sq = np.array([[-1, -1], [1, -1], [1, 1], [-1, 1]]) * s / 2
        rot = np.array([[np.cos(ps), -np.sin(ps)], [np.sin(ps), np.cos(ps)]])
        col = BIG if s > 2 else SMALL
        ax.add_patch(Polygon(sq @ rot.T + [cx, cy], closed=True, color=col, lw=0))
        L = 9 if s > 2 else 6
        ax.annotate('', xy=(cx + L * np.cos(ps), cy + L * np.sin(ps)), xytext=(cx, cy),
                    arrowprops=dict(arrowstyle='->', lw=0.6, color=col))
    ax.set_title(f'ring {k}, cubes at z {rings.tops[k] - tp.TOP_GAP:+.1f} (top)\n{int((q.size_mm > 2).sum())} x 1/8", '
                 f'{int((q.size_mm < 2).sum())} x 1/16"', fontsize=8.5, color=INK)
    ax.set_xlim(-108, 108); ax.set_ylim(-108, 108); ax.set_aspect('equal'); ax.axis('off')
fig.suptitle(f'One-pass shim, build {tag}: {nb} x 1/8" B222 (grey) + {ns} x 1/16" B111 (red) at r {tp.RR:g} mm in '
             f'rings OD {tp.RING_OD:g} / ID {tp.RING_ID:g}; true size, arrows = magnetization, grey dots = M2 rod '
             f'holes; +x = B0 to the right', fontsize=10, color=INK)
fig.savefig(a.layout_png, dpi=130)
print('wrote', *[f for f in (a.field_png, a.layout_png) if f])
