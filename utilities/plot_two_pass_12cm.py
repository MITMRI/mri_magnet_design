#!/usr/bin/env python3
"""Pictures of a two-pass shim from shim_two_pass_12cm.py, for one simulated build:

  field_<tag>.png   Bx over the DSV surface (ppm, equal-area map) unshimmed, after pass 1 and after pass 2, real cubes
                    (pass 1 with the error draw pass 2 was designed on, pass 2 with one fresh draw)
  layout_<tag>.png  every ring at true size: 1/8" (pass 1) and 1/16" (pass 2) cubes, magnetization arrows, rod holes

  python utilities/plot_two_pass_12cm.py designs/12cm_fdm_72mT/placements.csv designs/12cm_fdm_72mT/shim_two_pass --build 2
"""
import argparse, os, sys
import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Circle

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import shim_12cm as sh
import shim_two_pass_12cm as tp

INK, MUTED, BIG, SMALL = '#1f2328', '#6e7781', '#57606a', '#c4314b'

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument('csv')
ap.add_argument('shim_dir')
ap.add_argument('--build', type=int, default=2)
ap.add_argument('--build-seed', type=int, default=1)
ap.add_argument('--installed-draw', type=int, default=0)
ap.add_argument('--seed', type=int, default=7, help='error draw for the pass 2 cubes')
a = ap.parse_args()
tag = f'b{a.build}' + (f's{a.build_seed}' if a.build_seed != 1 else '')
lay = pd.read_csv(os.path.join(a.shim_dir, f'pass2_{tag}.csv'))
rings = tp.Rings(a.csv)

# equal-area grid on the DSV surface (cos-theta x phi)
nu, nv = 90, 180
u = (np.arange(nu) + 0.5) / nu * 2 - 1
v = (np.arange(nv) + 0.5) / nv * 2 * np.pi - np.pi
U, V = np.meshgrid(u, v, indexing='ij')
s_ = np.sqrt(1 - U ** 2)
P = 60 * np.c_[s_.ravel() * np.cos(V.ravel()), s_.ravel() * np.sin(V.ravel()), U.ravel()]   # u = z / 60
_, _, _, builds = sh.as_built(a.csv, 1300, 3.0, 1.5, 0.1, [P], a.build_seed, a.build + 1)
(B,), _, _ = builds[a.build]
p1, p2 = lay[lay.new_in_pass == 0], lay[lay.new_in_pass == 2]
irng = np.random.default_rng(5000 + a.installed_draw)
B1 = B.copy()
for s in np.unique(p1.size_mm):
    q = p1[p1.size_mm == s]
    B1 += tp.perturbed_field(rings, q.ring.to_numpy(), np.deg2rad(q.phi_deg.to_numpy()), np.deg2rad(q.psi_deg.to_numpy()),
                             s, [P], irng)[0]
B2 = B1 + tp.perturbed_field(rings, p2.ring.to_numpy(), np.deg2rad(p2.phi_deg.to_numpy()), np.deg2rad(p2.psi_deg.to_numpy()),
                             p2.size_mm.iloc[0], [P], np.random.default_rng(a.seed))[0]

fig, axs = plt.subplots(1, 3, figsize=(16, 4.6), constrained_layout=True)
for ax, F, name in zip(axs, (B, B1, B2), ('unshimmed', f'after pass 1 ({len(p1)} x 1/8")',
                                          f'after pass 2 (+ {len(p2)} x 1/16")')):
    d = 1e6 * (F - F.mean()) / F.mean()
    lim = np.abs(d).max()
    im = ax.imshow(d.reshape(nu, nv), origin='lower', extent=(-180, 180, -60, 60), aspect='auto', cmap='RdBu_r',
                   vmin=-lim, vmax=lim)
    ax.set_title(f'{name}: {d.max() - d.min():.0f} ppm peak to peak', fontsize=10, color=INK)
    ax.set_xlabel('angle around the bore from +x (= B0), deg', fontsize=8.5)
    ax.set_ylabel('z on the sphere, mm (equal area)', fontsize=8.5)
    fig.colorbar(im, ax=ax, shrink=0.85, label='ppm')
fig.suptitle(f'Bx over the 120 mm DSV surface, as-built build {tag} (blocks +-3% Br, +-1.5 deg, +-0.1 mm; real shim '
             f'cubes, one installation; each panel on its own colour scale)', fontsize=10.5, color=INK)
fig.savefig(os.path.join(a.shim_dir, f'field_{tag}.png'), dpi=130)

# layout, ring by ring, true size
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
    nb, ns = int((q.size_mm > 2).sum()), int((q.size_mm < 2).sum())
    ax.set_title(f'ring {k}, cubes at z {rings.tops[k] - tp.TOP_GAP:+.1f} (top)\n{nb} x 1/8", {ns} x 1/16"', fontsize=8.5,
                 color=INK)
    ax.set_xlim(-108, 108); ax.set_ylim(-108, 108); ax.set_aspect('equal'); ax.axis('off')
fig.suptitle(f'Two-pass shim, build {tag}: {int((lay.size_mm > 2).sum())} x 1/8" B222 (grey, pass 1) + '
             f'{int((lay.size_mm < 2).sum())} x 1/16" B111 (red, pass 2) at r {tp.RR:g} mm in rings OD {tp.RING_OD:g} / '
             f'ID {tp.RING_ID:g}; true size, arrows = magnetization, grey dots = M2 rod holes; +x = B0 to the right',
             fontsize=10, color=INK)
fig.savefig(os.path.join(a.shim_dir, f'layout_{tag}.png'), dpi=130)
print('wrote', f'field_{tag}.png', f'layout_{tag}.png')
