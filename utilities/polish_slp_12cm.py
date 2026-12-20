"""
Sequential-LP ppm polish of a finished design (magnet counts fixed): exact (magpylib) finite-difference Jacobian of Bx
wrt slice z and ring r on a quarter of the 20,000-point sphere (Bx is even in y and z), minimax LP in Gurobi inside a
trust region, B0 >= --b0, geometry kept. A step is accepted only if the exact 20k-point ppm drops; the trust region
grows on success and halves on failure. utilities/polish_ppm.py (SLSQP on a dipole model) stalls on designs whose
ppm moves ~10 ppm per 0.003 mm of one ring radius; this one does not.

    python utilities/polish_slp_12cm.py results/12cm_fdm/L345_p56_m0.5_g2.455.json \
        results/12cm_fdm/L345_p56_m0.5_g2.455_placements.csv --iters 40 --out designs/12cm_fdm_72mT/placements.csv

Rings are rebuilt from the placements CSV (the design JSON rounds radii to 0.01 mm, which alone can cost ~10 ppm).
"""
import sys, json, argparse, time
import os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import numpy as np, pandas as pd, gurobipy as gp
import field_design_12cm as fd
from types import SimpleNamespace

ap = argparse.ArgumentParser()
ap.add_argument('js'); ap.add_argument('csv'); ap.add_argument('--b0', type=float, default=72.0)
ap.add_argument('--zmax', type=float); ap.add_argument('--step', type=float, default=0.05)
ap.add_argument('--iters', type=int, default=40); ap.add_argument('--out')
a = ap.parse_args()
T0 = time.time()
log = lambda m: print(f'[{time.time() - T0:6.1f} s] {m}', flush=True)

js = json.load(open(a.js)); args = js['args']
geo = fd.Geometry(SimpleNamespace(**{k: args[k] for k in ('a', 'h', 'br', 'slice_wall', 'layer_wall', 'bore',
    'bore_wall', 'max_od', 'od_wall', 'max_length', 'ring_wall', 'sphere_d')}))
df = pd.read_csv(a.csv); df['r'] = np.hypot(df.x, df.y); df['rr'] = df.r.round(3); df['zz'] = df.z.round(4)
zm = df.groupby('zz').z.mean()
d = fd.Design(geo, [dict(r=g.r.mean(), z=float(zm[k[0]]), n=len(g)) for k, g in df[df.z > 0].groupby(['zz', 'rr'])])
geo.zmax = a.zmax if a.zmax else max(d.z)
P = fd.sphere_points(20000, args['sphere_d'] / 2)
P = P[(P[:, 1] >= -1e-9) & (P[:, 2] >= -1e-9)]      # Bx is even in y and z for these designs: a quarter is exact
Pf = fd.sphere_points(20000, args['sphere_d'] / 2)


def ringB(rg, z, r):
    return fd.ring_field(geo, r, z, rg['n'], P)


def full(d):
    B = d.field(Pf); return B.mean(), fd.ppm(B)


nz = len(d.z)
step = a.step
m0, p0 = full(d)
log(f'start {d.count()} magnets {m0:.4f} mT {p0:.3f} ppm, {len(P)} pts, geometry {d.constraints()[0].min():+.5f}')
best = p0
for it in range(a.iters):
    x = d.pack()
    parts = [ringB(rg, d.z[rg['k']], rg['r']) for rg in d.rings]
    B = sum(parts)
    J = np.zeros((len(P), len(x)))
    h = 1e-3
    for i, rg in enumerate(d.rings):
        dr = (ringB(rg, d.z[rg['k']], rg['r'] + h) - ringB(rg, d.z[rg['k']], rg['r'] - h)) / (2 * h)
        J[:, nz + i] = dr
        dz = (ringB(rg, d.z[rg['k']] + h, rg['r']) - ringB(rg, d.z[rg['k']] - h, rg['r'])) / (2 * h)
        if not (d.center and rg['k'] == 0):
            J[:, rg['k']] += dz
    g, G = d.constraints()
    m = gp.Model(); m.Params.OutputFlag = 0
    lo = -step * np.ones(len(x)); hi = step * np.ones(len(x))
    if d.center: lo[0] = hi[0] = 0
    dx = m.addMVar(len(x), lb=lo, ub=hi); t = m.addVar(lb=0)
    s = 1e3                                          # mT -> uT
    Bn = s * (B + J @ np.zeros(len(x)))
    mean = s * B.mean() + (s * J.mean(0)) @ dx
    Bl = s * B + (s * J) @ dx
    m.addConstr(Bl - mean <= t); m.addConstr(mean - Bl <= t)
    m.addConstr(mean >= s * a.b0)
    m.addConstr(G @ dx >= -g - 1e-6)
    m.setObjective(t); m.optimize()
    if m.Status != 2:
        log(f'iter {it}: LP status {m.Status}'); step /= 2; continue
    xn = x + dx.X
    e = d.copy(); e.unpack(xn)
    mn, pn = full(e)
    gn = e.constraints()[0].min()
    pred = 2 * t.X / (s * B.mean()) * 1e6
    if pn < best - 1e-3 and mn >= a.b0 and gn >= -1e-4:
        d, best = e, pn
        log(f'iter {it}: step {step:.4f} accepted: {mn:.4f} mT {pn:.3f} ppm (LP predicted {pred:.3f} on quarter), geo {gn:+.5f}')
        step = min(step * 1.5, 1.0)
    else:
        log(f'iter {it}: step {step:.4f} rejected: {mn:.4f} mT {pn:.3f} ppm (pred {pred:.3f}), geo {gn:+.5f}')
        step /= 2
        if step < 1e-4: break
m1, p1 = full(d)
log(f'final {d.count()} {m1:.4f} mT {p1:.3f} ppm len {2 * max(d.z) + geo.h:.2f}\n' + d.summary())
if a.out:
    d.ledger()[['x', 'y', 'z', 'rot_z_deg']].to_csv(a.out, index=False)
