"""
Fewest-magnet, as-built-robust, short Halbach design for a 120 mm imaging sphere (same blocks, envelope and pipeline as
field_design_12cm.py).

Objectives, in priority order (each stage keeps the previous ones within a relative slack):
  1. fewest magnets with B0 >= --b0 and ideal peak-to-peak <= --ppm on the sphere
  2. smallest expected as-built inhomogeneity (block-to-block Br, magnetization-angle and position errors)
  3. shortest magnet length

As-built model: each block has independent zero-mean errors: Br scale (uniform +-br_tol), magnetization tilt (uniform on a
cap of half-angle ang_tol) and position (uniform +-pos_tol per axis). Linearized, the expected mean-square of the
de-meaned Bx error over the sphere surface is a sum over blocks of
    var_br |Gx|^2 + var_tilt (|Gy|^2 + |Gz|^2) + var_pos (|Dx|^2 + |Dy|^2 + |Dz|^2)
(G = de-meaned Bx of the block for unit magnetization along its local axes, D = its position derivatives), so it is
linear in the ring magnet counts and goes straight into the MILP. "as-built ppm rms" = 1e6 sqrt(that) / B0; the
peak-to-peak of a build is a few times larger (checked by Monte Carlo, utilities/tolerance_12cm.py).

Stage 0 first maximizes B0 without the floor (a feasible start is easy to find that way) and stops at the first design
>= --b0. A stage with no solution at its time limit resumes in --resume-chunk pieces instead of giving up; each stage
writes <out>_stage_<k>.json. The --margin (ppm held back for ring ripple) matters a lot near the length limit: at
345 mm, 72 mT needs margin <= 2 (margin 3 tops out at 70.96 mT, proven). If the exact 20k-point ppm still misses the
cap, utilities/polish_ppm.py nudges z and r (never longer) to minimize ppm at B0 >= --b0.

    python final_design_12cm.py out.xlsx --b0 72 --max-length 335 --margin 1 --sensors 1200
(designs/12cm_72mT; the sweep that chose it: utilities/engaging/sweep.sh)
"""

import argparse
from concurrent.futures import ProcessPoolExecutor
import json
import os
import time

import magpylib as magpy
import numpy as np
from scipy.spatial.transform import Rotation

import field_design_12cm as fd
from field_design_12cm import Design, Geometry, ppm, ring_table, sphere_points

T0 = time.time()


def log(msg):
    print(f'[{time.time() - T0:7.1f} s] {msg}', flush=True)


fd.log = log


def block_bx(geo, pos, rot, mag, sensors):
    nm, ns = len(pos), len(sensors)
    B = magpy.getB('Cuboid', observers=np.tile(sensors, (nm, 1)), position=np.repeat(pos, ns, 0),
                   orientation=Rotation.from_euler('z', np.repeat(rot, ns)[:, None]),
                   magnetization=np.repeat(mag, ns, 0), dimension=(geo.a, geo.a, geo.h))
    return B[:, 0].reshape(nm, ns)


def asbuilt_var(geo, r, zs, sensors, var, nth=16):
    """Expected sum over sensors of the squared de-meaned Bx error (mT^2) per block of a ring at radius r, slice z
    (one block; the ring average over nth azimuths), for every z in zs. var = (var_br, var_tilt, var_pos)."""
    th = 2 * np.pi * (np.arange(nth) + 0.5) / nth
    out = []
    for z in zs:
        pos = np.stack([r * np.cos(th), r * np.sin(th), np.full(nth, z)], 1)
        rot = 2 * th
        tot = np.zeros(nth)
        for j, v in enumerate((var[0], var[1], var[1])):            # local Mx (Br), My, Mz (tilt)
            m = np.zeros((nth, 3)); m[:, j] = geo.br
            G = block_bx(geo, pos, rot, m, sensors)
            G -= G.mean(1, keepdims=True)
            tot += v * (G ** 2).sum(1)
        m = np.zeros((nth, 3)); m[:, 0] = geo.br
        h = 0.01
        for j in range(3):
            dp = np.zeros(3); dp[j] = h
            D = (block_bx(geo, pos + dp, rot, m, sensors) - block_bx(geo, pos - dp, rot, m, sensors)) / (2 * h)
            D -= D.mean(1, keepdims=True)
            tot += var[2] * (D ** 2).sum(1)
        out.append(tot.mean())
    return np.array(out)


def design_var(geo, d, sensors, var):
    """Expected squared-error sum (mT^2) of a Design, exact per block (not ring-averaged)."""
    tot = 0.0
    for rg in d.rings:
        pos, rot = fd.ring_positions(rg['r'], d.z[rg['k']], rg['n'])
        for j, v in enumerate((var[0], var[1], var[1])):
            m = np.zeros((len(pos), 3)); m[:, j] = geo.br
            G = block_bx(geo, pos, rot, m, sensors); G -= G.mean(1, keepdims=True)
            tot += v * (G ** 2).sum()
        m = np.zeros((len(pos), 3)); m[:, 0] = geo.br
        for j in range(3):
            dp = np.zeros(3); dp[j] = 0.01
            D = (block_bx(geo, pos + dp, rot, m, sensors) - block_bx(geo, pos - dp, rot, m, sensors)) / 0.02
            D -= D.mean(1, keepdims=True)
            tot += var[2] * (D ** 2).sum()
    return tot


def rms_ppm(V, nsens, b0):
    return 1e6 * np.sqrt(V / nsens) / b0


def tables(geo, a, sensors, full):
    radii = np.arange(geo.rmax, geo.rmin - 1e-9, -a.dr_grid)[::-1]
    zs = np.concatenate([[0.0], np.arange(geo.pitch / 2, geo.zmax + 1e-9, a.dz)])
    nmax = np.array([geo.nmax(r) for r in radii])
    var = (a.br_tol ** 2 / 3, np.deg2rad(a.ang_tol) ** 2 / 4, a.pos_tol ** 2 / 3)
    L = len(radii)
    zchunks = np.array_split(zs, max(1, (a.jobs * 2) // L + 1))
    with ProcessPoolExecutor(a.jobs) as ex:
        A = np.array(list(ex.map(ring_table, [geo] * L, radii, nmax, [zs] * L, [sensors] * L))) / nmax[:, None, None]
        jobs = [(l, c) for l in range(L) for c in range(len(zchunks))]
        res = list(ex.map(asbuilt_var, [geo] * len(jobs), [radii[l] for l, _ in jobs], [zchunks[c] for _, c in jobs],
                          [full] * len(jobs), [var] * len(jobs)))
    W = np.zeros((L, len(zs)))
    for (l, c), w in zip(jobs, res):
        i0 = sum(len(zchunks[k]) for k in range(c))
        W[l, i0:i0 + len(w)] = w
    W *= np.where(zs > 1e-9, 2, 1)[None]                               # a z > 0 ring stands for two rings
    return radii, zs, nmax, A, W, var


def milp(geo, a, radii, zs, nmax, A, W, sensors, nfull):
    import gurobipy as gp
    eps = (a.ppm - a.margin) * 1e-6 / 2
    L, Z, S = len(radii), len(zs), len(sensors)
    nmin = np.minimum(np.ceil(1 + np.log(a.ripple) / np.log(geo.rs / radii)), nmax + 1)
    mult = np.where(zs > 1e-9, 2, 1)[None]

    m = gp.Model()
    m.Params.OutputFlag = 1 if a.verbose else 0
    m.Params.MIPGap = 1e-4
    if a.threads:
        m.Params.Threads = a.threads
    n = m.addMVar((L, Z), vtype='I', ub=np.repeat(nmax[:, None], Z, 1))
    y = m.addMVar((L, Z), vtype='B')
    s = m.addMVar(Z, vtype='B')
    b0 = m.addMVar(1)
    zt = m.addMVar(1, lb=0)                                             # outermost slice z
    B = A.reshape(L * Z, S).T @ n.reshape(-1)
    m.addConstr(B <= (1 + eps) * b0)
    m.addConstr(B >= (1 - eps) * b0)
    m.addConstr(n <= nmax[:, None] * y)
    m.addConstr(n >= nmin[:, None] * y)
    m.addConstr(zt >= zs * s)
    for l in range(L):
        win = [k for k in range(l, L) if radii[k] < radii[l] + geo.dr]
        for j in range(Z):
            m.addConstr(y[win, j].sum() <= s[j])
    for j in range(Z):
        win = np.where((zs >= zs[j]) & (zs < zs[j] + geo.pitch))[0]
        if len(win) > 1:
            m.addConstr(s[win].sum() <= 1)
    if a.b0_max:
        m.addConstr(b0 <= a.b0_max)
    count = (n * mult).sum()
    Wn = W / W.max()                                                    # scaled for numerics
    var = (n * Wn).sum()

    def val(e):
        return float(np.sum(e.getValue()))

    def solve(obj, t, what, gap_abs=0.0, gap_rel=1e-4):
        m.setObjective(obj, gp.GRB.MINIMIZE)
        m.Params.TimeLimit, m.Params.MIPGapAbs, m.Params.MIPGap = t, gap_abs, gap_rel
        m.optimize()
        for _ in range(a.resume_chunks):                                # nothing yet: resume, never quit empty-handed
            if m.SolCount:
                break
            log(f'{what}: no solution after {m.Runtime:.0f} s, resuming for {a.resume_chunk:.0f} s')
            m.Params.TimeLimit = a.resume_chunk
            m.optimize()
        if m.SolCount == 0:
            raise SystemExit(f'{what}: no solution (status {m.Status})')
        log(f'{what}: {m.ObjVal:.4g}, bound {m.ObjBound:.4g} (status {m.Status}, gap {100 * m.MIPGap:.2f}%, '
            f'{m.Runtime:.0f} s); {int(round(val(count)))} magnets, B0 {b0.X[0]:.2f} mT, as-built rms '
            f'{rms_ppm(val(var) * W.max(), nfull, b0.X[0]):.0f} ppm, length {2 * zt.X[0] + geo.h:.1f} mm')
        for v in (n, y, s, b0, zt):
            v.Start = v.X
        nn = np.round(n.X).astype(int)                                  # checkpoint, in case the job dies later
        with open(a.out.rsplit('.', 1)[0] + f'_stage_{what.split()[1]}.json', 'w') as f:
            json.dump(dict(stage=what, objective=m.ObjVal, bound=m.ObjBound, magnets=int(round(val(count))),
                           b0_linear_mT=float(b0.X[0]), rings=[dict(r=float(radii[l]), z=float(zs[j]), n=int(nn[l, j]))
                                                               for l, j in zip(*np.nonzero(nn))]), f, indent=1)
        return m.ObjVal, m.ObjBound

    stages = {}
    m.setObjective(b0.sum(), gp.GRB.MAXIMIZE)                           # stage 0: any design with B0 >= floor (found
    m.Params.TimeLimit, m.Params.MIPFocus = a.t_start, 1               # fast without the floor) to seed stage 1;
    m.Params.BestObjStop = a.b0 + 0.5                                   # stops as soon as it has one
    m.optimize()
    for _ in range(a.resume_chunks):
        if m.SolCount and b0.X[0] >= a.b0:
            break
        log(f'stage 0: best {b0.X[0] if m.SolCount else 0:.2f} mT after {m.Runtime:.0f} s, resuming for {a.resume_chunk:.0f} s')
        m.Params.TimeLimit = a.resume_chunk
        m.optimize()
    m.Params.MIPFocus, m.Params.BestObjStop = 0, -gp.GRB.INFINITY   # default; +inf would stop min stages at once
    if m.SolCount and b0.X[0] >= a.b0:
        log(f'stage 0 max B0: {b0.X[0]:.2f} mT, bound {m.ObjBound:.2f} mT ({m.Runtime:.0f} s), {int(round(val(count)))} magnets')
        for v in (n, y, s, b0, zt):
            v.Start = v.X
    else:
        log(f'stage 0: no design reaches {a.b0} mT yet (status {m.Status}, best bound {m.ObjBound:.2f} mT)')
    m.addConstr(b0 >= a.b0)
    if a.fix_count:
        m.addConstr(count <= a.fix_count)
    else:
        stages['count'] = solve(count, a.t_count, 'stage 1 fewest magnets', gap_abs=0.999)
        m.addConstr(count <= np.floor(stages['count'][0] * (1 + a.slack_count) + 1e-6))
    stages['var'] = solve(var, a.t_var, 'stage 2 as-built variance', gap_rel=0.005)
    m.addConstr(var <= stages['var'][0] * (1 + a.slack_var))
    stages['length'] = solve(zt.sum(), a.t_len, 'stage 3 length', gap_abs=a.dz - 1e-3)
    nn = np.round(n.X).astype(int)
    rings = [dict(r=radii[l], z=zs[j], n=nn[l, j]) for l, j in zip(*np.nonzero(nn))]
    return rings, b0.X[0], stages


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('out')
    ap.add_argument('--b0', type=float, default=72, help='B0 floor, mT')
    ap.add_argument('--b0-max', type=float, help='optional B0 ceiling, mT')
    ap.add_argument('--sphere-d', type=float, default=120)
    ap.add_argument('--ppm', type=float, default=50)
    ap.add_argument('--margin', type=float, default=2)
    ap.add_argument('--bore', type=float, default=200)
    ap.add_argument('--max-od', type=float, default=325)
    ap.add_argument('--max-length', type=float, default=345)
    ap.add_argument('--a', type=float, default=12.7)
    ap.add_argument('--h', type=float, default=25.4)
    ap.add_argument('--br', type=float, default=1300)
    ap.add_argument('--bore-wall', type=float, default=2)
    ap.add_argument('--od-wall', type=float, default=2)
    ap.add_argument('--slice-wall', type=float, default=3)
    ap.add_argument('--layer-wall', type=float, default=2)
    ap.add_argument('--ring-wall', type=float, default=1.5)
    ap.add_argument('--dr-grid', type=float, default=5)
    ap.add_argument('--dz', type=float, default=2)
    ap.add_argument('--sensors', type=int, default=1200)
    ap.add_argument('--var-sensors', type=int, default=1000, help='full-sphere points for the as-built model')
    ap.add_argument('--ripple', type=float, default=5e-7)
    ap.add_argument('--br-tol', type=float, default=0.03)
    ap.add_argument('--ang-tol', type=float, default=1.5)
    ap.add_argument('--pos-tol', type=float, default=0.1)
    ap.add_argument('--slack-count', type=float, default=0.0, help='relative magnet-count slack after stage 1')
    ap.add_argument('--slack-var', type=float, default=0.02, help='relative variance slack after stage 2')
    ap.add_argument('--fix-count', type=int, help='skip stage 1: at most this many magnets')
    ap.add_argument('--t-start', type=float, default=300, help='stage 0 (max B0, feasible start) time')
    ap.add_argument('--resume-chunks', type=int, default=6, help='if a stage has no solution yet, resume this many times')
    ap.add_argument('--resume-chunk', type=float, default=600, help='seconds per resume')
    ap.add_argument('--t-count', type=float, default=300)
    ap.add_argument('--t-var', type=float, default=300)
    ap.add_argument('--t-len', type=float, default=120)
    ap.add_argument('--polish', type=float, default=300, help='> 0: polish ppm (utilities/polish_ppm.py) if the exact ppm misses the cap')
    ap.add_argument('--jobs', type=int, default=min(6, os.cpu_count()))
    ap.add_argument('--threads', type=int, default=0)
    ap.add_argument('--verbose', action='store_true')
    a = ap.parse_args()

    geo = Geometry(a)
    sensors = sphere_points(a.sensors, a.sphere_d / 2)
    sensors = sensors[(sensors[:, 1] >= 0) & (sensors[:, 2] >= 0)]
    full = sphere_points(a.var_sensors, a.sphere_d / 2)
    log(f'r {geo.rmin:.1f}-{geo.rmax:.1f} mm, z <= {geo.zmax:.1f} mm, B0 >= {a.b0} mT, {a.ppm} ppm; tolerances '
        f'Br +-{100 * a.br_tol}%, angle +-{a.ang_tol} deg, position +-{a.pos_tol} mm')
    radii, zs, nmax, A, W, var = tables(geo, a, sensors, full)
    log(f'tables: {len(radii)} radii x {len(zs)} z, {len(sensors)} MILP points; as-built rms per block '
        f'{np.sqrt(W.min() / len(full)) * 1e3:.2f}-{np.sqrt(W.max() / len(full)) * 1e3:.2f} uT')

    rings, b_lin, stages = milp(geo, a, radii, zs, nmax, A, W, sensors, len(full))
    d = Design(geo, rings)
    dense = sphere_points(20000, a.sphere_d / 2)
    Bd = d.field(dense)
    log(f'MILP design: {d.count()} magnets, exact {Bd.mean():.2f} mT / {ppm(Bd):.1f} ppm\n' + d.summary())
    if ppm(Bd) > a.ppm and a.polish > 0:                                # ring ripple: nudge z and r (never longer) to
        import sys                                                      # minimize ppm at B0 >= floor
        sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'utilities'))
        from polish_ppm import polish
        geo.zmax = max(d.z)
        e = d.copy()
        S = sphere_points(4000, a.sphere_d / 2)
        polish(e, S[(S[:, 1] >= 0) & (S[:, 2] >= 0)], a.b0, dense)
        Be = e.field(dense)
        if Be.mean() >= a.b0 and ppm(Be) < ppm(Bd):
            d, Bd = e, Be
        log(f'polished: {Bd.mean():.2f} mT / {ppm(Bd):.1f} ppm\n' + d.summary())

    V = design_var(geo, d, full, var)
    rmin, rmax = min(rg['r'] for rg in d.rings), max(rg['r'] for rg in d.rings)
    half = geo.a / np.sqrt(2)
    info = dict(B0_mT=round(float(Bd.mean()), 2), B_center_mT=round(float(d.field(np.zeros((1, 3)))[0]), 2),
                ppm_120mm_sphere=round(float(ppm(Bd)), 1), magnets=d.count(),
                asbuilt_rms_ppm=round(float(rms_ppm(V, len(full), Bd.mean())), 1),
                tolerances=dict(br=a.br_tol, angle_deg=a.ang_tol, pos_mm=a.pos_tol),
                magnet_mass_kg=round(d.count() * 0.03073, 1), magnet_length_mm=round(2 * max(d.z) + geo.h, 1),
                bore_id_mm=round(2 * (rmin - half - a.bore_wall), 1), od_mm=round(2 * (rmax + half + a.od_wall), 1),
                br_mT=a.br, milp_linear_mT=round(float(b_lin), 2),
                milp_stages={k: dict(value=float(v[0]), bound=float(v[1])) for k, v in stages.items()},
                args=vars(a), slices=d.table())
    stem = a.out.rsplit('.', 1)[0]
    d.ledger().to_excel(a.out, index=False)
    d.ledger()[['x', 'y', 'z', 'rot_z_deg']].to_csv(stem + '_placements.csv', index=False)
    with open(stem + '.json', 'w') as f:
        json.dump(info, f, indent=1)
    log(f'done: B0 {Bd.mean():.2f} mT, {ppm(Bd):.1f} ppm, {d.count()} magnets, as-built rms {info["asbuilt_rms_ppm"]} '
        f'ppm, length {info["magnet_length_mm"]} mm\n' + d.summary())


if __name__ == '__main__':
    main()
