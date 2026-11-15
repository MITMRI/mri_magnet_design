"""
Polish a finished design for homogeneity: move slice z and ring radii (magnet counts fixed, never longer) to minimize the
peak-to-peak Bx on the sphere while keeping B0 >= a floor. field_design_12cm.refine() does the opposite (raises B0 at a
fixed ppm), which is wrong when the design has spare B0 but is a little over the ppm cap.

SLSQP on (z, r, t): minimize t s.t. |B_k - mean| <= t * mean on the sensors, mean >= b0, geometry. Gradients from the
3-dipole-per-block model; the exact-minus-dipole field is a fixed correction re-computed every outer iteration (trust
region +-step mm), so constraint values are exact at each restart.

    python utilities/polish_ppm.py results/12cm/final_pre/L340_m1_s0.json --b0 72 --out designs/12cm_72mT
"""

import argparse
import json
import os
import sys
import time

import numpy as np
from scipy.optimize import minimize

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
import field_design_12cm as fd  # noqa: E402

T0 = time.time()


def log(msg):
    print(f'[{time.time() - T0:6.1f} s] {msg}', flush=True)


def polish(d, base, b0_min, dense, step=1.0, iters=15, nhot=300, gtol=1e-3):
    """base: polishing points; each outer iteration adds the nhot highest and nhot lowest points of the dense check
    set (where the peak-to-peak is decided). Geometry may be violated by at most gtol mm."""
    best = None
    for it in range(iters):
        x0 = d.pack()
        Bd = d.field(dense)
        o = np.argsort(Bd)
        sensors = np.vstack([base, dense[o[:nhot]], dense[o[-nhot:]]])
        B = d.field(sensors)
        corr = B - d.field_dipole(sensors)[0]
        t0 = (B.max() - B.min()) / B.mean() / 2
        lo, hi = x0 - step, x0 + step
        if d.center:
            lo[0] = hi[0] = 0.0
        cache = {}

        def fld(x):
            k = x[:-1].tobytes()
            if k not in cache:
                d.unpack(x[:-1])
                Bd, J = d.field_dipole(sensors)
                cache.clear(); cache[k] = (Bd + corr, J)
            return cache[k]

        def cons(x):
            B, _ = fld(x); m = B.mean(); t = x[-1]; d.unpack(x[:-1])
            return np.r_[1e6 * ((1 + t) * m - B) / m, 1e6 * (B - (1 - t) * m) / m, m - b0_min, d.constraints()[0]]

        def cjac(x):
            B, J = fld(x); m, dm = B.mean(), J.mean(0); t = x[-1]; d.unpack(x[:-1])
            up = 1e6 * (B[:, None] * dm[None] - J * m) / m ** 2           # d/dx of 1e6*((1+t) m - B)/m
            lo_ = -up
            nb = len(B)
            Jt_up, Jt_lo = np.full((nb, 1), 1e6), np.full((nb, 1), 1e6)
            g = d.constraints()[1]
            return np.vstack([np.hstack([up, Jt_up]), np.hstack([lo_, Jt_lo]),
                              np.r_[dm, 0][None], np.hstack([g, np.zeros((len(g), 1))])])

        res = minimize(lambda x: (x[-1] * 1e6, np.r_[np.zeros(len(x) - 1), 1e6]), np.r_[x0, t0], jac=True,
                       method='SLSQP', bounds=list(zip(lo, hi)) + [(0, 1e-3)],
                       constraints=[dict(type='ineq', fun=cons, jac=cjac)], options=dict(maxiter=200, ftol=1e-12))
        d.unpack(res.x[:-1])
        B = d.field(dense)
        p, g = fd.ppm(B), d.constraints()[0].min()
        ok = g >= -gtol and B.mean() >= b0_min
        log(f'  iter {it}: {B.mean():.3f} mT, {p:.2f} ppm (20k), geometry {g:+.4f} ({res.message})')
        if ok and (best is None or p < best[0] - 0.01):
            best = (p, d.pack())
        else:
            break
    if best is not None:
        d.unpack(best[1])
    return best


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('design_json', help='design JSON from final_design_12cm.py (slices with z, rings r/n)')
    ap.add_argument('--b0', type=float, default=72)
    ap.add_argument('--out', help='write <out>/design.json, placements.csv here')
    ap.add_argument('--sensors', type=int, default=4000, help='full-sphere points for polishing (one quarter used)')
    ap.add_argument('--step', type=float, default=1.0)
    a = ap.parse_args()

    js = json.load(open(a.design_json))
    args = js['args']
    from types import SimpleNamespace
    geo = fd.Geometry(SimpleNamespace(**{k: args[k] for k in ('a', 'h', 'br', 'slice_wall', 'layer_wall', 'bore',
                                                               'bore_wall', 'max_od', 'od_wall', 'max_length',
                                                               'ring_wall', 'sphere_d')}))
    d = fd.Design(geo, [dict(r=q['r'], z=t['z'], n=q['n']) for t in js['slices'] for q in t['rings']])
    geo.zmax = max(d.z)                                                 # never longer
    dense = fd.sphere_points(20000, args['sphere_d'] / 2)
    S = fd.sphere_points(a.sensors, args['sphere_d'] / 2)
    S = S[(S[:, 1] >= 0) & (S[:, 2] >= 0)]
    Bd = d.field(dense)
    log(f'start: {d.count()} magnets, {Bd.mean():.3f} mT, {fd.ppm(Bd):.2f} ppm (20k), length {2 * max(d.z) + geo.h:.1f} mm')
    polish(d, S, a.b0, dense, a.step)
    Bd = d.field(dense)
    log(f'polished: {Bd.mean():.3f} mT, {fd.ppm(Bd):.2f} ppm (20k), length {2 * max(d.z) + geo.h:.1f} mm\n' + d.summary())
    if a.out:
        os.makedirs(a.out, exist_ok=True)
        half = geo.a / np.sqrt(2)
        rmin, rmax = min(rg['r'] for rg in d.rings), max(rg['r'] for rg in d.rings)
        info = dict(js)
        info.update(B0_mT=round(float(Bd.mean()), 2), B_center_mT=round(float(d.field(np.zeros((1, 3)))[0]), 2),
                    ppm_120mm_sphere=round(float(fd.ppm(Bd)), 1), magnets=d.count(),
                    magnet_mass_kg=round(d.count() * 0.03073, 1), magnet_length_mm=round(2 * max(d.z) + geo.h, 1),
                    bore_id_mm=round(2 * (rmin - half - args['bore_wall']), 1),
                    od_mm=round(2 * (rmax + half + args['od_wall']), 1), slices=d.table(),
                    polished_from=os.path.basename(a.design_json))
        with open(os.path.join(a.out, 'design.json'), 'w') as f:
            json.dump(info, f, indent=1)
        d.ledger()[['x', 'y', 'z', 'rot_z_deg']].to_csv(os.path.join(a.out, 'placements.csv'), index=False)
        log(f'wrote {a.out}/design.json, placements.csv')


if __name__ == '__main__':
    main()
