#!/usr/bin/env python3
"""Two-pass passive shim for the 12 cm magnets: few cubes, each pass designed from the field as it is.

  pass 1: ~38 K&J B222 1/8" cubes take out the bulk of the error (e.g. 4,400 -> ~350 ppm);
  measure again (the map now holds pass 1's cubes with their real errors);
  pass 2: 1/16" (K&J B111) cubes, designed from that map, trim to the target (~240 ppm with ~100 cubes in all).

Each pass, for one cube size:
  1. continuous optimum (LP): the least magnet, as density on every ring plane, that reaches --target ppm; sites near
     installed cubes and the rods are excluded;
  2. rounded to whole cubes (shim_12cm.place, several offsets, best kept);
  3. local search on a grid of exact cube fields (add / remove / move within +-near sites, random kicks), at most --cap
     cubes;
  4. sequential-LP refinement of every new cube's angle around its ring and magnetization angle (exact
     finite-difference Jacobian, Gurobi minimax LP over the grid points plus the 600 worst of the check points; cubes
     keep clear of each other, the installed cubes and the rods);
  5. checked on --check-points with each new cube's own errors (+-3 % Br, +-1.5 deg, +-0.1 mm), median / p90.

Why two passes: a whole 1/8" cube is ~2,000 ppm at the nearest point of the sphere, so whole 1/8" cubes alone stall at
~300-500 ppm, and their own errors add ~60 ppm; 1/16" cubes alone need 300+ cubes for 72 ppm and still >160 for
300 ppm. Big cubes for the bulk and small ones for the rest, designed from a fresh map, need far fewer, and the second
pass also corrects the first pass's cube errors (only the 1/16" cubes' errors, ~10 ppm, remain).

Field source: a simulated as-built build of the design (--build, --build-seed: the same builds as shim_12cm.py) or a
measured map (--map x, y, z mm, Bx mT, points on the DSV surface). --installed lists cubes already in the rings
(their sites are blocked); with a simulated build their field is added with one random error draw (--installed-draw),
with a map it is already in the map.

  utilities/shim_two_pass_12cm.py designs/12cm_fdm_72mT/placements.csv --pass 1 --build 0 --out DIR
  utilities/shim_two_pass_12cm.py designs/12cm_fdm_72mT/placements.csv --pass 2 --build 0 --installed DIR/pass1_b0.csv --out DIR
"""
import argparse, os, sys, time, hashlib
import numpy as np, pandas as pd, magpylib as magpy, gurobipy as gp
from gurobipy import GRB
from scipy.spatial.transform import Rotation as R
from concurrent.futures import ProcessPoolExecutor

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import shim_12cm as sh

SIZES = {1: 3.175, 2: 1.5875}            # pass -> cube side (mm)
RING_OD, RING_ID = 195.0, 185.0           # 5 mm wall: a 1/8" cube turns freely; both sizes centred at r 95
RR = (RING_OD + RING_ID) / 4
TOP_GAP, POCKET_WALL, ROD_D, ROD_WALL, N_RODS = 0.3, 1.0, 2.2, 0.8, 4
ND = 16                                   # magnetization directions on the search grid
BLOCK_H = 25.4


def half_diag(a):
    return a / np.sqrt(2)


def dphi(a, b):
    """least angle between centres of cubes a and b (mm) on radius RR: any rotation of either fits"""
    return 2 * np.arcsin((half_diag(a) + half_diag(b) + POCKET_WALL) / (2 * RR))


def rod_keep(a):
    return 2 * np.arcsin((ROD_D / 2 + ROD_WALL + half_diag(a)) / (2 * RR))


def sector(phi, a):
    """rod sector index and its allowed [lo, hi] for angles in [0, 2 pi)"""
    u = np.mod(phi, 2 * np.pi)
    k = np.minimum((u // (2 * np.pi / N_RODS)).astype(int), N_RODS - 1)
    lo = k * 2 * np.pi / N_RODS + rod_keep(a)
    return k, lo, (k + 1) * 2 * np.pi / N_RODS - rod_keep(a)


class Rings:
    def __init__(self, csv):
        pz = np.sort(pd.read_csv(csv).z.round(1).unique())
        self.tops = np.r_[(pz[:-1] + pz[1:]) / 2, pz[-1] + BLOCK_H / 2]
        self.n = len(pz)

    def z(self, ring, a):
        return self.tops[ring] - TOP_GAP - a / 2

    def pos(self, ring, phi, a):
        return np.c_[RR * np.cos(phi), RR * np.sin(phi), self.z(np.asarray(ring), a)]


def cube_fields(rings, ring, phi, psi, a, P, rows=400_000):
    return sh.each_bx(rings.pos(ring, phi, a), psi, 1300, a, P, rows=rows)


def perturbed_field(rings, ring, phi, psi, a, P_list, rng):
    """field of these cubes with one random error draw (+-0.1 mm, +-3 % Br, +-1.5 deg) on each point set"""
    p = rings.pos(ring, phi, a) + rng.uniform(-0.1, 0.1, (len(ring), 3))
    mag = sh.random_magnetization(len(ring), 1300, 0.03, 1.5, rng)
    q = R.from_euler('z', np.asarray(psi)[:, None]).as_quat()
    out = []
    for P in P_list:
        M = len(P)
        out.append(magpy.getB('Cuboid', observers=np.tile(P, (len(ring), 1)), position=np.repeat(p, M, 0),
                              orientation=R.from_quat(np.repeat(q, M, 0)), magnetization=np.repeat(mag, M, 0),
                              dimension=(a,) * 3)[:, 0].reshape(len(ring), M).sum(0))
    return out


def _fields_part(args):
    rings, ring, phi, psi, a, P = args
    return cube_fields(rings, ring, phi, psi, a, P).astype(np.float32)


def candidate_fields(rings, CR, CPHI, CPSI, a, P, cache_dir, jobs):
    key = hashlib.md5(np.r_[P.ravel(), CR, CPHI, CPSI, a].tobytes()).hexdigest()[:12]
    f = os.path.join(cache_dir, f'cand_{a:g}_{key}.npy')
    if os.path.exists(f):
        return np.load(f)
    cuts = np.linspace(0, len(CR), 4 * jobs + 1).astype(int)
    parts = [(rings, CR[i:j], CPHI[i:j], CPSI[i:j], a, P) for i, j in zip(cuts[:-1], cuts[1:])]
    with ProcessPoolExecutor(jobs) as ex:
        A = np.vstack(list(ex.map(_fields_part, parts)))
    np.save(f + '.tmp.npy', A)
    os.replace(f + '.tmp.npy', f)
    return A


def continuous_seed(rings, a, B_opt, P_opt, B_chk, P_chk, inst, target, grid, threads, log):
    """least magnet reaching `target` (LP over density on every ring plane, 8 directions), rounded to whole cubes at
    several offsets; the best on the check points"""
    st = sh.Stack(a, 1300, rings.z(np.arange(rings.n), a), 200, ring_od=RING_OD, ring_id=RING_ID, n_rods=N_RODS,
                  rod_d=ROD_D, rod_wall=ROD_WALL)
    phi_g = 2 * np.pi * np.arange(grid) / grid
    dirs = 2 * np.pi * np.arange(8) / 8
    ring = np.repeat(np.arange(rings.n), grid * 8)
    ph = np.tile(np.repeat(phi_g, 8), rings.n)
    A = cube_fields(rings, ring, ph, ph + np.tile(dirs, rings.n * grid), a, P_opt)
    Ac = (A - A.mean(1, keepdims=True)).T
    del A
    d0 = B_opt - B_opt.mean()
    scale = B_opt.mean() / 2e6
    cap = np.tile(np.where(st.allowed(phi_g), (2 * np.pi * RR / grid) / st.gap, 0.0), (rings.n, 1))
    keep = {s: dphi(a, s) + 1.0 / RR for s in set(inst['a'])}           # 1 mm margin from installed cubes
    for r_, f_, s_ in zip(inst['ring'], inst['phi'], inst['a']):
        cap[r_, np.abs(np.angle(np.exp(1j * (phi_g - f_)))) < keep[s_]] = 0
    m = gp.Model()
    m.Params.OutputFlag, m.Params.Threads, m.Params.Method, m.Params.Crossover = 0, threads, 2, 0
    x = m.addMVar(Ac.shape[1], lb=0)
    t = m.addVar(lb=0)
    m.addConstr(Ac @ x - t <= -d0)
    m.addConstr(-Ac @ x - t <= d0)
    m.addConstr(x.reshape(rings.n * grid, 8).sum(1) <= cap.ravel())
    m.setObjective(t, GRB.MINIMIZE)
    m.optimize()
    best_reach = t.X / scale
    m.setObjective(x.sum(), GRB.MINIMIZE)
    t.UB = max(target, best_reach * 1.001) * scale
    m.optimize()
    X = x.X.reshape(rings.n, grid, 8)
    V = X @ np.c_[np.cos(dirs), np.sin(dirs)]
    best = None
    for off in np.linspace(0.5, 0.0, 6, endpoint=False):
        rg, pp, ps = sh.place(st, phi_g, V, off, 5000)
        ok = np.ones(len(rg), bool)
        for r_, f_, s_ in zip(inst['ring'], inst['phi'], inst['a']):
            ok &= ~((rg == r_) & (np.abs(np.angle(np.exp(1j * (pp - f_)))) < dphi(a, s_)))
        rg, pp, ps = rg[ok], pp[ok], ps[ok]
        v = sh.ppm(B_chk + (cube_fields(rings, rg, pp, ps, a, P_chk).sum(0) if len(rg) else 0))
        if best is None or v < best[0]:
            best = (v, rg, pp, ps)
    log(f'continuous optimum: best reachable {best_reach:.0f} ppm; {target:g} ppm needs {X.sum():.1f} cubes of magnet; '
        f'rounded: {len(best[1])} cubes -> {best[0]:.0f} ppm')
    return best[1], best[2], best[3]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('csv', help='design placements.csv')
    ap.add_argument('--pass', dest='npass', type=int, choices=[1, 2], required=True,
                    help='1: 1/8" cubes (B222), 2: 1/16" cubes (B111)')
    ap.add_argument('--out', required=True, help='output folder')
    ap.add_argument('--build', type=int, default=0, help='simulated as-built build index')
    ap.add_argument('--build-seed', type=int, default=1, help='seed of the simulated builds (shim_12cm.py uses 1)')
    ap.add_argument('--map', help='measured map csv (x, y, z mm, Bx mT) instead of a simulated build')
    ap.add_argument('--installed', help='cubes already in the rings (a layout csv from this script)')
    ap.add_argument('--installed-draw', type=int, default=0, help='error draw for the installed cubes (simulation)')
    ap.add_argument('--target', type=float, help='ppm for the continuous seed (default: pass 1 200, pass 2 220)')
    ap.add_argument('--cap', type=int, help='most new cubes (default: pass 1 38, pass 2 the seed count)')
    ap.add_argument('--grid-points', type=int, default=2000, help='DSV-surface points for the search and the LP')
    ap.add_argument('--check-points', type=int, default=8000)
    ap.add_argument('--sites', type=int, help='sites per ring on the search grid (default: pass 1 240, pass 2 480)')
    ap.add_argument('--search-time', type=float, help='s of random kicks (default: pass 1 400, pass 2 200)')
    ap.add_argument('--kick', type=int, default=5, help='cubes removed per kick')
    ap.add_argument('--search-seed', type=int, default=0, help='seed of the random kicks: rerun pass 1 with a few and '
                                                               'keep the best (it sets how many pass 2 needs)')
    ap.add_argument('--near', type=int, default=12, help='a move shifts a cube by at most this many sites')
    ap.add_argument('--slp', type=int, default=150, help='refinement iterations')
    ap.add_argument('--error-draws', type=int, default=300)
    ap.add_argument('--jobs', type=int, default=6, help='processes for the candidate fields')
    ap.add_argument('--cache', help='folder for the candidate-field cache (0.3-1.2 GB per pass; default OUT/.cache)')
    ap.add_argument('--threads', type=int, default=2, help='Gurobi threads')
    a = ap.parse_args()
    T0 = time.time()
    os.makedirs(a.out, exist_ok=True)
    tag = 'map' if a.map else f'b{a.build}' + (f's{a.build_seed}' if a.build_seed != 1 else '')
    logf = open(os.path.join(a.out, f'pass{a.npass}_{tag}.log'), 'w')

    def log(s):
        s = f'[{time.time() - T0:6.0f} s] pass {a.npass} {tag}: {s}'
        print(s, flush=True); logf.write(s + '\n'); logf.flush()

    side = SIZES[a.npass]
    target = a.target or (200 if a.npass == 1 else 220)
    NS = a.sites or (240 if a.npass == 1 else 480)
    search_time = a.search_time if a.search_time is not None else (400 if a.npass == 1 else 200)
    rings = Rings(a.csv)
    rng = np.random.default_rng(11 + a.build + 100 * a.build_seed + a.npass + 7919 * a.search_seed)

    # field
    if a.map:
        M = pd.read_csv(a.map)
        P_chk, B_chk = M[['x', 'y', 'z']].to_numpy(float), np.abs(M['Bx'].to_numpy(float))
        sub = np.linspace(0, len(P_chk) - 1, min(a.grid_points, len(P_chk))).round().astype(int)
        P_g, B_g = P_chk[sub], B_chk[sub]
    else:
        P_g, P_chk = sh.sphere_points(a.grid_points, 60), sh.sphere_points(a.check_points, 60)
        _, _, _, builds = sh.as_built(a.csv, 1300, 3.0, 1.5, 0.1, [P_g, P_chk], a.build_seed, a.build + 1)
        (B_g, B_chk), _, _ = builds[a.build]
    P_opt = P_g[::2]
    log(f'{len(P_chk)} check points; field {sh.ppm(B_chk):.0f} ppm, B0 {B_chk.mean():.3f} mT')
    inst = dict(ring=np.zeros(0, int), phi=np.zeros(0), psi=np.zeros(0), a=np.zeros(0))
    if a.installed:
        L = pd.read_csv(a.installed)
        inst = dict(ring=L.ring.to_numpy(int), phi=np.deg2rad(L.phi_deg.to_numpy()),
                    psi=np.deg2rad(L.psi_deg.to_numpy()), a=L.size_mm.to_numpy(float))
        if not a.map:
            irng = np.random.default_rng(5000 + a.installed_draw)
            for s in np.unique(inst['a']):
                i = inst['a'] == s
                fg, fc = perturbed_field(rings, inst['ring'][i], inst['phi'][i], inst['psi'][i], s, [P_g, P_chk], irng)
                B_g, B_chk = B_g + fg, B_chk + fc
            log(f'{len(inst["ring"])} installed cubes (one error draw): {sh.ppm(B_chk):.0f} ppm')
        else:
            log(f'{len(inst["ring"])} installed cubes (in the map)')
    B0 = B_g.mean()

    # 1-2: continuous optimum, rounded
    s_ring, s_phi, s_psi = continuous_seed(rings, side, B_g[::2], P_opt, B_g, P_g, inst, target, NS, a.threads, log)
    cap = a.cap or (38 if a.npass == 1 else len(s_ring))

    # 3: grid search
    PHI = 2 * np.pi * np.arange(NS) / NS
    DIRS = 2 * np.pi * np.arange(ND) / ND
    kk, ii, jj = np.meshgrid(np.arange(rings.n), np.arange(NS), np.arange(ND), indexing='ij')
    CR, CI, CJ = kk.ravel(), ii.ravel(), jj.ravel()
    _, lo, hi = sector(PHI, side)
    okc = (PHI[CI] >= lo[CI]) & (PHI[CI] <= hi[CI])
    CR, CI, CJ = CR[okc], CI[okc], CJ[okc]
    CPHI, CPSI = PHI[CI], PHI[CI] + DIRS[CJ]
    cache = a.cache or os.path.join(a.out, '.cache')
    os.makedirs(cache, exist_ok=True)
    A = candidate_fields(rings, CR, CPHI, CPSI, side, P_g, cache, a.jobs)
    dsite = 2 * np.pi / NS
    w_self = int(np.ceil(dphi(side, side) / dsite)) - 1
    base_block = np.zeros((rings.n, NS), np.int32)
    for r_, f_, s_ in zip(inst['ring'], inst['phi'], inst['a']):
        w = int(np.ceil(dphi(side, s_) / dsite))                           # one extra site of margin
        base_block[r_, (int(np.round(np.mod(f_, 2 * np.pi) / dsite)) + np.arange(-w, w + 1)) % NS] += 1

    class State:
        def __init__(self, sel):
            self.sel, self.F, self.block = [], B_g.astype(np.float32).copy(), base_block.copy()
            for c in sel:
                self.add(c)

        def add(self, c):
            self.sel.append(c); self.F = self.F + A[c]
            self.block[CR[c], (CI[c] + np.arange(-w_self, w_self + 1)) % NS] += 1

        def rm(self, c):
            self.sel.remove(c); self.F = self.F - A[c]
            self.block[CR[c], (CI[c] + np.arange(-w_self, w_self + 1)) % NS] -= 1

        def free(self):
            return np.flatnonzero(self.block[CR, CI] == 0)

    score = lambda F: (F.max(-1) - F.min(-1)) / B0 * 1e6

    def best_add(st):
        ok, best = st.free(), (np.inf, -1)
        for s in range(0, len(ok), 6000):
            idx = ok[s:s + 6000]
            v = score(st.F[None] + A[idx]); j = v.argmin()
            if v[j] < best[0]:
                best = (v[j], idx[j])
        return best

    def descend(st):
        cur = score(st.F)
        while True:
            moves = []
            if len(st.sel) < cap:
                v, c = best_add(st); moves.append((v, None, c))
            for c in list(st.sel):
                moves.append((score(st.F - A[c]), c, None))
            if not any(m_[0] < cur - 1e-3 for m_ in moves):
                for c in list(st.sel):
                    st.rm(c)
                    d = np.abs((CI - CI[c] + NS // 2) % NS - NS // 2)
                    idx = np.flatnonzero((CR == CR[c]) & (d <= a.near) & (st.block[CR, CI] == 0))
                    if len(idx):
                        v = score(st.F[None] + A[idx]); j = v.argmin()
                        moves.append((v[j], c, idx[j]))
                    st.add(c)
            m_ = min(moves, key=lambda x_: x_[0])
            if m_[0] >= cur - 1e-3:
                return cur
            if m_[1] is not None: st.rm(m_[1])
            if m_[2] is not None: st.add(m_[2])
            cur = score(st.F)

    st = State([])
    for r_, f_, p_ in zip(s_ring, s_phi, s_psi):                          # snap the seed to the grid
        i = int(np.round(np.mod(f_, 2 * np.pi) / dsite)) % NS
        j = int(np.round(np.mod(p_ - PHI[i], 2 * np.pi) / (2 * np.pi / ND))) % ND
        for di in (0, 1, -1, 2, -2):
            hit = np.flatnonzero((CR == r_) & (CI == (i + di) % NS) & (CJ == j))
            if len(hit) and st.block[r_, (i + di) % NS] == 0 and len(st.sel) < cap:
                st.add(hit[0]); break
    log(f'seed on the grid: {len(st.sel)} cubes, {score(st.F):.0f} ppm')
    best = (descend(st), list(st.sel))
    T1, it = time.time(), 0
    while time.time() - T1 < search_time and best[1]:
        it += 1
        st = State(best[1])
        for c in rng.choice(st.sel, size=min(a.kick, len(st.sel)), replace=False):
            st.rm(c)
        v = descend(st)
        if v < best[0] - 0.05:
            best = (v, list(st.sel))
    sel = np.array(best[1], int)
    ring, phi, psi = CR[sel], np.mod(CPHI[sel], 2 * np.pi), CPSI[sel]
    n = len(ring)
    nf = lambda P, ph, ps: cube_fields(rings, ring, ph, ps, side, P)
    ev = lambda ph, ps: sh.ppm(B_chk + nf(P_chk, ph, ps).sum(0))
    log(f'search ({it} kicks): {n} cubes, {best[0]:.0f} ppm on the grid points, {ev(phi, psi):.0f} on the check points')

    # 4: sequential-LP refinement; installed cubes are fixed neighbours
    allr = np.r_[ring, inst['ring']]
    alla = np.r_[np.full(n, side), inst['a']]
    step_phi, step_psi, h = 0.5 / RR, np.deg2rad(5), 1e-5
    cur = ev(phi, psi)
    for k in range(a.slp):
        Fc = B_chk + nf(P_chk, phi, psi).sum(0)
        o = np.argsort(Fc)
        hot = np.r_[o[:300], o[-300:]]
        P = np.vstack([P_g, P_chk[hot]])
        E = nf(P, phi, psi)
        B = np.r_[B_g, B_chk[hot]] + E.sum(0)
        J = np.vstack([(nf(P, phi + h, psi) - E) / h, (nf(P, phi, psi + h) - E) / h]).T
        sc = 1e6 / B.mean()
        m = gp.Model()
        m.Params.OutputFlag, m.Params.Threads = 0, a.threads
        dx = m.addMVar(2 * n, lb=np.r_[np.full(n, -step_phi), np.full(n, -step_psi)],
                       ub=np.r_[np.full(n, step_phi), np.full(n, step_psi)])
        t = m.addVar(lb=0)
        Jc, d0 = (J - J.mean(0)) * sc, (B - B.mean()) * sc
        m.addConstr(Jc @ dx + d0 <= t)
        m.addConstr(Jc @ dx + d0 >= -t)
        _, slo, shi = sector(phi, side)
        m.addConstr(dx[:n] >= slo - phi)
        m.addConstr(dx[:n] <= shi - phi)
        allp = np.r_[phi, np.mod(inst['phi'], 2 * np.pi)]
        secs = sector(allp, side)[0]
        for r_ in np.unique(ring):
            for q in range(N_RODS):
                j = np.flatnonzero((allr == r_) & (secs == q))
                j = j[np.argsort(allp[j])]
                for p_, q_ in zip(j[:-1], j[1:]):
                    if p_ >= n and q_ >= n:
                        continue
                    need = dphi(alla[p_], alla[q_]) - (allp[q_] - allp[p_])
                    lhs = (dx[q_] if q_ < n else 0) - (dx[p_] if p_ < n else 0)
                    m.addConstr(lhs >= need)
        m.setObjective(t)
        m.optimize()
        if m.Status != GRB.OPTIMAL:
            step_phi, step_psi = step_phi / 2, step_psi / 2
            continue
        nphi, npsi = phi + dx.X[:n], psi + dx.X[n:]
        new = ev(nphi, npsi)
        if new < cur - 0.05:
            phi, psi, cur = np.mod(nphi, 2 * np.pi), npsi, new
            step_phi, step_psi = min(step_phi * 1.5, 3 / RR), min(step_psi * 1.5, np.deg2rad(20))
        else:
            step_phi, step_psi = step_phi / 2, step_psi / 2
            if step_phi * RR < 0.002:
                break
    log(f'refined: {cur:.1f} ppm on the check points')

    # 5: the new cubes' own errors, one installation each
    erng = np.random.default_rng(1000 + a.build + 100 * a.build_seed + a.npass)
    real = [sh.ppm(B_chk + perturbed_field(rings, ring, phi, psi, side, [P_chk], erng)[0])
            for _ in range(a.error_draws)]
    med, p90 = np.median(real), np.percentile(real, 90)
    log(f'RESULT {n} new {side:g} mm cubes (+ {len(inst["ring"])} installed): perfect {cur:.0f} ppm, '
        f'as built {med:.0f} median / {p90:.0f} p90 ({a.error_draws} installations)')
    lay = pd.DataFrame(dict(ring=np.r_[ring, inst['ring']], z=np.r_[rings.z(ring, side), rings.z(inst['ring'], inst['a'])],
                            size_mm=alla, phi_deg=np.degrees(np.r_[phi, inst['phi']]),
                            psi_deg=np.degrees(np.mod(np.r_[psi, inst['psi']], 2 * np.pi)),
                            pass_=np.r_[np.full(n, a.npass), np.zeros(len(inst['ring']), int)]))
    lay = lay.rename(columns={'pass_': 'new_in_pass'})
    lay.round(4).to_csv(os.path.join(a.out, f'pass{a.npass}_{tag}.csv'), index=False)
    with open(os.path.join(a.out, 'summary.csv'), 'a') as f:
        if f.tell() == 0:
            f.write('field,pass,before,new_cubes,installed,perfect,real_median,real_p90\n')
        f.write(f'{tag},{a.npass},{sh.ppm(B_chk):.1f},{n},{len(inst["ring"])},{cur:.1f},{med:.1f},{p90:.1f}\n')


if __name__ == '__main__':
    main()
