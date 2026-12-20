#!/usr/bin/env python3
"""One-pass passive shim for the 12 cm magnets: 1/8" (K&J B222) and 1/16" (K&J B111) cubes, one map, at most --cap
cubes, optimized for the as-built ppm (each cube's own errors included), not the perfect-cube ppm.

Why the robust score: in a single pass the cubes' own errors (+-3 % Br, +-1.5 deg, +-0.1 mm) stay in the final field
(a 75-cube layout at 227 ppm perfect is 290 ppm as built). Every point p of the DSV gets an error spread sigma(p) from
the cubes near it: sigma^2 = sum over cubes of (s_Br A)^2 + (s_ang A_90)^2 + (s_ang A_z)^2 (A: the cube's Bx at p;
A_90: the same cube magnetized 90 deg further round; A_z: magnetized along z; s_Br = 3 %/sqrt 3 and s_ang = 1.5 deg/2
are the rms of the error model). The search and the refinement minimize the peak-to-peak of the band
[B - k sigma, B + k sigma]; k = 1.25 matches the Monte Carlo median of earlier layouts (1.7: the p90).

  A. 1/8" cubes: continuous optimum (LP, density on every ring plane) rounded to whole cubes, grid local search on the
     perfect field (add / remove / move, random kicks), sequential-LP refinement on the robust band;
  B. 1/16" cubes on top of them, up to --cap in all: continuous optimum of what is left, rounded, grid local search on
     the robust band;
  C. every cube refined together (angle round the ring and magnetization angle; exact finite-difference Jacobian,
     Gurobi LP on the robust band over the grid points and the 600 worst check points; cubes keep clear of each other
     and the rods);
  D. checked on --check-points with every cube's own errors, --error-draws installations: median / p90.

Fields come from utilities/fastshim.py (numba, all cores; magpylib's exact cuboid formula). Ring stack as
shim_two_pass_12cm.py: 195/185 mm rings, cube centres r 95, 4 M2 rods.

  utilities/shim_one_pass_12cm.py designs/12cm_fdm_72mT/placements.csv --build 0 --cap 60 --out DIR
  utilities/shim_one_pass_12cm.py designs/12cm_fdm_72mT/placements.csv --map map.csv --cap 60 --out DIR
"""
import argparse, os, sys, time
import numpy as np, pandas as pd, gurobipy as gp
from gurobipy import GRB

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import shim_12cm as sh
import shim_two_pass_12cm as tp
import fastshim as fs

BR = 1300.0                               # N42, mT
NSITES = {3.175: 240, 1.5875: 480}        # grid sites per ring for the search
ND = 16                                   # magnetization directions on the search grid
S_BR = 0.03 / np.sqrt(3)                  # rms of uniform +-3 %
S_ANG = np.deg2rad(1.5) / 2               # rms per axis of a tilt uniform on a 1.5 deg cap
EPS = 0.01                                # ppm: least improvement a search move must make


def cube_pos(rings, ring, phi, a):
    return np.c_[tp.RR * np.cos(phi), tp.RR * np.sin(phi), rings.tops[ring] - tp.TOP_GAP - a / 2]


def bx(rings, ring, phi, psi, a, P):
    """nominal Bx (n, m) of each cube; a: side of each cube (array) or one side"""
    a = np.ascontiguousarray(np.broadcast_to(np.asarray(a, float), np.shape(ring)))
    return fs.cube_bx(cube_pos(rings, ring, phi, a), np.asarray(psi, float), a, BR, P)


def bx_var(rings, ring, phi, psi, a, P):
    """nominal Bx (n, m) and error variance (n, m) of each cube"""
    a = np.ascontiguousarray(np.broadcast_to(np.asarray(a, float), np.shape(ring)))
    g = fs.cube_g(cube_pos(rings, ring, phi, a), np.asarray(psi, float), a, P)
    return BR * g[0], BR ** 2 * (S_BR ** 2 * g[0] ** 2 + S_ANG ** 2 * (g[1] ** 2 + g[2] ** 2))


def bx_real(rings, ring, phi, psi, a, P, rng):
    """total Bx of the cubes with one random error draw (+-0.1 mm, +-3 % Br, +-1.5 deg)"""
    n = len(ring)
    pos = cube_pos(rings, ring, phi, a) + rng.uniform(-0.1, 0.1, (n, 3))
    mag = sh.random_magnetization(n, BR, 0.03, 1.5, rng)
    return fs.sum_bx(pos, np.asarray(psi, float), np.asarray(a, float), mag, P)


class Grid:
    """search candidates of one cube size: (ring, site, direction), with Bx and error variance on the grid points"""

    def __init__(self, rings, a, P):
        self.a, self.ns = a, NSITES[a]
        self.PHI = 2 * np.pi * np.arange(self.ns) / self.ns
        dirs = 2 * np.pi * np.arange(ND) / ND
        kk, ii, jj = np.meshgrid(np.arange(rings.n), np.arange(self.ns), np.arange(ND), indexing='ij')
        CR, CI, CJ = kk.ravel(), ii.ravel(), jj.ravel()
        _, lo, hi = tp.sector(self.PHI, a)
        ok = (self.PHI[CI] >= lo[CI]) & (self.PHI[CI] <= hi[CI])
        self.CR, self.CI, self.CJ = CR[ok], CI[ok], CJ[ok]
        self.CPHI, self.CPSI = self.PHI[self.CI], self.PHI[self.CI] + dirs[self.CJ]
        self.n = len(self.CR)
        self.look = -np.ones((rings.n, self.ns, ND), np.int64)
        self.look[self.CR, self.CI, self.CJ] = np.arange(self.n)
        self.A = np.empty((self.n, len(P)), np.float32)
        self.V = np.empty((self.n, len(P)), np.float32)
        for s in range(0, self.n, 8000):
            e = slice(s, s + 8000)
            A, V = bx_var(rings, self.CR[e], self.CPHI[e], self.CPSI[e], a, P)
            self.A[e], self.V[e] = A, V

    def near(self, ring, phi, deg):
        """candidates on this ring within +-deg of phi"""
        w = int(deg / (360 / self.ns))
        c = int(round(phi / (2 * np.pi / self.ns)))
        idx = self.look[ring, (c + np.arange(-w, w + 1)) % self.ns].ravel()
        return idx[idx >= 0]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('csv', help='design placements.csv')
    ap.add_argument('--out', required=True, help='output folder')
    ap.add_argument('--cap', type=int, default=74, help='most cubes (both sizes)')
    ap.add_argument('--big-cap', type=int, default=38, help='most 1/8" cubes')
    ap.add_argument('--k', type=float, default=1.25, help='sigmas of cube error on each side of the field in the score')
    ap.add_argument('--build', type=int, default=0, help='simulated as-built build index')
    ap.add_argument('--build-seed', type=int, default=1, help='seed of the simulated builds (shim_12cm.py uses 1)')
    ap.add_argument('--map', help='measured map csv (x, y, z mm, Bx mT) instead of a simulated build')
    ap.add_argument('--target', type=float, default=230, help='ppm for the continuous 1/8" seed')
    ap.add_argument('--target2', type=float, default=200, help='ppm for the continuous 1/16" seed')
    ap.add_argument('--lp-sites', type=int, default=120, help='density sites per ring in the continuous LPs')
    ap.add_argument('--grid-points', type=int, default=2000)
    ap.add_argument('--check-points', type=int, default=8000)
    ap.add_argument('--search-big', type=float, default=90, help='s of random kicks, 1/8" cubes')
    ap.add_argument('--search-time', type=float, default=120, help='s of random kicks, 1/16" cubes')
    ap.add_argument('--kick', type=int, default=5, help='cubes removed per kick')
    ap.add_argument('--search-seed', type=int, default=0)
    ap.add_argument('--near', type=float, default=15, help='a move shifts a cube by at most this many degrees')
    ap.add_argument('--slp', type=int, default=150, help='refinement iterations (each refinement)')
    ap.add_argument('--error-draws', type=int, default=300)
    ap.add_argument('--threads', type=int, default=0, help='Gurobi threads (0: all)')
    ap.add_argument('--tag', default='', help='suffix of the output names')
    a = ap.parse_args()
    T0 = time.time()
    os.makedirs(a.out, exist_ok=True)
    tag = ('map' if a.map else f'b{a.build}' + (f's{a.build_seed}' if a.build_seed != 1 else '')) + a.tag
    logf = open(os.path.join(a.out, f'one_pass_{tag}.log'), 'w')

    def log(s):
        s = f'[{time.time() - T0:6.0f} s] {tag}: {s}'
        print(s, flush=True); logf.write(s + '\n'); logf.flush()

    rings = tp.Rings(a.csv)
    rng = np.random.default_rng(31 + a.build + 100 * a.build_seed + 7919 * a.search_seed)
    if a.map:
        M = pd.read_csv(a.map)
        P_chk, B_chk = M[['x', 'y', 'z']].to_numpy(float), np.abs(M['Bx'].to_numpy(float))
        sub = np.linspace(0, len(P_chk) - 1, min(a.grid_points, len(P_chk))).round().astype(int)
        P_g, B_g = P_chk[sub], B_chk[sub]
    else:
        P_g, P_chk = sh.sphere_points(a.grid_points, 60), sh.sphere_points(a.check_points, 60)
        _, _, _, builds = sh.as_built(a.csv, 1300, 3.0, 1.5, 0.1, [P_g, P_chk], a.build_seed, a.build + 1)
        (B_g, B_chk), _, _ = builds[a.build]
    B0 = B_g.mean()
    log(f'{len(P_chk)} check points; field {sh.ppm(B_chk):.0f} ppm, B0 {B_chk.mean():.3f} mT; cap {a.cap}, k {a.k}')
    G = [Grid(rings, s, P_g) for s in (3.175, 1.5875)]
    log('candidates: ' + ', '.join(f'{g.n} x {g.a:g} mm' for g in G))
    # W[s][z]: sites of grid s within the clearance of a cube of size z (|offset| <= W conflicts)
    W = [[int(np.ceil(tp.dphi(G[s].a, G[z].a) / (2 * np.pi / G[s].ns) - 1e-9)) - 1 for z in range(2)] for s in range(2)]
    k = a.k

    def band(F, V, kk):
        if kk == 0:
            return (F.max(-1) - F.min(-1)) / B0 * 1e6
        sd = kk * np.sqrt(np.maximum(V, 0))
        return ((F + sd).max(-1) - (F - sd).min(-1)) / B0 * 1e6

    class State:
        """grid cubes in sel on top of a fixed base (field, variance, blocked sites)"""

        def __init__(self, sel, base):
            self.sel, self.F, self.V = [], base[0].astype(float).copy(), base[1].astype(float).copy()
            self.block = [b.copy() for b in base[2]]
            for c in sel:
                self.add(c)

        def _mark(self, c, d):
            z, i = c
            phi = G[z].CPHI[i]
            for s in range(2):
                ctr = int(round(phi / (2 * np.pi / G[s].ns)))
                self.block[s][G[z].CR[i], (ctr + np.arange(-W[s][z], W[s][z] + 1)) % G[s].ns] += d

        def add(self, c):
            self.sel.append(c); self.F += G[c[0]].A[c[1]]; self.V += G[c[0]].V[c[1]]
            self._mark(c, 1)

        def rm(self, c):
            self.sel.remove(c); self.F -= G[c[0]].A[c[1]]; self.V -= G[c[0]].V[c[1]]
            self._mark(c, -1)

        def free(self, s, idx):
            g = G[s]
            return idx[self.block[s][g.CR[idx], g.CI[idx]] == 0]

        def score(self, kk):
            return band(self.F, self.V, kk)

    def best_of(st, s, idx, kk):
        if not len(idx):
            return np.inf, None
        v = fs.band_rows(st.F, st.V, G[s].A, G[s].V, idx, float(kk)) / B0 * 1e6
        j = v.argmin()
        return v[j], (s, int(idx[j]))

    def descend(st, sizes, kk, cap, deadline):
        cur = st.score(kk)
        while time.time() < deadline:
            moves = []
            if len(st.sel) < cap:
                for s in sizes:
                    moves.append((*best_of(st, s, st.free(s, np.arange(G[s].n)), kk), None))
            for c in list(st.sel):
                st.rm(c); moves.append((st.score(kk), None, c)); st.add(c)
            if not any(m_[0] < cur - EPS for m_ in moves):
                for c in list(st.sel):
                    st.rm(c)
                    ring, phi = G[c[0]].CR[c[1]], G[c[0]].CPHI[c[1]]
                    for s in sizes:
                        moves.append((*best_of(st, s, st.free(s, G[s].near(ring, phi, a.near)), kk), c))
                    st.add(c)
            v, c_in, c_out = min(moves, key=lambda x_: x_[0])
            if v >= cur - EPS:
                return cur
            if c_out is not None: st.rm(c_out)
            if c_in is not None: st.add(c_in)
            cur = st.score(kk)
        return cur

    def search(sel, base, sizes, kk, cap, secs, what):
        T1, it = time.time(), 0
        st = State(sel, base)
        best = (descend(st, sizes, kk, cap, T1 + secs), list(st.sel))
        while time.time() - T1 < secs and best[1]:
            it += 1
            st = State(best[1], base)
            for j in rng.choice(len(st.sel), size=min(a.kick, len(st.sel)), replace=False):
                st.rm(best[1][j])
            v = descend(st, sizes, kk, cap, T1 + secs)
            if v < best[0] - 0.05:
                best = (v, list(st.sel))
        log(f'{what} ({it} kicks): {len(best[1])} cubes, {best[0]:.1f} ppm on the grid')
        return best[1]

    def continuous(z, base, lay, target, cap):
        """least magnet of size z reaching `target` on top of the fixed layout (LP over density on every ring plane,
        8 directions; sites near fixed cubes and the rods excluded), rounded to whole cubes (shim_12cm.place, several
        offsets), snapped to the grid; over the cap, the least useful cubes are dropped"""
        g = G[z]
        st0 = sh.Stack(g.a, BR, rings.z(np.arange(rings.n), g.a), 200, ring_od=tp.RING_OD, ring_id=tp.RING_ID,
                       n_rods=tp.N_RODS, rod_d=tp.ROD_D, rod_wall=tp.ROD_WALL)
        ns = a.lp_sites
        phi_g = 2 * np.pi * np.arange(ns) / ns
        dirs = 2 * np.pi * np.arange(8) / 8
        ring = np.repeat(np.arange(rings.n), ns * 8)
        ph = np.tile(np.repeat(phi_g, 8), rings.n)
        Popt, Bopt = P_g[::2], base[0][::2].astype(float)
        Ac = bx(rings, ring, ph, ph + np.tile(dirs, rings.n * ns), g.a, Popt)
        Ac = (Ac - Ac.mean(1, keepdims=True)).T
        d0 = Bopt - Bopt.mean()
        scale = Bopt.mean() / 2e6                                          # t is the half-width
        cap_d = np.tile(np.where(st0.allowed(phi_g), (2 * np.pi * tp.RR / ns) / st0.gap, 0.0), (rings.n, 1))
        for r_, f_, s_ in zip(lay['ring'], lay['phi'], lay['size']):
            cap_d[r_, np.abs(np.angle(np.exp(1j * (phi_g - f_)))) < tp.dphi(g.a, s_) + 1.0 / tp.RR] = 0
        m = gp.Model()
        m.Params.OutputFlag, m.Params.Threads, m.Params.Method, m.Params.Crossover = 0, a.threads, 2, 0
        x = m.addMVar(Ac.shape[1], lb=0)
        t = m.addVar(lb=0, ub=target * scale)
        m.addConstr(Ac @ x - t <= -d0)
        m.addConstr(-Ac @ x - t <= d0)
        m.addConstr(x.reshape(rings.n * ns, 8).sum(1) <= cap_d.ravel())
        m.setObjective(x.sum(), GRB.MINIMIZE)
        m.optimize()
        if m.Status != GRB.OPTIMAL:                                       # target out of reach: the best reachable
            t.UB = GRB.INFINITY
            m.setObjective(t, GRB.MINIMIZE); m.optimize()
            t.UB = t.X * 1.02
            m.setObjective(x.sum(), GRB.MINIMIZE); m.optimize()
        X = x.X.reshape(rings.n, ns, 8)
        Vd = X @ np.c_[np.cos(dirs), np.sin(dirs)]
        best = None
        for off in np.linspace(0.5, 0.0, 6, endpoint=False):
            rg, pp, ps = sh.place(st0, phi_g, Vd, off, 5000)
            ok = np.ones(len(rg), bool)
            for r_, f_, s_ in zip(lay['ring'], lay['phi'], lay['size']):
                ok &= ~((rg == r_) & (np.abs(np.angle(np.exp(1j * (pp - f_)))) < tp.dphi(g.a, s_)))
            rg, pp, ps = rg[ok], pp[ok], ps[ok]
            v = sh.ppm(base[0] + (bx(rings, rg, pp, ps, g.a, P_g).sum(0) if len(rg) else 0))
            if best is None or v < best[0]:
                best = (v, rg, pp, ps)
        _, rg, pp, ps = best
        st = State([], base)
        for r_, f_, p_ in zip(rg, pp, ps):
            i = int(np.round(np.mod(f_, 2 * np.pi) / (2 * np.pi / g.ns))) % g.ns
            j = int(np.round(np.mod(p_ - g.PHI[i], 2 * np.pi) / (2 * np.pi / ND))) % ND
            for di in (0, 1, -1, 2, -2):
                c = g.look[r_, (i + di) % g.ns, j]
                if c >= 0 and st.block[z][r_, (i + di) % g.ns] == 0:
                    st.add((z, int(c))); break
        n0 = len(st.sel)
        while len(st.sel) > cap:
            v = []
            for c in list(st.sel):
                st.rm(c); v.append((st.score(k), c)); st.add(c)
            st.rm(min(v, key=lambda x_: x_[0])[1])
        log(f'{g.a:g} mm continuous optimum: {target:g} ppm needs {X.sum():.1f} cubes of magnet; rounded {n0} cubes, '
            f'{len(st.sel)} kept: {st.score(0):.0f} ppm perfect on the grid')
        return st.sel

    def as_layout(sel, lay=None):
        out = dict(ring=np.array([G[z].CR[i] for z, i in sel], int),
                   phi=np.mod(np.array([G[z].CPHI[i] for z, i in sel], float), 2 * np.pi),
                   psi=np.array([G[z].CPSI[i] for z, i in sel], float), size=np.array([G[z].a for z, _ in sel]))
        if lay is not None:
            out = {key: np.r_[lay[key], out[key]] for key in out}
        return out

    def fields(lay, P, ph=None, ps=None, var=False):
        ph = lay['phi'] if ph is None else ph
        ps = lay['psi'] if ps is None else ps
        if var:
            return bx_var(rings, lay['ring'], ph, ps, lay['size'], P)
        return bx(rings, lay['ring'], ph, ps, lay['size'], P)

    def base_of(lay):
        """field, variance and blocked grid sites (one extra site of margin) of a fixed layout"""
        F, V = fields(lay, P_g, var=True)
        block = [np.zeros((rings.n, g.ns), np.int32) for g in G]
        for r_, f_, a_ in zip(lay['ring'], lay['phi'], lay['size']):
            for s in range(2):
                w = int(np.ceil(tp.dphi(G[s].a, a_) / (2 * np.pi / G[s].ns)))
                block[s][r_, (int(np.round(f_ / (2 * np.pi / G[s].ns))) + np.arange(-w, w + 1)) % G[s].ns] += 1
        return B_g + F.sum(0), V.sum(0), block

    def ev(lay, ph, ps):
        F, V = fields(lay, P_chk, ph, ps, True)
        Bt, Vt = B_chk + F.sum(0), V.sum(0)
        return band(Bt, Vt, k), sh.ppm(Bt), Bt, Vt

    def refine(lay, iters, what):
        """sequential-LP refinement of every cube's angle round the ring and magnetization angle, robust band"""
        ring, size, n = lay['ring'], lay['size'], len(lay['ring'])
        phi, psi = lay['phi'].copy(), lay['psi'].copy()
        cur, perf, Bc, Vc = ev(lay, phi, psi)
        log(f'{what}: {n} cubes, band {cur:.0f} on the check points (perfect {perf:.0f})')
        step_phi, step_psi, h = 0.5 / tp.RR, np.deg2rad(5), 1e-5
        keep = np.array([tp.rod_keep(s) - tp.rod_keep(0.0) for s in size])
        it_ = 0
        for it_ in range(iters):
            sd = k * np.sqrt(Vc)
            hot = np.r_[np.argsort(Bc + sd)[-300:], np.argsort(Bc - sd)[:300]]
            P = np.vstack([P_g, P_chk[hot]])
            E, Ve = fields(lay, P, phi, psi, True)
            B = np.r_[B_g, B_chk[hot]] + E.sum(0)
            S = k * np.sqrt(Ve.sum(0))
            J = np.vstack([(fields(lay, P, phi + h, psi) - E) / h, (fields(lay, P, phi, psi + h) - E) / h]).T
            sc = 1e6 / B.mean()
            m = gp.Model()
            m.Params.OutputFlag, m.Params.Threads = 0, a.threads
            dx = m.addMVar(2 * n, lb=np.r_[np.full(n, -step_phi), np.full(n, -step_psi)],
                           ub=np.r_[np.full(n, step_phi), np.full(n, step_psi)])
            U, L = m.addVar(lb=-GRB.INFINITY), m.addVar(lb=-GRB.INFINITY)
            Js, Bs, Ss = J * sc, (B - B.mean()) * sc, S * sc
            m.addConstr(Js @ dx + Bs + Ss <= U)
            m.addConstr(Js @ dx + Bs - Ss >= L)
            secs, slo, shi = tp.sector(phi, 0.0)
            m.addConstr(dx[:n] >= slo + keep - phi)
            m.addConstr(dx[:n] <= shi - keep - phi)
            for r_ in np.unique(ring):
                for qd in range(tp.N_RODS):
                    j = np.flatnonzero((ring == r_) & (secs == qd))
                    j = j[np.argsort(phi[j])]
                    for p_, q_ in zip(j[:-1], j[1:]):
                        m.addConstr(dx[q_] - dx[p_] >= tp.dphi(size[p_], size[q_]) - (phi[q_] - phi[p_]))
            m.setObjective(U - L)
            m.optimize()
            if m.Status != GRB.OPTIMAL:
                step_phi, step_psi = step_phi / 2, step_psi / 2
                continue
            nphi, npsi = phi + dx.X[:n], psi + dx.X[n:]
            new, newp, nB, nV = ev(lay, nphi, npsi)
            if new < cur - 0.05:
                phi, psi, cur, perf, Bc, Vc = np.mod(nphi, 2 * np.pi), npsi, new, newp, nB, nV
                step_phi, step_psi = min(step_phi * 1.5, 3 / tp.RR), min(step_psi * 1.5, np.deg2rad(20))
            else:
                step_phi, step_psi = step_phi / 2, step_psi / 2
                if step_phi * tp.RR < 0.002:
                    break
        log(f'{what} refined ({it_ + 1} steps): band {cur:.1f} ppm on the check points (perfect {perf:.1f})')
        return dict(lay, phi=phi, psi=psi), cur, perf

    # A: 1/8" cubes
    empty = dict(ring=np.zeros(0, int), phi=np.zeros(0), psi=np.zeros(0), size=np.zeros(0))
    base0 = (B_g, np.zeros(len(B_g)), [np.zeros((rings.n, g.ns), np.int32) for g in G])
    ncap = min(a.big_cap, a.cap)
    sel = continuous(0, base0, empty, a.target, ncap)
    sel = search(sel, base0, [0], 0, ncap, a.search_big, '1/8" cubes, perfect field')
    lay, cur, perf = refine(as_layout(sel), a.slp, '1/8" cubes')
    # B, C: 1/16" cubes on top, then all together
    if a.cap > len(lay['ring']):
        base = base_of(lay)
        room = a.cap - len(lay['ring'])
        sel = continuous(1, base, lay, a.target2, room)
        sel = search(sel, base, [1], k, room, a.search_time, '1/16" cubes, robust band')
        lay, cur, perf = refine(as_layout(sel, lay), a.slp, 'all cubes')
    ring, phi, psi, size = lay['ring'], lay['phi'], lay['psi'], lay['size']
    n = len(ring)

    # D: every cube's own errors
    erng = np.random.default_rng(2000 + a.build + 100 * a.build_seed)
    real = [sh.ppm(B_chk + bx_real(rings, ring, phi, psi, size, P_chk, erng)) for _ in range(a.error_draws)]
    med, p90 = np.median(real), np.percentile(real, 90)
    nbig, nsmall = int((size == 3.175).sum()), int((size == 1.5875).sum())
    log(f'RESULT {n} cubes ({nbig} x 1/8", {nsmall} x 1/16"): perfect {perf:.0f} ppm, band {cur:.0f}, '
        f'as built {med:.0f} median / {p90:.0f} p90 ({a.error_draws} installations), {(time.time() - T0) / 60:.1f} min')
    o = np.lexsort((phi, ring))
    pd.DataFrame(dict(ring=ring[o], z=rings.z(ring[o], size[o]), size_mm=size[o], phi_deg=np.degrees(phi[o]),
                      psi_deg=np.degrees(np.mod(psi[o], 2 * np.pi)))).round(4).to_csv(
        os.path.join(a.out, f'one_pass_{tag}.csv'), index=False)
    with open(os.path.join(a.out, 'summary.csv'), 'a') as f:
        if f.tell() == 0:
            f.write('field,cap,k,before,cubes,eighth,sixteenth,perfect,band,real_median,real_p90,minutes\n')
        f.write(f'{tag},{a.cap},{a.k:g},{sh.ppm(B_chk):.1f},{n},{nbig},{nsmall},{perf:.1f},{cur:.1f},{med:.1f},'
                f'{p90:.1f},{(time.time() - T0) / 60:.1f}\n')


if __name__ == '__main__':
    main()
