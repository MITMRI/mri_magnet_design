"""numba kernels for the shim tools: exact cuboid fields (magpylib's analytic formula, Yang / Engel-Herbert / Cichon
bottQ4 form) and the fused peak-to-peak score of many candidate cubes. Parallel over all cores.

Cubes lie flat, rotated by psi about z, side a, centre pos; local magnetization (mx, my, mz) in mT along the cube's own
axes (local x is the nominal direction). Only Bx (global) is returned: the field the shims correct."""
import numpy as np
from numba import njit, prange

INV4PI = 1.0 / (4.0 * np.pi)


@njit(cache=True, fastmath=False, inline='always')
def _local_g(x, y, z, a, b, c):
    """local field of unit magnetization along local x, y, z: returns the 9 components (B_from_mx, B_from_my,
    B_from_mz), each (bx, by, bz), for an observer at local (x, y, z) of a cuboid of half-sides a, b, c"""
    sx = 1.0
    sy = 1.0
    sz = 1.0
    # signs: qsigns[i, j] built from flips
    q00 = 1.0; q01 = 1.0; q02 = 1.0
    q10 = 1.0; q11 = 1.0; q12 = 1.0
    q20 = 1.0; q21 = 1.0; q22 = 1.0
    if x < 0:
        x = -x
        q01 = -q01; q02 = -q02; q10 = -q10; q20 = -q20
    if y > 0:
        y = -y
        q01 = -q01; q10 = -q10; q12 = -q12; q21 = -q21
    if z > 0:
        z = -z
        q02 = -q02; q12 = -q12; q20 = -q20; q21 = -q21
    xma = x - a; xpa = x + a
    ymb = y - b; ypb = y + b
    zmc = z - c; zpc = z + c
    xma2 = xma * xma; xpa2 = xpa * xpa
    ymb2 = ymb * ymb; ypb2 = ypb * ypb
    zmc2 = zmc * zmc; zpc2 = zpc * zpc
    mmm = np.sqrt(xma2 + ymb2 + zmc2)
    pmp = np.sqrt(xpa2 + ymb2 + zpc2)
    pmm = np.sqrt(xpa2 + ymb2 + zmc2)
    mmp = np.sqrt(xma2 + ymb2 + zpc2)
    mpm = np.sqrt(xma2 + ypb2 + zmc2)
    ppp = np.sqrt(xpa2 + ypb2 + zpc2)
    ppm = np.sqrt(xpa2 + ypb2 + zmc2)
    mpp = np.sqrt(xma2 + ypb2 + zpc2)
    ff2x = np.log((xma + mmm) * (xpa + ppm) * (xpa + pmp) * (xma + mpp)) - \
        np.log((xpa + pmm) * (xma + mpm) * (xma + mmp) * (xpa + ppp))
    ff2y = np.log((-ymb + mmm) * (-ypb + ppm) * (-ymb + pmp) * (-ypb + mpp)) - \
        np.log((-ymb + pmm) * (-ypb + mpm) * (ymb - mmp) * (ypb - ppp))
    ff2z = np.log((-zmc + mmm) * (-zmc + ppm) * (-zpc + pmp) * (-zpc + mpp)) - \
        np.log((-zmc + pmm) * (zmc - mpm) * (-zpc + mmp) * (zpc - ppp))
    ff1x = (np.arctan2(ymb * zmc, xma * mmm) - np.arctan2(ymb * zmc, xpa * pmm)
            - np.arctan2(ypb * zmc, xma * mpm) + np.arctan2(ypb * zmc, xpa * ppm)
            - np.arctan2(ymb * zpc, xma * mmp) + np.arctan2(ymb * zpc, xpa * pmp)
            + np.arctan2(ypb * zpc, xma * mpp) - np.arctan2(ypb * zpc, xpa * ppp))
    ff1y = (np.arctan2(xma * zmc, ymb * mmm) - np.arctan2(xpa * zmc, ymb * pmm)
            - np.arctan2(xma * zmc, ypb * mpm) + np.arctan2(xpa * zmc, ypb * ppm)
            - np.arctan2(xma * zpc, ymb * mmp) + np.arctan2(xpa * zpc, ymb * pmp)
            + np.arctan2(xma * zpc, ypb * mpp) - np.arctan2(xpa * zpc, ypb * ppp))
    ff1z = (np.arctan2(xma * ymb, zmc * mmm) - np.arctan2(xpa * ymb, zmc * pmm)
            - np.arctan2(xma * ypb, zmc * mpm) + np.arctan2(xpa * ypb, zmc * ppm)
            - np.arctan2(xma * ymb, zpc * mmp) + np.arctan2(xpa * ymb, zpc * pmp)
            + np.arctan2(xma * ypb, zpc * mpp) - np.arctan2(xpa * ypb, zpc * ppp))
    return (ff1x * q00 * INV4PI, ff2z * q01 * INV4PI, ff2y * q02 * INV4PI,
            ff2z * q10 * INV4PI, ff1y * q11 * INV4PI, -ff2x * q12 * INV4PI,
            ff2y * q20 * INV4PI, -ff2x * q21 * INV4PI, ff1z * q22 * INV4PI)


@njit(cache=True, inline='always')
def _gx3(px, py, pz, cx, cy, cz, cs, sn, h):
    """global Bx at p of a cube (centre c, rotation cs/sn, half side h) from unit local mx, my, mz"""
    rx = px - cx; ry = py - cy; rz = pz - cz
    xl = cs * rx + sn * ry
    yl = -sn * rx + cs * ry
    g = _local_g(xl, yl, rz, h, h, h)
    # global Bx = cs * bx_local - sn * by_local
    return (cs * g[0] - sn * g[1], cs * g[3] - sn * g[4], cs * g[6] - sn * g[7])


@njit(parallel=True, cache=True)
def cube_g(pos, psi, a, P):
    """(3, n, m): global Bx at P of each cube for unit (1 mT) local magnetization along x, y, z"""
    n, m = pos.shape[0], P.shape[0]
    out = np.empty((3, n, m))
    for t in prange(n * m):
        i = t // m; j = t - i * m
        g = _gx3(P[j, 0], P[j, 1], P[j, 2], pos[i, 0], pos[i, 1], pos[i, 2], np.cos(psi[i]), np.sin(psi[i]),
                 0.5 * a[i])
        out[0, i, j] = g[0]; out[1, i, j] = g[1]; out[2, i, j] = g[2]
    return out


@njit(parallel=True, cache=True)
def cube_bx(pos, psi, a, br, P):
    """(n, m): global Bx at P of each cube magnetized along local x with br mT"""
    n, m = pos.shape[0], P.shape[0]
    out = np.empty((n, m))
    for t in prange(n * m):
        i = t // m; j = t - i * m
        g = _gx3(P[j, 0], P[j, 1], P[j, 2], pos[i, 0], pos[i, 1], pos[i, 2], np.cos(psi[i]), np.sin(psi[i]),
                 0.5 * a[i])
        out[i, j] = br * g[0]
    return out


@njit(parallel=True, cache=True)
def sum_bx(pos, psi, a, mag, P):
    """(m,): total global Bx at P of cubes with local magnetization mag (n, 3), mT"""
    n, m = pos.shape[0], P.shape[0]
    out = np.zeros(m)
    for j in prange(m):
        s = 0.0
        for i in range(n):
            g = _gx3(P[j, 0], P[j, 1], P[j, 2], pos[i, 0], pos[i, 1], pos[i, 2], np.cos(psi[i]), np.sin(psi[i]),
                     0.5 * a[i])
            s += mag[i, 0] * g[0] + mag[i, 1] * g[1] + mag[i, 2] * g[2]
        out[j] = s
    return out


@njit(parallel=True, cache=True, fastmath=True)
def band_rows(F, V, A, VA, idx, k):
    """peak-to-peak of [F + A_j - k sqrt(V + VA_j), F + A_j + k sqrt(V + VA_j)] for every row j in idx (k = 0: of
    F + A_j; VA unused)"""
    out = np.empty(len(idx))
    m = F.shape[0]
    for r in prange(len(idx)):
        j = idx[r]
        hi = -1e30; lo = 1e30
        if k == 0.0:
            for p in range(m):
                f = F[p] + A[j, p]
                if f > hi: hi = f
                if f < lo: lo = f
        else:
            for p in range(m):
                f = F[p] + A[j, p]
                s = k * np.sqrt(max(V[p] + VA[j, p], 0.0))
                if f + s > hi: hi = f + s
                if f - s < lo: lo = f - s
        out[r] = hi - lo
    return out
