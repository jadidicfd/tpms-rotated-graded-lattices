"""p2_geom.py - voxel boxes for the second JFM paper: graded, hybrid (blended) and rotated TPMS lattices.

A box is (mx, my, mz) cells with N voxels per cell edge L (cubic cells; lam != 1 only for uniform stretched cells).
Level set of a blend of families A and B with weight w (0 = A, 1 = B):
    H = (1 - w) F_A / s_A + w F_B / s_B,   s = rms of F over one period;   SOLID where H >= T(w, eps),
with T the eps-quantile of H over one period at that w, so the LOCAL porosity follows the prescribed eps(s)
in graded lattices and stays at eps through every blend (scale separation between s and the cell is not assumed
in the solver, only in this definition of the local design porosity).
Profiles along the grading coordinate s (box axis `gax`, period P cells, xi = s / P in [0, 1)):
    cos : eps = e0 - de cos(2 pi xi)          (minimum porosity at xi = 0, maximum at 1/2; mirror symmetric)
    saw : eps = e0 + de (2 xi_s - 1), xi_s = periodic ramp that rises over 1 - r and falls back over r = 1 cell / P
          (pores open gradually along +s and close over one cell: the box is not mirror symmetric)
    lay : w = smoothed square wave, A for xi < 1/2 and B for xi > 1/2, tanh transitions of 10-90 % width del cells
Rotation: the flow is rotated relative to the lattice by rotating the body force in the lattice-aligned box (the
infinite periodic medium is the same). 'vox345' instead turns the lattice by atan(3/4) about y (5 x my x 5 cells is
an exact period), as a check of that equivalence and of the voxel walls."""
import numpy as np
import tpms_geom as tg

_S = {}


def _std(f):
    if f not in _S:
        _S[f] = float(np.sqrt(np.mean(_per(f) ** 2)))
    return _S[f]


_P = {}


def _per(f, M=72):
    if f not in _P:
        t = 2 * np.pi * (np.arange(M) + 0.5) / M
        X, Y, Z = np.meshgrid(t, t, t, indexing="ij")
        _P[f] = tg.F(f, X, Y, Z).ravel()
    return _P[f]


def threshold(A, B, w, eps):
    h = _per(A) / _std(A) if w == 0 else (1 - w) * _per(A) / _std(A) + w * _per(B) / _std(B)
    n = h.size
    k = min(max(int(round(eps * n)), 1), n - 1)
    q = np.partition(h, [k - 1, k])
    return 0.5 * (q[k - 1] + q[k])


def profile(sp, s):
    """local design (w, eps) at grading coordinate s in cells (arrays)"""
    e0, de, P = float(sp["eps"]), float(sp.get("de", 0)), float(sp.get("P", 1))
    kind = sp.get("kind", "uni")
    xi = np.mod(s / P, 1.0)
    w = np.full_like(s, float(sp.get("w", 0.0))); eps = np.full_like(s, e0)
    if kind == "cos":
        eps = e0 - de * np.cos(2 * np.pi * xi)
    elif kind == "saw":
        r = 1.0 / P
        x1 = np.where(xi < 1 - r, xi / (1 - r), (1 - xi) / r)
        eps = e0 + de * (2 * x1 - 1)
    elif kind == "lay":
        d = float(sp.get("del", 0.25)) / 2.197 / P             # 10-90 % width of a tanh(x/(2a)) step is 4.394 a
        if d <= 0:
            w = (xi >= 0.5).astype(float)
        else:
            f = lambda x: 0.5 * (1 + np.tanh(x / d))           # noqa: E731
            w = f(xi - 0.5) - f(xi - 1.0) + 1 - f(xi)          # A on (0, 1/2), B on (1/2, 1), periodic
            w = np.clip(w, 0, 1)
    return w, eps


def _build_vec(sp, eps0):
    """porosity wave along any direction k (cycles per cell, whole periods in the box), xi = k.x: cosv = eps0 - de cos(2 pi xi),
    sawv = the asymmetric sawtooth of 'saw' (porosity rises along +k over 3/4 of the period and falls back over 1/4)"""
    N = int(sp["N"]); A = sp["A"]; k = [float(v) for v in sp["k"]]; m = sp["cells"]; de = float(sp["de"])
    h = np.sort(_per(A) / _std(A)); q = (np.arange(h.size) + 0.5) / h.size                 # threshold T(eps) = eps-quantile of H
    t = [(np.arange(c * N) + 0.5) / N for c in m]; out = np.empty([c * N for c in m], bool)
    Y, Z = np.meshgrid(t[1], t[2], indexing="ij"); p = 2 * np.pi
    for i, x in enumerate(t[0]):
        f = k[0] * x + k[1] * Y + k[2] * Z
        if sp["kind"] == "sawv":
            f = f % 1.0; e = eps0 + de * (2 * np.where(f < 0.75, f / 0.75, (1 - f) / 0.25) - 1)
        else:
            e = eps0 - de * np.cos(p * f)
        out[i] = tg.F(A, p * x, p * Y, p * Z) / _std(A) >= np.interp(e, q, h)
    return out


def build(sp, shift=None):
    """as _build; for graded and layered boxes the design porosity is shifted by a constant (|shift| < 0.012) so that
    the box porosity meets the target within 0.0005 (blending while F varies leaves a small bias otherwise)"""
    if sp.get("kind") in ("cosv", "sawv"):
        o = [c if abs(k) > 0 else 1 for c, k in zip(sp["cells"], sp["k"])]; e = float(sp["eps"]); x = 0.0; r = [c // d for c, d in zip(sp["cells"], o)]
        for _ in range(4):
            s = _build_vec(dict(sp, cells=o), e + x); err = 1 - s.mean() - e
            if abs(err) < 5e-4:
                break
            x -= err
        s = np.tile(s, r); return s, dict(L=float(sp["N"]), eps_box=float(1 - s.mean()), eps_shift=x), tuple(r)
    if sp.get("kind", "uni") not in ("cos", "saw", "lay"):
        return _build(sp)
    e = float(sp["eps"]); one = dict(sp, cells=[c if k == int(sp.get("gax", 0)) else 1 for k, c in enumerate(sp["cells"])])
    x = 0.0
    for _ in range(4):
        err = _build(dict(one, eps=e + x))[1]["eps_box"] - e
        if abs(err) < 5e-4:
            break
        x -= err
    s, i, r = _build(dict(sp, eps=e + x))
    return s, dict(i, eps_shift=x), r


def _build(sp):
    """returns solid (bool box), info dict, reps (repeats of the box period along x, y, z, for phase averages)"""
    N = int(sp["N"]); mx, my, mz = sp["cells"]; A = sp["A"]; B = sp.get("B") or A
    kind = sp.get("kind", "uni")
    if kind == "uni" and A == B:
        c, info = tg.cell(A, float(sp["eps"]), float(sp.get("lam", 1.0)), N)
        solid = np.tile(c, (mx, my, mz))
        return solid, dict(info, L=float(np.cbrt(c.size)), eps_box=float(1 - solid.mean())), (mx, my, mz)
    if kind == "vox345":
        t = 2 * np.pi * (np.arange(N * 5) + 0.5) / N
        ty = 2 * np.pi * (np.arange(N) + 0.5) / N
        c = threshold(A, A, 0, float(sp["eps"])) * _std(A)
        X, Z = np.meshgrid(t, t, indexing="ij")
        x1, z1 = 0.8 * X - 0.6 * Z, 0.6 * X + 0.8 * Z          # box x is the lattice direction (4, 0, 3) / 5
        solid = np.stack([tg.F(A, x1, y, z1) >= c for y in ty], axis=1)
        solid = np.tile(solid, (1, my, 1))
        return solid, dict(L=float(N), eps_box=float(1 - solid.mean())), (1, my, 1)
    gax = int(sp.get("gax", 0)); m = (mx, my, mz)[gax]
    s = (np.arange(m * N) + 0.5) / N
    w, eps = profile(sp, s)
    t = 2 * np.pi * (np.arange(N) + 0.5) / N
    Y, Z = np.meshgrid(t, t, indexing="ij")
    slabs, memo = [], {}
    for k in range(m * N):
        key = (round(float(w[k]), 9), round(float(eps[k]), 9))
        if key not in memo:
            memo[key] = threshold(A, B, *key)
        a = t[k % N]
        co = [Y, Z]; co.insert(gax, a)
        h = (1 - key[0]) * tg.F(A, *co) / _std(A) + (key[0] * tg.F(B, *co) / _std(B) if key[0] else 0)
        slabs.append(h >= memo[key])
    solid = np.stack(slabs, axis=gax)
    reps = [mx, my, mz]
    solid = np.tile(solid, [1 if a == gax else reps[a] for a in range(3)])
    P = float(sp.get("P", 1)) if kind != "uni" else 1.0
    reps[gax] = int(round(m / P))
    return solid, dict(L=float(N), eps_box=float(1 - solid.mean())), tuple(reps)


def percolates(mask):
    """does a periodic mask connect through the box along x, y, z? (label on a doubled box) + main-cluster fraction"""
    from scipy import ndimage as nd
    out = []
    for ax in range(3):
        lab, n = nd.label(np.concatenate([mask, mask], axis=ax))
        m = mask.shape[ax]
        a, b = np.take(lab, 0, axis=ax), np.take(lab, m, axis=ax)
        out.append(bool(np.any((a == b) & (a > 0))))
    lab, n = nd.label(np.pad(mask, 0)); cnt = np.bincount(lab.ravel())[1:]
    return out, float(cnt.max() / cnt.sum())
