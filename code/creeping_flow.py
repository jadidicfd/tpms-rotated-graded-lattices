"""creeping_flow.py - permeability and onset constant of inertia of a uniform lattice from creeping flow alone.

    A = <|grad u1|^2> / <|grad u0|^2>,   R - 1 = A Re^2 at weak inertia

u0 is the Stokes flow and u1 its first correction, a linear Stokes problem forced by -(u0.grad)u0 (section S8 of the supplementary material).
Finite volumes on a staggered grid, walls on the voxel faces, cell length, viscosity and superficial velocity equal to 1.

  python creeping_flow.py G 0.65 --N 32          about 20 s, prints K/L^2 and A along the axis, at 45 degrees and along [111]
Needs numpy and scipy. The table data/creeping_flow_prediction.csv was made with N = 48."""
import argparse

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sla

import tpms_geom as tg

class Cell:
    def __init__(s, solid):
        s.n = n = solid.shape[0]; assert solid.shape == (n, n, n)
        s.h = 1.0/n; f = ~solid; s.f = f; idx = np.arange(n**3).reshape(n, n, n)
        # face i of direction d lies between cell c and c+e_d
        s.open = [f & np.roll(f, -1, d) for d in range(3)]
        s.sol2 = [(~f) & np.roll(~f, -1, d) for d in range(3)]
        s.lu = []; s.num = []
        for d in range(3):
            op = s.open[d]; num = -np.ones(n**3, int); num[op.ravel()] = np.arange(op.sum()); s.num.append(num)
            m = op.sum(); diag = np.zeros(m); R = []; C = []
            me = np.arange(m)
            for ax in range(3):
                for sg in (-1, 1):
                    nb = np.roll(op, sg, ax)[op]; ns = np.roll(s.sol2[d], sg, ax)[op]
                    diag += np.where(ns & (ax != d), 2.0, 1.0)
                    j = num[np.roll(idx, sg, ax)[op]]; R.append(me[nb]); C.append(j[nb])
            R = np.concatenate(R); C = np.concatenate(C)
            A = (sp.diags(diag) - sp.csr_matrix((np.ones(len(R)), (R, C)), shape=(m, m)))/s.h**2
            s.lu.append((A.tocsr(), A.tocsr().astype(np.float64), 1/A.diagonal()))
        s.nf = f.sum()
    def lap(s, u):
        return np.array([s._emb(d, s.lu[d][0] @ u[d][s.open[d]]) for d in range(3)])
    def _emb(s, d, x):
        a = np.zeros((s.n,)*3); a[s.open[d]] = x; return a
    def grad(s, p):
        return np.array([(np.roll(p, -1, d)-p)/s.h*s.open[d] for d in range(3)])
    def div(s, u):
        return sum((u[d]-np.roll(u[d], 1, d))/s.h for d in range(3))
    def mean(s, u): return u.reshape(3, -1).mean(1)
    def conv(s, a, b):
        """(a.grad) b, skew-symmetric part of the central scheme for divergence-free a."""
        out = np.zeros_like(b)
        for d in range(3):
            for ax in range(3):
                # flux velocity a_ax interpolated to the point between b_d(x) and b_d(x+e_ax)
                if ax == d: af = 0.5*(a[d]+np.roll(a[d], -1, d))
                else: af = 0.5*(a[ax]+np.roll(a[ax], -1, d))
                F = af*0.5*(b[d]+np.roll(b[d], -1, ax))
                out[d] += (F-np.roll(F, 1, ax))/s.h
            out[d] *= s.open[d]
        return out

class Stokes(Cell):
    """Direct factorisation of the three velocity blocks, conjugate gradients on the pressure."""
    def factor(s):
        s.F = []
        for d in range(3): s.F.append(sla.splu(s.lu[d][0].tocsc(), permc_spec='MMD_AT_PLUS_A', diag_pivot_thresh=0.0, options=dict(SymmetricMode=True)))
    def ainv(s, r): return np.array([s._emb(d, s.F[d].solve(r[d][s.open[d]])) for d in range(3)])
    def solve(s, rhs, tol=1e-9, itmax=400):
        """-lap u + grad p = rhs, div u = 0"""
        u = s.ainv(rhs); f = s.f; r = -s.div(u)*f; r[f] -= r[f].mean()
        p = np.zeros_like(r); q = r.copy(); rr = (r*r).sum(); r0 = max(np.sqrt((s.div(np.abs(u))**2).sum()), 1e-300); s.it = 0
        while np.sqrt(rr) > tol*r0 and s.it < itmax:
            w = s.ainv(s.grad(q)); Sq = -s.div(w)*f; Sq[f] -= Sq[f].mean()
            al = rr/(q*Sq).sum(); p += al*q; r -= al*Sq
            rn = (r*r).sum(); q = r+rn/rr*q; rr = rn; s.it += 1
        u = s.ainv(rhs-s.grad(p)); s.res = np.abs(s.div(u)*f).max()
        return u, p


def onset(family, porosity, N=48, tol=1e-7):
    """K/L^2 and the onset constant for flow along [100], [101] and [111]"""
    c = Stokes(tg.cell(family, porosity, 1.0, N)[0]); c.factor(); E = []
    for d in range(3):
        e = np.zeros((3, N, N, N)); e[d] = c.open[d]; E.append(c.solve(e, tol)[0])
    M = np.array([c.mean(e) for e in E]).T; inv = np.linalg.inv(M); out = {}
    for name, n in (("0", (1, 0, 0)), ("45", (1, 0, 1)), ("111", (1, 1, 1))):
        n = np.array(n) / np.linalg.norm(n); g = inv @ n; u0 = sum(g[d] * E[d] for d in range(3))
        x = c.solve(-c.conv(u0, u0), tol)[0]; g = -inv @ c.mean(x); u1 = x + sum(g[d] * E[d] for d in range(3))
        out[name] = (u1 * c.lap(u1)).sum() / (u0 * c.lap(u0)).sum()
    return np.trace(M) / 3, out


if __name__ == "__main__":
    p = argparse.ArgumentParser(); p.add_argument("family", choices=list("GDSPIV")); p.add_argument("porosity", type=float); p.add_argument("--N", type=int, default=32); q = p.parse_args()
    K, A = onset(q.family, q.porosity, q.N); print(f"K/L^2 = {K:.4g}   " + "   ".join(f"A({k}) = {v:.4e}" for k, v in A.items()))
