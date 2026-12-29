"""predict_lattice.py - drag and deflection of rotated and graded TPMS lattices from the data of uniform lattices.

Laws of the paper "Inertial drag and flow deflection in rotated and graded porous lattices" (M. Jadidi). Needs Python 3.8 or later and numpy.

  python predict_lattice.py rotated G 0.65 --theta 30 --Re 1        weak inertia (Re <= 7), symmetry law, drag and deflection
  python predict_lattice.py rotated P 0.65 --theta 45 --Re 100      finite Re, measured ratio of the rotated lattice, drag only
  python predict_lattice.py graded  G 0.15 0.95 --phi 45 --Re 100   porosity between the two values, gradient at phi to the force
  python predict_lattice.py graded  D 0.50 0.70 --phi 0 --Re 30 --profile sinusoidal
  python predict_lattice.py graded  G 0.15 0.95 --phi 45 --Re 100 --creeping     drag of the layers estimated from creeping flow (section S8)

Families: G Gyroid, D Diamond, S Fischer-Koch S, P Primitive, I I-WP, V Neovius.
Definitions: L cell edge, U superficial velocity, G force per unit mass, Re = U L / nu, f = G L / U^2, R = G K / (nu U).

The graded case is the layered-medium model of the paper. Every layer resists as the uniform lattice of its own porosity, crossed in the
direction of its own velocity. It is the limit of a gradient period that is long compared with the distance between the constrictions.
It is accurate to about 20 % for gradients over four cells up to Re = 100, except for the Primitive (and, less so, the Neovius)
with a streamwise gradient, whose drag it underestimates several times. See table 2 of the paper. With --creeping no simulation of inertial
flow through a rotated or graded lattice enters. The errors of this estimate are given in section S8 of the supplementary material."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent.parent
RANGE = dict(G=(0.15, 0.95), D=(0.15, 0.90), S=(0.20, 0.85), P=(0.25, 0.75), I=(0.15, 0.90), V=(0.40, 0.65))


class Lattice:
    """uniform lattice of one family: permeability, inertial coefficient, direction ratio and weak-inertia constants"""

    def __init__(self, family):
        z = np.load(HERE / "model/uniform_drag_model.npz")
        self.family = family
        self.eK, self.lnK = z[family + "_eps_K"], z[family + "_lnK"]
        self.eF, self.lnRe, self.lnF = z[family + "_eps_F"], z[family + "_lnRe"], z[family + "_lnF"]
        t = {}
        for r in csv.DictReader(open(HERE / "model/direction_ratio.csv")):
            if r["family"] == family:
                t.setdefault(float(r["porosity"]), []).append([float(r["Re"]), 1.0, float(r["ratio_30"]), float(r["ratio_45"])])
        self.eD = np.array(sorted(t))
        self.tD = [np.array(t[e]) for e in self.eD]
        w = [r for r in csv.DictReader(open(HERE / "data/weak_inertia_constants.csv")) if r["family"] == family]
        self.eW, self.alpha, self.beta = (np.array([float(r[k]) for r in w]) for k in ("porosity", "alpha", "beta"))

    def K(self, eps):
        """permeability over L^2"""
        return np.exp(np.interp(eps, self.eK, self.lnK))

    def F(self, eps, Re):
        """coefficient of R = 1 + F Re sqrt(K)/L for flow along a cell axis, bilinear in porosity and ln Re"""
        eps, Re = np.broadcast_arrays(np.atleast_1d(np.asarray(eps, float)), np.asarray(Re, float))
        x, y = np.clip(eps, self.eF[0], self.eF[-1]), np.clip(np.log(np.maximum(Re, 1e-300)), self.lnRe[0], self.lnRe[-1])
        i = np.clip(np.searchsorted(self.eF, x) - 1, 0, self.eF.size - 2)
        j = np.clip(np.searchsorted(self.lnRe, y) - 1, 0, self.lnRe.size - 2)
        a, b = (x - self.eF[i]) / (self.eF[i + 1] - self.eF[i]), (y - self.lnRe[j]) / (self.lnRe[j + 1] - self.lnRe[j])
        q = self.lnF
        v = (q[i, j] * (1 - a) + q[i + 1, j] * a) * (1 - b) + (q[i, j + 1] * (1 - a) + q[i + 1, j + 1] * a) * b
        return np.exp(v) * np.minimum(Re / 8, 1)          # below Re = 8 the excess drag grows as Re^2

    def force(self, eps, Re):
        """G L^3 / nu^2 for flow along a cell axis"""
        K = self.K(eps)
        return (1 / K + self.F(eps, Re) * Re / np.sqrt(K)) * Re

    def ratio(self, psi, Re, eps):
        """drag in the direction psi (radians, in the x-z plane) over that along the axis; at Re = 10 to 300 and three or four porosities"""
        psi, Re, eps = np.broadcast_arrays(np.atleast_1d(np.asarray(psi, float)), np.asarray(Re, float), np.asarray(eps, float))
        a = np.degrees(np.abs(psi)) % 90
        a = np.minimum(a, 90 - a)
        q = []
        for t in self.tD:
            x = np.clip(np.log(np.maximum(Re, 1e-9)), np.log(t[0, 0]), np.log(t[-1, 0]))
            r0, r30, r45 = (np.interp(x, np.log(t[:, 0]), t[:, k]) for k in (1, 2, 3))
            q.append(np.where(a < 30, r0 + (r30 - r0) * np.sin(np.radians(3 * a)) ** 2, r30 + (r45 - r30) * (a - 30) / 15))
        q, k = np.array(q), np.arange(eps.size)
        i = np.clip(np.searchsorted(self.eD, eps) - 1, 0, self.eD.size - 2)
        w = np.clip((eps - self.eD[i]) / (self.eD[i + 1] - self.eD[i]), 0, 1)
        return q[i, k] * (1 - w) + q[i + 1, k] * w

    def weak(self, eps, Re, theta):
        """weak inertia, eqs (3.4) to (3.6): R and the in-plane deflection in radians, positive away from the axis x (force at theta in the x-z plane)"""
        al, be = np.interp(eps, self.eW, self.alpha), np.interp(eps, self.eW, self.beta)
        R0, R45 = 1 + Re ** 2 * (al + be), 1 + Re ** 2 * (al + be / 2)
        return R0 + (R45 - R0) * np.sin(2 * theta) ** 2, -0.5 * (R45 - R0) * np.sin(4 * theta)


class CreepingLattice(Lattice):
    """the same lattice with the drag estimated from creeping flow and the pore geometry (section S8 of the supplementary material): the onset constant A from two
    linear problems per direction, the line-of-sight share chi from the geometry, and the drag law of section S8 in the direction of the flow"""

    def __init__(self, family):
        super().__init__(family)
        w = [r for r in csv.DictReader(open(HERE / "data/creeping_flow_prediction.csv")) if r["family"] == family]
        self.eC, self.lnA0, self.lnA45 = np.array([float(r["porosity"]) for r in w]), *(np.log([float(r[k]) for r in w]) for k in ("A_0", "A_45"))
        t = [r for r in csv.DictReader(open(HERE / "model/line_of_sight.csv")) if r["family"] == family]
        self.angle = np.array([float(k[4:]) for k in t[0] if k.startswith("chi_") and k != "chi_111"])
        self.eX, self.X = np.array([float(r["porosity"]) for r in t]), np.array([[float(r[f"chi_{a:g}"]) for a in self.angle] for r in t])
        self.a, self.k, self.p = (float(v) for v in json.load(open(HERE / "model/drag_law_constants.json")).values())

    def R(self, eps, psi, Re):
        """drag over that of creeping flow for a flow at the angle psi (radians) to the cell axis"""
        eps, psi, Re = np.broadcast_arrays(np.atleast_1d(np.asarray(eps, float)), np.asarray(psi, float), np.asarray(Re, float))
        A0, A45 = np.exp(np.interp(eps, self.eC, self.lnA0)), np.exp(np.interp(eps, self.eC, self.lnA45))
        x = np.sqrt(A0 + (A45 - A0) * np.sin(2 * psi) ** 2) * Re
        g = np.degrees(np.abs(psi)) % 90
        g = np.minimum(g, 90 - g)
        e = np.clip(eps, self.eX[0], self.eX[-1])
        i = np.clip(np.searchsorted(self.eX, e) - 1, 0, self.eX.size - 2)
        j = np.clip(np.searchsorted(self.angle, g) - 1, 0, self.angle.size - 2)
        u, w = (e - self.eX[i]) / (self.eX[i + 1] - self.eX[i]), (g - self.angle[j]) / (self.angle[j + 1] - self.angle[j])
        chi = (self.X[i, j] * (1 - w) + self.X[i, j + 1] * w) * (1 - u) + (self.X[i + 1, j] * (1 - w) + self.X[i + 1, j + 1] * w) * u
        return 1 + x ** 2 / (1 + (x / (self.a * np.exp(-self.k * chi))) ** self.p) ** (1 / self.p)

    def force(self, eps, Re):
        return Re / self.K(eps) * self.R(eps, 0.0, Re)

    def ratio(self, psi, Re, eps):
        return self.R(eps, psi, Re) / self.R(eps, 0.0, Re)


def profile(lo, hi, kind="sawtooth", n=384):
    """porosity at the middle of n layers of one period"""
    x, m, d = (np.arange(n) + 0.5) / n, 0.5 * (lo + hi), 0.5 * (hi - lo)
    if kind == "sinusoidal":
        return m - d * np.cos(2 * np.pi * x)
    return m + d * (2 * np.where(x < 0.75, x / 0.75, (1 - x) / 0.25) - 1)


def root(fun, a, b, tol):
    """root of an increasing function between a and b, false position with the Illinois step"""
    fa, fb, side = fun(a), fun(b), 0
    if fa * fb > 0:
        raise ValueError("no root in the interval")
    for _ in range(200):
        m = (a * fb - b * fa) / (fb - fa) if _ % 4 else 0.5 * (a + b)          # every fourth step halves the interval
        fm = fun(m)
        if fm > 0:
            fa, side = (0.5 * fa if side == 1 else fa), 1
            done, b, fb = abs(b - m), m, fm
        else:
            fb, side = (0.5 * fb if side == -1 else fb), -1
            done, a, fa = abs(a - m), m, fm
        if fm == 0 or done < tol or b - a < tol:
            return m
    return 0.5 * (a + b)


def graded(lat, eps, Re, phi, directional=True, cells_rotated=False):
    """layered-medium model, eqs (3.8) and (3.9). eps: porosity of the layers, phi: angle between the gradient and the force in radians.
    directional: each layer has the drag of its own flow direction. cells_rotated: the cells are aligned with the gradient, not with the force.
    Returns f and the deflection in radians (positive towards the layers of equal porosity)"""
    n, one = eps.size, np.ones(eps.size)
    A = lambda psi, U: lat.ratio(psi - (0 if cells_rotated else phi), U, eps) if directional else one    # noqa: E731
    if abs(phi) < 1e-9:                                   # streamwise gradient, layers in series: the forces add at a common velocity
        return float(np.mean(lat.force(eps, Re * one))) / Re ** 2, 0.0

    def solve(Un, Gt):                                    # tangential velocity of every layer at a given normal velocity and tangential force
        a, b = 1e-6 * Re * one, 30.0 * Re * one
        for _ in range(38):
            m = 0.5 * (a + b)
            U = np.hypot(Un, m)
            low = lat.force(eps, U) * A(np.arctan2(m, Un), U) * m / U < Gt
            a, b = np.where(low, m, a), np.where(low, b, m)
        Ut = 0.5 * (a + b)
        U = np.hypot(Un, Ut)
        return Ut, float(np.mean(lat.force(eps, U) * A(np.arctan2(Ut, Un), U) * Un / U))

    g0 = np.log(np.mean(lat.force(eps, Re * one)))
    if abs(phi - np.pi / 2) < 1e-9:                       # transverse gradient, layers in parallel: the velocities add under a common force
        lg = root(lambda q: np.log(solve(0.0, np.exp(q))[0].mean() / Re), g0 - 13, g0 + 2, 1e-8)
        return float(np.exp(lg)) / Re ** 2, 0.0

    def state(Un):
        lg = root(lambda q: np.arctan2(np.exp(q), solve(Un, np.exp(q))[1]) - phi, g0 - 13, g0 + 6, 1e-7)
        return (*solve(Un, np.exp(lg)), np.exp(lg))
    Un = root(lambda q: np.hypot(q, state(q)[0].mean()) - Re, 1e-3 * Re, Re, 1e-6 * Re)
    Ut, Gn, Gt = state(Un)
    return float(np.hypot(Gt, Gn)) / Re ** 2, float(np.arctan2(Ut.mean(), Un) - phi)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    s = p.add_subparsers(dest="mode", required=True)
    a = s.add_parser("rotated"); a.add_argument("family", choices=RANGE); a.add_argument("porosity", type=float)
    a.add_argument("--theta", type=float, default=0, help="angle of the force to the cell axis in the x-z plane, degrees"); a.add_argument("--Re", type=float, required=True)
    b = s.add_parser("graded"); b.add_argument("family", choices=RANGE); b.add_argument("low", type=float); b.add_argument("high", type=float)
    b.add_argument("--phi", type=float, default=0, help="angle between the gradient and the force, 0 to 90 degrees"); b.add_argument("--Re", type=float, required=True)
    b.add_argument("--profile", choices=("sawtooth", "sinusoidal"), default="sawtooth")
    for c in (a, b):
        c.add_argument("--creeping", action="store_true", help="estimate the drag from creeping flow and the pore geometry instead of the simulated drag of the uniform lattice")
    q = p.parse_args()
    lat = (CreepingLattice if q.creeping else Lattice)(q.family)
    lo, hi = RANGE[q.family]
    e = [q.porosity] if q.mode == "rotated" else [q.low, q.high]
    if min(e) < lo - 1e-9 or max(e) > hi + 1e-9:
        p.error(f"porosity outside the range of the data, {lo} to {hi}")
    if q.Re <= 0 or q.Re > 1000:
        p.error("Re outside the range of the data, up to 1000")
    if q.mode == "rotated":
        K, th = float(lat.K(q.porosity)), np.radians(q.theta)
        if q.Re <= 7 and not q.creeping:
            R, d = lat.weak(q.porosity, q.Re, th)
            print(f"K/L^2 = {K:.4g}   R = {R:.4f}   f = {R / (K * q.Re):.4g}   in-plane deflection = {np.degrees(d):.3f} deg (symmetry law)")
        else:
            f = float(lat.force(q.porosity, q.Re)[0]) / q.Re ** 2 * float(lat.ratio(th, q.Re, q.porosity)[0])
            print(f"K/L^2 = {K:.4g}   R = {f * K * q.Re:.4f}   f = {f:.4g}   " + ("(estimate from creeping flow)" if q.creeping else "(ratio of the rotated lattice, held constant above Re = 300)"))
    else:
        eps = profile(q.low, q.high, q.profile)
        f, d = graded(lat, eps, q.Re, np.radians(q.phi))
        fu = float(lat.force(0.5 * (q.low + q.high), q.Re)[0]) / q.Re ** 2
        print(f"f = {f:.4g}   f / f(uniform, mean porosity) = {f / fu:.3f}   deflection towards the layers = {np.degrees(d):.2f} deg (layered-medium model)")
        if q.family in "PV" and q.phi < 20:
            print("note: for a streamwise gradient the drag of this network lies above the layered-medium model unless the period is long")


if __name__ == "__main__":
    main()
