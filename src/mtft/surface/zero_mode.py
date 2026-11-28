"""mtft.surface.zero_mode — the Higgs zero mode on X₀(143) with a height on its line (NUMERICAL; ZM-01, 2026-11-28).

From records FF-32 and FF-33 (26 and 27 November 2026).  The setting is TP-4's: the Higgs class on the curve is the constant
(K_C ⊗ L_H = O).  A height difference Δh on the Higgs line, a weight-2 cusp form F = Σ c_k f_k scaled to A path e-folds,
gives the constant a position-dependent mass m = κ|Δh|_g, and the light mode is the φ that minimises

    E[φ] = ∫ |∂φ/∂z̄|² m⁻² dx dy + ∫ |φ|² dA,        φ = 1 and ∂φ/∂z̄ = 0 at every zero of Δh,

in the compact uniformising metric g = e^{2u} g_hyp (FF32-H1; SM-08's Liouville solution on the SPEC mesh), κ = ½.

What FF-32 found, and what this module lets one see again: a height does not tilt the Higgs profile, it *moves* the Higgs
onto the 24 zeros of the line's height difference, where φ = 1, and φ decays as e^{−d} away from them.  The two numbers the
flavour fits use are read off φ:

    lever  η = |φ(cusp ∞)| / |φ(P2)|,        home value  C = |φ(P2)| · √(area / E)       (P2 = i/√143, the Fricke home).

**The cusp extension** (FF-33).  When Δh vanishes at a cusp, its zeros there are not points of the mesh.  The solve then
fixes φ = 1 on that cusp's horocycle nodes and caps the weight m⁻² at 10¹⁰ times its median.  FF-33's decisive height,
f₁₁(13τ) = η(13τ)²η(143τ)², has all 24 zeros at two cusps (``mtft.modular_units.F11_13``) and is solved this way.

**Class and limits: NUMERICAL, one route.**  The lab's second route (the χ-formulation) is not here: it failed the W₁₄₃
test near the cusps and its repaired form is unreliable above A ≈ 3 for heights that vanish at a cusp.  The checks that
replace it are in ``tests/test_zm01_zero_mode.py``: the zero-height limit, the W₁₄₃ gate (for a height that is one
Atkin–Lehner eigenform, |φ| is the same at all four cusps), the compact area against 48π, and convergence against tables
frozen from meshes of 143,448 and 283,719 nodes (``_data/zero_mode_reference.json``).  Mesh error, as recorded:

* a generic height (rand34): the registered mesh (h = 0.2, nx = 8; 39,484 nodes) is within about 2 % of the finest up
  to A = 4, and the two finest agree within 0.6 % up to A = 4.5;
* a height vanishing to high order at a cusp (f₁₁(13τ)): the registered mesh is 6 % low in the lever at A = 1, 27 % at
  A = 2 and 49 % at A = 3, and even the two finest differ by 2 to 8 % above A ≈ 2.5.  Use h ≤ 0.1 for such heights, and
  compare two meshes before trusting a number.

Most of the cost is evaluating the 13 forms at the quadrature points: 16 s at 15,475 nodes, 40 s at 39,484.
"""
from __future__ import annotations

import json
import time
from pathlib import Path

import numpy as np
import scipy.sparse as sps
import scipy.sparse.linalg as spla

from . import hym
from . import petersson as PET
from . import transport as TR
from .spectral import Evaluator
from .yukawa import al_eigenbasis, load_basis

__all__ = [
    "CUSP_OF_WIDTH", "GAUSS_BONNET_AREA", "KAPPA", "LEVEL", "P2", "Height", "Mesh", "NodeForms", "Probes", "ZeroModeSolver",
    "cusp_orders", "eigenforms", "eval_forms", "find_zeros", "path_efolds", "reference", "solve",
]

LEVEL = 143
KAPPA = 0.5
"""FF-29's e-fold convention: the mass is κ|Δh|_g."""

P2 = 1j / np.sqrt(143.0)
"""The Fricke home i/√143, the top's point."""

GAUSS_BONNET_AREA = 48 * np.pi
"""The area of the compact metric of curvature −1 on a curve of genus 13: 4π(g − 1)."""

CUSP_OF_WIDTH = {1: "inf", 143: "0", 13: "1/11", 11: "1/13"}
"""The four cusps by their widths (CC-15): ∞, 0, 1/11 and 1/13."""

_QW, _QA = hym.QW, hym.QA                     # 6-point rule: ∫_T f = Σ_q QW_q · A2 · f(z_q), A2 = twice the area
_R = np.array([[0, 1], [-1, 1]])
_S = np.array([[0, -1], [1, 0]])
_RP = [np.eye(2, dtype=int), _R, _R @ _R]


def _mob(M, z):
    return (M[0, 0] * z + M[0, 1]) / (M[1, 0] * z + M[1, 1])


def _dmob(M, z):
    return 1.0 / (M[1, 0] * z + M[1, 1]) ** 2


# ── the forms ───────────────────────────────────────────────────────────────────────────────────────────────────────

def eigenforms(prec: int = 400) -> tuple:
    """(coefs, labels): q-expansions of the 13 Atkin–Lehner eigenforms of weight 2, and their signs (W₁₁, W₁₃)."""
    forms, labels, _dens, _vecs = al_eigenbasis(load_basis(), prec=prec)
    return [np.array([int(x) for x in f], dtype=float) for f in forms], labels


def eval_forms(coefs, labels, z, chunk: int = 40000) -> np.ndarray:
    """f_k(z) for the 13 eigenforms at points z of the upper half-plane, as an array (13, len(z)).

    Each point is first moved into the package's reduced domain (``petersson.reduce_points``), where the series converge.
    """
    z = np.asarray(z, dtype=complex).ravel()
    out = np.zeros((len(coefs), len(z)), complex)
    C = np.array(coefs)[:, 1:]                                      # (13, prec): a_1 … a_prec
    for s in range(0, len(z), chunk):
        zz = z[s:s + chunk]
        zr, mult, n11, n13 = PET.reduce_points(zz.copy(), 1)
        q = np.exp(2j * np.pi * zr)
        V = np.empty((len(zz), C.shape[1]), complex)
        V[:, 0] = q
        for n in range(1, C.shape[1]):
            V[:, n] = V[:, n - 1] * q
        ser = V @ C.T
        for i, (e11, e13) in enumerate(labels):
            out[i, s:s + chunk] = mult * (float(e11) ** n11) * (float(e13) ** n13) * ser[:, i]
    return out


def path_efolds(axis_values, y, c) -> float:
    """∫ |Σ c_k f_k(iy)| dy along the imaginary axis: the path e-folds of a height with unit scale."""
    v = np.abs(np.tensordot(np.asarray(c, complex), axis_values, axes=1))
    return float(np.trapezoid(v, y))


def cusp_orders(coefs, labels, c, tol: float = 1e-9) -> dict:
    """The order of the differential F dτ, F = Σ c_k f_k, at the four cusps: {'inf', '0', '1/11', '1/13'} → order.

    The expansion at W_Q(∞) is that of Σ c_k ε_k f_k with ε_k the sign of f_k under W_Q; the order is ord_q − 1.
    """
    C = np.array(coefs)
    out = {}
    for name, sgn in (("inf", lambda e: 1.0), ("0", lambda e: e[0] * e[1]), ("1/11", lambda e: e[1]), ("1/13", lambda e: e[0])):
        ser = np.tensordot(np.asarray(c, complex) * np.array([sgn(e) for e in labels]), C, axes=1)
        sc = np.max(np.abs(ser[1:40]))
        k = int(np.argmax(np.abs(ser[1:]) > tol * sc)) + 1
        out[name] = k - 1
    return out


# ── the mesh ────────────────────────────────────────────────────────────────────────────────────────────────────────

class Mesh:
    """The SPEC mesh of X₀(143), cut at height Y0·width in each cusp, with the compact metric on it.

    ``h`` is the mesh size and ``nx`` the number of points across a cusp end.  Recorded sizes: (0.2, 8) 39,484 nodes,
    (0.14, 11) 74,536, (0.1, 16) 143,448, (0.07, 23) 283,719.  ``area`` should be close to 48π (:data:`GAUSS_BONNET_AREA`).
    """

    def __init__(self, Y0: float = 2.0, h: float = 0.2, nx: int = 8):
        t0 = time.time()
        self.Y0, self.h, self.nx = Y0, h, nx
        cx, faces, K, M, b = hym.assemble(LEVEL, Y0, h, nx)
        self.cx, self.faces, self.K, self.M, self.b, self.G = cx, faces, K, M, b, K.shape[0]
        self.width = [len(o) for o in cx.vertices]
        self.lift = [np.array(TR.lift_dart(o[0][0], o[0][1], LEVEL)).reshape(2, 2) for o in cx.faces]
        # the compact metric
        self.u, res, it = hym.solve_liouville(K, M, b, Y0)
        self.liouville = {"residual": float(res), "iterations": int(it)}
        # per-triangle geometry and quadrature points, all faces concatenated
        T_gid, T_face, T_loc, A2s, Bs, Cs, ZQ = [], [], [], [], [], [], []
        for f, (nodes, tri, gid) in enumerate(faces):
            z = nodes[tri]
            x, y = z.real, z.imag
            A2 = (x[:, 1] - x[:, 0]) * (y[:, 2] - y[:, 0]) - (x[:, 2] - x[:, 0]) * (y[:, 1] - y[:, 0])
            flip = A2 < 0
            tri = tri.copy()
            tri[flip] = tri[flip][:, [0, 2, 1]]
            z = nodes[tri]
            x, y = z.real, z.imag
            A2 = (x[:, 1] - x[:, 0]) * (y[:, 2] - y[:, 0]) - (x[:, 2] - x[:, 0]) * (y[:, 1] - y[:, 0])
            Bs.append(np.stack([y[:, 1] - y[:, 2], y[:, 2] - y[:, 0], y[:, 0] - y[:, 1]], 1))
            Cs.append(np.stack([x[:, 2] - x[:, 1], x[:, 0] - x[:, 2], x[:, 1] - x[:, 0]], 1))
            A2s.append(A2)
            T_gid.append(gid[tri])
            T_face.append(np.full(len(tri), f))
            T_loc.append(tri)
            ZQ.append(z @ _QA.T)
        self.T_gid = np.concatenate(T_gid)
        self.T_face = np.concatenate(T_face)
        self.T_loc = np.concatenate(T_loc)
        self.A2 = np.concatenate(A2s)
        B, C = np.concatenate(Bs), np.concatenate(Cs)
        self.ZQ = np.concatenate(ZQ)
        self.dzb = (B + 1j * C) / (2 * self.A2[:, None])              # ∂/∂z̄ of the barycentric functions, (nt, 3)
        L = np.array([self.lift[f] for f in self.T_face])
        a, bb, c, d = L[:, 0, 0, None], L[:, 0, 1, None], L[:, 1, 0, None], L[:, 1, 1, None]
        self.TAUQ = (a * self.ZQ + bb) / (c * self.ZQ + d)            # the quadrature points in the upper half-plane
        self.DGQ = 1.0 / (c * self.ZQ + d) ** 2
        self.UQ = self.u[self.T_gid] @ _QA.T
        self.YQ = self.ZQ.imag
        self.WQ = _QW[None, :] * self.A2[:, None]
        self.RHO = np.exp(2 * self.UQ) / self.YQ ** 2                 # the compact area density in the chart
        self.area = float(np.sum(self.WQ * self.RHO))
        Mr = np.einsum("tq,qi,qj->tij", self.WQ * self.RHO, _QA, _QA)
        self.MB = self._assemble(Mr)                                  # the mass block, the same for every height
        # the horocycle nodes of each cusp: cusp -> list of (face, local index)
        self.cusp_nodes = {c: [] for c in range(len(self.width))}
        for f, o in enumerate(cx.faces):
            nodes = faces[f][0]
            ci, c0, c1 = cx.vertex_of[o[0]], cx.vertex_of[cx.S(o[0])], cx.vertex_of[cx.S(o[1])]
            Yi, Yz, Yo = Y0 * self.width[ci], Y0 * self.width[c0], Y0 * self.width[c1]
            for j in range(len(nodes)):
                z = nodes[j]
                if abs(z.imag - Yi) < 1e-7:
                    self.cusp_nodes[ci].append((f, j))
                if abs((1 - 1 / z).imag - Yz) < 1e-6:
                    self.cusp_nodes[c0].append((f, j))
                if abs((1 / (1 - z)).imag - Yo) < 1e-6:
                    self.cusp_nodes[c1].append((f, j))
        self.cusp_index = {self.width[c]: c for c in range(len(self.width))}      # width -> cusp
        self.ev = Evaluator(cx, faces)
        self.build_seconds = time.time() - t0

    def _assemble(self, Kloc):
        g = self.T_gid
        r = np.repeat(g, 3, axis=1).ravel()
        c = np.tile(g, (1, 3)).ravel()
        return sps.coo_matrix((Kloc.ravel(), (r, c)), shape=(self.G, self.G)).tocsc()

    def locate(self, z) -> tuple:
        """(face, triangle, barycentric weights, chart point, least weight) of a point of the upper half-plane."""
        f, w = self.ev.locate(z)
        idx = np.where(self.T_face == f)[0]
        P = self.faces[f][0][self.T_loc[idx]]
        x0, y0 = P[:, 0].real, P[:, 0].imag
        x1, y1 = P[:, 1].real, P[:, 1].imag
        x2, y2 = P[:, 2].real, P[:, 2].imag
        det = (x1 - x0) * (y2 - y0) - (x2 - x0) * (y1 - y0)
        l1 = ((w.real - x0) * (y2 - y0) - (x2 - x0) * (w.imag - y0)) / det
        l2 = ((x1 - x0) * (w.imag - y0) - (w.real - x0) * (y1 - y0)) / det
        lam = np.column_stack([1 - l1 - l2, l1, l2])
        k = int(np.argmax(lam.min(1)))
        lk = np.clip(lam[k], 0, 1)
        return f, int(idx[k]), lk / lk.sum(), w, float(lam[k].min())

    def horocycle_ids(self, width: int) -> list:
        """The global node ids on the horocycle of the cusp of the given width."""
        if width not in self.cusp_index:
            raise ValueError(f"no cusp of width {width}; the widths are {sorted(self.cusp_index)}")
        return sorted({self.faces[f][2][j] for (f, j) in self.cusp_nodes[self.cusp_index[width]]})


class Height:
    """A height Δh = s·F, F = Σ c_k f_k, scaled to ``A`` path e-folds; ``GQ`` is κ·Δh(e) at the quadrature points."""

    def __init__(self, mesh: Mesh, FQ, c, A: float, apath_unit: float):
        if apath_unit <= 0:
            raise ValueError("the height's path e-folds per unit scale must be positive")
        self.c = np.asarray(c, complex)
        self.A = float(A)
        self.s = self.A / apath_unit
        Fc = np.tensordot(self.c, FQ, axes=1) * mesh.DGQ             # chart coefficient of the 1-form
        self.GQ = KAPPA * self.s * Fc * mesh.YQ * np.exp(-mesh.UQ)   # |GQ| = m


class Probes:
    """Where φ is read: named points of the upper half-plane, and the horocycle nodes of chosen cusps."""

    def __init__(self, mesh: Mesh, points=(), cusp_widths=()):
        gids, lam, tags = [], [], []
        for name, z in points:
            _f, k, lk, _w, _mn = mesh.locate(z)
            gids.append(mesh.T_gid[k])
            lam.append(lk)
            tags.append(name)
        for wdt in cusp_widths:
            mesh.horocycle_ids(wdt)                                   # validates the width
            for (f, j) in mesh.cusp_nodes[mesh.cusp_index[wdt]]:      # as listed face by face: a node shared by two
                g = mesh.faces[f][2][j]                               # listings counts twice, as in the records
                gids.append(np.array([g, g, g]))
                lam.append(np.array([1.0, 0, 0]))
                tags.append(("cusp", wdt))
        self.gids, self.lam, self.tags = np.array(gids), np.array(lam), tags

    def select(self, tag) -> np.ndarray:
        return np.array([i for i, t in enumerate(self.tags) if t == tag], dtype=int)

    def read(self, phi) -> np.ndarray:
        return np.sum(self.lam * phi[self.gids], 1)


# ── the zeros of a height ───────────────────────────────────────────────────────────────────────────────────────────

class NodeForms:
    """Chart coefficients of the 13 forms at every face's nodes and at the midpoints of its triangles' edges."""

    def __init__(self, mesh: Mesh, coefs, labels):
        self.FN, self.FM, self.mid_of, self.zmid = [], [], [], []
        for f, (nodes, _tri, _gid) in enumerate(mesh.faces):
            L = mesh.lift[f]
            self.FN.append(eval_forms(coefs, labels, _mob(L, nodes)) * _dmob(L, nodes))
            loc = mesh.T_loc[mesh.T_face == f]
            E = np.sort(np.concatenate([loc[:, [0, 1]], loc[:, [1, 2]], loc[:, [2, 0]]]), axis=1)
            U, inv = np.unique(E, axis=0, return_inverse=True)
            nt = len(loc)
            self.mid_of.append(np.asarray(inv).reshape(3, nt).T)     # (nt, 3): midpoints of the edges 01, 12, 20
            zm = 0.5 * (nodes[U[:, 0]] + nodes[U[:, 1]])
            self.zmid.append(zm)
            self.FM.append(eval_forms(coefs, labels, _mob(L, zm)) * _dmob(L, zm))


def find_zeros(mesh: Mesh, NF: NodeForms, coefs, labels, c, iters: int = 120) -> list:
    """The zeros of F = Σ c_k f_k inside the cut surface, each placed in a triangle of the mesh.

    Candidates are triangles with a winding (of the triangle or of one of its four sub-triangles) and nodes where |F| has a
    local minimum; Newton's method runs in the face charts; duplicates are removed by the canonical image [f₁ : … : f₁₃],
    which is an embedding because X₀(143) is not hyperelliptic.
    """
    c = np.asarray(c, complex)
    Sf, Sz = [], []

    def lin_start(zz, FF):
        Am = np.column_stack([np.ones(3), zz])
        sol, *_ = np.linalg.lstsq(Am, FF, rcond=None)
        z0 = -sol[0] / sol[1] if abs(sol[1]) > 0 else zz.mean()
        return z0 if (np.isfinite(z0) and abs(z0 - zz.mean()) < 3 * np.max(np.abs(zz - zz.mean()))) else zz.mean()

    for f, (nodes, _tri, _gid) in enumerate(mesh.faces):
        Fn = c @ NF.FN[f]
        loc = mesh.T_loc[np.where(mesh.T_face == f)[0]]
        a0, a1, a2 = Fn[loc[:, 0]], Fn[loc[:, 1]], Fn[loc[:, 2]]
        with np.errstate(all="ignore"):
            wnd = (np.angle(a1 / a0) + np.angle(a2 / a1) + np.angle(a0 / a2)) / (2 * np.pi)
        for k in np.where(~(np.abs(wnd) < 0.5))[0]:
            zz = nodes[loc[k]]
            FF = np.array([a0[k], a1[k], a2[k]])
            Sf.append(f)
            Sz.append(zz.mean())
            if np.all(np.isfinite(FF)):
                Sf.append(f)
                Sz.append(lin_start(zz, FF))
        Fm = c @ NF.FM[f]
        mo, zmid = NF.mid_of[f], NF.zmid[f]
        m01, m12, m20 = Fm[mo[:, 0]], Fm[mo[:, 1]], Fm[mo[:, 2]]
        zc = nodes[loc]
        z01, z12, z20 = zmid[mo[:, 0]], zmid[mo[:, 1]], zmid[mo[:, 2]]
        for (p, q_, r, zp, zq, zr) in ((a0, m01, m20, zc[:, 0], z01, z20), (m01, a1, m12, z01, zc[:, 1], z12),
                                       (m20, m12, a2, z20, z12, zc[:, 2]), (m01, m12, m20, z01, z12, z20)):
            with np.errstate(all="ignore"):
                ws = (np.angle(q_ / p) + np.angle(r / q_) + np.angle(p / r)) / (2 * np.pi)
            for k in np.where(~(np.abs(ws) < 0.5))[0]:
                zz = np.array([zp[k], zq[k], zr[k]])
                FF = np.array([p[k], q_[k], r[k]])
                Sf.append(f)
                Sz.append(zz.mean())
                if np.all(np.isfinite(FF)):
                    Sf.append(f)
                    Sz.append(lin_start(zz, FF))
        aF = np.abs(Fn)
        nb = np.full(len(nodes), np.inf)
        for (p, q) in ((0, 1), (1, 2), (2, 0)):
            np.minimum.at(nb, loc[:, p], aF[loc[:, q]])
            np.minimum.at(nb, loc[:, q], aF[loc[:, p]])
        for j in np.where((aF <= nb) & (aF < 0.05 * np.median(aF)))[0]:
            Sf.append(f)
            Sz.append(nodes[j])
    if not Sf:
        return []
    Sf = np.array(Sf)
    Z = np.array(Sz, complex)
    nstart = len(Z)
    Lm = np.array([mesh.lift[f] for f in Sf])
    A_, B_, C_, D_ = Lm[:, 0, 0], Lm[:, 0, 1], Lm[:, 1, 0], Lm[:, 1, 1]

    def Fc(zz, a, b, cc, d):
        return (c @ eval_forms(coefs, labels, (a * zz + b) / (cc * zz + d))) / (cc * zz + d) ** 2

    conv = np.zeros(nstart, bool)
    dead = np.zeros(nstart, bool)
    der = np.ones(nstart, complex)
    v0 = np.ones(nstart, complex)
    for _ in range(iters):
        act = ~conv & ~dead
        if not act.any():
            break
        z = Z[act]
        hh = 1e-6 * np.maximum(1.0, np.abs(z))
        a, b, cc, d = A_[act], B_[act], C_[act], D_[act]
        v = Fc(np.concatenate([z, z + hh, z - hh]), np.tile(a, 3), np.tile(b, 3), np.tile(cc, 3), np.tile(d, 3))
        n = len(z)
        dv = (v[n:2 * n] - v[2 * n:]) / (2 * hh)
        dz = -v[:n] / dv
        lim = 0.8 * np.maximum(0.05, z.imag)
        big = np.abs(dz) > lim
        dz[big] *= lim[big] / np.abs(dz[big])
        Z[act] = z + dz
        der[act] = dv
        v0[act] = v[:n]
        cv = np.abs(dz) < 1e-9 * np.maximum(1.0, np.abs(z))
        ii = np.where(act)[0]
        conv[ii[cv]] = True
        dead[ii[Z[ii].imag <= 0]] = True
    good = np.where(conv)[0]
    if len(good) == 0:
        return []
    tau = (A_[good] * Z[good] + B_[good]) / (C_[good] * Z[good] + D_[good])
    FP = eval_forms(coefs, labels, tau)
    FP = FP / FP[np.argmax(np.abs(FP), axis=0), np.arange(FP.shape[1])]
    found, keep = [], []
    for m, gi in enumerate(good):
        if any(np.max(np.abs(FP[:, m] - FP[:, k])) < 1e-6 for k in keep):
            continue
        keep.append(m)
        fz, k, lk, w, mn = mesh.locate(complex(tau[m]))
        found.append({"tau": complex(tau[m]), "face": int(fz), "tri": int(k), "lam": lk, "w": complex(w), "minbary": mn,
                      "deriv_chart": float(abs(der[gi])), "residual": float(abs(v0[gi]))})
    return found


# ── the solve ───────────────────────────────────────────────────────────────────────────────────────────────────────

def solve(mesh: Mesh, height: Height, zeros: list, probes: Probes, cusp_widths=(), cap: float = 1e10) -> dict:
    """Minimise E[φ] with φ = 1, ∂φ/∂z̄ = 0 at ``zeros`` and φ = 1 on the horocycles of the cusps in ``cusp_widths``.

    ``cusp_widths`` are the cusps where the height vanishes (the cusp extension).  The weight m⁻² is capped at ``cap``
    times its median over the triangles; ``capped`` in the result counts the triangles that hit the cap.
    Returns the lever ``eta``, the home value ``C``, φ at P2 and its mean on each probed cusp, E/area and the field ``phi``.
    """
    with np.errstate(divide="ignore"):                               # where the height underflows to zero the weight is
        W = mesh.WQ / np.abs(height.GQ) ** 2                          # infinite, and the cap below takes it
    wT = W.sum(1)
    limit = cap * np.median(wT)
    ncap = int(np.sum(wT > limit))
    wT = np.minimum(wT, limit)
    if zeros:
        wT[np.array([z["tri"] for z in zeros])] = 0.0
    K1 = (wT[:, None, None] * mesh.dzb.conj()[:, :, None] * mesh.dzb[:, None, :]).astype(complex)
    K = (mesh._assemble(K1) + mesh.MB).tocsc()
    fixed = sorted({g for wdt in cusp_widths for g in mesh.horocycle_ids(wdt)})
    if not zeros and not fixed:
        raise ValueError("a height with no zero in the mesh and no cusp extension leaves φ unconstrained")
    isfix = np.zeros(mesh.G, bool)
    isfix[fixed] = True
    free, fix = np.where(~isfix)[0], np.where(isfix)[0]
    n0 = len(zeros)
    Cm = np.zeros((2 * n0, mesh.G), complex)
    for k, z in enumerate(zeros):
        g = mesh.T_gid[z["tri"]]
        np.add.at(Cm[k], g, z["lam"])
        np.add.at(Cm[n0 + k], g, mesh.dzb[z["tri"]])
    phi = np.zeros(mesh.G, complex)
    phi[fix] = 1.0
    lu = spla.splu(K[free][:, free].tocsc())
    phip = lu.solve(-(K[free][:, fix] @ np.ones(len(fix), complex))) if len(fix) else np.zeros(len(free), complex)
    if n0:
        Cf, Cs = Cm[:, free], Cm[:, fix]
        v = np.concatenate([np.ones(n0), np.zeros(n0)]) - Cf @ phip
        if len(fix):
            v = v - Cs @ np.ones(len(fix))
        Z = lu.solve(Cf.conj().T.copy())
        phif = phip + Z @ np.linalg.solve(Cf @ Z, v)
    else:
        phif = phip
    phi[free] = phif
    E = float(np.real(phi.conj() @ (K @ phi)))
    vals = probes.read(phi)
    i2 = probes.select("P2")
    if len(i2) == 0:
        raise ValueError("the probes must include the point named 'P2'")
    p2 = vals[i2][0]
    cusps = {}
    for wdt in sorted({t[1] for t in probes.tags if isinstance(t, tuple)}):
        ic = probes.select(("cusp", wdt))
        mean = np.mean(vals[ic])
        cusps[wdt] = {"phi": complex(mean), "spread": float(np.ptp(np.abs(vals[ic])) / max(1e-300, abs(mean)))}
    if 1 not in cusps:
        raise ValueError("the probes must include the cusp of width 1 (∞)")
    norm = np.sqrt(mesh.area / E)
    return {"eta": float(abs(cusps[1]["phi"]) / abs(p2)), "C": float(abs(p2) * norm), "C_cusp": float(abs(cusps[1]["phi"]) * norm),
            "phi_P2": complex(p2), "cusps": cusps, "E_over_area": float(E / mesh.area), "n_zeros": n0,
            "cusp_extended": sorted(cusp_widths), "capped": ncap, "phi": phi}


# ── one object that does the bookkeeping ────────────────────────────────────────────────────────────────────────────

_WIDTH_OF_NAME = {"inf": 1, "0": 143, "1/11": 13, "1/13": 11}


class ZeroModeSolver:
    """The mesh, the forms on it and the probes, built once; then ``solve(c, A)`` for any height.

    ``c`` is the height's 13 coefficients in the Atkin–Lehner eigenbasis of :func:`eigenforms` and ``A`` its path e-folds
    from the Fricke home to the cusp ∞ (∫ |Δh(iy)| dy = A).  Zeros are found once per ``c`` and kept.
    """

    def __init__(self, h: float = 0.2, nx: int = 8, Y0: float = 2.0, prec: int = 400):
        self.coefs, self.labels = eigenforms(prec)
        self.mesh = Mesh(Y0=Y0, h=h, nx=nx)
        m = self.mesh
        self.FQ = eval_forms(self.coefs, self.labels, m.TAUQ.ravel()).reshape(len(self.coefs), *m.TAUQ.shape)
        self.probes = Probes(m, points=[("P2", P2)], cusp_widths=(1, 143, 13, 11))
        self.node_forms = NodeForms(m, self.coefs, self.labels)
        self._yax = np.geomspace(1 / np.sqrt(143.0), 6.0, 3000)
        self._axis = eval_forms(self.coefs, self.labels, 1j * self._yax)
        self._zeros = {}

    def path_efolds(self, c) -> float:
        return path_efolds(self._axis, self._yax, c)

    def cusp_orders(self, c) -> dict:
        return cusp_orders(self.coefs, self.labels, c)

    def zeros(self, c) -> dict:
        """{'zeros', 'expected', 'complete', 'cusp_widths'}: the zeros inside, how many there must be (24 minus those at
        the cusps), whether all were found, and the cusps where the height vanishes."""
        key = tuple(np.asarray(c, complex).round(14))
        if key not in self._zeros:
            orders = self.cusp_orders(c)
            expected = 24 - sum(orders.values())
            zs = find_zeros(self.mesh, self.node_forms, self.coefs, self.labels, c) if expected > 0 else []
            self._zeros[key] = {"zeros": zs, "expected": expected, "complete": len(zs) == expected,
                                "cusp_widths": tuple(_WIDTH_OF_NAME[k] for k, v in orders.items() if v > 0)}
        return self._zeros[key]

    def solve(self, c, A: float, cap: float = 1e10, zeros: list | None = None) -> dict:
        """The zero mode of the height (c, A).  Raises if the zero search did not find every zero of the height."""
        info = self.zeros(c)
        zs = info["zeros"] if zeros is None else zeros
        if len(zs) != info["expected"]:
            raise ValueError(f"{len(zs)} zeros were given or found where the height has {info['expected']} inside the mesh; "
                             "refine the mesh or pass the zeros")
        H = Height(self.mesh, self.FQ, c, A, self.path_efolds(c))
        out = solve(self.mesh, H, zs, self.probes, cusp_widths=info["cusp_widths"], cap=cap)
        out["A"] = float(A)
        return out

    def table(self, c, amplitudes) -> list:
        """[{A, eta, C, capped}, …] for a list of path e-folds."""
        rows = []
        for A in amplitudes:
            r = self.solve(c, A)
            rows.append({"A": float(A), "eta": r["eta"], "C": r["C"], "capped": r["capped"]})
        return rows


# ── frozen reference tables ─────────────────────────────────────────────────────────────────────────────────────────

def reference() -> dict:
    """The frozen tables of FF-33 to FF-35: three heights on the meshes of 143,448 and 283,719 nodes.

    ``profiles[name]`` has the coefficients ``c`` and, per mesh, rows {A, eta, C}.  Names: ``f11_13`` (FF-33's height,
    f₁₁(13τ)), ``rand34`` (the generic H_d height of FF-33 to FF-35) and ``f11_family`` (FF-34's f₁₁(13τ) + ε f₁₁(τ) at
    θ = π, ε = 0.03).  The file carries the SHA-1 of each source it was cut from.
    """
    path = Path(__file__).parent / "_data" / "zero_mode_reference.json"
    data = json.loads(path.read_text())
    for p in data["profiles"].values():
        p["c"] = np.array(p["c_re"]) + 1j * np.array(p["c_im"])
    return data
