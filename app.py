#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
WaveCouple - Couplage electromagnetique entre guides d'ondes de sections differentes
Mini-projet M115 "Propagation electromagnetique" - GSR1 / S1 - 2026-2027

Lancement :   python app.py          (puis ouvrir http://127.0.0.1:5000)
Auto-tests :  python app.py --selftest

===============================================================================
MODELE PHYSIQUE ET METHODE NUMERIQUE
===============================================================================
Hypotheses : guides parfaitement conducteurs, remplis d'air, coaxiaux (meme
axe), discontinuite brusque de section en z = 0, mode fondamental incident
(TE10 pour les GOR, TE11 pour les GOC), regime harmonique exp(+j w t).

Methode : RACCORDEMENT MODAL ("mode matching") avec modes evanescents.
  * Les champs transverses de chaque guide sont developpes sur la base complete
    de ses modes TE/TM (normalises : integrale de |e|^2 sur la section = 1) :
        E_t = somme_i ( A_i e^{-j b_i z} + B_i e^{+j b_i z} ) e_i
        H_t = somme_i   Y_i ( A_i e^{-j b_i z} - B_i e^{+j b_i z} ) z^ x e_i
    avec  Y_TE = b/(k eta0)  et  Y_TM = k/(b eta0).
  * Dans le plan z = 0, le champ E est nul sur la bride metallique et continu
    dans l'ouverture commune Sc = S1 inter S2.  Le champ d'ouverture est
    developpe sur les modes d'un guide "virtuel" de section Sc :
        E_a = somme_p x_p e_p^(ap)
  * Projection de la continuite de E sur les modes de chaque guide, puis
    continuite de H dans l'ouverture (projection sur e_p^(ap)) :
        a + b = M1 x          c = M2 x
        (M1^T Y1 M1 + M2^T Y2 M2) x = 2 M1^T Y1 a
    avec M1_kp = integrale_Sc ( e1_k . e_p^ap ) dS  (idem M2).
  * Les modes retenus sont ceux de frequence de coupure kc <= Kmax (meme Kmax
    pour les 3 jeux de modes : "convergence relative").
  * Par symetrie (TE10 / TE11 centres), seuls les modes symetriques sont excites :
      GOR : TE_mn (m impair, n pair) et TM_mn (m impair, n pair >= 2)
      GOC : TE_1n et TM_1n (ordre azimutal 1)
  * Grandeurs : Gamma = b_1 ; S21 = c_1 sqrt(Re Y2_1 / Re Y1_1) ;
    R = |Gamma|^2 ; T = |S21|^2 ; bilan  R + T + P_modes_superieurs = 1
    (verifie a la precision machine) ; ROS = (1+|G|)/(1-|G|).

Limites : conducteurs parfaits (pas de pertes), discontinuite abrupte, guides
parfaitement coaxiaux, troncature modale (convergence verifiee par le niveau de
precision), singularites d'arete traitees par convergence seulement.
===============================================================================
"""
from __future__ import annotations

import math
import mimetypes
import os
import sys
import traceback
from functools import lru_cache

import numpy as np
from flask import Flask, jsonify, request, send_from_directory
from scipy.special import jn_zeros, jnp_zeros, jv
from werkzeug.exceptions import HTTPException

# Dossier des ressources (index.html, vendor/) : dossier du script, ou dossier
# temporaire d'extraction (sys._MEIPASS) quand l'application est empaquetee en .exe.
BASE_DIR = getattr(sys, "_MEIPASS", os.path.dirname(os.path.abspath(__file__)))
C0 = 299_792_458.0          # vitesse de la lumiere (m/s)
ETA0 = 376.730313668        # impedance du vide (ohm)
PI = math.pi
P11 = float(jnp_zeros(1, 1)[0])   # 1,8412 : 1er zero de J1'  -> TE11
P01 = float(jn_zeros(0, 1)[0])    # 2,4048 : 1er zero de J0   -> TM01

# niveau de precision -> nombre d'harmoniques de l'ouverture
LEVELS = {"GOR": {1: 1, 2: 3, 3: 5, 4: 8}, "GOC": {1: 1, 2: 4, 3: 8, 4: 14}}
MAX_MODES = {"GOR": 340, "GOC": 180}      # garde-fou (temps de calcul)

REG_G1_CUT, REG_G2_CUT, REG_MONO, REG_MULTI = 0, 1, 2, 3


# =============================================================================
# 1. OUTILS
# =============================================================================
@lru_cache(maxsize=64)
def _gl(n):
    return np.polynomial.legendre.leggauss(n)


def gl(n, lo, hi):
    """Noeuds et poids de Gauss-Legendre sur [lo, hi]."""
    x, w = _gl(int(n))
    return 0.5 * (hi - lo) * x + 0.5 * (hi + lo), 0.5 * (hi - lo) * w


def num(x, nd=6):
    try:
        x = float(x)
    except (TypeError, ValueError):
        return None
    return round(x, nd) if math.isfinite(x) else None


def arr(a, nd=5):
    """ndarray -> liste JSON (NaN/inf -> None)."""
    a = np.asarray(a, dtype=float)
    out = np.round(a, nd).astype(object)
    out[~np.isfinite(a)] = None
    return out.tolist()


# =============================================================================
# 2. MODES DES GUIDES
# =============================================================================
def _rect_list(a, b, kmax):
    out = []
    mmax = int(kmax * a / PI) + 1
    nmax = int(kmax * b / PI) + 1
    for m in range(1, mmax + 1, 2):          # m impair
        for n in range(0, nmax + 1, 2):      # n pair
            kc = math.hypot(m * PI / a, n * PI / b)
            if kc <= kmax * (1 + 1e-12):
                out.append((kc, 0, m, n))            # TE_mn
                if n >= 2:
                    out.append((kc, 1, m, n))        # TM_mn
    out.sort()
    return out


class RectModes:
    """Modes symetriques TE/TM d'un guide rectangulaire a x b (axes centres)."""

    kind = "GOR"

    def __init__(self, a, b, kmax, single=False):
        self.a, self.b = a, b
        L = _rect_list(a, b, kmax)
        if single:
            L = L[:1]
        A = np.array(L, dtype=float)
        self.kc = A[:, 0]
        self.tm = A[:, 1] > 0.5
        self.m = A[:, 2].astype(int)
        self.n = A[:, 3].astype(int)
        self.N = len(L)
        self.mh = self.m * PI / a
        self.nh = self.n * PI / b
        te = ~self.tm
        norm2 = np.where(self.tm, a * b / 4, np.where(self.n == 0, a * b / 2, a * b / 4))
        self.cN = 1.0 / np.sqrt(norm2)
        # e_x = cex * cos(m pi x'/a) sin(n pi y'/b) ; e_y = cey * sin(.) cos(.)
        self.cex = self.cN / self.kc * (np.where(te, self.nh, 0.0) - np.where(self.tm, self.mh, 0.0))
        self.cey = -self.cN / self.kc * (np.where(te, self.mh, 0.0) + np.where(self.tm, self.nh, 0.0))
        self.um, self.un = np.unique(self.m), np.unique(self.n)
        pm = {int(v): i for i, v in enumerate(self.um)}
        pn = {int(v): i for i, v in enumerate(self.un)}
        im = np.array([pm[int(v)] for v in self.m])
        jn = np.array([pn[int(v)] for v in self.n])
        self.ix_ex, self.iy_ex = im, len(self.un) + jn
        self.ix_ey, self.iy_ey = len(self.um) + im, jn

    def name(self, i):
        return ("TM" if self.tm[i] else "TE") + f"{self.m[i]}{self.n[i]}"

    def tables(self, xs, ys):
        xp, yp = xs + self.a / 2, ys + self.b / 2
        ax = np.outer(self.um * PI / self.a, xp)
        ay = np.outer(self.un * PI / self.b, yp)
        return np.vstack([np.cos(ax), np.sin(ax)]), np.vstack([np.cos(ay), np.sin(ay)])

    def fields(self, x, y):
        """Champs modaux (ex, ey) et forme de Ez (modes TM) aux points (x, y)."""
        xp = np.asarray(x, float) + self.a / 2
        yp = np.asarray(y, float) + self.b / 2
        ax, ay = np.outer(self.mh, xp), np.outer(self.nh, yp)
        cx, sx, cy, sy = np.cos(ax), np.sin(ax), np.cos(ay), np.sin(ay)
        ex = self.cex[:, None] * cx * sy
        ey = self.cey[:, None] * sx * cy
        ez = np.where(self.tm, self.cN, 0.0)[:, None] * sx * sy
        return ex, ey, ez


def overlap_rect(g, ap):
    """M[k,p] = integrale sur l'ouverture (centree) de e_k(g) . e_p(ap)."""
    ac, bc = ap.a, ap.b
    qx = 96 + 10 * int(ap.um.max())
    qy = 96 + 10 * int(ap.un.max())
    xn, xw = gl(qx, -ac / 2, ac / 2)
    yn, yw = gl(qy, -bc / 2, bc / 2)
    Txg, Tyg = g.tables(xn, yn)
    Txp, Typ = ap.tables(xn, yn)
    Gx = (Txg * xw) @ Txp.T
    Gy = (Tyg * yw) @ Typ.T
    return (g.cex[:, None] * ap.cex[None, :] * Gx[np.ix_(g.ix_ex, ap.ix_ex)] * Gy[np.ix_(g.iy_ex, ap.iy_ex)]
            + g.cey[:, None] * ap.cey[None, :] * Gx[np.ix_(g.ix_ey, ap.ix_ey)] * Gy[np.ix_(g.iy_ey, ap.iy_ey)])


@lru_cache(maxsize=1)
def _circ_zeros():
    return jnp_zeros(1, 260), jn_zeros(1, 260)


class CircModes:
    """Modes TE_1n et TM_1n (dependance azimutale en 1) d'un guide circulaire de rayon R.
       Champ transverse : E_r = Rr(r) sin(phi), E_phi = Rp(r) cos(phi)."""

    kind = "GOC"

    def __init__(self, R, kmax, single=False):
        self.R = R
        pte, ptm = _circ_zeros()
        L = [(p / R, 0) for p in pte if p / R <= kmax] + [(p / R, 1) for p in ptm if p / R <= kmax]
        L.sort()
        if single:
            L = L[:1]
        self.kc = np.array([v[0] for v in L])
        self.tm = np.array([v[1] for v in L], dtype=bool)
        self.N = len(L)
        # normalisation analytique : int_S |e|^2 dS = pi * int_0^R J1(kr)^2 r dr
        p = self.kc * R
        j1 = jv(1, p)
        i_te = 0.5 * R * R * (1 - 1 / p ** 2) * j1 ** 2          # J1'(p') = 0
        i_tm = 0.5 * R * R * (jv(0, p) - j1 / p) ** 2            # J1(p) = 0
        self.cN = 1.0 / np.sqrt(PI * np.where(self.tm, i_tm, i_te))

    def name(self, i):
        idx = int(np.sum(self.tm[:i + 1] == self.tm[i]))
        return ("TM" if self.tm[i] else "TE") + f"1{idx}"

    def radial(self, r):
        x = np.outer(self.kc, r)
        j1 = jv(1, x)
        small = x < 1e-9
        xs = np.where(small, 1.0, x)
        f = np.where(small, 0.5, j1 / xs)                 # J1(x)/x
        jp = jv(0, x) - f                                 # J1'(x) = J0(x) - J1(x)/x
        te = (~self.tm)[:, None]
        Rr = np.where(te, f, -jp) * self.cN[:, None]
        Rp = np.where(te, jp, -f) * self.cN[:, None]
        return Rr, Rp

    def fields(self, x, y):
        x, y = np.asarray(x, float), np.asarray(y, float)
        r, ph = np.hypot(x, y), np.arctan2(y, x)
        Rr, Rp = self.radial(r)
        s, c = np.sin(ph)[None, :], np.cos(ph)[None, :]
        ex = (Rr - Rp) * s * c
        ey = Rr * s * s + Rp * c * c
        xr = np.outer(self.kc, r)
        ez = np.where(self.tm[:, None], self.cN[:, None] * jv(1, xr) * s, 0.0)
        return ex, ey, ez


def overlap_circ(g, ap):
    q = 100 + 8 * ap.N
    r, w = gl(q, 0, ap.R)
    Rgr, Rgp = g.radial(r)
    Rar, Rap = ap.radial(r)
    wr = w * r
    return PI * ((Rgr * wr) @ Rar.T + (Rgp * wr) @ Rap.T)


# =============================================================================
# 3. JONCTION ET RESOLUTION
# =============================================================================
class Junction:
    """Jonction brusque en z=0 : guide 1 (z<0) -> guide 2 (z>0)."""

    def __init__(self, kind, d1, d2, N):
        self.kind, self.d1, self.d2, self.level_N = kind, d1, d2, N
        single = N <= 1
        if kind == "GOR":
            (a1, b1), (a2, b2) = d1, d2
            ac, bc = min(a1, a2), min(b1, b2)
            ref = max(bc, 0.7 * ac)
            kmax = 2 * max(N, 1) * PI / ref
            while max(len(_rect_list(a1, b1, kmax)), len(_rect_list(a2, b2, kmax))) > MAX_MODES["GOR"] and kmax > 4 * PI / ac:
                kmax *= 0.93
            self.g1, self.g2 = RectModes(a1, b1, kmax, single), RectModes(a2, b2, kmax, single)
            self.ap = RectModes(ac, bc, kmax, single)
            self.M1, self.M2 = overlap_rect(self.g1, self.ap), overlap_rect(self.g2, self.ap)
        else:
            R1, R2 = d1[0], d2[0]
            Rc = min(R1, R2)
            kmax = (max(N, 1) + 0.25) * PI / Rc
            pte, ptm = _circ_zeros()

            def count(R):
                return int(np.sum(pte / R <= kmax) + np.sum(ptm / R <= kmax))

            while max(count(R1), count(R2)) > MAX_MODES["GOC"] and kmax > 4 * PI / Rc:
                kmax *= 0.93
            self.g1, self.g2, self.ap = CircModes(R1, kmax, single), CircModes(R2, kmax, single), CircModes(Rc, kmax, single)
            self.M1, self.M2 = overlap_circ(self.g1, self.ap), overlap_circ(self.g2, self.ap)
        self.kmax = kmax


@lru_cache(maxsize=96)
def get_junction(kind, d1, d2, N):
    return Junction(kind, d1, d2, N)


def modal(modes, k):
    """Constante de propagation (Im <= 0 si evanescent) et admittance (normalisee par eta0)."""
    beta = np.sqrt(k * k - modes.kc ** 2 + 0j)
    beta = np.where(beta.imag > 0, -beta, beta)
    beta = np.where(np.abs(beta) < 1e-7 * k, -1j * 1e-7 * k, beta)
    Y = np.where(modes.tm, k / beta, beta / k)
    return beta, Y


def solve(J, f, single=False):
    """Resout la jonction a la frequence f (Hz). None si le fondamental est coupe dans le guide 1."""
    k = 2 * PI * f / C0
    if k <= J.g1.kc[0] * (1 + 1e-9):
        return None
    beta1, Y1 = modal(J.g1, k)
    beta2, Y2 = modal(J.g2, k)
    if single:
        M1, M2, Y1u, Y2u = J.M1[:1, :1], J.M2[:1, :1], Y1[:1], Y2[:1]
    else:
        M1, M2, Y1u, Y2u = J.M1, J.M2, Y1, Y2
    A = M1.T @ (Y1u[:, None] * M1) + M2.T @ (Y2u[:, None] * M2)
    x = np.linalg.solve(A, 2 * Y1u[0] * M1[0, :])
    b = M1 @ x
    b[0] -= 1.0
    c = M2 @ x
    prop1 = J.g1.kc[:len(b)] < k
    prop2 = J.g2.kc[:len(c)] < k
    P0 = Y1u[0].real
    gam = b[0]
    s21 = c[0] * math.sqrt(Y2u[0].real / P0) if prop2[0] else 0j
    pr = np.where(prop1, Y1u.real * np.abs(b) ** 2, 0.0) / P0
    pt = np.where(prop2, Y2u.real * np.abs(c) ** 2, 0.0) / P0
    R, T = abs(gam) ** 2, abs(s21) ** 2
    Phm = (pr.sum() - pr[0]) + (pt.sum() - pt[0])
    return dict(k=k, gamma=gam, s21=s21, R=R, T=T, Phm=Phm, balance=R + T + Phm,
                x=x, b=b, c=c, beta1=beta1, beta2=beta2, Y1=Y1u, Y2=Y2u)


def ros_of(g):
    g = min(abs(g), 1.0)
    return (1 + g) / (1 - g) if g < 1 - 1e-12 else float("inf")


# =============================================================================
# 4. GEOMETRIE, COUPURES, GRANDEURS PAR GUIDE
# =============================================================================
def cutoffs(kind, d):
    """(fc du fondamental, fc du mode suivant) en Hz."""
    if kind == "GOR":
        a, b = d
        return C0 / (2 * a), C0 * min(1 / a, 1 / (2 * b))
    R = d[0]
    return C0 * P11 / (2 * PI * R), C0 * P01 / (2 * PI * R)


def regime(kind, d1, d2, f):
    fc1, fc1b = cutoffs(kind, d1)
    fc2, fc2b = cutoffs(kind, d2)
    if f <= fc1:
        return REG_G1_CUT
    if f <= fc2:
        return REG_G2_CUT
    if f >= min(fc1b, fc2b):
        return REG_MULTI
    return REG_MONO


def section(kind, d):
    return d[0] * d[1] if kind == "GOR" else PI * d[0] ** 2


def scale_guide2(kind, d1, d2, rho):
    """Guide 2 de section rho*S1, en conservant le facteur de forme du guide 2."""
    if kind == "GOR":
        kap = d2[0] / d2[1]
        S = rho * section(kind, d1)
        return (math.sqrt(S * kap), math.sqrt(S / kap))
    return (d1[0] * math.sqrt(rho),)


def list_cutoffs(kind, d, n=6):
    out = []
    if kind == "GOR":
        a, b = d
        for m in range(0, 7):
            for q in range(0, 7):
                if m == q == 0:
                    continue
                kc = math.hypot(m * PI / a, q * PI / b)
                out.append((kc, f"TE{m}{q}"))
                if m >= 1 and q >= 1:
                    out.append((kc, f"TM{m}{q}"))
    else:
        R = d[0]
        for m in range(0, 5):
            for i, p in enumerate(jnp_zeros(m, 3), 1):
                if p > 0:
                    out.append((p / R, f"TE{m}{i}"))
            for i, p in enumerate(jn_zeros(m, 3), 1):
                out.append((p / R, f"TM{m}{i}"))
    out.sort()
    return [dict(mode=nm, fc_ghz=num(C0 * kc / (2 * PI) / 1e9, 4)) for kc, nm in out[:n]]


def guide_info(kind, d, f):
    fc, fc2 = cutoffs(kind, d)
    k = 2 * PI * f / C0
    kc = 2 * PI * fc / C0
    info = dict(mode="TE10" if kind == "GOR" else "TE11",
                next_mode=("TE20" if (1 / d[0] <= 1 / (2 * d[1])) else "TE01") if kind == "GOR" else "TM01",
                fc_ghz=num(fc / 1e9, 5), fc2_ghz=num(fc2 / 1e9, 5), f_over_fc=num(f / fc, 4),
                lambda0_mm=num(C0 / f * 1e3, 4), k0=num(k, 4))
    if k > kc:
        beta = math.sqrt(k * k - kc * kc)
        info.update(propagating=True, beta=num(beta, 4), alpha=0.0, lambda_g_mm=num(2 * PI / beta * 1e3, 4),
                    Z_re=num(ETA0 * k / beta, 4), Z_im=0.0,
                    vphi_over_c=num(k / beta, 4), vg_over_c=num(beta / k, 4))
    else:
        alpha = math.sqrt(kc * kc - k * k)
        info.update(propagating=False, beta=0.0, alpha=num(alpha, 4), lambda_g_mm=None,
                    Z_re=0.0, Z_im=num(ETA0 * k / alpha, 4), vphi_over_c=None, vg_over_c=None)
    return info


# =============================================================================
# 5. BALAYAGES
# =============================================================================
def sweep_freq(J, fs, single=False):
    n = len(fs)
    G, S, R, T, P = (np.full(n, np.nan) for _ in range(5))
    for i, f in enumerate(fs):
        s = solve(J, f, single)
        if s is None:
            continue
        G[i], S[i], R[i], T[i], P[i] = abs(s["gamma"]), abs(s["s21"]), s["R"], s["T"], s["Phm"]
    return G, S, R, T, P


def _ros_arr(G):
    out = np.full(len(G), np.nan)
    for i, g in enumerate(G):
        if np.isfinite(g):
            out[i] = ros_of(g)
    return out


def sweep_ratio(kind, d1, d2, f, N, rhos, single=False):
    n = len(rhos)
    G, S, R, T, P = (np.full(n, np.nan) for _ in range(5))
    reg = np.zeros(n, dtype=int)
    for i, rho in enumerate(rhos):
        d2r = tuple(round(v, 9) for v in scale_guide2(kind, d1, d2, rho))
        reg[i] = regime(kind, d1, d2r, f)
        s = solve(get_junction(kind, d1, d2r, N), f, single)
        if s is None:
            continue
        G[i], S[i], R[i], T[i], P[i] = abs(s["gamma"]), abs(s["s21"]), s["R"], s["T"], s["Phm"]
    return G, S, R, T, P, reg


# =============================================================================
# 6. CHAMPS
# =============================================================================
def _grid(kind, d, n=45):
    if kind == "GOR":
        a, b = d
        nx = n
        ny = max(15, int(round(n * b / a))) | 1
        xs, ys = np.linspace(-a / 2, a / 2, nx), np.linspace(-b / 2, b / 2, ny)
        X, Y = np.meshgrid(xs, ys)
        mask = np.ones_like(X, dtype=bool)
    else:
        R = d[0]
        xs = ys = np.linspace(-R, R, n)
        X, Y = np.meshgrid(xs, ys)
        mask = np.hypot(X, Y) <= R * (1 + 1e-9)
    return xs, ys, X, Y, mask


def _transverse(g, kind, d, Af, Ab, beta, Y, z, sig, E0):
    xs, ys, X, Yg, mask = _grid(kind, d)
    ex, ey, _ = g.fields(X.ravel(), Yg.ravel())
    fwd, bwd = Af * np.exp(-1j * beta * z), Ab * np.exp(1j * beta * z)
    Ve, Vh = sig * (fwd + bwd), sig * Y * (fwd - bwd)
    sh = X.shape
    comp = dict(Ex=(Ve @ ex), Ey=(Ve @ ey), Hx=-(Vh @ ey), Hy=(Vh @ ex))
    out = dict(x=arr(xs * 1e3, 4), y=arr(ys * 1e3, 4))
    for key, v in comp.items():
        v = (v / E0).reshape(sh)
        v = np.where(mask, v, np.nan)
        out[key + "_re"] = arr(v.real, 4)
        out[key + "_im"] = arr(v.imag, 4)
    return out


def fields_payload(J, f, plane="H", z1=0.0, z2=0.0, smooth=True, nu=61, nz=200):
    sol = solve(J, f)
    if sol is None:
        return None
    kind, g1, g2 = J.kind, J.g1, J.g2
    k = sol["k"]
    N1, N2 = g1.N, g2.N
    a = np.zeros(N1, complex)
    a[0] = 1.0
    b, c = sol["b"], sol["c"]
    sig1 = np.sinc(g1.kc / (1.25 * J.kmax)) if smooth else np.ones(N1)
    sig2 = np.sinc(g2.kc / (1.25 * J.kmax)) if smooth else np.ones(N2)
    _, _, X1, Y1g, m1 = _grid(kind, J.d1)
    ex0, ey0, _ = g1.fields(X1.ravel(), Y1g.ravel())
    E0 = float(np.max(np.hypot(ex0[0], ey0[0])[m1.ravel()]))

    trans1 = _transverse(g1, kind, J.d1, a, b, sol["beta1"], sol["Y1"], -z1, sig1, E0)
    trans2 = _transverse(g2, kind, J.d2, c, np.zeros(N2, complex), sol["beta2"], sol["Y2"], z2, sig2, E0)

    # ---- plan longitudinal -------------------------------------------------
    if kind == "GOR":
        w1 = J.d1[0] if plane == "H" else J.d1[1]
        w2 = J.d2[0] if plane == "H" else J.d2[1]
    else:
        w1, w2 = 2 * J.d1[0], 2 * J.d2[0]
    Wmax = max(w1, w2)
    beta1_0 = sol["beta1"][0]
    lam = 2 * PI / beta1_0.real if beta1_0.real > 1e-6 * k else 4 * Wmax
    L = min(max(2.0 * lam, 1.5 * Wmax), 8 * Wmax)
    us = np.linspace(-Wmax / 2, Wmax / 2, nu)
    zeros = np.zeros_like(us)
    xp, yp = (us, zeros) if plane == "H" else (zeros, us)
    dz = 2 * L / nz
    zs = -L + (np.arange(nz) + 0.5) * dz
    zl, zr = zs[zs < 0], zs[zs > 0]

    def side(g, Af, Ab, beta, zz, sig):
        ex, ey, ez = g.fields(xp, yp)
        fwd = Af[:, None] * np.exp(-1j * beta[:, None] * zz[None, :])
        bwd = Ab[:, None] * np.exp(1j * beta[:, None] * zz[None, :])
        Ey = ey.T @ (sig[:, None] * (fwd + bwd))
        Ez = ez.T @ (sig[:, None] * (-1j * (g.kc / beta))[:, None] * (fwd - bwd))
        return Ey, Ez

    Eyl, Ezl = side(g1, a, b, sol["beta1"], zl, sig1)
    Eyr, Ezr = side(g2, c, np.zeros(N2, complex), sol["beta2"], zr, sig2)
    Ey = np.hstack([Eyl, Eyr]) / E0
    Ez = np.hstack([Ezl, Ezr]) / E0
    inside = np.zeros((nu, len(zs)), dtype=bool)
    inside[:, :len(zl)] = (np.abs(us) <= w1 / 2 * (1 + 1e-9))[:, None]
    inside[:, len(zl):] = (np.abs(us) <= w2 / 2 * (1 + 1e-9))[:, None]
    Ey = np.where(inside, Ey, np.nan)
    Ez = np.where(inside, Ez, np.nan)
    longi = dict(z=arr(zs * 1e3, 3), u=arr(us * 1e3, 3), w1=num(w1 * 1e3, 4), w2=num(w2 * 1e3, 4),
                 L=num(L * 1e3, 3), plane=plane,
                 ey_re=arr(Ey.real, 4), ey_im=arr(Ey.imag, 4),
                 ez_re=arr(Ez.real, 4) if plane == "E" else None,
                 ez_im=arr(Ez.imag, 4) if plane == "E" else None)
    return dict(kind=kind, transverse1=trans1, transverse2=trans2, longitudinal=longi,
                z1_mm=num(z1 * 1e3, 3), z2_mm=num(z2 * 1e3, 3), n_modes=[N1, N2, J.ap.N])


# =============================================================================
# 7. VALIDATION
# =============================================================================
def validation(kind, d1, d2, f):
    rows = []
    for lev in (1, 2, 3, 4):
        N = LEVELS[kind][lev]
        J = get_junction(kind, d1, d2, N)
        s = solve(J, f)
        if s is None:
            continue
        rows.append(dict(level=lev, n_ap=J.ap.N, n1=J.g1.N, n2=J.g2.N, gamma=num(abs(s["gamma"]), 6),
                         T_pct=num(100 * s["T"], 4), R_pct=num(100 * s["R"], 4),
                         balance_err=float(abs(1 - s["balance"]))))
    recip = None
    if f > cutoffs(kind, d2)[0]:
        s12 = solve(get_junction(kind, d2, d1, LEVELS[kind][3]), f)
        s21 = solve(get_junction(kind, d1, d2, LEVELS[kind][3]), f)
        if s12 and s21:
            recip = dict(s21=num(abs(s21["s21"]), 8), s12=num(abs(s12["s21"]), 8),
                         diff=float(abs(abs(s21["s21"]) - abs(s12["s21"]))))
    return dict(convergence=rows, reciprocity=recip)


# =============================================================================
# 8. API FLASK
# =============================================================================
app = Flask(__name__, static_folder=None)


@app.after_request
def add_cors(resp):
    """Autorise la page a appeler l'API meme si elle est ouverte depuis un autre
    port (extension 'Live Server' de VS Code, par ex. http://127.0.0.1:5500)."""
    resp.headers["Access-Control-Allow-Origin"] = "*"
    resp.headers["Access-Control-Allow-Headers"] = "Content-Type"
    resp.headers["Access-Control-Allow-Methods"] = "GET, POST, OPTIONS"
    resp.headers["Access-Control-Allow-Private-Network"] = "true"
    return resp


@app.errorhandler(Exception)
def on_error(e):
    """Toute erreur renvoie du JSON lisible (jamais une page HTML) + trace dans le terminal."""
    if isinstance(e, HTTPException):
        return jsonify(error=f"{e.code} {e.name}"), e.code
    traceback.print_exc()
    return jsonify(error=f"Erreur interne du calcul : {type(e).__name__}: {e}"), 500


# Sous Windows, le registre peut declarer .css / .js en "text/plain" : le navigateur
# ignorerait alors la feuille de style. On fixe explicitement les types utiles.
for _ext, _mime in ((".css", "text/css"), (".js", "application/javascript"), (".woff2", "font/woff2")):
    mimetypes.add_type(_mime, _ext)


@app.get("/")
def index():
    return send_from_directory(BASE_DIR, "index.html")


@app.get("/vendor/<path:filename>")
def vendor(filename):
    """Bibliotheques embarquees (Plotly, KaTeX, polices) : l'application marche hors ligne."""
    return send_from_directory(os.path.join(BASE_DIR, "vendor"), filename)


@app.get("/health")
def health():
    return jsonify(ok=True)


def parse(body):
    kind = str(body.get("type", "GOR")).upper()
    if kind not in ("GOR", "GOC"):
        raise ValueError("type doit etre GOR ou GOC")
    f = float(body["f"]) * 1e9
    if not (5e7 <= f <= 3e11):
        raise ValueError("frequence hors limites")
    if kind == "GOR":
        a1, b1, a2, b2 = (float(body[k]) * 1e-3 for k in ("a1", "b1", "a2", "b2"))
        for a, b in ((a1, b1), (a2, b2)):
            if not (1e-3 <= b <= a <= 0.4):
                raise ValueError("dimensions GOR : il faut 1 mm <= b <= a <= 400 mm")
        d1, d2 = (round(a1, 9), round(b1, 9)), (round(a2, 9), round(b2, 9))
    else:
        R1, R2 = float(body["R1"]) * 1e-3, float(body["R2"]) * 1e-3
        if not (1e-3 <= R1 <= 0.2 and 1e-3 <= R2 <= 0.2):
            raise ValueError("rayons GOC hors limites")
        d1, d2 = (round(R1, 9),), (round(R2, 9),)
    level = min(max(int(body.get("level", 3)), 1), 4)
    return kind, d1, d2, f, level


def _wrap(fn):
    def inner():
        try:
            return jsonify(fn(request.get_json(force=True, silent=True) or {}))
        except (KeyError, ValueError, TypeError) as e:
            return jsonify(error=str(e)), 400
    inner.__name__ = fn.__name__
    return inner


def _scalars(sol, sol1=None):
    if sol is None:
        return None
    g = abs(sol["gamma"])
    out = dict(gamma_abs=num(g, 6), gamma_phase_deg=num(math.degrees(np.angle(sol["gamma"])), 3),
               s21_abs=num(abs(sol["s21"]), 6), s21_phase_deg=num(math.degrees(np.angle(sol["s21"])), 3),
               R_pct=num(100 * sol["R"], 4), T_pct=num(100 * sol["T"], 4), Phm_pct=num(100 * sol["Phm"], 4),
               ros=num(ros_of(g), 4), rl_db=num(-20 * math.log10(max(g, 1e-9)), 3),
               il_db=num(-10 * math.log10(sol["T"]), 4) if sol["T"] > 1e-12 else None,
               balance_err=float(abs(1 - sol["balance"])))
    if sol1 is not None:
        g1 = abs(sol1["gamma"])
        out.update(gamma_1mode=num(g1, 6), T1_pct=num(100 * sol1["T"], 4), ros_1mode=num(ros_of(g1), 4))
    return out


@app.post("/api/compute")
@_wrap
def api_compute(body):
    kind, d1, d2, f, level = parse(body)
    J = get_junction(kind, d1, d2, LEVELS[kind][level])
    sol = solve(J, f)
    sol1 = solve(J, f, single=True)
    S1, S2 = section(kind, d1), section(kind, d2)
    return dict(type=kind, f_ghz=num(f / 1e9, 5),
                geometry=dict(S1_mm2=num(S1 * 1e6, 4), S2_mm2=num(S2 * 1e6, 4), rho=num(S2 / S1, 5)),
                g1=guide_info(kind, d1, f), g2=guide_info(kind, d2, f),
                cut1=list_cutoffs(kind, d1), cut2=list_cutoffs(kind, d2),
                regime=regime(kind, d1, d2, f), valid=sol is not None,
                s=_scalars(sol, sol1), n_modes=dict(g1=J.g1.N, g2=J.g2.N, ap=J.ap.N, level=level))


@app.post("/api/fields")
@_wrap
def api_fields(body):
    kind, d1, d2, f, level = parse(body)
    plane = "E" if str(body.get("plane", "H")).upper() == "E" else "H"
    z1 = max(0.0, float(body.get("z1", 0))) * 1e-3
    z2 = max(0.0, float(body.get("z2", 0))) * 1e-3
    J = get_junction(kind, d1, d2, LEVELS[kind][level])
    res = fields_payload(J, f, plane, z1, z2, bool(body.get("smooth", True)))
    return dict(valid=res is not None, **(res or {}))


@app.post("/api/sweep")
@_wrap
def api_sweep(body):
    kind, d1, d2, f, level = parse(body)
    N = LEVELS[kind][level]
    J = get_junction(kind, d1, d2, N)
    fc1, fc1b = cutoffs(kind, d1)
    fc2, fc2b = cutoffs(kind, d2)
    fmin = float(body.get("f_min", 0)) * 1e9 or max(0.5 * min(fc1, fc2), 1e8)
    fmax = float(body.get("f_max", 0)) * 1e9 or 1.15 * max(fc1b, fc2b)
    nf = min(max(int(body.get("n_f", 220)), 20), 600)
    fs = np.linspace(fmin, fmax, nf)
    G, S, R, T, P = sweep_freq(J, fs)
    G1 = sweep_freq(J, fs, single=True)[0]
    reg_f = [regime(kind, d1, d2, x) for x in fs]
    rmin, rmax = float(body.get("rho_min", 0.2)), float(body.get("rho_max", 2.5))
    nr = min(max(int(body.get("n_rho", 70)), 10), 200)
    rhos = np.linspace(rmin, rmax, nr)
    Gr, Sr, Rr, Tr, Pr, regr = sweep_ratio(kind, d1, d2, f, N, rhos)
    Gr1 = sweep_ratio(kind, d1, d2, f, N, rhos, single=True)[0]
    return dict(
        freq=dict(f_ghz=arr(fs / 1e9, 5), gamma=arr(G, 6), s21=arr(S, 6), R_pct=arr(100 * R, 4), T_pct=arr(100 * T, 4),
                  Phm_pct=arr(100 * P, 4), ros=arr(_ros_arr(G), 4), gamma_1mode=arr(G1, 6), regime=reg_f,
                  fc1=num(fc1 / 1e9, 5), fc1b=num(fc1b / 1e9, 5), fc2=num(fc2 / 1e9, 5), fc2b=num(fc2b / 1e9, 5)),
        ratio=dict(rho=arr(rhos, 5), gamma=arr(Gr, 6), s21=arr(Sr, 6), R_pct=arr(100 * Rr, 4), T_pct=arr(100 * Tr, 4),
                   Phm_pct=arr(100 * Pr, 4), ros=arr(_ros_arr(Gr), 4), gamma_1mode=arr(Gr1, 6),
                   regime=[int(v) for v in regr]),
        f_ghz=num(f / 1e9, 5), rho=num(section(kind, d2) / section(kind, d1), 5))


@app.post("/api/map")
@_wrap
def api_map(body):
    kind, d1, d2, f, level = parse(body)
    N = LEVELS[kind][min(level, 3)]
    fc1, fc1b = cutoffs(kind, d1)
    fmin = float(body.get("f_min", 0)) * 1e9 or 0.8 * fc1
    fmax = float(body.get("f_max", 0)) * 1e9 or 1.25 * fc1b
    nf = min(max(int(body.get("n_f", 60)), 10), 120)
    nr = min(max(int(body.get("n_rho", 50)), 10), 100)
    fs = np.linspace(fmin, fmax, nf)
    rhos = np.linspace(float(body.get("rho_min", 0.2)), float(body.get("rho_max", 2.5)), nr)
    Tm, Gm = np.full((nr, nf), np.nan), np.full((nr, nf), np.nan)
    reg = np.zeros((nr, nf), dtype=int)
    for i, rho in enumerate(rhos):
        d2r = tuple(round(v, 9) for v in scale_guide2(kind, d1, d2, rho))
        J = get_junction(kind, d1, d2r, N)
        for j, fj in enumerate(fs):
            reg[i, j] = regime(kind, d1, d2r, fj)
            s = solve(J, fj)
            if s is not None:
                Tm[i, j], Gm[i, j] = 100 * s["T"], abs(s["gamma"])
    return dict(f_ghz=arr(fs / 1e9, 5), rho=arr(rhos, 5), T_pct=arr(Tm, 3), gamma=arr(Gm, 5), regime=reg.tolist(),
                f_now=num(f / 1e9, 5), rho_now=num(section(kind, d2) / section(kind, d1), 5))


def _status_codes(ros, ros_bon, ros_moy):
    return np.where(~np.isfinite(ros), 3, np.where(ros <= ros_bon, 0, np.where(ros <= ros_moy, 1, 2)))


@app.post("/api/compare")
@_wrap
def api_compare(body):
    """GOR vs GOC a meme frequence de coupure du fondamental du guide 1 et meme rapport de sections."""
    kind, d1, d2, f, level = parse(body)
    fc_ref = cutoffs(kind, d1)[0]
    kappa = d1[1] / d1[0] if kind == "GOR" else float(body.get("kappa", 0.4445))
    a1 = C0 / (2 * fc_ref)
    dR1 = (round(a1, 9), round(kappa * a1, 9))
    dC1 = (round(C0 * P11 / (2 * PI * fc_ref), 9),)
    rho_now = section(kind, d2) / section(kind, d1)
    ros_bon, ros_moy = float(body.get("ros_bon", 1.5)), float(body.get("ros_moyen", 3.0))
    out = {}
    for tag, k2, dd in (("GOR", "GOR", dR1), ("GOC", "GOC", dC1)):
        N = LEVELS[k2][min(level, 3)]
        homo = (lambda rho, dd=dd, k2=k2: tuple(round(v, 9) for v in scale_guide2(k2, dd, dd, rho)))
        rhos = np.linspace(0.25, 2.0, 60)
        Tr = np.full(len(rhos), np.nan)
        Gr = np.full(len(rhos), np.nan)
        for i, rho in enumerate(rhos):
            s = solve(get_junction(k2, dd, homo(rho), N), f)
            if s:
                Tr[i], Gr[i] = 100 * s["T"], abs(s["gamma"])
        fns = np.linspace(1.0, 2.0, 140)
        fs = fns * fc_ref
        d2 = homo(rho_now)
        J = get_junction(k2, dd, d2, N)
        G, S, R, T, P = sweep_freq(J, fs)
        regs = np.array([regime(k2, dd, d2, x) for x in fs])
        good = (regs == REG_MONO) & (_status_codes(_ros_arr(G), ros_bon, ros_moy) == 0)
        mono = regs == REG_MONO
        df = (fs[1] - fs[0]) / 1e9
        sol = solve(J, f)
        sc = _scalars(sol)
        out[tag] = dict(
            dims_mm=[num(v * 1e3, 3) for v in dd], d2_mm=[num(v * 1e3, 3) for v in d2],
            rho=arr(rhos, 4), T_vs_rho=arr(Tr, 3), gamma_vs_rho=arr(Gr, 5),
            fn=arr(fns, 4), T_vs_f=arr(100 * T, 3), gamma_vs_f=arr(G, 5), regime_f=regs.tolist(),
            band_mono_ghz=num(mono.sum() * df, 3), band_good_ghz=num(good.sum() * df, 3),
            point=sc, regime_now=regime(k2, dd, d2, f))
    return dict(f_ghz=num(f / 1e9, 5), fc_ref_ghz=num(fc_ref / 1e9, 5), rho=num(rho_now, 5), fn_now=num(f / fc_ref, 4), **out)


@app.post("/api/validate")
@_wrap
def api_validate(body):
    kind, d1, d2, f, level = parse(body)
    return validation(kind, d1, d2, f)


# =============================================================================
# 9. AUTO-TESTS
# =============================================================================
def selftest():
    ok = True

    def check(name, cond, info=""):
        nonlocal ok
        ok &= bool(cond)
        print(f"[{'OK ' if cond else 'ERR'}] {name} {info}")

    print("== Auto-tests WaveCouple ==")
    # 1) orthonormalite des modes
    for g, ap, M in ((RectModes(22.86e-3, 10.16e-3, 600.0), None, overlap_rect),
                     (CircModes(13e-3, 600.0), None, overlap_circ)):
        Mi = M(g, g)
        check(f"orthonormalite {g.kind}", np.max(np.abs(Mi - np.eye(g.N))) < 1e-9,
              f"(ecart max = {np.max(np.abs(Mi - np.eye(g.N))):.1e}, {g.N} modes)")
    # 2) rho = 1 -> pas de reflexion
    for kind, d, f in (("GOR", (22.86e-3, 10.16e-3), 10e9), ("GOC", (13e-3,), 8e9)):
        s = solve(get_junction(kind, d, d, LEVELS[kind][3]), f)
        check(f"{kind} rho=1 : Gamma = 0, T = 1", abs(s["gamma"]) < 1e-9 and abs(s["T"] - 1) < 1e-9)
    # 3) bilan energetique, reciprocite, 1-mode
    cases = [("GOR", (22.86e-3, 10.16e-3), (15.8e-3, 7.9e-3), 11e9),
             ("GOR", (22.86e-3, 10.16e-3), (22.86e-3, 6e-3), 9e9),
             ("GOR", (22.86e-3, 10.16e-3), (30e-3, 12e-3), 8e9),
             ("GOR", (22.86e-3, 10.16e-3), (15e-3, 12e-3), 10e9),
             ("GOC", (13e-3,), (11.5e-3,), 8e9), ("GOC", (13e-3,), (15e-3,), 7.5e9)]
    for kind, d1, d2, f in cases:
        N = LEVELS[kind][3]
        s = solve(get_junction(kind, d1, d2, N), f)
        check(f"{kind} {d1[0]*1e3:.1f}->{d2[0]*1e3:.1f} mm @ {f/1e9:g} GHz : R+T+P_hm = 1",
              abs(1 - s["balance"]) < 1e-9, f"(R={s['R']:.4f}, T={s['T']:.4f}, Phm={s['Phm']:.4f})")
        if f > cutoffs(kind, d2)[0]:
            r = solve(get_junction(kind, d2, d1, N), f)
            check("    reciprocite |S21| = |S12|", abs(abs(s["s21"]) - abs(r["s21"])) < 1e-6,
                  f"({abs(s['s21']):.6f} / {abs(r['s21']):.6f})")
    # 4) convergence
    print("-- convergence (GOR WR-90 -> WR-62, 11 GHz) --")
    for lev in (1, 2, 3, 4):
        J = get_junction("GOR", (22.86e-3, 10.16e-3), (15.8e-3, 7.9e-3), LEVELS["GOR"][lev])
        s = solve(J, 11e9)
        print(f"   niveau {lev}: {J.ap.N:3d} modes d'ouverture  |Gamma| = {abs(s['gamma']):.5f}  T = {100*s['T']:.3f} %")
    print("== Tous les tests sont OK ==" if ok else "== ECHEC d'au moins un test ==")
    return ok


if __name__ == "__main__":
    if "--selftest" in sys.argv:
        sys.exit(0 if selftest() else 1)
    port = int(os.environ.get("PORT", 5000))
    cloud = "PORT" in os.environ
    print(f"\n  WaveCouple demarre -> http://127.0.0.1:{port}\n")
    app.run(host="0.0.0.0" if cloud else "127.0.0.1", port=port, debug=False, threaded=True)
