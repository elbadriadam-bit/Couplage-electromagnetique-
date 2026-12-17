#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Verification INDEPENDANTE du raccordement modal (app.py) par volumes finis 2D.

Principe : une marche de guide rectangulaire, vue dans un plan de coupe, se
ramene a un probleme scalaire de Helmholtz 2D :
  * marche en largeur (plan H)  : u = E_y, parois = Dirichlet (u = 0)
  * marche en hauteur (plan E)  : u = H_x, parois = Neumann (du/dn = 0)
Le mode TE10 est injecte a gauche, un port absorbant est place a droite, et
le coefficient de reflexion |Gamma| est extrait par ajustement des ondes
aller/retour dans le guide 1. On compare a |Gamma| du raccordement modal.

Lancement :  python verification_fd.py
"""
import time

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sla

import app as A


def fd_gamma(W1, W2, a, f, neumann, h=1e-4, L=35e-3):
    """|Gamma| par volumes finis.
    W1, W2  : largeurs de coupe des guides 1 et 2 (dans le plan etudie)
    a       : grand cote (largeur) du guide, necessaire a beta dans le plan E
    neumann : False -> plan H (Dirichlet) ; True -> plan E (Neumann)
    h       : pas du maillage ; L : demi-longueur de la zone calculee."""
    k = 2 * np.pi * f / A.C0
    if neumann:                       # plan E : meme beta des deux cotes
        keff = np.sqrt(k ** 2 - (np.pi / a) ** 2)
        b1 = b2 = keff
    else:                             # plan H : beta propre a chaque largeur
        keff = k
        b1 = np.sqrt(k ** 2 - (np.pi / W1) ** 2)
        b2 = np.sqrt(k ** 2 - (np.pi / W2) ** 2 + 0j)

    nw, nz = int(round(W1 / h)), int(round(2 * L / h))
    w = (np.arange(nw) + 0.5) * h - W1 / 2
    z = -L + (np.arange(nz) + 0.5) * h
    mask = np.ones((nw, nz), bool)
    mask[:, z > 0] = (np.abs(w) < W2 / 2)[:, None]      # guide 2 plus etroit
    idx = -np.ones((nw, nz), int)
    idx[mask] = np.arange(mask.sum())
    n = int(mask.sum())

    rows, cols, vals = [], [], []
    diag = np.full(n, -keff ** 2 + 0j)
    rhs = np.zeros(n, complex)
    iw, iz = np.nonzero(mask)
    src = idx[iw, iz]
    for dw, dz in ((1, 0), (-1, 0), (0, 1), (0, -1)):
        jw, jz = iw + dw, iz + dz
        inside = (jw >= 0) & (jw < nw) & (jz >= 0) & (jz < nz)
        has_nb = np.zeros(len(iw), bool)
        has_nb[inside] = mask[jw[inside], jz[inside]]
        diag[src[has_nb]] += 1 / h ** 2
        rows += list(src[has_nb])
        cols += list(idx[jw[has_nb], jz[has_nb]])
        vals += [-1 / h ** 2] * int(has_nb.sum())
        if not neumann:                                 # paroi ou bride : u = 0
            is_port = (jz < 0) | (jz >= nz)
            diag[src[~has_nb & ~is_port]] += 2 / h ** 2

    prof = (lambda ww: np.sin(np.pi * (ww + W1 / 2) / W1)) if not neumann else (lambda ww: np.ones_like(ww))
    # port gauche : injection de l'onde incidente
    left = np.nonzero(mask[:, 0])[0]
    s = idx[left, 0]
    c1 = 1 / (1 + 1j * b1 * h / 2)
    diag[s] += 1j * b1 / h * c1
    rhs[s] += -2j * b1 * prof(w[left]) * np.exp(-1j * b1 * (z[0] - h / 2)) / h * c1
    # port droit : condition absorbante
    right = np.nonzero(mask[:, -1])[0]
    s = idx[right, -1]
    c2 = 1 / (1 + 1j * b2 * h / 2)
    diag[s] += 1j * b2 / h * c2

    M = sp.csr_matrix((vals, (rows, cols)), shape=(n, n)) + sp.diags(diag)
    sol = sla.spsolve(M.tocsc(), rhs)
    U = np.zeros((nw, nz), complex)
    U[mask] = sol

    # extraction : ajustement aller/retour sur deux colonnes du guide 1
    p = prof(w)
    zq = np.array([z[np.argmin(abs(z - q))] for q in (-25e-3, -22e-3)])
    C = [(U[:, np.argmin(abs(z - q))] @ p) / (p @ p) for q in (-25e-3, -22e-3)]
    Mat = np.array([[np.exp(-1j * b1 * q), np.exp(1j * b1 * q)] for q in zq])
    a_inc, b_ref = np.linalg.solve(Mat, np.array(C))
    return abs(b_ref / a_inc)


if __name__ == "__main__":
    a1, b1 = 22.86e-3, 10.16e-3          # WR-90
    f = 11e9
    t0 = time.time()
    print("== Verification par volumes finis 2D (WR-90, 11 GHz) ==\n")

    print("Marche plan H : a = 22,86 mm -> 15,8 mm")
    g_fd = fd_gamma(a1, 15.8e-3, a1, f, neumann=False, h=1e-4)
    for lev in (2, 3, 4):
        s = A.solve(A.get_junction("GOR", (a1, b1), (15.8e-3, b1), A.LEVELS["GOR"][lev]), f)
        print(f"   raccordement modal, niveau {lev} : |Gamma| = {abs(s['gamma']):.5f}")
    print(f"   volumes finis (h = 0,1 mm)      : |Gamma| = {g_fd:.5f}\n")

    print("Marche plan E : b = 10,16 mm -> 6 mm")
    for lev in (3, 4):
        s = A.solve(A.get_junction("GOR", (a1, b1), (a1, 6e-3), A.LEVELS["GOR"][lev]), f)
        print(f"   raccordement modal, niveau {lev} : |Gamma| = {abs(s['gamma']):.5f}")
    for h in (1e-4, 5e-5, 2.5e-5):
        g = fd_gamma(b1, 6e-3, a1, f, neumann=True, h=h)
        print(f"   volumes finis (h = {h*1e3:.3g} mm)    : |Gamma| = {g:.5f}")
    print(f"\nTermine en {time.time() - t0:.1f} s - ecarts attendus ~ 0,2 % (erreur de maillage des volumes finis).")
