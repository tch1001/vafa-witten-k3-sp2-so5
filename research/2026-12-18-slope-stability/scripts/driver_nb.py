import sys, itertools
import numpy as np
from engine_nb import *

class Ctx:
    def __init__(s, p, N, Phi):
        s.p, s.N = p, N
        s.J = Jmat(N)
        s.Phi = np.array(Phi, dtype=np.int64) % p
        s.Vall = np.array(vecs(p, N), dtype=np.int64)
        s.VPhi = (s.Vall @ s.Phi) % p
        s.types = {t[0]: t for t in module_types(N)}
        s.ends = {nm: end_basis(t[2], t[3], p) for nm, t in s.types.items()}
        # R-lists: Phi-stable lines, their perps, Phi-stable Lagrangians, chains
        L = lines(p, N)
        def stable(B):
            B = [list(b) for b in B]
            img = [list((s.Phi @ np.array(b)) % p) for b in B]
            return rank(B + img, p) == rank(B, p)
        Ls = [l for l in L if stable([l])]
        s.nl = len(Ls)
        s.Lb = np.array([[l] for l in Ls], dtype=np.int64).reshape(len(Ls), 1, N)
        if N == 4:
            perps = []
            for l in Ls:
                row = list((np.array(l) @ s.J) % p)
                perps.append(nullspace([row], p, N))
            s.Pb = np.array(perps, dtype=np.int64)
            Gs = []
            for M in rref_subspaces(p, N, 2):
                a, b = np.array(M[0]), np.array(M[1])
                if (a @ s.J @ b) % p == 0 and stable(M): Gs.append(M)
            s.Gb = np.array(Gs, dtype=np.int64).reshape(len(Gs), 2, N)
            ch = []
            for i, l in enumerate(Ls):
                for j, G in enumerate(Gs):
                    if rank(G + [l], p) == 2: ch.append((i, j))
            s.chains = np.array(ch, dtype=np.int64).reshape(len(ch), 2)
        else:
            s.Pb = np.zeros((0, 3, N), dtype=np.int64)
            s.Gb = np.zeros((0, 2, N), dtype=np.int64)
            s.chains = np.zeros((0, 2), dtype=np.int64)

    def compatible(s, name, phi):
        phi = np.array(phi, dtype=np.int64)
        target = (phi @ s.Phi) % s.p
        B = [list(((E @ phi) % s.p).flatten()) for E in s.ends[name]]
        return rank(B + [list(target.flatten())], s.p) == rank(B, s.p)

    def dv(s, name, phi):
        t = s.types[name]
        return dvectors(np.array(phi, dtype=np.int64), t[2], t[3], s.Lb, s.Pb, s.Gb, s.p)

    def slot(s, items):
        """items: list of (name, phi, mult) -> arrays"""
        nl, nL = s.Lb.shape[0], s.Gb.shape[0]
        n = len(items)
        AL = np.zeros((n, nl), dtype=np.int64); AP = np.zeros((n, nl), dtype=np.int64)
        AG = np.zeros((n, nL), dtype=np.int64); AM = np.zeros(n, dtype=np.int64)
        for i, (nm, phi, m) in enumerate(items):
            a, b, c = s.dv(nm, phi)
            AL[i], AP[i], AG[i], AM[i] = a, b, c, m
        return AL, AP, AG, AM

    # ---- enumeration of compatible normal forms (Phi nilpotent) ----
    def span_vecs(s, W):
        """mask of v with v*Phi in span(W)"""
        W = np.array(W, dtype=np.int64).reshape(len(W), s.N) if len(W) else np.zeros((1, s.N), dtype=np.int64)
        return compat_mask(s.Vall, s.VPhi, W, len(W) if W.any() else 0, s.p)

    def data(s, n, out=None):
        """all Phi-compatible normal-form data of length n: list of (name, phi, mult)"""
        p, N, q = s.p, s.N, s.p
        out = [] if out is None else out
        V = [list(v) for v in s.Vall]
        K0 = [V[i] for i in np.nonzero(s.span_vecs([]))[0]]
        K0L = [v for v in K0 if any(v) and [x for x in v if x][0] == 1]
        for nm, (_, nn, S, T, mult) in s.types.items():
            if nn != n: continue
            m = mult(q)
            cands = []
            if nm in ('k1', 'k2', 'k3'):
                for M in rref_subspaces(p, N, n) if n <= N else []:
                    cands.append(M)
            elif nm == 'cyc2':
                for a in K0L:
                    pa = pivot(a)
                    for i in np.nonzero(s.span_vecs([a]))[0]:
                        b = V[i]
                        if b[pa]: continue
                        cands.append([a, b])
            elif nm in ('cyc3', 'm2'):
                for a in K0L:
                    pa = pivot(a)
                    B1 = [V[i] for i in np.nonzero(s.span_vecs([a]))[0] if V[i][pa] == 0]
                    for b in B1:
                        W = [a, b] if nm == 'cyc3' else [a]
                        B2 = [V[i] for i in np.nonzero(s.span_vecs(W))[0] if V[i][pa] == 0]
                        for c in B2:
                            cands.append([a, b, c])
            elif nm == 'r1':
                for a in K0L:
                    pa = pivot(a)
                    C = [V[i] for i in np.nonzero(s.span_vecs([a]))[0]]
                    for c in C:
                        if c[pa] or not any(c): continue
                        if [x for x in c if x][0] != 1: continue
                        pc = pivot(c)
                        for i in np.nonzero(s.span_vecs([a, c]))[0]:
                            b = V[i]
                            if b[pa] or b[pc]: continue
                            cands.append([a, b, c])
            elif nm == 'r2':
                for a1 in K0L:
                    for a2 in K0:
                        if rank([a1, a2], p) < 2: continue
                        R, piv = rref([a1, a2], p)
                        for i in np.nonzero(s.span_vecs([a1, a2]))[0]:
                            c = V[i]
                            if c[piv[0]] or c[piv[1]]: continue
                            cands.append([a1, a2, c])
            for phi in cands:
                if s.compatible(nm, phi):
                    out.append((nm, phi, m))
        return out
