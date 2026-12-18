"""Finite-field stack count of self-dual Higgs sheaves with trivial double dual on K3.

Objects: E in O^N (N=2: SU(2)=Sp(1), N=4: SP2), symplectic form standard, colength k,
Higgs field Phi in sp_N constant (K_S = O).  E is given pointwise by local quotients
phi: F^N -> Q (Q a finite module over k[[s,t]]), modulo Aut_O(Q).
Weight of (E,Phi): [GS semistable] * (1 - 1/2 #equality flags + 3/8 #equality chains).
"""
import numpy as np
njit = lambda *a, **k: (a[0] if a and callable(a[0]) else (lambda f: f))
import itertools

# ---------- linear algebra mod p (python helpers) ----------
def rref(M, p):
    M = [[int(x) % p for x in r] for r in M]
    rows, cols = len(M), (len(M[0]) if M else 0)
    piv = []
    r = 0
    for c in range(cols):
        pr = None
        for i in range(r, rows):
            if M[i][c] % p:
                pr = i; break
        if pr is None: continue
        M[r], M[pr] = M[pr], M[r]
        inv = pow(M[r][c], p - 2, p)
        M[r] = [(x * inv) % p for x in M[r]]
        for i in range(rows):
            if i != r and M[i][c]:
                f = M[i][c]
                M[i] = [(x - f * y) % p for x, y in zip(M[i], M[r])]
        piv.append(c); r += 1
        if r == rows: break
    return M[:r], piv

def rank(M, p):
    if len(M) == 0: return 0
    return len(rref(M, p)[0])

def nullspace(M, p, ncols):
    R, piv = rref(M, p) if M else ([], [])
    free = [c for c in range(ncols) if c not in piv]
    basis = []
    for f in free:
        v = [0] * ncols; v[f] = 1
        for i, pc in enumerate(piv):
            v[pc] = (-R[i][f]) % p
        basis.append(v)
    return basis

def Jmat(N):
    if N == 2: return np.array([[0, 1], [-1, 0]])
    return np.array([[0, 0, 0, 1], [0, 0, 1, 0], [0, -1, 0, 0], [-1, 0, 0, 0]])

def vecs(p, N):
    return [list(v) for v in itertools.product(range(p), repeat=N)]

def lines(p, N):
    out = []
    for v in vecs(p, N):
        nz = [x for x in v if x]
        if nz and nz[0] == 1: out.append(v)
    return out

def rref_subspaces(p, N, d):
    """all d-dim subspaces of F_p^N as RREF d x N"""
    out = []
    for piv in itertools.combinations(range(N), d):
        free_pos = []
        for i, pc in enumerate(piv):
            for c in range(pc + 1, N):
                if c not in piv: free_pos.append((i, c))
        for vals in itertools.product(range(p), repeat=len(free_pos)):
            M = [[0] * N for _ in range(d)]
            for i, pc in enumerate(piv): M[i][pc] = 1
            for (i, c), v in zip(free_pos, vals): M[i][c] = v
            out.append(M)
    return out

# ---------- module types ----------
def module_types(N):
    """(name, n, S, T, multiplicity(q))"""
    Z = lambda n: np.zeros((n, n), dtype=np.int64)
    out = []
    out.append(('k1', 1, Z(1), Z(1), lambda q: 1))
    out.append(('k2', 2, Z(2), Z(2), lambda q: 1))
    S = Z(2); S[1, 0] = 1
    out.append(('cyc2', 2, S, Z(2), lambda q: q + 1))
    out.append(('k3', 3, Z(3), Z(3), lambda q: 1))
    S = Z(3); S[1, 0] = 1; S[2, 1] = 1
    out.append(('cyc3', 3, S, Z(3), lambda q: q * (q + 1)))
    S = Z(3); S[1, 0] = 1; T = Z(3); T[2, 0] = 1
    out.append(('m2', 3, S, T, lambda q: 1))
    S = Z(3); S[1, 0] = 1
    out.append(('r1', 3, S, Z(3), lambda q: q + 1))
    S = Z(3); S[2, 0] = 1; T = Z(3); T[2, 1] = 1
    out.append(('r2', 3, S, T, lambda q: 1))
    return out

def end_basis(S, T, p):
    n = S.shape[0]
    eqs = []
    for i in range(n):
        for j in range(n):
            for A in (S, T):
                # (M A - A M)_{ij} = sum_k M_ik A_kj - A_ik M_kj
                row = [0] * (n * n)
                for k in range(n):
                    row[i * n + k] += int(A[k, j])
                    row[k * n + j] -= int(A[i, k])
                eqs.append([x % p for x in row])
    B = nullspace(eqs, p, n * n)
    return [np.array(b, dtype=np.int64).reshape(n, n) for b in B]

def pivot(v):
    for i, x in enumerate(v):
        if x: return i
    return -1

def normal_forms(name, n, p, N):
    """list of phi (n x N lists) in normal form, one per Aut_O(Q)-class of surjections"""
    L = lines(p, N)
    V = vecs(p, N)
    out = []
    if name in ('k1', 'k2', 'k3'):
        return [M for M in rref_subspaces(p, N, n)] if n <= N else []
    if name == 'cyc2':
        for a in L:
            pa = pivot(a)
            for b in V:
                if b[pa]: continue
                out.append([a, b])
        return out
    if name in ('cyc3', 'm2'):
        for a in L:
            pa = pivot(a)
            red = [b for b in V if b[pa] == 0]
            for b in red:
                for c in red:
                    out.append([a, b, c])
        return out
    if name == 'r1':  # rows (a, b, c) for basis (1, eps, f); a, c independent
        for a in L:
            pa = pivot(a)
            for c in L:
                if c[pa]: continue
                pc = pivot(c)
                for b in V:
                    if b[pa] or b[pc]: continue
                    out.append([a, b, c])
        return out
    if name == 'r2':  # rows (a1, a2, c), (a1, a2) independent up to common scalar
        for a1 in L:
            for a2 in V:
                if rank([a1, a2], p) < 2: continue
                R, piv = rref([a1, a2], p)
                for c in V:
                    if c[piv[0]] or c[piv[1]]: continue
                    out.append([a1, a2, c])
        return out
    raise ValueError(name)

# ---------- numba kernels ----------
@njit(cache=True)
def rank_mod(A, nr, nc, p):
    A = A.copy()
    r = 0
    for c in range(nc):
        pr = -1
        for i in range(r, nr):
            if A[i, c] % p != 0:
                pr = i; break
        if pr < 0: continue
        for k in range(nc):
            t = A[r, k]; A[r, k] = A[pr, k]; A[pr, k] = t
        inv = 1
        a = A[r, c] % p
        # inverse by pow
        e = p - 2; b = a
        while e > 0:
            if e & 1: inv = (inv * b) % p
            b = (b * b) % p; e >>= 1
        for k in range(nc): A[r, k] = (A[r, k] * inv) % p
        for i in range(nr):
            if i != r and A[i, c] % p != 0:
                f = A[i, c]
                for k in range(nc): A[i, k] = (A[i, k] - f * A[r, k]) % p
        r += 1
        if r == nr: break
    return r

@njit(cache=True)
def mv(A, w, p):
    n = A.shape[0]
    out = np.zeros(n, dtype=np.int64)
    for i in range(n):
        t = 0
        for j in range(n): t += A[i, j] * w[j]
        out[i] = t % p
    return out

@njit(cache=True)
def dval(phi, S, T, basis, nb, p):
    """dimension of the O-span of phi(span basis[:nb]) in Q"""
    n = phi.shape[0]; N = phi.shape[1]
    M = np.zeros((6 * nb, n), dtype=np.int64)
    cnt = 0
    for j in range(nb):
        w = np.zeros(n, dtype=np.int64)
        for i in range(n):
            s = 0
            for k in range(N): s += phi[i, k] * basis[j, k]
            w[i] = s % p
        Sw = mv(S, w, p); Tw = mv(T, w, p)
        SSw = mv(S, Sw, p); STw = mv(S, Tw, p); TTw = mv(T, Tw, p)
        for v in (w, Sw, Tw, SSw, STw, TTw):
            for i in range(n): M[cnt, i] = v[i]
            cnt += 1
    return rank_mod(M, cnt, n, p)

@njit(cache=True)
def dvectors(phi, S, T, Lb, Pb, Gb, p):
    nl = Lb.shape[0]; nL = Gb.shape[0]
    dl = np.zeros(nl, dtype=np.int64); dp = np.zeros(nl, dtype=np.int64)
    dL = np.zeros(nL, dtype=np.int64)
    for i in range(nl):
        dl[i] = dval(phi, S, T, Lb[i], 1, p)
        if Pb.shape[0] > 0:
            dp[i] = dval(phi, S, T, Pb[i], 3, p)
    for j in range(nL):
        dL[j] = dval(phi, S, T, Gb[j], 2, p)
    return dl, dp, dL

@njit(cache=True)
def weight(dl, dp, dL, chains, k, N):
    """returns weight * 8 (integer): 8 - 4 flags + 3 chains, or 0 if unstable"""
    nl = dl.shape[0]; nL = dL.shape[0]
    flags = 0
    if N == 2:
        for i in range(nl):
            v = 2 * dl[i]
            if v < k: return 0
            if v == k: flags += 1
        return 8 - 4 * flags
    eqL = np.zeros(nl, dtype=np.bool_); eqG = np.zeros(nL, dtype=np.bool_)
    for i in range(nl):
        v = dl[i] + dp[i]
        if v < k: return 0
        if v == k:
            flags += 1; eqL[i] = True
    for j in range(nL):
        v = 2 * dL[j]
        if v < k: return 0
        if v == k:
            flags += 1; eqG[j] = True
    ch = 0
    for c in range(chains.shape[0]):
        if eqL[chains[c, 0]] and eqG[chains[c, 1]]: ch += 1
    return 8 - 4 * flags + 3 * ch

# ---------- combining kernels ----------
@njit(cache=True)
def combine1(AL, AP, AG, AM, chains, k, N):
    tot = 0
    for i in range(AL.shape[0]):
        w = weight(AL[i], AP[i], AG[i], chains, k, N)
        tot += AM[i] * w
    return tot

@njit(cache=True)
def combine2(AL, AP, AG, AM, BL, BP, BG, BM, chains, k, N):
    tot = 0
    for i in range(AL.shape[0]):
        for j in range(BL.shape[0]):
            w = weight(AL[i] + BL[j], AP[i] + BP[j], AG[i] + BG[j], chains, k, N)
            tot += AM[i] * BM[j] * w
    return tot

@njit(cache=True)
def combine3(AL, AP, AG, AM, BL, BP, BG, BM, CL, CP, CG, CM, chains, k, N):
    tot = 0
    for i in range(AL.shape[0]):
        for j in range(BL.shape[0]):
            sl = AL[i] + BL[j]; sp = AP[i] + BP[j]; sg = AG[i] + BG[j]
            for l in range(CL.shape[0]):
                w = weight(sl + CL[l], sp + CP[l], sg + CG[l], chains, k, N)
                tot += AM[i] * BM[j] * CM[l] * w
    return tot

@njit(cache=True)
def compat_mask(Vall, VPhi, W, nw, p):
    """mask of v in Vall with v Phi in span(W[:nw])"""
    n = Vall.shape[0]; N = Vall.shape[1]
    out = np.zeros(n, dtype=np.bool_)
    M = np.zeros((nw + 1, N), dtype=np.int64)
    for i in range(nw):
        for c in range(N): M[i, c] = W[i, c]
    r0 = rank_mod(M, nw, N, p)
    for t in range(n):
        for c in range(N): M[nw, c] = VPhi[t, c]
        out[t] = rank_mod(M, nw + 1, N, p) == r0
    return out
