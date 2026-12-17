#!/usr/bin/env python3
"""Odd SO(5) flux on K3 at charge 4: assembly of the count in the spinor (twisted symplectic rank-4) rule.

Everything here is exact integer / rational bookkeeping of the hand derivation in
collab/notes/odd-flux-rule.md.  It checks the arithmetic, not the geometry.

Standard library only.  Run: python3 -I count_assembly.py
"""
from fractions import Fraction as Fr

# ---------------------------------------------------------------- Mukai-lattice bookkeeping
# abstract Gram data: v0 = class of the rigid twisted rank-two bundle S0, pt = class of a point
G = {("v0", "v0"): -2, ("v0", "pt"): -2, ("pt", "pt"): 0}   # <(r,c,s),(0,0,1)> = -r, r = 2


def pair(x, y):
    tot = 0
    for a, ca in x.items():
        for b, cb in y.items():
            tot += ca * cb * G.get((a, b), G.get((b, a)))
    return tot


v0 = {"v0": 1}
vm = {"v0": 1, "pt": -1}          # S_- : one more unit of c2 than S0
w = {"v0": 2, "pt": -1}           # a colength-one subsheaf of S0 (x) C^2
print("Mukai pairings:")
print("   v0^2 =", pair(v0, v0), "  (rigid: dim 0)")
print("   v-^2 =", pair(vm, vm), "  (dim v^2+2 = 4: the fourfold M10)")
print("   <v0,v-> =", pair(v0, vm), "  (chi(S0,S-) = 0; v0 lies in v-^perp)")
print("   w^2 =", pair(w, w), "  (w = v0 + v- = 2 v0 - pt, primitive, dim 2: a K3 surface of sheaves F'_p)")
assert (pair(v0, v0), pair(vm, vm), pair(v0, vm), pair(w, w)) == (-2, 2, 0, 0)

# ---------------------------------------------------------------- Euler numbers
N = 6
hilb = [1] + [0] * (N - 1)
for m in range(1, N):
    for _ in range(24):
        for i in range(m, N):
            hilb[i] += hilb[i - m]
eS = hilb[1]
eM10 = hilb[2]
assert (eS, eM10) == (24, 324)

e_Delta = 2 * eS            # P(S0) -> S, fibre P^1: the sheaves S0 + S0'
e_bundles = eM10 - e_Delta  # S0 + S-, S- locally free
e_Bbar = 3 * eS             # relative Sym^2 P^1 = P^2-bundle: all colength-one F' in S0 (x) C^2 mod O(2)
e_B0 = e_Bbar - e_Delta     # defects that are not limits of bundles (fibre P^2 minus conic)
print()
print("Euler numbers of the strata (odd class, charge 4, spinor rule):")
print(f"   bundles S0 + S-            : {eM10} - {e_Delta} = {e_bundles}")
print(f"   Delta  = S0 + S0'          : 2 * {eS} = {e_Delta}     (non-locally-free limits of bundles)")
print(f"   B0     = other defects     : 3 * {eS} - {e_Delta} = {e_B0}     (not limits of bundles)")
assert (e_bundles, e_Delta, e_B0) == (276, 48, 24)

# ---------------------------------------------------------------- tangent-space bookkeeping at Delta
ext1 = {"(S0,S0)": 0, "(S0',S0')": 4, "(S0,S0')": 1, "(S0',S0)": 1}
T1 = ext1["(S0',S0')"] + ext1["(S0,S0')"]        # the (S0',S0) direction does not carry the form
dimM, dimB, dimDelta = 4, 4, 3
assert dimM + dimB - dimDelta == T1 == 5
print()
print("At a point of Delta: Ext^1(F',F') =", sum(ext1.values()), ", tangent space of the symplectic problem T^1 =", T1)
print("   two smooth 4-dimensional branches meeting in dimension 3 span exactly T^1: transversal.")
# multiplicity of the Brill-Noether divisor {Hom(S-,S0) != 0} = m * P(S0), class theta(v0):
sols = [(m, qD) for m in range(1, 5) for qD in range(-2, -40, -2) if m * m * qD == pair(v0, v0)]
print("   Brill-Noether divisor: m^2 * q(D) = v0^2 = -2 with q(D) a negative even integer  ->", sols)
assert sols == [(1, -2)]
print("   so m = 1, the quadratic obstruction x*y is nonzero, and the germ is the reduced normal crossing {xy=0} x C^3.")


def behrend_lci_hypersurface(n_ambient, branches):
    """repo recipe (k3-main.md 4.2, Behrend 1.1-1.2): for a reduced complete intersection the normal cone
    is a vector bundle, so nu = (-1)^dim * sum of Euler obstructions of the components (1 for a smooth branch)."""
    return (-1) ** (n_ambient - 1) * branches


nu_smooth = behrend_lci_hypersurface(5, 1)   # a smooth 4-fold
nu_Delta = behrend_lci_hypersurface(5, 2)
assert (nu_smooth, nu_Delta) == (1, 2)

# ---------------------------------------------------------------- the count
EVEN4 = 306
rows = [
    ("strict vector rule (charge-4 note)", -5838),
    ("bundles only", e_bundles),
    ("spinor rule, limits of bundles only (= e(M10))", e_bundles + e_Delta),
    ("spinor rule, all defects, weight 1 on Delta", e_bundles + e_B0 + e_Delta),
    ("spinor rule, all defects, repo weight 2 on Delta", e_bundles + nu_smooth * e_B0 + nu_Delta * e_Delta),
]
print()
print(f"Per odd class at charge 4, and minus the even-class number {EVEN4}:")
for name, val in rows:
    print(f"   {name:52s} {val:6d}    odd - even = {val - EVEN4:6d}")
assert rows[-1][1] == 396 and rows[-2][1] == 348 and rows[-3][1] == 324

kappa = Fr(1, 4)
print()
print("Bridge predictions for odd - even at charge 4 (shift-derivation.md): kappa*(12 + 104*(s - 9/2)) for s < 11/2")
for s in (Fr(9, 2), Fr(5)):
    print(f"   s = {s}: {kappa * (12 + 104 * (s - Fr(9, 2)))}")
print("   None of -6144, -30, 18, 42, 90 equals 3 or 16.")
