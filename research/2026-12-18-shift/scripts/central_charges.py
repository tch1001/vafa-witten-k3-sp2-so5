"""Central charges of the sigma-twisted 2d theory T[X, g'] versus Wu's (4.11).

g' = simply laced parent, sigma = diagram automorphism of order n, g = the
non-simply-laced algebra on the sigma-trace side.  In units of chi:

  sigma-trace side (untwisted sector, 4d coupling tau = tau'):
      c / chi      = rank(g')                      (c_L of T[X,g'] = r' chi)
  twisted-sector side (4d coupling tau'/n):
      c_check/chi  = n * (r' - 24 * E_sigma/chi),  E_sigma/chi = sum_a a(1-a)/4
  where a runs over the eigenvalues exp(2 pi i a), 0<a<1, of sigma on the
  Cartan of g' (each real Cartan direction carries chi left-moving bosons,
  a real boson twisted by exp(2 pi i a) raises the ground energy by a(1-a)/4).

Wu (arXiv:0802.2047, (4.11)): c = (r_long + n r_short) chi,
c_check = (r_short + n r_long) chi, for g.
Exact rationals, standard library only.
"""
from fractions import Fraction as Fr

def twisted(rp, n, eig):
    """rp = rank of parent, n = order, eig = list of a in (0,1) (non-trivial eigenvalues)."""
    c = Fr(rp)
    e_sigma = sum(a * (1 - a) for a in eig) / 4
    cc = n * (c - 24 * e_sigma)
    return c, cc, e_sigma

def wu(r_long, r_short, n):
    return Fr(r_long + n * r_short), Fr(r_short + n * r_long)

cases = []
for m in range(2, 8):
    # A_{2m-1} with Z2 flip: Cartan eigenvalues +1 (m times), -1 (m-1 times); g = C_m
    cases.append((f"A{2*m-1} / Z2 -> C{m}", 2*m - 1, 2, [Fr(1, 2)] * (m - 1), 1, m - 1))
    # D_{m+1} with Z2: +1 (m), -1 (1); g = B_m (r_long = m-1, r_short = 1)
    cases.append((f"D{m+1} / Z2 -> B{m}", m + 1, 2, [Fr(1, 2)], m - 1, 1))
# E6 with Z2: +1 (4), -1 (2); g = F4 (r_long = 2, r_short = 2)
cases.append(("E6 / Z2 -> F4", 6, 2, [Fr(1, 2)] * 2, 2, 2))
# D4 with Z3 triality: eigenvalues 1,1,w,wbar; g = G2 (r_long = 1, r_short = 1)
cases.append(("D4 / Z3 -> G2", 4, 3, [Fr(1, 3), Fr(2, 3)], 1, 1))

print(f"{'case':22s} {'c/chi 6d':>9s} {'c/chi Wu':>9s} {'cc/chi 6d':>10s} {'cc/chi Wu':>10s} {'E_sig/chi':>10s}  match")
allok = True
for name, rp, n, eig, rl, rs in cases:
    c, cc, es = twisted(rp, n, eig)
    wc, wcc = wu(rl, rs, n)
    ok = (c == wc) and (cc == wcc)
    allok &= ok
    print(f"{name:22s} {str(c):>9s} {str(wc):>9s} {str(cc):>10s} {str(wcc):>10s} {str(es):>10s}  {ok}")
print("all cases agree with Wu (4.11):", allok)

# Rank 2 on K3 (chi = 24)
c, cc, es = twisted(3, 2, [Fr(1, 2)])
print()
print("SP2 / SO5 on K3 (parent A3, chi = 24):")
print("  c      =", c * 24, "  -> pole of the sigma-trace  c/24     =", c)
print("  E_sig  =", es * 24, "(one sigma-odd Cartan direction, 24 twisted bosons x 1/16)")
print("  c_check=", cc * 24, "  -> pole of the twisted sector, in tau'/2: 2(3 - 3/2) =", cc)
print("  pole on the two sides equal (needed: B2 = C2 is one theory):", c == cc)
