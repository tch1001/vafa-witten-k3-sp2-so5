#!/usr/bin/env python3
"""SO(3) calibration of the two ways to compactify an odd-flux sector on K3.

Known answer (Vafa-Witten 1994; Yoshioka, twisted sheaves; Jiang-Kool 2020):
for SO(3) with odd flux on K3 the count at charge 3/2 + n is e(Hilb^{2n}(K3)),
the Euler number of a smooth moduli space of TWISTED RANK-TWO sheaves.
Charges are 3/2, 5/2, 7/2, ...; nothing sits in between.

Question: what would the repo's strict rule give if it were applied, as it is for SO(5),
to orthogonal sheaves in the VECTOR (here: adjoint, rank 3) representation?

  rank-3 orthogonal bundle G with odd flux:  c2(G) = 6, 10, 14, ...   charge = c2(G)/4
  G0 = the rigid one, c2 = 6 (charge 3/2).  It is stable, so every finite-colength
  subsheaf E of G0 is semistable for the Gomez-Sols test: the test is decided in degree one.
  E has c2 = 6 + n, charge 3/2 + n/4, and the family of such E is Quot(G0, n).

  e(Quot(G0, n)) = [q^n] prod_m (1 - q^m)^(-3 * 24)      (rank 3, e(K3) = 24)

Standard library only.  Run: python3 -I so3_calibration.py
"""
N = 8


def eta_power(k):
    """coefficients of prod_{m>=1} (1 - q^m)^(-k) up to q^(N-1), k >= 0 integer."""
    out = [1] + [0] * (N - 1)
    for m in range(1, N):
        for _ in range(k):
            for i in range(m, N):
                out[i] += out[i - m]
    return out


hilb = eta_power(24)
quot3 = eta_power(72)
print("e(Hilb^n(K3)), n = 0..7      :", hilb)
print("e(Quot(rank 3 bundle, n))    :", quot3)
assert hilb[:7] == [1, 24, 324, 3200, 25650, 176256, 1073720]

print()
print("Known SO(3) odd-flux counts on K3 (twisted rank-two sheaves):")
for j, n in enumerate([0, 2, 4, 6]):
    print(f"   charge {3 + 2 * j}/2 : {hilb[n]}")

print()
print("Strict rule in the vector (rank 3) representation, family with hull G0:")
for n in range(0, 5):
    num = 6 + n
    print(f"   colength {n}: c2 = {num}, charge {num}/4, e(Quot(G0,{n})) = {quot3[n]}")
print()
print("colength 1: Quot(G0,1) = P(G0) is smooth of dimension 4, trivial stabiliser, weight +1.")
print(f"   The vector rule therefore puts {quot3[1]} at charge 7/4.  The known answer has no charge 7/4 at all.")
print(f"colength 4 (charge 5/2): the vector rule adds a 16-dimensional family with Euler number {quot3[4]}")
print(f"   to the 276 bundles.  The known answer at charge 5/2 is {hilb[2]} = 276 + 48.")

print()
print("Where the true boundary sits in the vector picture:")
print("   a non-locally-free twisted rank-two sheaf S' = O + m (m = ideal of a point) has")
print("   Sym^2 S' = O + m + m^2 inside Sym^2 of its hull, of colength")
col = [k * (k + 1) // 2 for k in (0, 1, 2)]  # dim O/m^k on a surface
print(f"   {col[0]} + {col[1]} + {col[2]} = {sum(col)}   (= one whole unit of charge, c2 jumps by 4)")
assert sum(col) == 4
print("   So one whole-charge defect of the rank-two sheaf is a very special colength-4 point of")
print("   Quot(G0,4): a P^1 of them over each point of K3, Euler number 2 * 24 = 48.")
print("   The rank-two count keeps exactly these 48 (weight +1 each) and nothing else: 276 + 48 = 324.")
