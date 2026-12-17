#!/usr/bin/env python3
"""Regression of the bridge machinery on SU2 / SO3 and a numerical check of the SP2 building blocks.

Part 1 (SU2 / SO3 on K3, known answer, Vafa-Witten):
    G = eta^-24,
    Z_zero = G(2tau)/4 + [G(tau/2) + G(tau/2 + 1/2)]/2,
    Z_even = [G(tau/2) + G(tau/2 + 1/2)]/2,     Z_odd = [G(tau/2) - G(tau/2 + 1/2)]/2,
  and the law with the same flux kernel as flux_kernel.py:
    Z_u(-1/tau) = 2^-11 tau^-12 sum_v (-1)^(u.v) Z_v(tau),
  i.e. with the 3x3 matrix  [[1, ne, no], [1, 2^10 - 1, -2^10], [1, -(2^10 + 1), 2^10]].
  Checked numerically at a point of the upper half plane.  Here T is NOT a common phase
  (odd flux has half-integer charge), which is the structural difference from SP2 / SO5.

Part 2 (SP2 / SO5 building blocks): E(tau) = eta(tau)^12 eta(2tau)^12, h, t, psi_4^2, psi_2 under
  F: tau -> -1/(2 tau):  E -> (sqrt2 tau)^12 E,  h -> 4096/h,  t -> t,  psi_4^2 -> psi_4^2,  psi_2 -> -psi_2.

Part 3: what each variant of the SP2 law leaves invariant.  For the law
    Z_u(F tau) = c (sqrt2 tau)^w sum_v K(u,v) Z_v(tau)
  F^2 = 1 forces c^2 * 2^22 = 1.  With c = +2^-11: plain kernel fixes Z_odd - Z_even, twisted kernel
  fixes Z_odd + Z_even.  With c = -2^-11 they change sign instead.  Checked on the 3x3 matrices.
"""
import cmath
import math
from fractions import Fraction as Fr

fails = 0


def check(msg, ok):
    global fails
    print(("ok   " if ok else "FAIL ") + msg)
    if not ok:
        fails += 1


def eta(tau, terms=400):
    q = cmath.exp(2j * math.pi * tau)
    p = 1.0 + 0j
    for n in range(1, terms):
        p *= 1 - q ** n
    return cmath.exp(2j * math.pi * tau / 24) * p


def G(tau):
    return eta(tau) ** -24


ne, no = 2 ** 21 + 2 ** 10 - 1, 2 ** 21 - 2 ** 10
K = [[1, ne, no], [1, 2 ** 10 - 1, -2 ** 10], [1, -(2 ** 10 + 1), 2 ** 10]]

# ---- part 1
def su2(tau):
    a, b = G(tau / 2), G(tau / 2 + 0.5)
    return [G(2 * tau) / 4 + (a + b) / 2, (a + b) / 2, (a - b) / 2]


tau = complex(0.13, 0.9)
lhs = su2(-1 / tau)
rhs = [2 ** -11 * tau ** -12 * sum(K[u][v] * z for v, z in enumerate(su2(tau))) for u in range(3)]
err = max(abs(x - y) / abs(x) for x, y in zip(lhs, rhs))
check("SU2/SO3 on K3: flux-refined law with the brute-force kernel, relative error %.1e" % err, err < 1e-9)
zsu2 = lambda t: G(2 * t) / 8 + G(t / 2) / 4 + G(t / 2 + 0.5) / 4
z = su2(tau)
tot = (z[0] + ne * z[1] + no * z[2])
err = abs(zsu2(-1 / tau) - 2 ** -11 * 0.5 * tau ** -12 * tot) / abs(zsu2(-1 / tau))
check("SU2 partition function = 2^-12 tau^-12 * (sum of SO3 fluxes) at -1/tau, relative error %.1e" % err, err < 1e-9)
# known coefficients: SU2 charges, Z_SU2 = q^-2 sum a(k) q^k
p24 = [1]
for n in range(1, 12):
    # eta^-24 coefficients by the recurrence n p(n) = 24 sum sigma(k) p(n-k)
    sig = lambda k: sum(d for d in range(1, k + 1) if k % d == 0)
    p24.append(sum(24 * sig(k) * p24[n - k] for k in range(1, n + 1)) // n)
a = {}
for k in range(0, 5):
    val = Fr(0)
    # G(2tau)/8 = q^-2 sum p(m) q^(2m) / 8 ; [G(tau/2)+G(tau/2+1/2)]/4 = q^-1/2... only odd m: (1/2) p(m) q^((m-1)/2)
    if k % 2 == 0:
        val += Fr(p24[k // 2], 8)
    m = 2 * (k - 2) + 1
    if m >= 0:
        val += Fr(p24[m], 2)
    a[k] = val
check("SU2 on K3, twice the series (the unhalved convention of the repo and of Tanaka-Thomas): "
      "1/4, 0, 30, 3200, 176337 at charges 0..4 (got %s)" % [str(2 * a[k]) for k in range(5)],
      [2 * a[k] for k in range(5)] == [Fr(1, 4), 0, 30, 3200, 176337])

# ---- part 2
def E(t):
    return eta(t) ** 12 * eta(2 * t) ** 12


def h(t):
    return (eta(t) / eta(2 * t)) ** 24


F = lambda t: -1 / (2 * t)
tau = complex(0.21, 0.8)
r = E(F(tau)) / ((math.sqrt(2) * tau) ** 12 * E(tau))
check("E(F tau) = (sqrt2 tau)^12 E(tau): ratio %.12f%+.1ei" % (r.real, r.imag), abs(r - 1) < 1e-9)
r = h(F(tau)) * h(tau) / 4096
check("h(F tau) h(tau) = 4096: ratio %.12f" % r.real, abs(r - 1) < 1e-9)
x = lambda t: (eta(t) / eta(2 * t)) ** 12
check("x(F tau) x(tau) = 64 with x = h^(1/2) = (eta(tau)/eta(2tau))^12", abs(x(F(tau)) * x(tau) / 64 - 1) < 1e-9)

# ---- part 3
P = [1, 1, -1]
for cname, c in (("+2^-11", Fr(1, 2 ** 11)), ("-2^-11", Fr(-1, 2 ** 11))):
    for kname, tw in (("plain kernel", False), ("twisted kernel", True)):
        A = [[c * (P[u] * P[v] if tw else 1) * K[u][v] for v in range(3)] for u in range(3)]
        A2 = [[sum(A[i][k] * A[k][j] for k in range(3)) for j in range(3)] for i in range(3)]
        check("%s, c = %s: squares to the identity" % (kname, cname), A2 == [[1, 0, 0], [0, 1, 0], [0, 0, 1]])
        # row vectors w with w A = lam w, for the combinations Z_o - Z_e and Z_o + Z_e
        for wname, w in (("Z_odd - Z_even", [0, -1, 1]), ("Z_odd + Z_even", [0, 1, 1])):
            wA = [sum(w[u] * A[u][v] for u in range(3)) for v in range(3)]
            for lam in (1, -1):
                if wA == [lam * y for y in w]:
                    print("       %s, c = %s: %s goes to %+d times itself" % (kname, cname, wname, lam))

print()
print("failures: %d" % fails)
