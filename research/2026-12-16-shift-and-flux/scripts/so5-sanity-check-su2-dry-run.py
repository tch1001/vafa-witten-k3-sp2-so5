"""SU(2) -> SO(3) on K3: run the repo's duality bridge where the answer is known.
Exact rational arithmetic, standard library only.  Series are in t = q^(1/2).
"""
from fractions import Fraction as F
from math import comb

N = 40  # number of t-coefficients kept (t = q^(1/2))

def mul(a, b):
    out = [F(0)] * N
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if i + j >= N: break
                if y: out[i + j] += x * y
    return out

def binom(step, exponent, sign=-1):
    out = [F(0)] * N
    i = 0
    while i * step < N:
        c = comb(exponent, i) if exponent >= 0 else (-1) ** i * comb(i - exponent - 1, i)
        out[i * step] = F(c * sign ** i)
        i += 1
    return out

def eta_prod(step, exponent):
    """prod_{m>=1} (1 - t^(step*m))^exponent as a t-series."""
    out = [F(1)] + [F(0)] * (N - 1)
    m = 1
    while step * m < N:
        out = mul(out, binom(step * m, exponent))
        m += 1
    return out

def add(*terms):
    out = [F(0)] * N
    for c, s in terms:
        for i, x in enumerate(s):
            out[i] += c * x
    return out

def shift(s, k):
    return ([F(0)] * k + s)[:N]

def sub_t(s, sign):  # t -> sign * t
    return [x * sign ** i for i, x in enumerate(s)]

# G(q) = eta(tau)^-24 = q^-1 * E(q).  In t = q^(1/2):
E_q   = eta_prod(2, -24)      # prod (1-q^m)^-24
E_q2  = eta_prod(4, -24)      # prod (1-q^2m)^-24  -> G(q^2)  = q^-2 * E_q2
E_t   = eta_prod(1, -24)      # prod (1-t^m)^-24   -> G(q^1/2)= t^-1 * E_t
E_mt  = sub_t(E_t, -1)        #                     -> G(-q^1/2) = -t^-1 * E_mt

# Known Vafa-Witten sectors on K3, written as q^-2 * (series in t), i.e. t^-4 * series.
# G(q^2) = t^-4 E_q2 ; G(q^1/2) = t^-1 E_t = t^-4 * t^3 E_t ; G(-q^1/2) = -t^-4 * t^3 E_mt
Gp = shift(E_t, 3)
Gm = [-x for x in shift(E_mt, 3)]
Z0 = add((F(1, 4), E_q2), (F(1, 2), Gp), (F(1, 2), Gm))   # zero flux (unhalved)
Ze = add((F(1, 2), Gp), (F(1, 2), Gm))                    # one even nonzero flux
Zo = add((F(1, 2), Gp), (F(-1, 2), Gm))                   # one odd flux
N_EVEN = 2 ** 21 + 2 ** 10 - 1
N_ODD = 2 ** 21 - 2 ** 10
ZSU2 = [x / 2 for x in Z0]
ZSO3 = add((1, Z0), (N_EVEN, Ze), (N_ODD, Zo))

def show(name, s, n=12):
    print(name, [str(x) for x in s[:n]])

print("Known K3 series, coefficient of q^(k-2), k = 0, 1/2, 1, 3/2, ...")
show("  Z0 (unhalved SU(2) = SO(3) zero flux)", Z0)
show("  one even nonzero flux", Ze)
show("  one odd flux         ", Zo)
show("  SO(3) total          ", ZSO3, 8)
assert [Z0[2 * k] for k in range(4)] == [F(1, 4), 0, 30, 3200]

# ---------------------------------------------------------------
# The bridge, SU(2) version.  Normalizer Delta(tau) = eta^24 = q * prod(1-q^m)^24.
# f = Delta * Z_SU2 = q^-1 * (...), weight zero on Gamma_0(2).
# g = Delta * Z_SO3, and f(-1/tau) = g(tau)/4096.
# Hauptmodul h(tau) = Delta(tau)/Delta(2 tau) = q^-1 prod (1+q^m)^-24, h(-1/tau) = 4096/h(tau/2).
# f has a pole of order s - 1 = 1 at infinity (in q) and, through g, of order 2 in t at 0:
#   f = c1 h + c0 + c-1/h + c-2/h^2
#   g(tau) = 4096 * [ c1 * 4096/k + c0 + c-1 * k/4096 + c-2 * k^2/4096^2 ],  k = h(tau/2).
D_q = eta_prod(2, 24)                                   # Delta = q * D_q = t^2 * D_q
Hq = mul(eta_prod(2, 24), eta_prod(4, -24))             # h = q^-1 * Hq   (series in q -> even t)
Hq_inv = mul(eta_prod(2, -24), eta_prod(4, 24))         # 1/h = q * Hq_inv
Ht = mul(eta_prod(1, 24), eta_prod(2, -24))             # k = h(tau/2) = t^-1 * Ht
Ht_inv = mul(eta_prod(1, -24), eta_prod(2, 24))         # 1/k = t * Ht_inv

# f * q = D_q * (q^2 Z_SU2) : series in t starting at t^0, with f = t^-2 * F
Fser = mul(D_q, ZSU2)       # f = t^-2 * Fser
Gser = mul(D_q, ZSO3)       # g = t^-2 * Gser
# basis for f, as t^-2 * series
b1  = Hq                                  # h      = t^-2 * Hq
b0  = shift([F(1)] + [F(0)] * (N - 1), 2) # 1      = t^-2 * t^2
bm1 = shift(Hq_inv, 4)                    # 1/h    = t^2 * Hq_inv = t^-2 * t^4 Hq_inv
bm2 = shift(mul(Hq_inv, Hq_inv), 6)       # 1/h^2  = t^4 * ...    = t^-2 * t^6 ...

# INPUT only what the repo's bridge would use: low SU(2) charges and low SO(3) data.
# SU(2) side charges 0 and 1 fix c1, c0:
c1 = Fser[0] / b1[0]
c0 = (Fser[2] - c1 * b1[2]) / b0[2]
# SO(3) side: g = t^-2 Gser; basis in k: k^2 = t^-2 Ht^2, k = t^-2 * t Ht, 1 = t^-2 t^2, 1/k = t^-2 t^3 Ht_inv
k2 = mul(Ht, Ht); k1 = shift(Ht, 1); kinv = shift(Ht_inv, 3)
# g = 4096 [ c-2 k^2/4096^2 + c-1 k/4096 + c0 + 4096 c1 / k ]
# leading coefficient (SO(3) charge 0): Gser[0] = c-2/4096  ; shared zero sector says Gser[0] = Z0[0] = 2*a0
# next (SO(3) charge 1/2): Gser[1] = c-2/4096 * k2[1] + c-1 * k1[1]; nonzero-flux count at charge 1/2 is 0
b0_so3 = Z0[0]          # shared zero-flux sector: 1/4
bhalf_so3 = F(0)        # no sector contributes at charge 1/2
cm2 = 4096 * b0_so3 * D_q[0]
# Gser[1] = (D_q * ZSO3)[1] = ZSO3[1] since D_q[1]=0
cm1 = (bhalf_so3 - cm2 / 4096 * k2[1]) / k1[1]
print("\nLaurent coefficients from low-charge inputs only: c1, c0, c-1, c-2 =", c1, c0, cm1, cm2)

f_pred = add((c1, b1), (c0, b0), (cm1, bm1), (cm2, bm2))
g_pred = add((cm2 / 4096, k2), (cm1, k1), (4096 * c0, b0), (4096 * 4096 * c1, kinv))
# divide by Delta to get predicted series
D_inv = eta_prod(2, -24)
A_pred = mul(f_pred, D_inv)   # predicted q^2 Z_SU2
B_pred = mul(g_pred, D_inv)   # predicted q^2 Z_SO3
show("\nPredicted SU(2) (halved) from inputs a0,a1 + SO(3) charges 0, 1/2:", A_pred[::2], 8)
show("Known     SU(2) (halved):", ZSU2[::2], 8)
show("Predicted SO(3) total:", B_pred, 8)
show("Known     SO(3) total:", ZSO3, 8)
assert A_pred[:N - 8] == ZSU2[:N - 8]
assert B_pred[:N - 8] == ZSO3[:N - 8]
print("\nBridge reproduces the known SU(2) and SO(3) K3 series exactly (first", N - 8, "half-charges).")
print("Unhalved SU(2) charges 2,3 predicted:", 2 * A_pred[4], 2 * A_pred[6], " (known 30, 3200)")
