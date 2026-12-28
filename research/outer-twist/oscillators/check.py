"""Exact series after removing the written leading powers. Python 3.9+, no dependencies."""
from fractions import Fraction as F

N = 18


def times(*series):
    ans = [1] + [0] * N
    for b in series:
        ans = [sum(ans[i] * b[k-i] for i in range(k+1)) for k in range(N+1)]
    return ans


def oscillators(frequencies, copies, sign=1, cutoff=N):
    """One geometric series 1/(1-sign*q^n) per oscillator at frequency n."""
    a = [1] + [0]*cutoff
    for n in frequencies:
        for _ in range(copies):
            for j in range(n, cutoff+1):
                a[j] += sign*a[j-n]
    return a


def factor(copies, step=1):
    return oscillators(range(step, N+1, step), copies)


# K3 reduction in the (0,2) anomaly conventions of Alday-Benini-Tachikawa.
p1, chi, rank, dh = -48, 24, 3, 15*4
cl = chi*rank + (p1 + 2*chi)*dh
cr = F(p1 + 3*chi, 2)*rank + (p1 + 2*chi)*dh
assert (cl, cr) == (72, 36)
# One sign-odd left tensor, and one sign-odd right tensor in the Ramond index.
def energy(a):
    return -(a*a-a+F(1, 6))/4  # zeta-regularized real boson energy

e0, ehalf = energy(1), energy(F(1, 2))
hl = 24*(ehalf-e0)
assert hl == F(3, 2)
assert 2*(hl-F(cl, 24)) == -3
# Right real fermion has c=1/2 and Ramond/NS weights 1/16, 0.
assert 8*(e0 + F(1,16) - F(1,48)) == 8*(ehalf - F(1,48)) == 0
print(f"Relative central charges ({cl},{cr}), twisted oscillator h_L={hl}")

freq = range(1, N+1)
odd = oscillators(freq, 24, -1)
time = times(factor(48), odd)
space = times(factor(48, 2), oscillators(range(1, N+1, 2), 24))
# The four-component lift has two eigenvalues of each sign.
assert times(time, odd) == factor(48, 2)
assert times(odd, factor(24)) == factor(24, 2)
local = times(factor(1), factor(1, 2))
symmetric = times(factor(12), factor(12, 2))
assert time == space == times(*([local]*24)) == times(symmetric, symmetric)
assert time[:3] == [1, 24, 348]
assert symmetric[:4] == [1, 12, 102, 664]
print("q^3 O_time = q^3 O_space(2 tau) =", time[:5])
print("q^(3/2) / E =", symmetric[:5])
print("Signed RR zero-mode trace magnitude times noncompact parity integral =", F(2**4, 2**5))

# Paired N_b. Dedekind S sends eta(F tau) to (-2 i tau)^(1/2) eta(2 tau).
# Compare exponents of 2 relative to (sqrt(2)*tau)^(-12).
def k(j):
    return F(12-j, 4)


for b in range(25):
    assert k(b) + F(b-24, 2) + 6 == k(24-b)
    assert times(factor(24-b), factor(b, 2))[1] == 24-b

# SU(2) ordinary zero flux from G(2 tau)/4 plus the even projection of G(tau/2).
p = oscillators(range(1, 2*N+2), 24, cutoff=2*N+1)
su2 = [F(p[k//2], 4) if k%2 == 0 else 0 for k in range(N+1)]
for k in range(2, N+1):
    su2[k] += p[2*(k-2)+1]
norm = []
for k in range(N+1):
    norm.append(su2[k] - sum(norm[i]*p[k-i] for i in range(k)))
assert su2[:5] == [F(1,4), 0, 30, 3200, 176337]
assert norm[:4] == [F(1,4), -6, 93, 2112]
assert norm[1]/norm[0] == -24 and p[1]/p[0] == 24
print("q eta^24 Z_SU(2),0 =", [str(x) for x in norm[:4]])
print(f"All exact series identities checked through q^{N} after removing leading powers.")
