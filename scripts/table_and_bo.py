"""Exact checks for Section 3 of the paper (Python 3, standard library only).

Computes N(n) = N_3(n) from the recurrence n N(n) = sum_{k=1}^n c(k) N(n-k),
c(k) = sum_{d|k} d sigma(d), and checks
  (1) the values in Table 1 (0 <= n <= 40),
  (2) R = N(22)/N(21) < 17/10,
  (3) N(a) > (17/10)^a for 2 <= a <= 21,
  (4) among 2 <= a <= b <= 20, N(a)N(b) > N(a+b) fails exactly for the
      seven pairs of Theorem 1.2, and N(a)N(b) < N(a+b) for these.
"""
from fractions import Fraction

M = 45
sig = [0] * (M + 1)
for d in range(1, M + 1):
    for k in range(d, M + 1, d):
        sig[k] += d
c = [0] * (M + 1)
for d in range(1, M + 1):
    for k in range(d, M + 1, d):
        c[k] += d * sig[d]
N = [1] + [0] * M
for n in range(1, M + 1):
    s = sum(c[k] * N[n - k] for k in range(1, n + 1))
    assert s % n == 0
    N[n] = s // n

table = [1, 1, 4, 8, 21, 39, 92, 170, 360, 667, 1316, 2393, 4541, 8100, 14824,
         26071, 46422, 80314, 139978, 238641, 408201, 686799, 1156062, 1920992,
         3189144, 5238848, 8589850, 13963467, 22641585, 36447544, 58507590,
         93334008, 148449417, 234829969, 370345918, 581258657, 909531523,
         1417055567, 2201226370, 3405971022, 5254820379]
assert N[:41] == table, "table mismatch"
assert Fraction(N[22], N[21]) < Fraction(17, 10)
assert all(N[a] > Fraction(17, 10) ** a for a in range(2, 22))
fail = [(a, b) for a in range(2, 21) for b in range(a, 21) if N[a] * N[b] <= N[a + b]]
assert fail == [(2, 2), (2, 3), (2, 4), (2, 5), (3, 3), (3, 4), (3, 5)], fail
assert all(N[a] * N[b] < N[a + b] for a, b in fail)
print("All checks passed. Exceptional pairs:", fail)
