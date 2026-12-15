#!/usr/bin/env python3
"""Verify the closed-form rank lemmas used in the all-q upper bound."""
import math

def C(n, k):
    if k < 0 or n < 0 or k > n:
        return 0
    return math.comb(n, k)

def R(q, m):
    return sum(min(C(k + q - 1, q - 1), C(m - k + q - 1, q - 1)) for k in range(m + 1))

for q in range(1, 8):
    for m in range(0, 21):
        p = m // 2
        if m % 2 == 0:
            f = C(p + q - 1, q) + C(p + q, q)
        else:
            f = 2 * C(p + q, q)
        assert R(q, m) == f, (q, m, R(q, m), f)
print('Lemma 1 closed forms: OK for q=1..7, m=0..20')

for q in range(2, 8):
    for p in range(0, 10):
        assert R(q, 2 * p + 1) ** 2 <= R(q, 2 * p) * R(q, 2 * p + 2), (q, p)
print('Lemma 2 odd-below-chord: OK for q=2..7')

for q in range(2, 8):
    ratios = [R(q, 2 * p + 2) / R(q, 2 * p) for p in range(0, 10)]
    assert all(ratios[i] >= ratios[i + 1] - 1e-12 for i in range(len(ratios) - 1)), q
print('Lemma 3 decreasing even ratios: OK for q=2..7')

print('q=1 uses g(m)=log2(m+1), which is concave directly.')
print('All checks passed.')