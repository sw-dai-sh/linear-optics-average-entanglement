#!/usr/bin/env python3
"""Independently verify the q=3, n=6 counterexample U6 (S > log2 27)."""
import itertools, math, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, '..', 'data', 'counterexample_U6.npy')
n = 6

def occupations(n):
    out = []
    def rec(rem, k, cur):
        if k == n - 1:
            out.append(tuple(cur + [rem])); return
        for m in range(rem + 1):
            rec(rem - m, k + 1, cur + [m])
    rec(n, 0, [])
    return out

OCC = occupations(n)
IDX = {o: i for i, o in enumerate(OCC)}
ASSIGNS = list(itertools.product(range(n), repeat=n))

def state_vector(U):
    psi = np.zeros(len(OCC), dtype=complex)
    for assign in ASSIGNS:
        m = [0] * n
        for j in assign:
            m[j] += 1
        amp = 1.0 + 0.0j
        for i, j in enumerate(assign):
            amp *= U[j, i]
        for x in m:
            amp *= math.sqrt(math.factorial(x))
        psi[IDX[tuple(m)]] += amp
    return psi / np.sqrt(np.sum(np.abs(psi) ** 2))

def partial_trace(psi, keep):
    other = [i for i in range(n) if i not in keep]
    keys = sorted(set(tuple(o[i] for i in keep) for o in OCC))
    idx = {k: i for i, k in enumerate(keys)}
    # build via full density matrix, summing matching other occupations
    full = np.outer(psi, np.conj(psi))
    rho = np.zeros((len(keys), len(keys)), dtype=complex)
    groups = {}
    for oi, o in enumerate(OCC):
        k = tuple(o[i] for i in keep)
        r = tuple(o[i] for i in other)
        groups.setdefault((k, r), []).append(oi)
    for (k1, r1), i1 in groups.items():
        for (k2, r2), i2 in groups.items():
            if r1 != r2:
                continue
            s = 0.0j
            for a in i1:
                for b in i2:
                    s += full[a, b]
            rho[idx[k1], idx[k2]] += s
    return rho, keys

def entropy(rho):
    ev = np.linalg.eigvalsh(rho)
    ev = ev[ev > 1e-12]
    return float(-np.sum(ev * np.log2(ev))), len(ev), float(ev[-1])

def main():
    U = np.load(DATA)
    print('U orthogonality error:', np.max(np.abs(U.conj().T @ U - np.eye(n))))
    assert np.max(np.abs(U.conj().T @ U - np.eye(n))) < 1e-12
    psi = state_vector(U)
    print('norm:', np.sum(np.abs(psi) ** 2), ' <N>:', sum(sum(o) * abs(a) ** 2 for o, a in zip(OCC, psi)))
    rhoA, _ = partial_trace(psi, [0, 1, 2])
    rhoB, _ = partial_trace(psi, [3, 4, 5])
    SA, rA, lA = entropy(rhoA)
    SB, rB, lB = entropy(rhoB)
    print('S(A)=', SA, 'rank', rA, 'lmax', lA)
    print('S(B)=', SB, 'rank', rB, 'lmax', lB)
    print('log2 27 =', math.log2(27))
    assert SA > math.log2(27) + 1e-6
    assert SB > math.log2(27) + 1e-6
    print('counterexample verified: S(A)=S(B) > log2 27')

if __name__ == '__main__':
    main()