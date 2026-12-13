#!/usr/bin/env python3
"""Verify the exact average-entanglement bound and the explicit U4 construction."""
import itertools
import math
import numpy as np


def occupations(n):
    out = []
    def rec(rem, k, cur):
        if k == n - 1:
            out.append(tuple(cur + [rem]))
            return
        for m in range(rem + 1):
            rec(rem - m, k + 1, cur + [m])
    rec(n, 0, [])
    return out


def state_vector(n, U):
    occ = occupations(n)
    idx = {o: i for i, o in enumerate(occ)}
    psi = np.zeros(len(occ), dtype=complex)
    for assign in itertools.product(range(n), repeat=n):
        m = [0] * n
        for j in assign:
            m[j] += 1
        amp = 1.0 + 0.0j
        for i, j in enumerate(assign):
            amp *= U[j, i]
        for x in m:
            amp *= math.sqrt(math.factorial(x))
        psi[idx[tuple(m)]] += amp
    return psi, occ


def rho_A(n, U, MA=2):
    psi, occ = state_vector(n, U)
    groups = {}
    for o, a in zip(occ, psi):
        groups.setdefault(tuple(o[:MA]), []).append((o[MA:], a))
    alist = sorted(groups.keys())
    aidx = {a: i for i, a in enumerate(alist)}
    vecs = {}
    for aa, vals in groups.items():
        rlist = sorted(set(r for r, _ in vals))
        ridx = {r: i for i, r in enumerate(rlist)}
        v = np.zeros(len(rlist), dtype=complex)
        for r, a in vals:
            v[ridx[r]] += a
        vecs[aa] = (rlist, v)
    rho = np.zeros((len(alist), len(alist)), dtype=complex)
    for i, a1 in enumerate(alist):
        r1, v1 = vecs[a1]
        d1 = {r: x for r, x in zip(r1, v1)}
        for j, a2 in enumerate(alist):
            r2, v2 = vecs[a2]
            d2 = {r: x for r, x in zip(r2, v2)}
            keys = set(d1) & set(d2)
            rho[i, j] = sum(d1[k] * np.conj(d2[k]) for k in keys)
    return rho


def avg_entropy(n, U, MA=2, MB=2):
    psi, occ = state_vector(n, U)
    psi = psi / np.sqrt(np.sum(np.abs(psi) ** 2))
    groups = {}
    for o, a in zip(occ, psi):
        h = tuple(o[MA + MB:])
        groups.setdefault(h, []).append((o[:MA + MB], a))
    total = 0.0
    for h, vals in groups.items():
        alist = sorted(set(s[:MA] for s, _ in vals))
        blist = sorted(set(s[MA:] for s, _ in vals))
        ai = {a: i for i, a in enumerate(alist)}
        bi = {b: i for i, b in enumerate(blist)}
        M = np.zeros((len(alist), len(blist)), dtype=complex)
        for s, a in vals:
            M[ai[s[:MA]], bi[s[MA:]]] += a
        w = np.sum(np.abs(M) ** 2)
        if w < 1e-15:
            continue
        rho = M @ M.conj().T / w
        ev = np.linalg.eigvalsh(rho)
        ev = ev[ev > 1e-12]
        total += w * (-np.sum(ev * np.log2(ev)))
    return total


def exact_U4():
    theta = 0.5 * math.acos(1.0 / math.sqrt(3.0))
    c, s = math.cos(theta), math.sin(theta)
    U = np.eye(4)
    U2 = np.array([[c, -s], [s, c]])
    U[np.ix_([0, 2], [0, 2])] = U2
    U[np.ix_([1, 3], [1, 3])] = U2
    return U


def main():
    target = math.log2(9.0)
    U4 = exact_U4()
    rho = rho_A(4, U4)
    ev = np.linalg.eigvalsh(rho)
    ev = ev[ev > 1e-12]
    S = -np.sum(ev * np.log2(ev))
    print('exact U4: rank =', len(ev), 'entropy =', S, 'target =', target)
    assert abs(S - target) < 1e-10
    assert np.allclose(ev, 1.0 / 9.0, atol=1e-10)

    rng = np.random.default_rng(0)
    for n in [4, 5, 6]:
        for _ in range(5):
            A = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
            Q, _ = np.linalg.qr(A)
            val = avg_entropy(n, Q)
            assert val <= target + 1e-9, (n, val)
        print('n =', n, ': random checks <= log2 9 OK')
    print('all checks passed')


if __name__ == '__main__':
    main()