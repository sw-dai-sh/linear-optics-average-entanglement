#!/usr/bin/env python3
"""Recompute the q=3 lower bound from data/U6_best_4804.npy."""
import math, os
import numpy as np
from verify_counterexample import state_vector, partial_trace, entropy

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, '..', 'data', 'U6_best_4804.npy')

def main():
    U = np.load(DATA)
    psi = state_vector(U)
    rhoA, _ = partial_trace(psi, [0, 1, 2])
    S, rank, lmax = entropy(rhoA)
    print('S =', S, 'rank =', rank, 'lmax =', lmax)
    print('log2 30 =', math.log2(30))
    assert abs(S - 4.8042434563) < 1e-6
    assert S > 4.804
    print('lower-bound state verified: S =', S)

if __name__ == '__main__':
    main()