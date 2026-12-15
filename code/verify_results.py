import os, sys, math
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from qlib import Model

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(ROOT, 'data')

def load(name):
    return np.load(os.path.join(DATA, name))

def q3_diag(U):
    m = Model(6, 3); psi = m.state(U); r = np.array([1,3,6,10,6,3,1]); target = r / 30.0
    P = []; alls = []; Fi = 0.0; Rall = 0.0; R3 = 0.0; ratio3 = 0.0; P3 = 0.0; sv3 = None
    for k, ri, ci, fi, na, nb in m.groups[0][1]:
        M = np.zeros((na, nb), dtype=complex); M[ri, ci] = psi[fi]
        s = np.linalg.svd(M, compute_uv=False); rk = r[k]
        if len(s) < rk: s = np.concatenate([s, np.zeros(rk - len(s))])
        s = s[:rk]; alls += list(s); Pk = np.sum(s*s); P.append(Pk)
        Fi += np.sum(s**4) - Pk*Pk/rk
        nz = s > 1e-15
        if np.any(nz):
            prod = np.prod(s[nz]); base = (Pk/np.sum(nz))**(np.sum(nz)/2.0)
            Rk = math.log(max(prod/base, 1e-300)); Rall += Rk
            if k == 3: R3 = Rk
        if k == 3:
            P3 = Pk; sv3 = s.copy(); ratio3 = np.prod(s)/((Pk/10)**5) if s.min() > 1e-14 else 0.0
    P = np.array(P); Fw = np.sum((P-target)**2); S = m.avgS(U)
    N = float(np.sum(alls)); H = 2 - 2*N/math.sqrt(30); purity = float(np.sum(np.array(alls)**4))
    return dict(S=S, N=N, H=H, R=Rall, R3=R3, ratio3=ratio3, P3=P3, F=Fi+Fw, purity=purity)

def q4_diag(U):
    m = Model(8, 4); psi = m.state(U); r = np.array([1,4,10,20,35,20,10,4,1]); target = r / 105.0
    P = []; alls = []; Rall = 0.0; ratio4 = 0.0; P4 = 0.0; sv4 = None; Fi = 0.0
    for k, ri, ci, fi, na, nb in m.groups[0][1]:
        M = np.zeros((na, nb), dtype=complex); M[ri, ci] = psi[fi]
        s = np.linalg.svd(M, compute_uv=False); rk = r[k]
        if len(s) < rk: s = np.concatenate([s, np.zeros(rk - len(s))])
        s = s[:rk]; alls += list(s); Pk = np.sum(s*s); P.append(Pk)
        Fi += np.sum(s**4) - Pk*Pk/rk
        nz = s > 1e-15
        if np.any(nz):
            prod = np.prod(s[nz]); base = (Pk/np.sum(nz))**(np.sum(nz)/2.0)
            Rall += math.log(max(prod/base, 1e-300))
        if k == 4:
            P4 = Pk; sv4 = s.copy(); ratio4 = np.prod(s)/((Pk/35)**17.5) if s.min() > 1e-14 else 0.0
    P = np.array(P); Fw = np.sum((P-target)**2); S = m.avgS(U)
    N = float(np.sum(alls)); H = 2 - 2*N/math.sqrt(105); purity = float(np.sum(np.array(alls)**4))
    return dict(S=S, N=N, H=H, R=Rall, ratio4=ratio4, P4=P4, F=Fi+Fw, purity=purity)

def R_direct(q, m):
    return sum(min(math.comb(k+q-1, q-1), math.comb(m-k+q-1, q-1)) for k in range(m+1))

def main():
    ok = True
    print('== rank closed forms ==')
    for q in range(1, 9):
        for p in range(0, 7):
            assert R_direct(q, 2*p) == math.comb(p+q-1, q) + math.comb(p+q, q)
            assert R_direct(q, 2*p+1) == 2*math.comb(p+q, q)
    print('rank closed forms q=1..8, p=0..6: OK')

    print('== q=2 exact U4 ==')
    theta = 0.5*math.acos(1/math.sqrt(3)); c, s = math.cos(theta), math.sin(theta)
    U2 = np.array([[c, -s], [s, c]])
    U4 = np.eye(4); U4[np.ix_([0,2],[0,2])] = U2; U4[np.ix_([1,3],[1,3])] = U2
    S2 = Model(4, 2).avgS(U4); print('S(U4)=%.12f log2 9=%.12f' % (S2, math.log2(9)))
    ok &= abs(S2 - math.log2(9)) < 1e-12

    print('== q=3 saved points ==')
    q3files = ['counterexample_U6.npy','U6_best_4804.npy','U6_real_best.npy','U6_complex_best.npy',
               'U6_complex_Hbest.npy','U6_complex_Rbest.npy','U6_complex_ratio3_best.npy',
               'U6_real_Fbest.npy','U6_real_Wbest.npy','U6_complex_purity_best.npy']
    expected = {
      'counterexample_U6.npy': dict(S=4.7783497578),
      'U6_best_4804.npy': dict(S=4.8042434563),
      'U6_real_best.npy': dict(S=4.8042569269),
      'U6_complex_best.npy': dict(S=4.8046877951),
      'U6_complex_Hbest.npy': dict(H=0.03930543),
      'U6_complex_Rbest.npy': dict(R=-0.385619),
      'U6_complex_ratio3_best.npy': dict(ratio3=0.7977872771),
      'U6_real_Fbest.npy': dict(F=0.0084371175),
      'U6_real_Wbest.npy': dict(P3=1/3),
      'U6_complex_purity_best.npy': dict(purity=0.0370185804),
    }
    for fn in q3files:
        U = load(fn); d = q3_diag(U); exp = expected.get(fn, {})
        msg = '%-28s S=%.9f N=%.6f H=%.6f R=%.5f R3=%.5f ratio3=%.6f P3=%.5f purity=%.7f F=%.6f' % (
            fn, d['S'], d['N'], d['H'], d['R'], d['R3'], d['ratio3'], d['P3'], d['purity'], d['F'])
        print(msg)
        for key, val in exp.items():
            tol = 1e-9 if key == 'S' else 1e-5
            ok &= abs(d[key]-val) < tol
    print('q=3 checks:', 'OK' if ok else 'MISMATCH')

    print('== q=4 saved points ==')
    for fn in ['U8_q4_best.npy','U8_q4_Nbest.npy']:
        U = load(fn); d = q4_diag(U)
        print('%-18s S=%.9f N=%.6f H=%.6f R=%.4f ratio4=%.5g P4=%.5f purity=%.7f F=%.6f' % (fn, d['S'], d['N'], d['H'], d['R'], d['ratio4'], d['P4'], d['purity'], d['F']))
    U = load('U8_q4_best.npy'); d4 = q4_diag(U)
    ok &= abs(d4['S'] - 6.492789928055) < 1e-9 and abs(d4['N'] - 9.769601454) < 1e-6

    print('== q=3 n=7 U7_best ==')
    U7 = load('U7_best.npy'); m7 = Model(7,3); S7, dbg = m7.avgS(U7, ret_blocks=True)
    ws = [(h, wh) for h, wh, Sh, bl in dbg if wh > 1e-9]
    print('S7=%.12f  Harold weights=%s' % (S7, [(h, round(wh, 9)) for h, wh in ws]))
    ok &= abs(S7 - 4.8046877950676) < 1e-9 and len(ws) == 1 and abs(ws[0][1]-1.0) < 1e-9

    print('== equality example: q=2 n=5 U4+I ==')
    U5 = np.zeros((5,5), dtype=complex); U5[:4,:4] = U4; U5[4,4] = 1
    S5, dbg5 = Model(5,2).avgS(U5, ret_blocks=True)
    print('S5=%.12f log2 9=%.12f  h weights=%s' % (S5, math.log2(9), [(h, round(wh, 9)) for h, wh, Sh, bl in dbg5 if wh > 1e-9]))
    ok &= abs(S5 - math.log2(9)) < 1e-12

    print('== block-diagonal p0=p6=0 example (q=3) ==')
    U6bd = np.zeros((6,6), dtype=complex); U6bd[0,0] = 1; U6bd[3,3] = 1; U6bd[np.ix_([1,2,4,5],[1,2,4,5])] = U4
    S_bd = Model(6,3).avgS(U6bd); S4 = Model(4,2).avgS(U4)
    print('S(1_A0 + 1_B0 + U4)=%.12f  S(U4)=%.12f  diff=%.2e' % (S_bd, S4, S_bd-S4))
    ok &= abs(S_bd - S4) < 1e-12

    print('ALL CHECKS:', 'PASS' if ok else 'FAIL')
    return 0 if ok else 1

if __name__ == '__main__':
    sys.exit(main())