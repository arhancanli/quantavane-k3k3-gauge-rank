"""Part 2: the lattices T_0, the counting bounds and the Niemeier tables; [8 8 8], [9 9 9] and [8 2 2] in full.

For each entry: T_0 (data/t0_*.txt) is even, positive definite, of rank 6 and determinant 4ac - b^2; the anti-isometries
A_T -> A_T0 are counted (and there is no isometry, so the sign matters); the roots of T_0 contain an A2.
The certificate Y of data/t0_*.txt satisfies m^T Y m >= 1 on all nonzero dual vectors of norm <= 2 (bound
|Phi(W)| >= 2h(12 - tr Y G0)), and each Y_h of data/sh_*.txt satisfies s_h >= 1 on D' = {0 < norm < 2}, with
B_h = 24h - r0 - <Y_h, R_h> recomputed. Then the least root rank over the 22 Niemeier lattices, the full survivor
lists, and the tight-tetrahedron search for [8 8 8].
Copyright (c) 2026 Arhan Canli (Quantavane). MIT licence.
"""
from fractions import Fraction as Fr
import math
from itertools import combinations
from lattice import (read_t0, read_sh, sform, symmetric, even, positive_definite, det, FQF, isometries, gram_TS,
                     dual_short, t0_roots, NIEMEIER, check_niemeier_data, subsystems, key_string, require, IDX)

ENTRIES = {  # entry: (a, b, c), anti-isometry count, r0, tau, formula for B_h, proved lower bound
    '888': ((8, 8, 8), 48, 6, Fr(21, 2), lambda h: 3 * h + 3, 4),
    '999': ((9, 9, 9), 36, 6, Fr(11), lambda h: 2 * h + 6, 4),
    '777': ((7, 7, 7), 24, 6, Fr(10), lambda h: 4 * h + 6, 5),
    '844': ((8, 4, 4), 8, 8, Fr(10), lambda h: 4 * h + 8, 5),
    '822': ((8, 2, 2), 8, 12, Fr(10), lambda h: 4 * h + 20, 6),
}
H_LIST = [3, 4, 5, 6, 7, 8, 9, 10, 12, 13, 14, 16, 18, 22, 25, 30, 46]

# survivors of the refined bound below the final value (closed in parts 3 and 4); host component in brackets
EXPECTED = {
    '777': {'A5^4 D4: A5[A5]', 'A7^2 D5^2: D5[D5]'},
    '844': {'A7^2 D5^2: D5[D5]', 'A3^8: A3[A3]+A3[A3]', 'A5^4 D4: A1[A5]+A5[A5]', 'A5^4 D4: A5[A5]+A1[D4]',
            'A6^4: A6[A6]', 'A7^2 D5^2: A1[A7]+D5[D5]', 'A7^2 D5^2: A1[D5]+D5[D5]', 'A7^2 D5^2: A6[A7]',
            'A9^2 D6: D6[D6]', 'D6^4: D6[D6]', 'A11 D7 E6: E6[E6]', 'A11 D7 E6: D6[D7]', 'E6^4: E6[E6]'},
}


def tables(e, bound_of_h, R):
    """Survivors: subsystems of rank <= R with at least B_h roots, over the 22 Niemeier lattices."""
    out = []
    for name, h, comps in NIEMEIER:
        B = bound_of_h(h)
        for key, (rk, nr) in subsystems(comps, R).items():
            if nr >= B:
                out.append((rk, name, key, nr, B))
    return out


def least_rank(bound_of_h):
    best = 99
    for name, h, comps in NIEMEIER:
        B = bound_of_h(h)
        for key, (rk, nr) in subsystems(comps, 8).items():
            if nr >= B:
                best = min(best, rk)
    return best


def check_sh(e, G0, roots, Dp, sh):
    """The certificates Y_h of data/sh_<e>.txt: s_h >= 1 on D_prime and B_h = 24h - r0 - <Y_h, R_h>, recomputed, equal to
    the file value and to the formula of ENTRIES, at all 17 Coxeter numbers. Used by part2 and part5."""
    Bf = ENTRIES[e][4]
    require(sorted(sh) == H_LIST, e + ': Coxeter numbers missing in sh file')
    mb = [[sum(G0[i][j] * r[j] for j in range(6)) for i in range(6)] for r in roots]
    for h in H_LIST:
        Bfile, coef = sh[h]
        require(min(sform(coef, m) for m in Dp) == 1, e + ': Y_%d is not >= 1 on D_prime' % h)
        Rm = [[2 * h * G0[i][j] - sum(v[i] * v[j] for v in mb) for j in range(6)] for i in range(6)]
        B = 24 * h - len(roots) - sum(coef[k] * Rm[i][j] for k, (i, j) in enumerate(IDX))
        require(B == Bfile == Bf(h), e + ': B_%d = %s, file %s' % (h, B, Bfile))


def run():
    check_niemeier_data()
    print('Niemeier data: 22 root systems of rank 24 with 24h roots and one Coxeter number each')
    for e, ((a, b, c), n_anti, r0_exp, tau_exp, Bf, lb) in ENTRIES.items():
        t0 = read_t0('t0_%s.txt' % e)
        G0, Y = t0['G0'], t0['S']
        require(symmetric(G0) and even(G0) and positive_definite(G0), e + ': T_0 not even positive definite')
        require(det(G0) == 4 * a * c - b * b, e + ': det T_0 differs')
        AT, A0 = FQF(gram_TS(a, b, c)), FQF(G0)
        anti, iso = isometries(AT, A0, -1), isometries(AT, A0, +1)
        require(anti == n_anti and iso == 0, e + ': anti-isometries %d, isometries %d' % (anti, iso))
        short, inv = dual_short(G0)
        roots = t0_roots(G0, inv, short)
        require(len(roots) == r0_exp, e + ': T_0 has %d roots' % len(roots))
        g0 = lambda x, y: sum(G0[i][j] * x[i] * y[j] for i in range(6) for j in range(6))
        require(any(abs(g0(x, y)) == 1 for x in roots for y in roots), e + ': no A2 in T_0')
        # counting bound with one Y
        vals = [sum(Y[i][j] * m[i] * m[j] for i in range(6) for j in range(6)) for m, nm in short]
        tau = sum(Y[i][j] * G0[j][i] for i in range(6) for j in range(6))
        require(min(vals) == 1 and tau == tau_exp == t0['TAU'], e + ': certificate Y fails')
        # refined bounds B_h
        Dp = [m for m, nm in short if nm < 2]
        check_sh(e, G0, roots, Dp, read_sh('sh_%s.txt' % e))
        lr = least_rank(Bf)
        require(lr == lb, e + ': least rank %d' % lr)
        print('[%d %d %d] T_0 det %d, anti-isometries %d, isometries 0, %d roots (A2 inside); |D| = %d, |D_prime| = %d;'
              % (a, b, c, det(G0), anti, len(roots), len(short), len(Dp)))
        print('   tau = %s; B_h = %s checked for all 17 h; least root rank over the 22 Niemeier lattices: %d'
              % (tau, {'888': '3h+3', '999': '2h+6', '777': '4h+6', '844': '4h+8', '822': '4h+20'}[e], lr))
        if e in EXPECTED:
            R = 5 if e == '777' else 6
            surv = {'%s: %s' % (name, key_string(key)) for rk, name, key, nr, B in tables(e, Bf, R)}
            require(surv == EXPECTED[e], e + ': survivors differ: %s' % sorted(surv ^ EXPECTED[e]))
            print('   survivors of rank <= %d: %d (listed in the paper; closed in part %d)'
                  % (R, len(surv), 3 if e == '777' else 4))
        if e == '888':
            # first route: one Y, bound 2h(12 - 21/2) = 3h; the only survivor of rank <= 3 is A3 in N(A3^8)
            surv = {'%s: %s' % (name, key_string(key)) for rk, name, key, nr, B in
                    tables(e, lambda h: math.ceil(2 * h * (12 - tau)), 3)}
            require(surv == {'A3^8: A3[A3]'}, '888: tau survivors %s' % surv)
            tight = [m for (m, nm), v in zip(short, vals) if v == 1]
            T = set(tight)
            tri = sum(1 for x, y in combinations(tight, 2) if tuple(p - q for p, q in zip(x, y)) in T)
            tet = sum(1 for x, y, z in combinations(tight, 3)
                      if all(tuple(p - q for p, q in zip(u, v)) in T for u, v in ((x, y), (x, z), (y, z))))
            require(tri > 0 and tet == 0, '888: tetrahedra %d' % tet)
            print('   route 1: survivor A3 in N(A3^8) only; tight vectors %d, tight triangles %d, tight tetrahedra %d'
                  % (len(tight), tri, tet))


if __name__ == '__main__':
    run()
    print('part2 PASSED')
