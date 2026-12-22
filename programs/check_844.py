"""Part 4: [8 4 4] has root rank >= 7.

Roots of T_0: an A2 (roots u, v, u+v up to sign) and an orthogonal A1 (root w). P = the m-vectors of D' orthogonal
to all 8 roots of T_0. Exact inputs to the case analysis of the paper:
 (a) g(k) = least pair-excess of a plain A_k configuration (k+1 points, all differences in P), for k = 1..5,
     and g(6) > 8 (no 7 such points with pair-excess <= 8), at h = 4, 6, 7, 8, 10, 12;
 (b) plain D_n configurations (points X_a in (1/2)Z^6 with all X_a +- X_b in P): at h = 10 none of size 6 with
     pair-excess <= 6; at h = 8 none of size 5 with pair-excess <= 1;
 (c) h = 4, N(A3^8): with W_root = 2A3 every other root is tight; the pair-Gram matrices sum_{a<b} d d^T
     (d = X_a - X_b) of the possible C0 (holds the A2), C1 (holds w) and plain components are enumerated, and no
     choice gives C0 + C1 + 4 plain = 4 G0 (the identity sum over roots m m^T = 2h G0 halved).
Copyright (c) 2026 Arhan Canli (Quantavane). MIT licence.
"""
from fractions import Fraction as Fr
from itertools import product, combinations_with_replacement
from lattice import sform, require
from check_777 import setup, diff, max_points

G_EXPECTED = [0, 0, 0, 2, 3]


def least_excess(P, exc, k, cap):
    """Least pair-excess of {0, X_1..X_k} with X_i in P and all differences in P (None if none below cap)."""
    Pset = set(P)
    best = [cap]

    def rec(chosen, cand, used):
        if used >= best[0]:
            return
        if len(chosen) == k:
            best[0] = used
            return
        for i, x in enumerate(cand):
            add = exc[x] + sum(exc[diff(x, y)] for y in chosen)
            if used + add >= best[0]:
                continue
            rec(chosen + [x], [y for y in cand[i + 1:] if diff(y, x) in Pset], used + add)

    rec([], list(P), Fr(0))
    return best[0] if best[0] < cap else None


def d_configs_exist(P, exc, n, budget):
    """Is there a set of n points X_a in (1/2)Z^6 (stored as Y = 2X) with all X_a +- X_b in P and
    sum over a<b of exc(X_a - X_b) + exc(X_a + X_b) <= budget?"""
    Pset = set(P)
    cands = sorted({tuple(p + q for p, q in zip(u, v)) for u in P for v in P})
    half = lambda y: tuple(c // 2 for c in y) if all(c % 2 == 0 for c in y) else None

    def link(y, z):
        s, t = half(tuple(a + b for a, b in zip(y, z))), half(tuple(a - b for a, b in zip(y, z)))
        if s in Pset and t in Pset:
            return exc[s] + exc[t]
        return None
    nb = {}
    for y in cands:
        nb[y] = {}
        for u in P:                      # partner z with (y + z)/2 = u
            z = tuple(2 * a - b for a, b in zip(u, y))
            c = link(y, z)
            if c is not None:
                nb[y][z] = c
    found = [False]

    def rec(chosen, cand, used):
        if found[0]:
            return
        if len(chosen) == n:
            found[0] = True
            return
        for i, z in enumerate(cand):
            add = sum(nb[y][z] for y in chosen)
            if used + add > budget:
                continue
            rec(chosen + [z], [x for x in cand[i + 1:] if x in nb[z]], used + add)

    for y in cands:
        rec([y], [z for z in nb[y] if z > y], Fr(0))
        if found[0]:
            break
    return found[0]


def pair_gram(points):
    M = [[0] * 6 for _ in range(6)]
    for a in range(len(points)):
        for b in range(a + 1, len(points)):
            d = diff(points[a], points[b])
            for i in range(6):
                for j in range(6):
                    M[i][j] += d[i] * d[j]
    return tuple(tuple(r) for r in M)


def run():
    G0, roots, Dp, P, sh = setup('844')
    require(len(roots) == 8 and len(P) == 56, '844: roots %d, |P| = %d' % (len(roots), len(P)))
    ip = lambda x, y: sum(G0[i][j] * x[i] * y[j] for i in range(6) for j in range(6))
    A1 = [r for r in roots if all(ip(r, s) in (0, 2, -2) for s in roots)]
    A2 = [r for r in roots if r not in A1]
    require(len(A1) == 2 and len(A2) == 6 and all(ip(x, y) == 0 for x in A1 for y in A2), '844: T_0 roots not A2+A1')
    mvec = lambda b: tuple(sum(G0[i][j] * b[j] for j in range(6)) for i in range(6))
    # (a) and (b)
    for h in (4, 6, 7, 8, 10, 12):
        c = sh[h][1]
        exc = {m: sform(c, m) - 1 for m in P}
        g = [least_excess(P, exc, k, Fr(30)) for k in range(1, 6)]
        require(g == G_EXPECTED, '844: h = %d, g = %s' % (h, g))
        k7 = max_points(P, exc, 8)
        require(k7 <= 6, '844: h = %d, 7 points with pair-excess <= 8' % h)
        print('[8 4 4] h = %2d: g(1..5) = %s, g(6) > 8 (at most %d points with pair-excess <= 8)'
              % (h, ' '.join(str(x) for x in g), k7))
    exc10 = {m: sform(sh[10][1], m) - 1 for m in P}
    exc8 = {m: sform(sh[8][1], m) - 1 for m in P}
    require(not d_configs_exist(P, exc10, 6, 6), '844: plain D6 with pair-excess <= 6 at h = 10')
    require(not d_configs_exist(P, exc8, 5, 1), '844: plain D5 with pair-excess <= 1 at h = 8')
    # controls for the D_n search: the least pair-excess of a plain D4 at h = 10 is exactly 6, of a plain D5 exactly 12
    require(d_configs_exist(P, exc10, 4, 6) and not d_configs_exist(P, exc10, 4, 5), '844: D4 control')
    require(d_configs_exist(P, exc10, 5, 12) and not d_configs_exist(P, exc10, 5, 11), '844: D5 control')
    print('[8 4 4] no plain D6 with pair-excess <= 6 at h = 10; no plain D5 with pair-excess <= 1 at h = 8')
    print('        (controls at h = 10: least pair-excess of a plain D4 is 6, of a plain D5 is 12)')
    # (c) h = 4, N(A3^8)
    c4 = sh[4][1]
    tight = [m for m in Dp if sform(c4, m) == 1]
    perp = lambda m, bs: all(sum(b[i] * m[i] for i in range(6)) == 0 for b in bs)
    T_w = set(m for m in tight if perp(m, A1))            # roots of C0 other than the A2
    T_uv = set(m for m in tight if perp(m, A2))           # roots of C1 other than +-w
    T_P = set(m for m in tight if perp(m, A2 + A1))       # roots of a plain component
    zero = (0,) * 6
    C0 = set()
    for b1, b2 in product(A2, A2):
        if ip(b1, b2) == 1:
            X1, X2 = mvec(b1), mvec(b2)
            for X3 in T_w:
                if diff(X3, X1) in T_w and diff(X3, X2) in T_w:
                    C0.add(pair_gram([zero, X1, X2, X3]))
    C1 = set()
    for b in A1:
        X1 = mvec(b)
        for X2, X3 in product(T_uv, T_uv):
            if all(d in T_uv for d in (diff(X2, X1), diff(X3, X1), diff(X3, X2))):
                C1.add(pair_gram([zero, X1, X2, X3]))
    PL = set()
    for X1, X2, X3 in product(T_P, T_P, T_P):
        if all(d in T_P for d in (diff(X2, X1), diff(X3, X1), diff(X3, X2))):
            PL.add(pair_gram([zero, X1, X2, X3]))
    target = tuple(tuple(4 * G0[i][j] for j in range(6)) for i in range(6))
    hits = 0
    for a, b, ps in product(C0, C1, list(combinations_with_replacement(sorted(PL), 4))):
        if all(a[i][j] + b[i][j] + sum(p[i][j] for p in ps) == target[i][j] for i in range(6) for j in range(6)):
            hits += 1
    require(len(C0) > 0 and len(C1) > 0 and len(PL) > 0 and hits == 0, '844: h = 4 has a solution')
    print('[8 4 4] h = 4, N(A3^8): distinct pair-Grams C0 %d, C1 %d, plain %d; choices summing to 4 G0: %d'
          % (len(C0), len(C1), len(PL), hits))


if __name__ == '__main__':
    run()
    print('part4 PASSED')
