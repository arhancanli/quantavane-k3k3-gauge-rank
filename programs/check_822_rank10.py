"""Parts 6 to 10: [8 2 2] has root rank >= 11, so m([8 2 2]) is 11 or 12.

T_0 = data/t0_822.txt, its 12 roots form two orthogonal A2 (A2 'a' contains t_1, A2 'b' contains t_3), s_h from
data/sh_822.txt, B_h = 4h + 20. A root system of W of rank R inside a Niemeier lattice N needs
        sum over the components C of N of (positive roots of W in C - lb_C) >= B_h / 2 = 2h + 10,
where lb_C is a lower bound for the pair-excess of the roots of C outside W and outside Phi(T_0). At rank <= 10 the
pair-excess of a single component is at most 5h - (2h + 10) = 3h - 10 (every irreducible subsystem has Coxeter number
<= h, so W has at most 5h positive roots), so a table that lists every W-pattern with excess <= 3h - 10 is complete.

part6   exact g(0..5) = 0 0 0 2 7 14 (no 7 points) and gD(0..4) = 0 0 0 2 6 (no 5 coordinates) at all 17 h; for every
        subset L of simple roots of E6, E7, E8 the best bound from a W(E_n)-conjugate of a standard Levi subsystem of type
        A6, D5 (impossible), A5, A4, D4, A3 disjoint from Phi_L; compared line by line with data/hold_822.txt.
part7   holder tables of the A_n components (points X_a in Z^6, every orientation of each A2), compared with the file.
part8   holder tables of the D_n components (coordinates X_a in (1/2)Z^6), compared with the file.
part9   holder tables of E6 and E7 holding one A2 (search over the images of the simple roots); W(E_n) is transitive on
        the A2 subsystems; the centralisers of one and of two orthogonal A2 in E6, E7, E8 (2A2, A5, E6; A2, A2, 2A2).
part10  the enumeration over the 22 Niemeier lattices, every placement of the two A2 of T_0, every W-pattern: 0 survivors
        at ranks 1..10. Controls: rank 12 in N(A2^12) keeps 4A1+4A2 with slack 0 (the lattice of part1);
        rank 11 in N(A7^2 D5^2) keeps the two combinations W = A7+A4 and A6+A5 with slack 0.
A holder key that is not in the file (for example D7 or E7 holding 'a', every E8) uses the centraliser bound.

usage: python3 check_822_rank10.py part6|part7|part8|part9|part10      (python3 check_all.py runs them all)
       python3 check_822_rank10.py write header|A|D|E|L   recomputes one block of data/hold_822.txt and prints it
Copyright (c) 2026 Arhan Canli (Quantavane). MIT licence.
"""
import math
import os
import sys
from fractions import Fraction as Fr
from functools import lru_cache
from itertools import product
from lattice import (require, read_t0, read_sh, dual_short, t0_roots, sform, NIEMEIER, DATA, E_EDGES,
                     _tree_type)
from check_lower import check_sh

H_ALL = [3, 4, 5, 6, 7, 8, 9, 10, 12, 13, 14, 16, 18, 22, 25, 30, 46]
G_EXP = [0, 0, 0, 2, 7, 14]
GD_EXP = [0, 0, 0, 2, 6]
INF = 10 ** 9
RMAX = 10
HOLD = os.path.join(DATA, 'hold_822.txt')
KEYS = {'A': [(6, 'A', 5, 'a'), (6, 'A', 5, 'b'), (7, 'A', 6, 'a'), (7, 'A', 6, 'b'), (8, 'A', 7, 'a'), (8, 'A', 7, 'b'),
              (10, 'A', 9, 'a'), (10, 'A', 9, 'b'), (10, 'A', 9, 'ab'), (12, 'A', 11, 'a'), (12, 'A', 11, 'b')],
        'D': [(6, 'D', 4, 'a'), (6, 'D', 4, 'b'), (8, 'D', 5, 'a'), (8, 'D', 5, 'b'), (10, 'D', 6, 'a'), (10, 'D', 6, 'b'),
              (12, 'D', 7, 'b'), (14, 'D', 8, 'a'), (14, 'D', 8, 'b'), (18, 'D', 10, 'a'), (18, 'D', 10, 'b')],
        'E': [(12, 'E', 6, 'a'), (12, 'E', 6, 'b'), (18, 'E', 7, 'b')]}
BASE = 256                       # integer code of a vector of Z^6 with entries of absolute value < 128


def enc(v):
    return sum(x * BASE ** k for k, x in enumerate(v))


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def sub(a, b):
    return tuple(x - y for x, y in zip(a, b))


def addv(a, b):
    return tuple(x + y for x, y in zip(a, b))


def neg(a):
    return tuple(-x for x in a)


def cap_of(h):
    return 3 * h - 10


# ---------------------------------------------------------------- setup

class Ctx:
    pass


def setup():
    c = Ctx()
    G0 = read_t0('t0_822.txt')['G0']
    short, inv = dual_short(G0)
    roots = t0_roots(G0, inv, short)
    Dp = [m for m, nm in short if nm < 2]
    sh = read_sh('sh_822.txt')
    require(len(roots) == 12 and len(Dp) == 370, '822 rank 10: T_0 has %d roots, |D\'| = %d' % (len(roots), len(Dp)))
    check_sh('822', G0, roots, Dp, sh)

    def ip(b, d):
        return sum(b[i] * G0[i][j] * d[j] for i in range(6) for j in range(6))
    e1, e3 = (1, 0, 0, 0, 0, 0), (0, 0, 1, 0, 0, 0)
    ca = [b for b in roots if ip(b, e1) != 0]
    cb = [b for b in roots if ip(b, e3) != 0]
    require(len(ca) == 6 and len(cb) == 6 and not set(ca) & set(cb) and all(ip(x, y) == 0 for x in ca for y in cb),
            '822 rank 10: the roots of T_0 are not two orthogonal A2')
    c.G0, c.roots, c.Dp, c.sh, c.ip = G0, roots, Dp, sh, ip
    c.comp = {'a': ca, 'b': cb}
    c.mt = {b: tuple(sum(G0[i][j] * b[j] for j in range(6)) for i in range(6)) for b in roots}
    c.pairs = {k: [(x, y) for x in c.comp[k] for y in c.comp[k] if ip(x, y) == -1] for k in 'ab'}
    require(all(len(c.pairs[k]) == 12 for k in 'ab'), '822 rank 10: ordered simple pairs')
    c.P = [m for m in Dp if all(dot(b, m) == 0 for b in roots)]
    require(len(c.P) == 16, '822 rank 10: |P| = %d' % len(c.P))
    return c


def excess(c, h):
    """Excess s_h(m) - 1 on D', scaled by a common denominator den to integers."""
    ex = {m: sform(c.sh[h][1], m) - 1 for m in c.Dp}
    require(all(e >= 0 for e in ex.values()), '822: s_h < 1 on D\' at h = %d' % h)
    den = 1
    for e in ex.values():
        den = den * e.denominator // math.gcd(den, e.denominator)
    return {m: int(e * den) for m, e in ex.items()}, den


# ---------------------------------------------------------------- part 6: g, gD and the E tables

def plain_bounds(c, h):
    ex, den = excess(c, h)
    require(all(ex[m] % den == 0 for m in c.P), '822: excess not integral on P at h = %d' % h)
    W = {m: ex[m] // den for m in c.P}
    Ps = set(c.P)
    pts = sorted(c.P)
    best = {}

    def rec(cl, start, wt):                     # 0 and the points cl, all differences in P
        best[len(cl)] = min(best.get(len(cl), INF), wt)
        for i in range(start, len(pts)):
            p = pts[i]
            if all(sub(p, q) in Ps for q in cl):
                rec(cl + [p], i + 1, wt + W[p] + sum(W[sub(p, q)] for q in cl))
    rec([], 0, 0)
    g = [best[k] for k in range(max(best) + 1)]
    Y = {addv(u, v) for u in c.P for v in c.P} | {(0,) * 6}       # 2 X_a = (X_a - X_b) + (X_a + X_b)
    Yr = sorted(y for y in Y if y >= neg(y))                         # one of y, -y
    half = {addv(m, m): m for m in c.P}

    def adj(y, z):
        if y == (0,) * 6 or z == (0,) * 6:
            return addv(y, z) in half
        return sub(y, z) in half and addv(y, z) in half

    def pw(y, z):
        if y == (0,) * 6 or z == (0,) * 6:
            return 2 * W[half[addv(y, z)]]
        return W[half[sub(y, z)]] + W[half[addv(y, z)]]
    bestD = {}

    def recD(cl, start, wt):
        bestD[len(cl)] = min(bestD.get(len(cl), INF), wt)
        for i in range(start, len(Yr)):
            y = Yr[i]
            if all(adj(y, z) for z in cl):
                recD(cl + [y], i + 1, wt + sum(pw(y, z) for z in cl))
    recD([], 0, 0)
    gD = [bestD[k] for k in range(max(bestD) + 1)]
    return g, gD


def all_plain_bounds(c):
    for h in H_ALL:
        g, gD = plain_bounds(c, h)
        require(g == G_EXP, '822: g at h = %d is %s' % (h, g))
        require(gD == GD_EXP, '822: gD at h = %d is %s' % (h, gD))
    return G_EXP, GD_EXP


def cartan(t, n):
    C = [[2 * (i == j) for j in range(n)] for i in range(n)]
    if t == 'A':
        edges = [(i, i + 1) for i in range(n - 1)]
    elif t == 'D':
        edges = [(i, i + 1) for i in range(n - 2)] + [(n - 3, n - 1)]
    else:
        edges = [(x - 1, y - 1) for x, y in E_EDGES[n]]
    for i, j in edges:
        C[i][j] = C[j][i] = -1
    return C


@lru_cache(maxsize=None)
def root_system(t, n):
    """Positive roots (coefficient tuples over the simple roots) and the form, from the Cartan matrix."""
    C = cartan(t, n)
    sim = [tuple(int(i == j) for j in range(n)) for i in range(n)]

    def ipC(x, y):
        return sum(x[i] * C[i][j] * y[j] for i in range(n) if x[i] for j in range(n) if y[j])
    pos, fr = set(sim), list(sim)
    while fr:
        nf = []
        for r in fr:
            for i in range(n):
                if r != sim[i] and ipC(r, sim[i]) == -1:
                    s = addv(r, sim[i])
                    if s not in pos:
                        pos.add(s)
                        nf.append(s)
        fr = nf
    pos = sorted(pos)
    require(len(pos) == {'A': n * (n + 1) // 2, 'D': n * (n - 1), 'E': {6: 36, 7: 63, 8: 120}.get(n)}[t],
            'root system %s%d' % (t, n))
    return C, sim, pos, ipC


def e_tables(n, g, gD):
    """For every subset L of simple roots of E_n: the largest lower bound for a plain E_n with W-part Phi_L given by a
    W-conjugate of a standard Levi subsystem X disjoint from Phi_L (its roots are plain: A_k gives k+1 points with all
    differences in P, so >= g(k); D_k gives >= gD(k)); INF if X = A6 or D5 (no 7 points, no 5 coordinates)."""
    C, sim, pos, ipC = root_system('E', n)
    R = pos + [neg(r) for r in pos]
    idx = {r: i for i, r in enumerate(R)}
    perm = []
    for i in range(n):
        perm.append([idx[tuple(r[q] - ipC(r, sim[i]) * sim[i][q] for q in range(n))] for r in R])

    def mask(rs):
        return sum(1 << idx[r] for r in rs)

    def act(m, p):
        out = 0
        while m:
            low = m & -m
            out |= 1 << p[low.bit_length() - 1]
            m ^= low
        return out

    def phi(nodes):
        return [r for r in R if all(r[i] == 0 for i in range(n) if i not in nodes)]
    value = {('A', 6): INF, ('D', 5): INF, ('A', 5): g[5], ('A', 4): g[4], ('D', 4): gD[4], ('A', 3): g[3]}
    tests = {}
    for M in range(1, 1 << n):
        nodes = {i for i in range(n) if M >> i & 1}
        ty = _tree_type({i + 1 for i in nodes}, E_EDGES[n])
        if not connected(nodes, C) or ty not in value or (n == 8 and ty in (('D', 4), ('A', 3))):
            continue
        m0 = mask(phi(nodes))
        orbits = tests.setdefault(ty, [])
        if any(m0 in o for o in orbits):
            continue
        orb, fr = {m0}, [m0]
        while fr:
            nf = []
            for m in fr:
                for p in perm:
                    m2 = act(m, p)
                    if m2 not in orb:
                        orb.add(m2)
                        nf.append(m2)
            fr = nf
        orbits.append(orb)
    order = sorted(tests, key=lambda ty: -value[ty])
    table = {}
    for L in range(1 << n):
        mL = mask(phi({i for i in range(n) if L >> i & 1}))
        lb = 0
        for ty in order:
            if value[ty] <= lb:
                break
            if any(not (m & mL) for orb in tests[ty] for m in orb):
                lb = value[ty]
                break
        table[L] = lb
    sizes = {ty: [len(o) for o in tests[ty]] for ty in tests}
    return table, sizes


def connected(nodes, C):
    if not nodes:
        return False
    seen, st = set(), [min(nodes)]
    while st:
        v = st.pop()
        if v in seen:
            continue
        seen.add(v)
        st += [w for w in nodes if C[v][w] == -1 and w not in seen]
    return seen == nodes


def e_pattern(n, L):
    C, sim, pos, ipC = root_system('E', n)
    nodes = [i for i in range(n) if L >> i & 1]
    return len(nodes), sum(1 for r in pos if all(r[i] == 0 for i in range(n) if i not in nodes))


# ---------------------------------------------------------------- parts 7, 8: A_n and D_n holders (point model)

def holder_ad(c, t, n, role, h):
    """Least excess of the whole component for every W-pattern (rank <= RMAX, excess <= 3h - 10).
    A_n: points X_0..X_n (X_0 = 0), m(e_a - e_b) = X_a - X_b.  D_n: X_a in (1/2)Z^6, m(+-e_a +- e_b) = +-X_a +- X_b.
    The held A2 number jj occupies e_{3jj} - e_{3jj+1}, e_{3jj+1} - e_{3jj+2}, with every ordered simple pair (x, y).
    Identity: b_w . m(alpha) = <alpha, phi(w)> for the held roots w, = 0 for the roots of a non-held A2. Every other
    root has m in D' or m = 0 (a root of W). Coordinates are doubled: Y_a = 2 X_a."""
    ex, den = excess(c, h)
    cap = cap_of(h) * den
    EX2 = {enc(addv(m, m)): ex[m] for m in c.Dp}
    P2 = {enc(addv(m, m)) for m in c.P}
    held = ['a', 'b'] if role == 'ab' else [role]
    other = [k for k in 'ab' if k not in held]
    NC = n + 1 if t == 'A' else n
    nfix = 3 * len(held)
    nfree = NC - nfix
    require(nfree >= 0, 'holder %s%d cannot hold %s' % (t, n, role))
    best = {}

    def coef(phiv, a):                       # coefficient of e_a in a model vector
        return phiv.get(a, 0)

    for orient in product(*[c.pairs[k] for k in held]):
        cons_vec = []                        # (b, model vector phi(b)) for the simple held roots, phi = 0 for others
        for jj, k in enumerate(held):
            x, y = orient[jj]
            cons_vec.append((x, {3 * jj: 1, 3 * jj + 1: -1}))
            cons_vec.append((y, {3 * jj + 1: 1, 3 * jj + 2: -1}))
        for k in other:
            x, y = c.pairs[k][0]
            cons_vec += [(x, {}), (y, {})]

        def target(a):                       # required values b . Y_a (doubled)
            if t == 'A':
                return [2 * (coef(pv, a) - coef(pv, 0)) for b, pv in cons_vec]
            return [2 * coef(pv, a) for b, pv in cons_vec]

        def ok_point(Yv, a):
            return all(dot(b, Yv) == v for (b, pv), v in zip(cons_vec, target(a)))
        mx = [addv(c.mt[orient[jj][0]], c.mt[orient[jj][0]]) for jj in range(len(held))]
        my = [addv(c.mt[orient[jj][1]], c.mt[orient[jj][1]]) for jj in range(len(held))]
        # base of each held A2: A: X_0 = 0 and X_3 - X_0 in D'; D: 2 X_0 = m(e_0 - e_1) + m(e_0 + e_1) = m_x + D'
        if t == 'A':
            base0 = [(0,) * 6]
        else:
            base0 = [addv(c.mt[orient[0][0]], d) for d in c.Dp]
        base0 = [Yv for Yv in base0 if ok_point(Yv, 0)]
        for Y0 in base0:
            bases = [[Y0]]
            if len(held) == 2:
                bases.append([Yv for Yv in (addv(Y0, addv(d, d)) for d in c.Dp) if ok_point(Yv, 3)])
            for bs in product(*bases):
                Yf = []
                for jj in range(len(held)):
                    y0 = bs[jj]
                    y1 = sub(y0, mx[jj])
                    y2 = sub(y1, my[jj])
                    Yf += [y0, y1, y2]
                if not all(ok_point(Yf[a], a) for a in range(nfix)):
                    continue
                placed = set()
                for jj in range(len(held)):
                    placed |= {(3 * jj, 3 * jj + 1, '-'), (3 * jj + 1, 3 * jj + 2, '-'), (3 * jj, 3 * jj + 2, '-')}
                fexc, good = 0, True
                for a in range(nfix):
                    for b in range(a + 1, nfix):
                        for sg in ('-', '+') if t == 'D' else ('-',):
                            if (a, b, sg) in placed:
                                continue
                            v = enc(sub(Yf[a], Yf[b]) if sg == '-' else addv(Yf[a], Yf[b]))
                            if v not in EX2:             # roots meeting a held A2 are not in W
                                good = False
                                break
                            fexc += EX2[v]
                        if not good:
                            break
                    if not good:
                        break
                if not good or fexc > cap:
                    continue
                if nfree == 0:
                    if fexc < best.get((0, 0), INF * den):
                        best[(0, 0)] = fexc
                    continue
                fixE = [enc(y) for y in Yf]
                if t == 'A':
                    cand = [addv(d, d) for d in c.Dp]
                else:
                    cand = [addv(Yf[0], addv(d, d)) for d in c.Dp]
                F = []
                for Yv in cand:
                    if not ok_point(Yv, nfix):
                        continue
                    e, ye = 0, enc(Yv)
                    for fe in fixE:
                        for v in ((ye - fe,) if t == 'A' else (ye - fe, ye + fe)):
                            if v not in EX2:
                                e = None
                                break
                            e += EX2[v]
                        if e is None:
                            break
                    if e is not None:
                        F.append((ye, e))
                if t == 'D':                              # flipping the sign of one free coordinate is an automorphism
                    seen, F2 = set(), []
                    for ye, e in sorted(F):
                        if -ye not in seen:
                            seen.add(ye)
                            F2.append((ye, e))
                    F = F2
                free_patterns(t, F, nfree, fexc, cap, EX2, P2, best)
    return {k: Fr(v, den) for k, v in best.items()}


def free_patterns(t, F, nfree, fexc, cap, EX2, P2, best):
    L = len(F)
    pe = {}
    nb = [0] * L
    for i in range(L):
        for j in range(i + 1, L):
            yi, yj = F[i][0], F[j][0]
            if t == 'A':
                w = EX2[yi - yj] if yi - yj in P2 else None
            elif yi == 0 or yj == 0:
                w = 2 * EX2[yi + yj] if yi + yj in P2 else None
            else:
                w = EX2[yi - yj] + EX2[yi + yj] if (yi - yj in P2 and yi + yj in P2) else None
            if w is not None:
                pe[(i, j)] = w
                nb[i] |= 1 << j
                nb[j] |= 1 << i
    selfx = [0 if (t == 'A' or F[i][0] == 0) else (EX2[2 * F[i][0]] if 2 * F[i][0] in P2 else None) for i in range(L)]

    def comps(f, k):
        if k == 1:
            yield (f,)
            return
        for first in range(1, f - k + 2):
            for rest in comps(f - first, k - 1):
                yield (first,) + rest

    def evaluate(cl):
        k = len(cl)
        base = fexc
        for mu in comps(nfree, k):
            rank = pr = 0
            exc = base
            good = True
            for i, u in zip(cl, mu):
                exc += u * F[i][1]
                if t == 'D' and F[i][0] == 0:
                    rank += u if u >= 2 else 0
                    pr += u * (u - 1)
                else:
                    rank += u - 1
                    pr += u * (u - 1) // 2
                    if u >= 2:
                        if selfx[i] is None:
                            good = False
                            break
                        exc += u * (u - 1) // 2 * selfx[i]
            if not good or rank > RMAX:
                continue
            for p in range(k):
                for q in range(p + 1, k):
                    exc += mu[p] * mu[q] * pe[(cl[p], cl[q])]
            if exc <= cap and exc < best.get((rank, pr), cap + 1):
                best[(rank, pr)] = exc

    def rec(cl, cand):
        if cl and len(cl) <= nfree:
            evaluate(cl)
        if len(cl) >= nfree:
            return
        while cand:
            low = cand & -cand
            i = low.bit_length() - 1
            cand ^= low
            rec(cl + [i], cand & nb[i])
    rec([], (1 << L) - 1)


# ---------------------------------------------------------------- part 9: E holders (images of the simple roots)

def rank_q(vecs):
    rows = [[Fr(x) for x in v] for v in vecs]
    r = 0
    ncol = len(rows[0]) if rows else 0
    for col in range(ncol):
        piv = next((i for i in range(r, len(rows)) if rows[i][col] != 0), None)
        if piv is None:
            continue
        rows[r], rows[piv] = rows[piv], rows[r]
        for i in range(len(rows)):
            if i != r and rows[i][col] != 0:
                f = rows[i][col] / rows[r][col]
                rows[i] = [a - f * b for a, b in zip(rows[i], rows[r])]
        r += 1
    return r


def a2_orbit_check(n):
    """W(E_n) is transitive on the A2 subsystems (orbit of the A2 on simple roots 1, 3 = all A2 subsystems)."""
    C, sim, pos, ipC = root_system('E', n)
    R = pos + [neg(r) for r in pos]

    def a2(x, y):
        return frozenset([x, y, addv(x, y), neg(x), neg(y), neg(addv(x, y))])
    allA2 = {a2(x, y) for x in R for y in R if ipC(x, y) == -1}

    def refl(v, i):
        return tuple(v[q] - ipC(v, sim[i]) * sim[i][q] for q in range(n))
    st = a2(sim[0], sim[2])
    orb, fr = {st}, [st]
    while fr:
        nf = []
        for A in fr:
            for i in range(n):
                B = frozenset(refl(v, i) for v in A)
                if B not in orb:
                    orb.add(B)
                    nf.append(B)
        fr = nf
    return len(orb), len(allA2), orb == allA2


def centralisers(n):
    """Types of the roots orthogonal to the A2 on simple roots 1, 3, and to every second orthogonal A2."""
    C, sim, pos, ipC = root_system('E', n)
    R = pos + [neg(r) for r in pos]

    def perp(rs, S):
        return [r for r in rs if all(ipC(r, s) == 0 for s in S)]

    def typ(rs):
        if not rs:
            return ()
        comps, left = [], set(rs)
        while left:
            st = [left.pop()]
            cm = set(st)
            while st:
                x = st.pop()
                for y in list(left):
                    if ipC(x, y) != 0:
                        left.discard(y)
                        cm.add(y)
                        st.append(y)
            k = rank_q([list(r) for r in cm])
            nr = len(cm)
            comps.append({k * (k + 1): 'A', 2 * k * (k - 1): 'D'}.get(nr, 'E') + str(k) if nr != k * (k + 1) or k != 3
                         else 'A3')
        return tuple(sorted(comps))
    Z1 = perp(R, [sim[0], sim[2]])
    second = {typ(perp(Z1, [x, y])) for x in Z1 for y in Z1 if ipC(x, y) == -1}
    return typ(Z1), second


def holder_e(c, n, role, h):
    ex, den = excess(c, h)
    cap = cap_of(h) * den
    EXE = {enc(m): ex[m] for m in c.Dp}
    C, sim, pos, ipC = root_system('E', n)
    a0, a1 = 0, 2                                            # simple roots 1 and 3 (Bourbaki), adjacent
    other = [k for k in 'ab' if k != role]
    cands_all = list(c.Dp) + [(0,) * 6] + [c.mt[b] for b in c.roots]
    order = [a0, a1]
    while len(order) < n:
        order.append(next(j for j in range(n) if j not in order and any(C[i][j] == -1 for i in order)))
    lev = []
    for d in range(n):
        ss = set(order[:d + 1])
        lev.append([r for r in pos if r[order[d]] > 0 and all(r[i] == 0 for i in range(n) if i not in ss)])
    best = {}
    rank_cache = {}
    for (x, y) in c.pairs[role]:
        need = {sim[a0]: enc(c.mt[x]), sim[a1]: enc(c.mt[y]), addv(sim[a0], sim[a1]): enc(c.mt[x]) + enc(c.mt[y])}
        ox, oy = c.pairs[other[0]][0]
        cons = []
        for i in range(n):
            tv = [(x, C[i][a0]), (y, C[i][a1]), (ox, 0), (oy, 0)]
            cons.append([enc(m) for m in cands_all if all(dot(b, m) == v for b, v in tv)])
        img = [0] * n

        def rec(d, exc, wroots):
            if d == n:
                key = tuple(wroots)
                if key not in rank_cache:
                    rank_cache[key] = rank_q([list(r) for r in wroots]) if wroots else 0
                k2 = (rank_cache[key], len(wroots))
                if k2[0] <= RMAX and exc < best.get(k2, cap + 1):
                    best[k2] = exc
                return
            j = order[d]
            pre = []
            for r in lev[d]:
                base = sum(r[i] * img[i] for i in range(n) if i != j and r[i])
                pre.append((r, base, r[j]))
            for cj in cons[j]:
                e = exc
                wr = wroots
                good = True
                for r, base, cf in pre:
                    v = base + cf * cj
                    if r in need:
                        if v != need[r]:
                            good = False
                            break
                    elif v == 0:
                        wr = wr + [r]
                    else:
                        a = EXE.get(v)
                        if a is None:
                            good = False
                            break
                        e += a
                        if e > cap:
                            good = False
                            break
                if good:
                    img[j] = cj
                    rec(d + 1, e, wr)
            img[j] = 0
        rec(0, 0, [])
    return {k: Fr(v, den) for k, v in best.items()}


# ---------------------------------------------------------------- the data file

def read_hold():
    tabs, keys, etab = {}, set(), {}
    for line in open(HOLD):
        w = line.split()
        if not w or w[0].startswith('#'):
            continue
        if w[0] == 'K':
            keys.add((int(w[1]), w[2], int(w[3]), w[4]))
            tabs.setdefault((int(w[1]), w[2], int(w[3]), w[4]), {})
        elif w[0] == 'T':
            tabs.setdefault((int(w[1]), w[2], int(w[3]), w[4]), {})[(int(w[5]), int(w[6]))] = Fr(w[7])
        elif w[0] == 'E':
            etab.setdefault(int(w[1]), {})[int(w[2])] = INF if w[3] == 'none' else int(w[3])
    require(set(tabs) == keys, 'hold_822.txt: table lines without a K line')
    return tabs, etab


def compare(name, got, filetab):
    require(got == filetab, 'hold_822.txt: %s differs from the recomputed table: file %s, computed %s'
            % (name, sorted(filetab.items()), sorted(got.items())))


def fmt_key(k):
    return '%s%d %s (h = %d)' % (k[1], k[2], k[3], k[0])


def tab_string(tab):
    return ' '.join('%d/%d:%s' % (r, pr, e) for (r, pr), e in sorted(tab.items()))


def part6():
    c = setup()
    g, gD = all_plain_bounds(c)
    print('[8 2 2] certificates Y_h: s_h >= 1 on D\' and B_h = 4h + 20 at all 17 h; |P| = 16, excess integral on P')
    print('[8 2 2] at all 17 h: g(0..5) = %s, no 7 points; gD(0..4) = %s, no 5 coordinates'
          % (' '.join(map(str, g)), ' '.join(map(str, gD))))
    tabs, etab = read_hold()
    for n in (6, 7, 8):
        t, sizes = e_tables(n, g, gD)
        compare('E%d table' % n, t, etab.get(n, {}))
        imp = sum(1 for v in t.values() if v >= INF)
        print('[8 2 2] E%d: orbit sizes %s; of %d subsets L, %d impossible, the others lb in %s'
              % (n, ', '.join('%s%d %s' % (ty[0], ty[1], '+'.join(map(str, s))) for ty, s in sorted(sizes.items())),
                 1 << n, imp, sorted({v for v in t.values() if v < INF})))


def part_holders(letter):
    c = setup()
    tabs, etab = read_hold()
    filekeys = sorted(k for k in tabs if k[1] == letter)
    require(filekeys == sorted(KEYS[letter]), 'hold_822.txt: %s keys %s' % (letter, filekeys))
    if letter == 'E':
        for n in (6, 7, 8):
            no, na, ok = a2_orbit_check(n)
            require(ok, 'E%d: W not transitive on A2 subsystems' % n)
            z1, z2 = centralisers(n)
            exp = {6: (('A2', 'A2'), {('A2',)}), 7: (('A5',), {('A2',)}), 8: (('E6',), {('A2', 'A2')})}[n]
            require((z1, z2) == exp, 'E%d centralisers %s %s' % (n, z1, z2))
            print('E%d: W is transitive on the %d A2 subsystems; centraliser of an A2: %s; of two orthogonal A2: %s'
                  % (n, na, '+'.join(z1), ', '.join('+'.join(z) for z in z2)))
    for k in KEYS[letter]:
        h, t, n, role = k
        got = holder_e(c, n, role, h) if t == 'E' else holder_ad(c, t, n, role, h)
        compare(fmt_key(k), got, tabs[k])
        print('  %-14s cap %3d: %s' % (fmt_key(k), cap_of(h), tab_string(got) or '(no pattern)'))


# ---------------------------------------------------------------- part 10: the enumeration

def partitions(n, mx=None):
    mx = n if mx is None else mx
    if n == 0:
        yield ()
        return
    for k in range(min(n, mx), 0, -1):
        for r in partitions(n - k, k):
            yield (k,) + r


class Opts:
    """Options (rank, positive roots of W, lower bound) of a component; INF bounds are dropped (impossible)."""

    def __init__(self, g, gD, etab, tabs, R):
        self.g, self.gD, self.etab, self.tabs, self.R = g, gD, etab, tabs, R
        self.epat = {n: {L: e_pattern(n, L) for L in etab[n]} for n in etab}

    def G(self, j):
        return 0 if j < 0 else self.g[j] if j < len(self.g) else INF

    def GD(self, k):
        return self.gD[k] if k < len(self.gD) else INF

    def optA(self, k):
        q = k + 1
        if q <= 0:
            return [(0, 0, 0)]
        out = set()
        for lam in partitions(q):
            r, lb = q - len(lam), self.G(len(lam) - 1)
            if r <= self.R and lb < INF:
                out.add((r, sum(x * (x - 1) // 2 for x in lam), lb))
        return sorted(out)

    def optD(self, k):
        out = set()
        for z in range(k + 1):
            for mu in partitions(k - z):
                r = sum(x - 1 for x in mu) + (z if z >= 2 else 0)
                if r > self.R:
                    continue
                pr = sum(x * (x - 1) // 2 for x in mu) + z * (z - 1)
                cl = len(mu) + (1 if z else 0)
                pm = (1 if z else 0) + sum(2 if x >= 2 else 1 for x in mu)
                lb = max(self.GD(cl), self.G(pm - 1)) if pm else 0
                if lb < INF:
                    out.add((r, pr, lb))
        return sorted(out)

    def optE(self, n):
        out = set()
        for L, lb in self.etab[n].items():
            r, pr = self.epat[n][L]
            if r <= self.R and lb < INF:
                out.add((r, pr, lb))
        return sorted(out)

    def prod(self, lists):
        res = [(0, 0, 0)]
        for o in lists:
            res = sorted({(a[0] + b[0], a[1] + b[1], a[2] + b[2]) for a in res for b in o if a[0] + b[0] <= self.R})
        return res

    def plain(self, comp):
        t, n = comp
        return {'A': self.optA, 'D': self.optD, 'E': self.optE}[t](n)

    def holder(self, comp, role, h):
        t, n = comp
        key = (h, t, n, role)
        if key in self.tabs:
            return sorted((r, pr, e) for (r, pr), e in self.tabs[key].items() if r <= self.R)
        if t == 'A':
            return self.optA(n - (6 if role == 'ab' else 3))
        if t == 'D':
            return self.optD(n - (6 if role == 'ab' else 3))
        Z = {6: ([('A', 2), ('A', 2)], [('A', 2)]), 7: ([('A', 5)], [('A', 2)]), 8: ([('E', 6)], [('A', 2), ('A', 2)])}
        return self.prod([self.plain(z) for z in Z[n][1 if role == 'ab' else 0]])


def can_hold(comp, role):
    t, n = comp
    if role == 'ab':
        return t == 'E' or (t == 'A' and n >= 5) or (t == 'D' and n >= 6)
    return t == 'E' or (t == 'A' and n >= 2) or (t == 'D' and n >= 3)


def enumerate_rank(g, gD, etab, tabs, R, only=None):
    O_ = Opts(g, gD, etab, tabs, R)
    surv = []
    for name, h, comps in NIEMEIER:
        if only and name not in only:
            continue
        need = 2 * h + 10
        seen = set()
        for i0 in range(len(comps)):
            for i1 in range(len(comps)):
                roles = ['p'] * len(comps)
                if i0 == i1:
                    roles[i0] = 'ab'
                else:
                    roles[i0], roles[i1] = 'a', 'b'
                if not all(r == 'p' or can_hold(cp, r) for cp, r in zip(comps, roles)):
                    continue
                key = tuple(sorted(zip(comps, roles)))
                if key in seen:
                    continue
                seen.add(key)
                O = [O_.plain(cp) if r == 'p' else O_.holder(cp, r, h) for cp, r in key]
                m = len(O)
                best = [[-INF] * (R + 1) for _ in range(m + 1)]
                best[m][0] = 0
                for i in range(m - 1, -1, -1):
                    for r in range(R + 1):
                        best[i][r] = max([o[1] - o[2] + best[i + 1][r - o[0]] for o in O[i] if o[0] <= r] + [-INF])
                found = set()

                def dfs(i, r, gain, ch):
                    if i == m:
                        if r == 0 and gain >= need:
                            found.add((tuple(sorted(ch)), gain - need))
                        return
                    for o in O[i]:
                        if o[0] <= r and gain + o[1] - o[2] + best[i + 1][r - o[0]] >= need:
                            dfs(i + 1, r - o[0], gain + o[1] - o[2], ch + [(key[i][0], key[i][1], o)])
                if best[0][R] >= need:
                    dfs(0, R, 0, [])
                surv += [(h, name, ch, sl) for ch, sl in found]
    return surv


def part10():
    c = setup()
    g, gD = all_plain_bounds(c)
    tabs, etab = read_hold()
    counts = [len(enumerate_rank(g, gD, etab, tabs, R)) for R in range(1, RMAX + 1)]
    require(counts == [0] * RMAX, '822 enumeration: survivors by rank 1..10: %s' % counts)
    print('[8 2 2] enumeration, 22 Niemeier lattices, every placement of the two A2 and every W-pattern, %d exact holder'
          ' tables: survivors by rank 1..10: %s' % (len(tabs), ' '.join(map(str, counts))))
    s12 = enumerate_rank(g, gD, etab, tabs, 12, only=['A2^12'])
    target = sorted([(2, 3, 0)] * 4 + [(1, 1, 0)] * 4 + [(0, 0, 0)] * 2)
    hit = [s for s in s12 if s[3] == 0 and sorted(o for cp, r, o in s[2] if r == 'p') == target]
    require(len(hit) == 1, '822 control: 4A1+4A2 not found at rank 12')
    print('[8 2 2] control, rank 12 in N(A2^12): %d choices survive, among them W = 4A1+4A2 with slack 0' % len(s12))
    s11 = enumerate_rank(g, gD, etab, tabs, 11, only=['A7^2 D5^2'])
    d5 = [s for s in s11 if s[3] == 0 and sorted((cp, r) for cp, r, o in s[2] if r != 'p') == [(('D', 5), 'a'), (('D', 5), 'b')]]
    ty = sorted(tuple(sorted(o[:2] for cp, r, o in s[2] if r == 'p')) for s in d5)
    require(ty == [((4, 10), (7, 28)), ((5, 15), (6, 21))] and all(
        o == (0, 0, 5) for s in d5 for cp, r, o in s[2] if r != 'p'), '822 control: rank 11 in N(A7^2 D5^2): %s' % ty)
    print('[8 2 2] control, rank 11 in N(A7^2 D5^2): %d choices survive; with the two D5 as holders exactly W = A7+A4 and'
          ' A6+A5, slack 0, each D5 with excess 5' % len(s11))


def write_lines(sel):
    """Recompute one block of data/hold_822.txt and print it: sel = header, A, D, E (holder tables) or L (E tables)."""
    if sel == 'header':
        print('# hold_822.txt: exact tables for [8 2 2] (check_822_rank10.py). K h type n role = a complete holder table:')
        print('# every W-pattern (rank r <= 10, positive roots pr) with least excess e <= 3h - 10 is listed as T h type n role r pr e;')
        print('# a pattern that is not listed has excess > 3h - 10 or does not occur. E n L lb: a plain E_n with W-part Phi_L')
        print('# (L = bit mask of the simple roots, Bourbaki order, bit i-1 for root i) has pair-excess >= lb; none = impossible.')
        return
    c = setup()
    if sel == 'L':
        g, gD = all_plain_bounds(c)
        for n in (6, 7, 8):
            t, sizes = e_tables(n, g, gD)
            for L, v in sorted(t.items()):
                print('E %d %d %s' % (n, L, 'none' if v >= INF else v))
        return
    for k in KEYS[sel]:
        h, t, n, role = k
        got = holder_e(c, n, role, h) if t == 'E' else holder_ad(c, t, n, role, h)
        print('K %d %s %d %s' % k)
        for (r, pr), e in sorted(got.items()):
            print('T %d %s %d %s %d %d %s' % (k + (r, pr, e)))
        sys.stdout.flush()


PARTS = {'part6': part6, 'part7': lambda: part_holders('A'), 'part8': lambda: part_holders('D'),
         'part9': lambda: part_holders('E'), 'part10': part10}

if __name__ == '__main__':
    arg = sys.argv[1] if len(sys.argv) > 1 else ''
    if arg == 'write':
        write_lines(sys.argv[2])
    elif arg in PARTS:
        PARTS[arg]()
        print(arg, 'PASSED')
    else:
        print(__doc__)
