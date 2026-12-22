"""Exact lattice routines for the checks of "The smallest gauge algebra rank on five attractive K3 surfaces".

Python 3 standard library only. Every test uses integers and fractions; floating point is used only to choose
search ranges, which are then widened by one on each side and filtered exactly.
Copyright (c) 2026 Arhan Canli (Quantavane). MIT licence (LICENSE-CODE).
"""
from fractions import Fraction as Fr
import math
import os

DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data')


class CheckFailed(Exception):
    pass


def require(cond, msg):
    if not cond:
        raise CheckFailed(msg)


def mod(x, m):
    """x mod m for a Fraction x, in [0, m)."""
    return x - m * math.floor(x / m)


# ---------------------------------------------------------------- input files

def read_gram(name):
    toks = open(os.path.join(DATA, name)).read().split()
    vals = [int(t) for t in toks[toks.index('GRAM') + 1:]]
    n = math.isqrt(len(vals))
    require(n * n == len(vals), name + ': not a square matrix')
    return [vals[r * n:(r + 1) * n] for r in range(n)]


def read_t0(name):
    """File with lines 'G0 <36 integers>', 'TAU <fraction>', 'S <36 fractions>' (the certificate Y)."""
    out = {}
    for line in open(os.path.join(DATA, name)):
        t = line.split()
        if not t:
            continue
        if t[0] == 'G0':
            v = [int(x) for x in t[1:]]
            out['G0'] = [v[6 * i:6 * i + 6] for i in range(6)]
        elif t[0] == 'TAU':
            out['TAU'] = Fr(t[1])
        elif t[0] == 'S':
            v = [Fr(x) for x in t[1:]]
            out['S'] = [v[6 * i:6 * i + 6] for i in range(6)]
    return out


IDX = [(i, j) for i in range(6) for j in range(i, 6)]   # coefficient order of the per-h certificates


def read_sh(name):
    """File with lines 'h <h> bound <B> S <21 fractions>' (the certificate Y_h); s_h(m) = sum over i<=j of c_ij m_i m_j (order IDX)."""
    out = {}
    for line in open(os.path.join(DATA, name)):
        t = line.split()
        if len(t) == 26 and t[0] == 'h':
            out[int(t[1])] = (Fr(t[3]), [Fr(x) for x in t[5:]])
    return out


def sform(c, m):
    return sum(c[k] * m[i] * m[j] for k, (i, j) in enumerate(IDX))


# ---------------------------------------------------------------- matrices

def symmetric(G):
    return all(G[i][j] == G[j][i] for i in range(len(G)) for j in range(len(G)))


def even(G):
    return all(G[i][i] % 2 == 0 for i in range(len(G)))


def leading_minors(G):
    """Leading principal minors by fraction-free (Bareiss) elimination without pivoting; stops at a zero pivot."""
    n = len(G)
    M = [list(r) for r in G]
    prev, minors = 1, []
    for k in range(n):
        piv = M[k][k]
        minors.append(piv)
        if piv == 0:
            return minors
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                M[i][j] = (M[i][j] * piv - M[i][k] * M[k][j]) // prev
        prev = piv
    return minors


def positive_definite(G):
    m = leading_minors(G)
    return len(m) == len(G) and all(x > 0 for x in m)


def det(G):
    m = leading_minors(G)
    require(len(m) == len(G) and m[-1] != 0, 'singular or zero pivot')
    return m[-1]


def inverse(G):
    n = len(G)
    M = [[Fr(x) for x in row] + [Fr(int(i == j)) for j in range(n)] for i, row in enumerate(G)]
    for c in range(n):
        p = next(r for r in range(c, n) if M[r][c] != 0)
        M[c], M[p] = M[p], M[c]
        pv = M[c][c]
        M[c] = [x / pv for x in M[c]]
        for r in range(n):
            if r != c and M[r][c] != 0:
                f = M[r][c]
                M[r] = [x - f * y for x, y in zip(M[r], M[c])]
    return [row[n:] for row in M]


def qf(G, x, y=None):
    y = x if y is None else y
    return sum(G[i][j] * x[i] * y[j] for i in range(len(x)) if x[i] for j in range(len(y)) if y[j])


def rank_of(vectors):
    rows = [[Fr(x) for x in v] for v in vectors]
    r = 0
    ncols = len(rows[0]) if rows else 0
    for c in range(ncols):
        p = next((i for i in range(r, len(rows)) if rows[i][c] != 0), None)
        if p is None:
            continue
        rows[r], rows[p] = rows[p], rows[r]
        for i in range(r + 1, len(rows)):
            if rows[i][c] != 0:
                f = rows[i][c] / rows[r][c]
                rows[i] = [x - f * y for x, y in zip(rows[i], rows[r])]
        r += 1
    return r


# ---------------------------------------------------------------- short vectors (exact Fincke-Pohst)

def short_vectors(G, bound):
    """All nonzero x in Z^n with x^T G x <= bound, for G positive definite. Exact: G = L D L^T in fractions."""
    n = len(G)
    L = [[Fr(0)] * n for _ in range(n)]
    d = [Fr(0)] * n
    for i in range(n):
        d[i] = Fr(G[i][i]) - sum(L[i][k] * L[i][k] * d[k] for k in range(i))
        require(d[i] > 0, 'not positive definite')
        for j in range(i + 1, n):
            L[j][i] = (Fr(G[j][i]) - sum(L[j][k] * L[i][k] * d[k] for k in range(i))) / d[i]
    out, x = [], [0] * n

    def rec(i, R):
        c = sum((L[j][i] * x[j] for j in range(i + 1, n) if x[j]), Fr(0))
        t = R / d[i]
        s = math.sqrt(float(t)) if t > 0 else 0.0
        cf = float(c)
        for xi in range(math.floor(-cf - s) - 1, math.ceil(-cf + s) + 2):
            y = xi + c
            v = d[i] * y * y
            if v <= R:
                x[i] = xi
                if i == 0:
                    if any(x):
                        out.append(tuple(x))
                else:
                    rec(i - 1, R - v)
        x[i] = 0

    rec(n - 1, Fr(bound))
    return out


# ---------------------------------------------------------------- root systems

ROOTS = {'A': lambda k: k * (k + 1), 'D': lambda k: 2 * k * (k - 1), 'E': lambda k: {6: 72, 7: 126, 8: 240}[k]}


def ade_name(k, nroots):
    if nroots == k * (k + 1):
        return ('A', k)
    if k >= 4 and nroots == 2 * k * (k - 1):
        return ('D', k)
    if (k, nroots) in ((6, 72), (7, 126), (8, 240)):
        return ('E', k)
    raise CheckFailed('not a simply laced root system: rank %d, %d roots' % (k, nroots))


def type_string(pieces):
    pieces = sorted(pieces)
    if not pieces:
        return 'none'
    out = []
    for p in sorted(set(pieces)):
        c = pieces.count(p)
        out.append(('%d' % c if c > 1 else '') + '%s%d' % p)
    return '+'.join(out)


def root_system(G):
    """Roots (norm-2 vectors) of an even positive definite G: (number of roots, root rank, type string)."""
    vs = short_vectors(G, 2)
    require(all(qf(G, v) == 2 for v in vs), 'even lattice has a vector of norm < 2')
    pos = [v for v in vs if next(a for a in v if a) > 0]
    parent = list(range(len(pos)))

    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a
    for i in range(len(pos)):
        for j in range(i + 1, len(pos)):
            if qf(G, pos[i], pos[j]) != 0:
                parent[find(i)] = find(j)
    comps = {}
    for i in range(len(pos)):
        comps.setdefault(find(i), []).append(pos[i])
    pieces = [ade_name(rank_of(c), 2 * len(c)) for c in comps.values()]
    rk = rank_of(pos) if pos else 0
    require(rk == sum(p[1] for p in pieces), 'components not independent')
    return len(vs), rk, type_string(pieces)


# ---------------------------------------------------------------- discriminant forms

class FQF:
    """Discriminant group L*/L with its quadratic form q(x) = x.x mod 2. Elements: integer vectors u mod d,
    meaning the vector u/d in coordinates of the basis of L."""

    def __init__(self, G):
        self.G, self.n = G, len(G)
        self.d = d = det(G)
        inv = inverse(G)
        adj = [[int(inv[i][j] * d) for j in range(self.n)] for i in range(self.n)]
        gens = [tuple(adj[i][j] % d for i in range(self.n)) for j in range(self.n)]
        zero = tuple([0] * self.n)
        seen, queue = {zero}, [zero]
        while queue:
            x = queue.pop()
            for g in gens:
                y = self.add(x, g)
                if y not in seen:
                    seen.add(y)
                    queue.append(y)
        self.elems = sorted(seen)
        self.zero = zero
        require(len(self.elems) == abs(d), 'discriminant group has the wrong order')
        self.qv = {x: self.q(x) for x in self.elems}

    def add(self, x, y):
        return tuple((a + b) % self.d for a, b in zip(x, y))

    def q(self, x):
        return mod(Fr(qf(self.G, x), self.d * self.d), 2)

    def b(self, x, y):
        return mod(Fr(qf(self.G, x, y), self.d * self.d), 1)

    def order(self, x):
        k, y = 1, x
        while y != self.zero:
            y, k = self.add(y, x), k + 1
        return k

    def generators(self):
        gens, span = [], {self.zero}
        for e in self.elems:
            if e not in span:
                gens.append(e)
                new, queue = set(span), list(span)
                while queue:
                    x = queue.pop()
                    for g in gens:
                        y = self.add(x, g)
                        if y not in new:
                            new.add(y)
                            queue.append(y)
                span = new
        return gens


def isometries(A, B, sign, first_only=False):
    """Number of group isomorphisms phi: A -> B with q_B(phi x) = sign * q_A(x) mod 2 for every x."""
    if len(A.elems) != len(B.elems):
        return 0
    gens = A.generators()
    ords = [A.order(g) for g in gens]
    bord = {y: B.order(y) for y in B.elems}
    count = 0

    def full_check(img):
        phi, queue = {A.zero: B.zero}, [A.zero]
        while queue:
            x = queue.pop()
            for g, y in zip(gens, img):
                x2, y2 = A.add(x, g), B.add(phi[x], y)
                if x2 in phi:
                    if phi[x2] != y2:
                        return False
                else:
                    phi[x2] = y2
                    queue.append(x2)
        if len(phi) != len(A.elems) or len(set(phi.values())) != len(A.elems):
            return False
        return all(B.qv[phi[x]] == mod(sign * A.qv[x], 2) for x in A.elems)

    def rec(i, img):
        nonlocal count
        if first_only and count:
            return
        if i == len(gens):
            if full_check(img):
                count += 1
            return
        g = gens[i]
        for y in B.elems:
            if bord[y] != ords[i] or B.qv[y] != mod(sign * A.qv[g], 2):
                continue
            if any(B.b(y, img[j]) != mod(sign * A.b(g, gens[j]), 1) for j in range(i)):
                continue
            rec(i + 1, img + [y])

    rec(0, [])
    return count


def gram_TS(a, b, c):
    return [[2 * a, b], [b, 2 * c]]


# ---------------------------------------------------------------- dual vectors of T_0 of norm <= 2

def dual_short(G0):
    """All m in Z^6, m != 0, with m^T G0^-1 m <= 2, with that norm. m_k = alpha.t_k for a vector alpha whose
    projection to T_0 has norm m^T G0^-1 m; by Cauchy-Schwarz |m_k| <= sqrt(2 G0_kk)."""
    inv = inverse(G0)
    box = [math.isqrt(2 * G0[k][k]) for k in range(6)]
    out = []

    def rec(k, m):
        if k == 6:
            if any(m):
                nm = sum(inv[i][j] * m[i] * m[j] for i in range(6) if m[i] for j in range(6) if m[j])
                if nm <= 2:
                    out.append((tuple(m), nm))
            return
        for v in range(-box[k], box[k] + 1):
            rec(k + 1, m + [v])

    rec(0, [])
    return out, inv


def t0_roots(G0, inv, short):
    """Roots b of T_0 (b^T G0 b = 2), from the dual vectors m = G0 b of norm 2."""
    roots = []
    for m, nm in short:
        if nm == 2:
            b = [sum(inv[i][j] * m[j] for j in range(6)) for i in range(6)]
            if all(x.denominator == 1 for x in b):
                roots.append(tuple(int(x) for x in b))
    return roots


# ---------------------------------------------------------------- Niemeier lattices and parabolic subsystems

COXETER = {'A': lambda k: k + 1, 'D': lambda k: 2 * k - 2, 'E': lambda k: {6: 12, 7: 18, 8: 30}[k]}

NIEMEIER = [  # the 22 Niemeier lattices other than N(A1^24) and the Leech lattice: name, Coxeter number, components
    ('A2^12', 3, [('A', 2)] * 12), ('A3^8', 4, [('A', 3)] * 8), ('A4^6', 5, [('A', 4)] * 6),
    ('A5^4 D4', 6, [('A', 5)] * 4 + [('D', 4)]), ('D4^6', 6, [('D', 4)] * 6), ('A6^4', 7, [('A', 6)] * 4),
    ('A7^2 D5^2', 8, [('A', 7)] * 2 + [('D', 5)] * 2), ('A8^3', 9, [('A', 8)] * 3),
    ('A9^2 D6', 10, [('A', 9)] * 2 + [('D', 6)]), ('D6^4', 10, [('D', 6)] * 4),
    ('A11 D7 E6', 12, [('A', 11), ('D', 7), ('E', 6)]), ('E6^4', 12, [('E', 6)] * 4), ('A12^2', 13, [('A', 12)] * 2),
    ('D8^3', 14, [('D', 8)] * 3), ('A15 D9', 16, [('A', 15), ('D', 9)]), ('A17 E7', 18, [('A', 17), ('E', 7)]),
    ('D10 E7^2', 18, [('D', 10)] + [('E', 7)] * 2), ('D12^2', 22, [('D', 12)] * 2), ('A24', 25, [('A', 24)]),
    ('D16 E8', 30, [('D', 16), ('E', 8)]), ('E8^3', 30, [('E', 8)] * 3), ('D24', 46, [('D', 24)])]

E_EDGES = {6: [(1, 3), (3, 4), (4, 5), (5, 6), (2, 4)], 7: [(1, 3), (3, 4), (4, 5), (5, 6), (6, 7), (2, 4)],
           8: [(1, 3), (3, 4), (4, 5), (5, 6), (6, 7), (7, 8), (2, 4)]}


def _a_parts(coords, R, maxpart):
    """Multisets of parts a >= 1 (pieces A_a), each using a+1 of `coords` coordinates, total rank <= R."""
    res = [()]
    for a in range(min(maxpart, R, coords - 1), 0, -1):
        for rest in _a_parts(coords - a - 1, R - a, a):
            res.append((a,) + rest)
    return res


def _tree_type(nodes, edges):
    adj = {v: [w for (x, y) in edges for w in ((y,) if x == v else (x,) if y == v else ()) if w in nodes]
           for v in nodes}
    branch = [v for v in nodes if len(adj[v]) == 3]
    if not branch:
        return ('A', len(nodes))
    c = branch[0]
    arms = []
    for w in adj[c]:
        length, prev, cur = 1, c, w
        while True:
            nxt = [u for u in adj[cur] if u != prev]
            if not nxt:
                break
            prev, cur, length = cur, nxt[0], length + 1
        arms.append(length)
    arms.sort()
    if arms[0] == 1 and arms[1] == 1:
        return ('D', len(nodes))
    return ('E', len(nodes))   # arms (1,2,2), (1,2,3), (1,2,4)


def parabolic_types(comp, R):
    """Types (sorted tuples of pieces) of the subsystems Phi cap U^perp of an irreducible root system, rank <= R.
    A_n: groups of s >= 2 equal coordinates of a vector in R^(n+1) give A_(s-1).
    D_n: k zero coordinates give D_k (D2 = 2A1, D3 = A3), groups of s equal absolute values give A_(s-1).
    E_n: every parabolic subsystem is conjugate to one spanned by a subset of the simple roots."""
    letter, n = comp
    out = set()
    if letter == 'A':
        for parts in _a_parts(n + 1, R, n):
            out.add(tuple(sorted(('A', a) for a in parts)))
    elif letter == 'D':
        for k in range(0, n + 1):
            dk = [] if k <= 1 else [('A', 1), ('A', 1)] if k == 2 else [('A', 3)] if k == 3 else [('D', k)]
            rk = sum(p[1] for p in dk)
            if rk > R:
                continue
            for parts in _a_parts(n - k, R - rk, n):
                out.add(tuple(sorted(dk + [('A', a) for a in parts])))
    else:
        edges = E_EDGES[n]
        for mask in range(1 << n):
            nodes = {i + 1 for i in range(n) if mask >> i & 1}
            if len(nodes) > R:
                continue
            pieces, left = [], set(nodes)
            while left:
                comp_nodes, stack = set(), [left.pop()]
                while stack:
                    v = stack.pop()
                    comp_nodes.add(v)
                    for (x, y) in edges:
                        for u in ((y,) if x == v else (x,) if y == v else ()):
                            if u in left:
                                left.discard(u)
                                stack.append(u)
                pieces.append(_tree_type(comp_nodes, edges))
            out.add(tuple(sorted(pieces)))
    return out


def nroots(pieces):
    return sum(ROOTS[p[0]](p[1]) for p in pieces)


def check_niemeier_data():
    for name, h, comps in NIEMEIER:
        require(sum(c[1] for c in comps) == 24, name + ': rank is not 24')
        require(all(COXETER[c[0]](c[1]) == h for c in comps), name + ': Coxeter numbers differ')
        require(sum(ROOTS[c[0]](c[1]) for c in comps) == 24 * h, name + ': not 24h roots')


def subsystems(comps, R):
    """All ways to choose a parabolic subsystem in each component, total rank <= R.
    Returns dict key -> (rank, roots); key = sorted tuple of (host component, pieces)."""
    states = {(): (0, 0)}
    for comp in comps:
        opts = parabolic_types(comp, R)
        new = {}
        for key, (rk, nr) in states.items():
            for o in opts:
                r2 = rk + sum(p[1] for p in o)
                if r2 > R:
                    continue
                k2 = key if not o else tuple(sorted(key + ((comp, o),)))
                new[k2] = (r2, nr + nroots(o))
        states = new
    return states


def key_string(key):
    if not key:
        return 'none'
    return '+'.join(type_string(list(o)) + '[%s%d]' % c for c, o in key)
