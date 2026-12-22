"""Part 3: [7 7 7] has root rank >= 6.

P = {m in D' : b.m = 0 for every root b of T_0} (the m-vectors of roots in a component that holds no root of T_0
and no root of W). An A_k component gives points X_0 = 0, X_1, ..., X_k with m(e_a - e_b) = X_a - X_b.
Its pair-excess is the sum over pairs a < b of s_h(X_a - X_b) - 1.
 h = 6, N(A5^4 D4): a plain A5 would be 6 points, all 15 differences in P and tight (s_6 = 1).
   The graph on {0} and the tight vectors of P (edges: tight differences) has clique number 4.
 h = 8, N(A7^2 D5^2): a plain A7 would be 8 points with differences in P and pair-excess <= 1.
   The largest such point set has 5 points.
Copyright (c) 2026 Arhan Canli (Quantavane). MIT licence.
"""
from lattice import read_t0, read_sh, sform, dual_short, t0_roots, require

Fr0 = 0


def setup(e):
    G0 = read_t0('t0_%s.txt' % e)['G0']
    short, inv = dual_short(G0)
    roots = t0_roots(G0, inv, short)
    Dp = [m for m, nm in short if nm < 2]
    P = [m for m in Dp if all(sum(b[i] * m[i] for i in range(6)) == 0 for b in roots)]
    return G0, roots, Dp, P, read_sh('sh_%s.txt' % e)


def diff(x, y):
    return tuple(p - q for p, q in zip(x, y))


def clique_number(V, edge):
    """Largest clique of the graph (V, edge), by Bron-Kerbosch with pivoting."""
    nb = {v: {w for w in V if w != v and edge(v, w)} for v in V}
    best = 0

    def bk(R, Pset, X):
        nonlocal best
        if not Pset and not X:
            best = max(best, R)
            return
        if R + len(Pset) <= best:
            return
        u = max(Pset | X, key=lambda w: len(nb[w] & Pset))
        for v in list(Pset - nb[u]):
            bk(R + 1, Pset & nb[v], X & nb[v])
            Pset = Pset - {v}
            X = X | {v}

    bk(0, set(V), set())
    return best


def max_points(P, exc, budget):
    """Largest set {0, X_1, ..., X_k}, X_i in P, all differences in P, total pair-excess <= budget."""
    Pset = set(P)
    best = 1

    def rec(chosen, cand, used):
        nonlocal best
        best = max(best, len(chosen) + 1)
        if len(chosen) + 1 + len(cand) <= best:
            return
        for i, x in enumerate(cand):
            add = exc[x] + sum(exc[diff(x, y)] for y in chosen)
            if used + add > budget:
                continue
            rest = [y for y in cand[i + 1:] if diff(y, x) in Pset]
            rec(chosen + [x], rest, used + add)

    rec([], list(P), 0)
    return best


def run():
    G0, roots, Dp, P, sh = setup('777')
    require(len(roots) == 6 and len(P) == 138, '777: |P| = %d' % len(P))
    # h = 6
    c6 = sh[6][1]
    tight = [m for m in P if sform(c6, m) == 1]
    T = set(tight)
    w = clique_number(tight, lambda x, y: diff(x, y) in T) + 1   # + the point 0
    require(w == 4, '777: clique number %d' % w)
    # h = 8
    c8 = sh[8][1]
    exc = {m: sform(c8, m) - 1 for m in P}
    k = max_points(P, exc, 1)
    require(k == 5, '777: budget search gives %d points' % k)
    print('[7 7 7] |P| = %d; h = 6: %d tight vectors in P, clique number %d < 6 (no plain A5 at excess 0)'
          % (len(P), len(tight), w))
    print('[7 7 7] h = 8: largest point set with differences in P and pair-excess <= 1: %d < 8 (no plain A7)' % k)


if __name__ == '__main__':
    run()
    print('part3 PASSED')
