"""Part 5: [8 4 4] has root rank >= 8, so [8 4 4] = 8.

(a) Exact bounds on plain configurations, at every Coxeter number h: g(j) = least pair-excess of j+1 points with all
    differences in P (j = 0..10; no 12 such points), gD(c) = least pair-excess of c coordinates X_a (2X_a integral)
    with all +-X_a +- X_b in P (c = 0..6; no 7 such coordinates).
(b) E6 averaging constants from the root system: 36 subsystems A5 and 27 subsystems D5, each root in 15 of each kind;
    avoiding a root alpha: 21 A5 and 12 D5, each other root in at most 9 and 8 of them.
(c) Every Niemeier lattice (22), every placement of the A2 (C0) and the A1 (C1) of T_0, every parabolic W-part in the
    centraliser Z of each component: survivors have total rank 7 and sum(positive roots - lower bound) >= B_h/2 = 2h + 4,
    where B_h comes from the certificates Y_h of data/sh_844.txt, checked first as in part2 (s_h >= 1 on D', B_h
    recomputed). Exactly 4 survive, all in N(A2^12) and N(A3^8), the types and slacks of the paper. Without the E6 bound for a W-part A1 a fifth survives in N(E6^4).
(d) Direct integer search in N(A2^12) and N(A3^8), not using (a)-(c): every configuration of each component, then
    one configuration per component with pair-Grams summing to h G0. The largest slack of any W-pattern combination is
    computed from the block patterns alone and must be <= CAP. Rank 7: 0 solutions. Controls: rank 8 at h = 3
    has 3 solutions (the lattice 4A1+2A2 exists), rank 6 at h = 4 has 0.
Copyright (c) 2026 Arhan Canli (Quantavane). MIT licence.
"""
import math
from fractions import Fraction as Fr
from itertools import combinations, product, combinations_with_replacement
from lattice import sform, require, NIEMEIER, IDX, parabolic_types, nroots
from check_777 import setup, diff
from check_lower import check_sh

INF = 10 ** 6
H_ALL = [3, 4, 5, 6, 7, 8, 9, 10, 12, 13, 14, 16, 18, 22, 25, 30, 46]
G_EXP = [0, 0, 0, 0, 2, 3, 9, 16, 26, 40, 56]
GD_EXP = [0, 0, 0, 0, 6, 12, 20]


def add(x, y):
    return tuple(a + b for a, b in zip(x, y))


def all_cliques_min(V, adj, ew, vw, nh):
    """best[k] = componentwise minimum (over h) of the total weight of the cliques with k vertices."""
    n = len(V)
    nb = [sum(1 << j for j in range(n) if j != i and adj(V[i], V[j])) for i in range(n)]
    best = {}

    def rec(cl, cand, wt):
        k = len(cl)
        b = best.get(k)
        best[k] = wt if b is None else tuple(min(x, y) for x, y in zip(b, wt))
        while cand:
            i = cand.bit_length() - 1
            cand &= ~(1 << i)
            nw = vw(V[i]) if vw else (0,) * nh
            for j in cl:
                nw = add(nw, ew(V[i], V[j]))
            rec(cl + [i], cand & nb[i], add(wt, nw))

    rec([], (1 << n) - 1, (0,) * nh)
    return best


def bounds(P, sh):
    Ps = set(P)
    W = {m: tuple(sform(sh[h][1], m) - 1 for h in H_ALL) for m in P}
    require(all(x.denominator == 1 for m in P for x in W[m]), '844 rank 7: excess not integral on P')
    Pp = [m for m in P if m > (0,) * 6]
    bA = all_cliques_min(Pp, lambda x, y: diff(x, y) in Ps, lambda x, y: W[diff(x, y)], lambda x: W[x], len(H_ALL))
    half = lambda y: tuple(c // 2 for c in y) if all(c % 2 == 0 for c in y) else None
    Y = {add(u, v) for u in P for v in P} | {(0,) * 6}
    Yr = sorted(y for y in Y if y >= (0,) * 6)
    bD = all_cliques_min(Yr, lambda a, b: half(add(a, b)) in Ps and half(diff(a, b)) in Ps,
                         lambda a, b: add(W[half(add(a, b))], W[half(diff(a, b))]), None, len(H_ALL))
    g = {h: [bA[k][i] for k in range(max(bA) + 1)] for i, h in enumerate(H_ALL)}
    gD = {h: [bD[k][i] for k in range(max(bD) + 1)] for i, h in enumerate(H_ALL)}
    for h in H_ALL:
        require(g[h] == G_EXP, '844 rank 7: g at h = %d is %s' % (h, g[h]))
        require(gD[h] == GD_EXP, '844 rank 7: gD at h = %d is %s' % (h, gD[h]))
    return g, gD, len(Yr)


def e6_constants():
    R = []
    for i, j in combinations(range(8), 2):
        for si, sj in product((2, -2), repeat=2):
            v = [0] * 8
            v[i], v[j] = si, sj
            R.append(tuple(v))
    R += [s for s in product((1, -1), repeat=8) if s.count(-1) % 2 == 0]   # E8, coordinates doubled
    ip = lambda x, y: sum(a * b for a, b in zip(x, y)) // 4
    require(len(R) == 240 and all(sum(a * a for a in r) == 8 for r in R), 'E8 roots')
    a, b = (2, -2, 0, 0, 0, 0, 0, 0), (0, 2, -2, 0, 0, 0, 0, 0)
    E6 = [r for r in R if ip(r, a) == 0 and ip(r, b) == 0]
    pos = [r for r in E6 if r > tuple(-x for x in r)]
    A5 = {frozenset(x for x in E6 if ip(x, be) == 0) for be in pos}
    D5 = {frozenset(x for x in E6 if ip(x, ga) == 0) for ga in R if ip(ga, a) == 1 and ip(ga, b) == 0}
    require(len(E6) == 72 and len(A5) == 36 and len(D5) == 27, 'E6 subsystems')
    require(all(len(s) == 30 for s in A5) and all(len(s) == 40 for s in D5), 'E6 subsystem sizes')
    require(all(sum(x in s for s in A5) == 15 and sum(x in s for s in D5) == 15 for x in E6), 'E6 multiplicities')
    out = set()
    for al in pos:
        na = tuple(-x for x in al)
        avA = [s for s in A5 if al not in s]
        avD = [s for s in D5 if al not in s]
        mA = max(sum(x in s for s in avA) for x in E6 if x not in (al, na))
        mD = max(sum(x in s for s in avD) for x in E6 if x not in (al, na))
        out.add((len(avA), mA, len(avD), mD))
    require(out == {(21, 9, 12, 8)}, 'E6 avoiding constants %s' % out)
    return 36, 15, 27, 15, 21, 9, 12, 8


# ---------------------------------------------------------------- (c) the enumeration

def parts(n, mx=None):
    mx = n if mx is None else mx
    if n == 0:
        yield ()
        return
    for k in range(min(n, mx), 0, -1):
        for r in parts(n - k, k):
            yield (k,) + r


class Bounds:
    def __init__(self, g, gD, e6, use_e6a1=True):
        self.g, self.gD, self.e6, self.use_e6a1 = g, gD, e6, use_e6a1

    def G(self, j):
        return self.g[j] if 0 <= j < len(self.g) else (0 if j < 0 else INF)

    def GD(self, c):
        return self.gD[c] if c < len(self.gD) else INF

    def optA(self, k, R):
        """Z = A_k on k+1 points; W-part = a partition of the points into blocks."""
        q = k + 1
        if q <= 0:
            return [(0, 0, 0)]
        out = set()
        for lam in parts(q):
            r = q - len(lam)
            if r <= R:
                out.add((r, sum(x * (x - 1) // 2 for x in lam), self.G(len(lam) - 1)))
        return list(out)

    def optD(self, k, R):
        """Z = D_k on k coordinates; W-part = a zero class of size z and classes mu of equal absolute value."""
        out = set()
        for z in range(k + 1):
            for mu in parts(k - z):
                r = sum(x - 1 for x in mu) + (z if z >= 2 else 0)
                if r > R:
                    continue
                pr = sum(x * (x - 1) // 2 for x in mu) + z * (z - 1)
                c = len(mu) + (1 if z else 0)
                pm = (1 if z else 0) + sum(2 if x >= 2 else 1 for x in mu)
                out.add((r, pr, max(self.GD(c), self.G(pm - 1)) if pm else 0))
        return list(out)

    def optE(self, n, R):
        cA, mA0, cD, mD0, aA, mA, aD, mD = self.e6
        out = set()
        for pieces in parabolic_types(('E', n), R):
            r = sum(p[1] for p in pieces)
            pr = nroots(pieces) // 2
            if r == 0:
                lb = {6: max(Fr(cA * self.G(5), mA0), Fr(cD * self.GD(5), mD0)), 7: Fr(63 * self.G(7), 28),
                      8: Fr(120 * self.G(8), 36)}[n]
            elif r == 1 and n == 6 and self.use_e6a1:
                lb = max(Fr(aA * self.G(5), mA), Fr(aD * self.GD(5), mD))
            else:
                lb = 0
            out.add((r, pr, math.ceil(lb)))
        return list(out)

    def prod(self, opts, R):
        res = [(0, 0, 0)]
        for o in opts:
            res = list({(a[0] + b[0], a[1] + b[1], a[2] + b[2]) for a in res for b in o if a[0] + b[0] <= R})
        return res

    def Z(self, comp, role, R):
        t, n = comp
        if t == 'A':
            return self.optA({'p': n, 'C0': n - 3, 'C1': n - 2, 'C01': n - 5}[role], R)
        if t == 'D':
            if role == 'p':
                return self.optD(n, R)
            if role == 'C0':
                return self.optD(n - 3, R)
            return self.prod([self.optA(1, R), self.optD(n - 2 if role == 'C1' else n - 5, R)], R)
        if role == 'p':
            return self.optE(n, R)
        Zt = {6: {'C0': [('A', 2), ('A', 2)], 'C1': [('A', 5)], 'C01': [('A', 2)]},
              7: {'C0': [('A', 5)], 'C1': [('D', 6)], 'C01': [('A', 3)]},
              8: {'C0': [('E', 6)], 'C1': [('E', 7)], 'C01': [('A', 5)]}}[n][role]
        return self.prod([self.optA(k, R) if s == 'A' else self.optD(k, R) if s == 'D' else self.optE(k, R)
                          for s, k in Zt], R)


def can_hold(comp, role):
    t, n = comp
    if role == 'C0':
        return not (t == 'A' and n < 2)
    if role == 'C01':
        return not ((t == 'A' and n < 4) or (t == 'D' and n < 5))
    return True


def enumerate_rank(B, R, needs):
    surv = set()
    for name, h, comps in NIEMEIER:
        need = needs[h]
        seen = set()
        for i0 in range(len(comps)):
            for i1 in range(len(comps)):
                roles = ['p'] * len(comps)
                if i0 == i1:
                    roles[i0] = 'C01'
                else:
                    roles[i0], roles[i1] = 'C0', 'C1'
                if not all(can_hold(c, r) for c, r in zip(comps, roles)):
                    continue
                key = tuple(sorted(zip(comps, roles)))
                if key in seen:
                    continue
                seen.add(key)
                O = [B.Z(c, r, R) for c, r in key]
                n = len(O)
                best = [[-INF] * (R + 1) for _ in range(n + 1)]
                best[n][0] = 0
                for i in range(n - 1, -1, -1):
                    for r in range(R + 1):
                        best[i][r] = max([o[1] - o[2] + best[i + 1][r - o[0]] for o in O[i] if o[0] <= r] + [-INF])

                def dfs(i, r, gain, ch):
                    if i == n:
                        if r == 0 and gain >= need:
                            surv.add((h, name, tuple(sorted(ch)), gain - need))
                        return
                    for o in O[i]:
                        if o[0] <= r and gain + o[1] - o[2] + best[i + 1][r - o[0]] >= need:
                            dfs(i + 1, r - o[0], gain + o[1] - o[2], ch + [(key[i][0], key[i][1], o)])
                dfs(0, R, 0, [])
    return surv


# ---------------------------------------------------------------- (d) direct integer search

def direct_search(h, RANK, G0, roots, Dp, sh, need, CAP=2):
    ipG = lambda x, y: sum(G0[i][j] * x[i] * y[j] for i in range(6) for j in range(6))
    A1c = [r for r in roots if all(ipG(r, s) in (0, 2, -2) for s in roots)]
    A2c = [r for r in roots if r not in A1c]
    mof = lambda c: tuple(sum(G0[i][j] * c[j] for j in range(6)) for i in range(6))
    A2m, A1m = {mof(c) for c in A2c}, {mof(c) for c in A1c}
    n, NC = {3: 2, 4: 3}[h], {3: 12, 4: 8}[h]
    rk = lambda lam: sum(x - 1 for x in lam)
    pr = lambda lam: sum(x * (x - 1) // 2 for x in lam)
    # largest slack over every choice of one block pattern (partition of the n+1 points) per component, any roles,
    # total rank RANK: an upper bound for the pair-excess of every component of a solution, so CAP must cover it
    top = {0: 0}
    for _ in range(NC):
        nxt = {}
        for r0, p0 in top.items():
            for lam in parts(n + 1):
                if r0 + rk(lam) <= RANK:
                    nxt[r0 + rk(lam)] = max(nxt.get(r0 + rk(lam), -INF), p0 + pr(lam))
        top = nxt
    emax = top[RANK] - need
    require(emax <= CAP, '844 direct search h = %d rank %d: largest slack %d > CAP' % (h, RANK, emax))
    Z0 = (0,) * 6
    V = set(Dp) | A2m | A1m | {Z0}
    w = {m: sform(sh[h][1], m) - 1 for m in Dp}
    for m in A2m | A1m | {Z0}:
        w[m] = 0
    VL = sorted(V)
    NB = {x: [y for y in VL if y != x and diff(y, x) in V and w[diff(y, x)] <= CAP] + [x] for x in VL}
    pair = lambda d: frozenset((d, tuple(-x for x in d)))
    outside = {'p': A2c + A1c, 'C0': A1c, 'C1': A2c, 'C01': []}
    fam = {}

    def rec(pts, exc):
        if len(pts) == n + 1:
            diffs = [diff(pts[a], pts[b]) for a in range(n + 1) for b in range(a + 1, n + 1)]
            t2 = [d for d in diffs if d in A2m]
            t1 = [d for d in diffs if d in A1m]
            if len({pair(d) for d in t2 + t1}) != len(t2 + t1):
                return                      # a root of T_0 used twice
            k2, k1 = len(t2), len(t1)
            if k2 not in (0, 3):
                return                      # the A2 is irreducible: whole or absent
            role = {(0, 0): 'p', (3, 0): 'C0', (0, 1): 'C1', (3, 1): 'C01'}.get((k2, k1))
            if role is None:
                return
            if any(sum(c[i] * d[i] for i in range(6)) != 0 for c in outside[role] for d in diffs):
                return                      # orthogonal to the roots of T_0 in other components
            blocks = {}
            for p in pts:
                blocks[p] = blocks.get(p, 0) + 1
            lam = tuple(sorted(blocks.values(), reverse=True))
            gram = tuple(sum(d[i] * d[j] for d in diffs) for (i, j) in IDX)
            D = fam.setdefault((role, lam), {})
            if gram not in D or D[gram] > exc:
                D[gram] = exc
            return
        for x in NB[pts[-1]]:
            e, ok = exc, True
            for p in pts:
                d = diff(x, p)
                if d not in V:
                    ok = False
                    break
                e += w[d]
                if e > CAP:
                    ok = False
                    break
            if ok:
                rec(pts + [x], e)

    rec([Z0], 0)
    keys = sorted(fam)
    plain = [k for k in keys if k[0] == 'p']
    role_sets = [((k0, 1), (k1, 1)) for k0 in keys if k0[0] == 'C0' for k1 in keys if k1[0] == 'C1'] + \
                [((k, 1),) for k in keys if k[0] == 'C01']
    combos = []
    for rl in role_sets:
        for ms in combinations_with_replacement(range(len(plain)), NC - len(rl)):
            cnt = dict(rl)
            for i in ms:
                cnt[plain[i]] = cnt.get(plain[i], 0) + 1
            it = tuple(sorted(cnt.items()))
            if sum(rk(k[1]) * v for k, v in it) != RANK:
                continue
            E = sum(pr(k[1]) * v for k, v in it) - need
            mins = sum(min(fam[k].values()) * v for k, v in it)
            if E < 0 or mins > E:
                continue
            require(E <= CAP, 'search cap too small')
            combos.append((it, E, mins))
    tgt = tuple(h * G0[i][j] for (i, j) in IDX)
    DIAG = [IDX.index((i, i)) for i in range(6)]
    total = 0
    for it, E, mins in combos:
        slots = []
        for fi, (k, v) in enumerate(it):
            cap = min(fam[k].values()) + (E - mins)
            gl = sorted(g for g, e in fam[k].items() if e <= cap)
            slots += [(fi, gl)] * v
        res = [0]

        def dfs(i, acc, last):
            if i == len(slots):
                if acc == tgt:
                    res[0] += 1
                return
            fi, gl = slots[i]
            start = last if (i > 0 and slots[i - 1][0] == fi) else 0
            for j in range(start, len(gl)):
                nacc = add(acc, gl[j])
                if any(nacc[d] > tgt[d] for d in DIAG):
                    continue
                dfs(i + 1, nacc, j)
        dfs(0, (0,) * 21, 0)
        total += res[0]
    return len(combos), total, emax


def survivor_types(surv):
    """(h, lattice, sorted (role, rank, positive roots) of the components with roots of W, slack) per survivor."""
    out = {(h, name, tuple(sorted((role, o[0], o[1]) for comp, role, o in ch if o[0] > 0)), sl)
           for h, name, ch, sl in surv}
    require(len(out) == len(surv), '844 rank 7: survivor types not distinct')
    return out


A1, A2, A3 = (1, 1), (2, 3), (3, 6)   # (rank, positive roots)
T = lambda *xs: tuple(sorted(xs))
SURV6 = {(4, 'A3^8', T(('p',) + A3, ('p',) + A3), 0)}                       # 2A3, two whole components
SURV7 = {(3, 'A2^12', T(('p',) + A2, ('p',) + A2, ('p',) + A2, ('p',) + A1), 0),  # 3A2+A1
         (4, 'A3^8', T(('p',) + A3, ('p',) + A3, ('p',) + A1), 1),            # 2A3+A1, A1 without roots of T_0
         (4, 'A3^8', T(('p',) + A3, ('p',) + A3, ('C1',) + A1), 1),           # 2A3+A1, A1 in C_1
         (4, 'A3^8', T(('p',) + A3, ('p',) + A2, ('p',) + A2), 0)}            # A3+2A2


def run():
    G0, roots, Dp, P, sh = setup('844')
    require(len(P) == 56 and sorted(sh) == H_ALL, '844 rank 7: setup')
    check_sh('844', G0, roots, Dp, sh)
    needs = {h: math.ceil(Fr(sh[h][0], 2)) for h in H_ALL}
    print('[8 4 4] certificates Y_h: s_h >= 1 on D\' and B_h = 4h + 8 recomputed at all 17 h; need B_h/2 = 2h + 4')
    g, gD, ny = bounds(P, sh)
    print('[8 4 4] at all 17 h: g(0..10) = %s, no 12 points; gD(0..6) = %s, no 7 coordinates (%d candidates)'
          % (' '.join(map(str, g[3])), ' '.join(map(str, gD[3])), ny))
    e6 = e6_constants()
    print('[8 4 4] E6: 36 A5 and 27 D5, each root in 15; avoiding a root: 21 A5 (<= 9 per root), 12 D5 (<= 8)')
    B = Bounds(g[3], gD[3], e6)
    lower = [enumerate_rank(B, R, needs) for R in range(1, 7)]
    counts = [len(s) for s in lower]
    require(survivor_types(lower[5]) == SURV6, '844 rank 7: rank-6 survivors %s' % sorted(survivor_types(lower[5])))
    surv = enumerate_rank(B, 7, needs)
    require(counts[:5] == [0] * 5, '844 rank 7: survivors below rank 6: %s' % counts)
    require(survivor_types(surv) == SURV7, '844 rank 7: survivors %s' % sorted(survivor_types(surv)))
    s4 = enumerate_rank(Bounds(g[3], gD[3], e6, use_e6a1=False), 7, needs)
    require(len(s4) == 5 and any(s[1] == 'E6^4' for s in s4), '844 rank 7: E6 A1 bound test')
    per_h = sorted({s[0] for s in surv})
    print('[8 4 4] survivors by rank 1..7: %s (rank 6: 2A3 in N(A3^8), slack 0); rank 7: %s;'
          % (' '.join(map(str, counts + [len(surv)])),
             ', '.join('%d at h = %d' % (sum(s[0] == h for s in surv), h) for h in per_h)))
    for h, name, ty, sl in sorted(survivor_types(surv)):
        print('        h = %d, N(%s): %s, slack %d' % (h, name, ' + '.join(
            '%s%s' % ({1: 'A1', 3: 'A2', 6: 'A3'}[p], '' if role == 'p' else ' in ' + role) for role, r, p in ty), sl))
    print('        without the E6 bound for a W-part A1 a fifth survivor appears in N(E6^4)')
    for h, R, exp_combos, exp_sol, exp_emax in ((3, 7, 1, 0, 0), (4, 7, 3, 0, 1), (3, 8, None, 3, 2), (4, 6, None, 0, 0)):
        nc, sol, emax = direct_search(h, R, G0, roots, Dp, sh, needs[h])
        require(sol == exp_sol and (exp_combos is None or nc == exp_combos) and emax == exp_emax,
                '844 direct search h = %d rank %d: %d patterns, %d solutions, slack %d' % (h, R, nc, sol, emax))
        print('[8 4 4] direct search h = %d, rank %d: largest slack %d (cap 2), %d pattern combinations, %d integer solutions%s'
              % (h, R, emax, nc, sol, ' (control)' if R != 7 else ''))


if __name__ == '__main__':
    run()
    print('part5 PASSED')
