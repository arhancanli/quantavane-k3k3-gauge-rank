"""Part 1: the upper-bound lattices and the control lattices.

For each Gram matrix in data/W_*.txt: symmetric, even, positive definite (all 18 leading minors > 0), determinant
4ac - b^2, an explicit isomorphism of discriminant forms q_W -> q_T for T = [a b c] (checked on every element),
no isomorphism q_W -> -q_T, and all roots (norm-2 vectors, exact enumeration) with the rank and type of their span.
Copyright (c) 2026 Arhan Canli (Quantavane). MIT licence.
"""
from lattice import read_gram, symmetric, even, positive_definite, det, FQF, isometries, gram_TS, root_system, require

CASES = [  # (a, b, c), file, expected (number of roots, root rank, type)
    ((7, 7, 7), 'W_7_7_7.txt', (18, 6, '3A2')),
    ((8, 8, 8), 'W_8_8_8.txt', (12, 4, '2A2')),
    ((9, 9, 9), 'W_9_9_9.txt', (12, 4, '2A2')),
    ((8, 4, 4), 'W_8_4_4.txt', (20, 8, '4A1+2A2')),
    ((8, 2, 2), 'W_8_2_2.txt', (32, 12, '4A1+4A2')),
    ((7, 0, 7), 'ctrl_W_7_0_7.txt', (12, 6, '6A1')),
    ((6, 6, 6), 'ctrl_W_6_6_6.txt', (24, 8, '4A2')),
    ((4, 2, 4), 'ctrl_W_4_2_4.txt', (48, 11, 'A1+A2+2A4')),
    ((5, 0, 5), 'ctrl_W_5_0_5.txt', (28, 9, '2A1+2A2+A3')),
    ((10, 10, 10), 'ctrl_W_10_10_10.txt', (0, 0, 'none')),
]


def run():
    for (a, b, c), name, expected in CASES:
        G = read_gram(name)
        T = gram_TS(a, b, c)
        require(len(G) == 18, name + ': rank is not 18')
        require(symmetric(G) and even(G), name + ': not symmetric and even')
        require(positive_definite(G), name + ': not positive definite')
        require(det(G) == det(T), name + ': determinant differs from 4ac - b^2')
        AT, AW = FQF(T), FQF(G)
        iso = isometries(AT, AW, +1, first_only=True)
        anti = isometries(AT, AW, -1, first_only=True)
        require(iso >= 1, name + ': q_W is not isomorphic to q_T')
        if name.startswith('W_'):
            require(anti == 0, name + ': q_W is also isomorphic to -q_T (sign test fails)')
        got = root_system(G)
        require(got == expected, name + ': roots %s, expected %s' % (got, expected))
        print('[%d %d %d] %-20s det %3d  q_W = +q_T yes, = -q_T %s  roots %2d  root rank %2d  %s'
              % (a, b, c, name, det(G), 'yes' if anti else 'no', got[0], got[1], got[2]))


if __name__ == '__main__':
    run()
    print('part1 PASSED')
