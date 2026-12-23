"""Runs every check of "The smallest gauge algebra rank on five attractive K3 surfaces". Python 3 standard library only.
Usage (from this folder): python3 check_all.py            all parts
                          python3 check_all.py part2      one part (part1 .. part10)
Copyright (c) 2026 Arhan Canli (Quantavane). MIT licence.
"""
import sys
import time
from lattice import CheckFailed
import check_upper
import check_lower
import check_777
import check_844
import check_844_rank7
import check_822_rank10 as c822


class Part:
    def __init__(self, f):
        self.run = f


PARTS = [('part1', 'upper-bound and control lattices', check_upper),
         ('part2', 'T_0, counting bounds, Niemeier tables, [8 8 8], [9 9 9], [8 2 2]', check_lower),
         ('part3', '[7 7 7] >= 6', check_777),
         ('part4', '[8 4 4] >= 7', check_844),
         ('part5', '[8 4 4] >= 8', check_844_rank7),
         ('part6', '[8 2 2]: g, gD and the E tables', Part(c822.PARTS['part6'])),
         ('part7', '[8 2 2]: holder tables of A_n', Part(c822.PARTS['part7'])),
         ('part8', '[8 2 2]: holder tables of D_n', Part(c822.PARTS['part8'])),
         ('part9', '[8 2 2]: holder tables of E6, E7', Part(c822.PARTS['part9'])),
         ('part10', '[8 2 2] >= 11: the enumeration and the controls', Part(c822.PARTS['part10']))]


def main():
    want = sys.argv[1:]
    bad = [w for w in want if w not in [p[0] for p in PARTS]]
    if bad:
        print('FAILED: unknown part %s (use part1 .. part10)' % bad[0])
        return 1
    for name, title, mod in PARTS:
        if want and name not in want:
            continue
        print('== %s: %s' % (name, title))
        t = time.time()
        try:
            mod.run()
        except CheckFailed as e:
            print('FAILED: %s: %s' % (name, e))
            return 1
        except Exception as e:  # any crash is a failure
            print('FAILED: %s crashed: %r' % (name, e))
            return 1
        print('%s passed (%.1f s)' % (name, time.time() - t))
    print('ALL CHECKS PASSED' if not want else 'PARTS PASSED: ' + ' '.join(want))
    return 0


if __name__ == '__main__':
    sys.exit(main())
