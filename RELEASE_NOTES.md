# Release notes

## Version 1.1 (23 December 2026)
- New result: the entry [8 2 2] of table 3 of arXiv 2304.06751 improves from 6 ≤ r ≤ 12 to **11 ≤ r ≤ 12**: no lattice in the genus has a root system of rank 10 or less. The entry stays open; what remains is a finite list of rank-11 combinations in six Niemeier lattices (Section 4.5 of the paper; this list rests partly on tables computed by one program and is not checked by the release programs).
- The new bound rests on two independent programs, both in exact integer arithmetic, whose tables agree on every entry that both computed; the release program `programs/check_822_rank10.py` (parts 6 to 10) is a third, written from the definitions, and its 25 tables agree with both on all 191 entries it uses.
- New files: `programs/check_822_rank10.py`, `programs/data/hold_822.txt`. `check_all.py` now runs ten parts.
- Unchanged: [7 7 7] = 6, [8 8 8] = 4, [9 9 9] = 4, [8 4 4] = 8, the upper bounds and the controls.

## Version 1.0 (22 December 2026)
- First release.
