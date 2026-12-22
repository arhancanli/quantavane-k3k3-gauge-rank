Programs for "The smallest gauge algebra rank on five attractive K3 surfaces: four entries of a table of K3 x K3 flux vacua
settled" (Arhan Canli, Quantavane)
https://github.com/arhancanli/quantavane-k3k3-gauge-rank

Python 3 standard library only, no other package. Every test uses integers and fractions. Floating point is used only to
choose search ranges in the short-vector enumeration; each range is widened by one on each side and filtered exactly.

    python3 check_all.py              all five parts, about two minutes in total, under 20 MB; last line ALL CHECKS PASSED
    python3 check_all.py part2        one part (part1 .. part5), each about a minute or less; a failure prints FAILED and the reason

part1  check_upper.py   about 2 s
   For the five lattices data/W_a_b_c.txt and the five controls data/ctrl_W_*.txt: symmetric, even, positive definite (all
   18 leading minors > 0), determinant 4ac - b^2, an explicit isomorphism of discriminant forms q_T -> q_W checked on every
   element, no anti-isometry (for the five entries: so q_T is not isomorphic to -q_T), all roots by exact Fincke-Pohst, the
   rank and the type of their span. Proves the upper bounds 6, 4, 4, 8, 12 and reproduces the controls 6, 8, 11, 9, 0.

part2  check_lower.py   about 20 s
   The 22 Niemeier root systems (rank 24, one Coxeter number h, 24h roots). For each entry the lattice T_0 of
   data/t0_*.txt: even, positive definite, determinant; anti-isometries A_T -> A_T0 counted (48, 36, 24, 8, 8 for
   [8 8 8], [9 9 9], [7 7 7], [8 4 4], [8 2 2]) and no isometry; its roots (an A2 inside). The certificate Y: m^T Y m >= 1
   on every dual vector of norm <= 2, tau = tr(Y G0). The 17 certificates Y_h of data/sh_*.txt: s_h >= 1 on D' and
   B_h = 24h - r0 - <Y_h, R_h> recomputed (3h+3, 2h+6, 4h+6, 4h+8, 4h+20). Then every choice of parabolic subsystems
   with total rank <= R and >= B_h roots in every Niemeier lattice: least ranks 4, 4, 5, 5, 6, and the survivor lists for
   [7 7 7] (2) and [8 4 4] (13), which the paper closes. For [8 8 8] also the second route: the only survivor of the tau bound
   is A3 in N(A3^8), and there is no tight tetrahedron (54 tight vectors, 270 tight triangles).
   Proves [8 8 8] = 4, [9 9 9] = 4, [8 2 2] >= 6.

part3  check_777.py     about 3 s
   [7 7 7]: |P| = 138; at h = 6 the graph of tight vectors of P has clique number 4 (< 6); at h = 8 the largest point set
   with all differences in P and pair-excess <= 1 has 5 points (< 8). With part2 this proves [7 7 7] = 6.

part4  check_844.py     about 6 s
   [8 4 4]: roots of T_0 are A2 + A1, |P| = 56; g(1..5) = 0 0 0 2 3 and g(6) > 8 at h = 4, 6, 7, 8, 10, 12; no plain D6 with
   pair-excess <= 6 at h = 10 and no plain D5 with pair-excess <= 1 at h = 8 (controls: least plain D4 = 6, D5 = 12 at
   h = 10); at h = 4 in N(A3^8) the possible pair-Gram matrices (3 for C0, 6 for C1, 1 plain) never sum to 4 G0.
   With part2 and the case analysis of the paper this proves [8 4 4] >= 7.

part5  check_844_rank7.py   about 25 s of CPU (about one minute wall-clock)
   [8 4 4], rank 7: first the certificates Y_h of data/sh_844.txt as in part2 (s_h >= 1 on D', B_h = 4h + 8);
   exact g(0..10) = 0 0 0 0 2 3 9 16 26 40 56 (no 12 points) and gD(0..6) = 0 0 0 0 6 12 20 (no 7
   coordinates) at all 17 h; the E6 constants (36 A5, 27 D5, 15 per root; avoiding a root 21 A5 / at most 9, 12 D5 / at
   most 8) from the E6 roots inside E8; the enumeration over all 22 Niemeier lattices, all placements of the roots of T_0
   and all parabolic W-parts of their centralisers: survivors by rank 0 0 0 0 0 1 4, the four of rank 7 in N(A2^12) and
   N(A3^8); without the E6 bound for a W-part A1 a fifth appears in N(E6^4). Then the direct integer search in N(A2^12) and
   N(A3^8): rank 7 gives 0 solutions; controls: rank 8 at h = 3 gives 3 solutions (it must: 4A1+2A2 exists), rank 6 at
   h = 4 gives 0. With part2 and the paper this proves [8 4 4] >= 8, so [8 4 4] = 8.

Times are wall-clock on a loaded laptop. The programs check finite statements; the reductions to them are proved in the paper.
