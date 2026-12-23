Programs for "The smallest gauge algebra rank on five attractive K3 surfaces: four entries of a table of K3 x K3 flux vacua
settled" (Arhan Canli, Quantavane)
https://github.com/arhancanli/quantavane-k3k3-gauge-rank

Python 3 standard library only, no other package. Every test uses integers and fractions. Floating point is used only to
choose search ranges in the short-vector enumeration; each range is widened by one on each side and filtered exactly.

    python3 check_all.py              all ten parts, about two and a half minutes in total, under 25 MB; last line ALL CHECKS PASSED
    python3 check_all.py part2        one part (part1 .. part10), each about a minute or less; a failure prints FAILED and the reason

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

Parts 6 to 10 (version 1.1) are in check_822_rank10.py, written from the definitions of Section 4.5 of the paper. They use
data/hold_822.txt: 25 exact holder tables (K and T lines) and the E tables (E lines). Parts 6 to 9 recompute every line of
that file and stop with FAILED if one differs; part10 reads it.

part6  check_822_rank10.py part6   about 15 s
   [8 2 2]: the certificates Y_h (s_h >= 1 on D', B_h = 4h + 20 at all 17 h); |P| = 16 and the excess is integral on P;
   exact g(0..5) = 0 0 0 2 7 14 (no 7 points with all differences in P) and gD(0..4) = 0 0 0 2 6 (no 5 coordinates) at
   all 17 h. For E6, E7, E8: the W-orbits of the standard Levi subsystems of type A6, D5, A5, A4 (and D4, A3 in E6 and
   E7), and for each of the 64, 128, 256 subsets L of simple roots the largest bound given by one of them disjoint from
   Phi_L (A6 or D5: impossible). Compared with the E lines of the file.

part7  check_822_rank10.py part7   about 10 s
   Holder tables of A_n by the point model (X_0 = 0, every ordered simple pair of each A2, both orientations of the
   second A2): A5, A6, A7, A11 holding one A2 (each of the two), A9 holding one A2 or both.

part8  check_822_rank10.py part8   about 8 s
   Holder tables of D_n by the coordinate model (X_a in (1/2)Z^6): D4, D5, D6, D8, D10 holding one A2 (each of the
   two) and D7 holding the A2 that contains t_3.

part9  check_822_rank10.py part9   about 13 s
   W(E_n) is transitive on the A2 subsystems (120, 336, 1120); the centraliser of an A2 is 2A2, A5, E6 and that of two
   orthogonal A2 is A2, A2, 2A2 in E6, E7, E8. Holder tables of E6 holding one A2 (each) and E7 holding the A2 that
   contains t_3, by a search over the images of the simple roots.

part10 check_822_rank10.py part10  about 5 s
       (its rank-11 and rank-12 controls use the tables capped at the rank-10 limit 3h-10; this is enough there, because the
       D5 holder table already lists all three patterns of its centraliser D2)
   The enumeration over the 22 Niemeier lattices, every placement of the two A2 of T_0 (in two components or both in
   one), every W-pattern of every component, with the tables where the file has them and the centraliser bound
   elsewhere: survivors by rank 1..10 are 0 0 0 0 0 0 0 0 0 0. With part2 and the paper this proves [8 2 2] >= 11.
   Controls: at rank 12 in N(A2^12) the choice W = 4A1+4A2 (the lattice of part1) survives with slack 0; at rank 11 in
   N(A7^2 D5^2), with the two D5 as holders, exactly W = A7+A4 and A6+A5 survive (slack 0, each D5 with excess 5).
   Changing one line of data/hold_822.txt makes part6, 7, 8 or 9 fail.

Times are wall-clock on a loaded laptop. The programs check finite statements; the reductions to them are proved in the paper.
