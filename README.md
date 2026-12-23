# The smallest gauge algebra rank on five attractive K3 surfaces

**Arhan Canli** (Quantavane). Preprint, version 1.1, December 2026: [`paper/main.pdf`](paper/main.pdf) (source `paper/main.tex`). Proved, checked internally. Not peer reviewed.

In F-theory flux vacua on K3×K3 with all complex structure moduli fixed, Braun, Fraiman, Graña, Lüst and Parra de Freitas listed the smallest rank of the non-abelian gauge algebra for every attractive K3 surface up to tadpole 30 ([arXiv 2304.06751](https://arxiv.org/abs/2304.06751), table 3). Five entries were left as ranges.

**Theorem.** Write T_S = [a b c] for the transcendental lattice with Gram matrix ((2a, b), (b, 2c)). The entry is the least rank of the root sublattice over the genus of even positive definite lattices of rank 18 with discriminant form +q(T_S). Then

| T_S | printed in 2304.06751 | proved here | |
|---|---|---|---|
| [7 7 7] | 1 ≤ r ≤ 6 | **6** | closed; the printed upper bound is sharp |
| [8 8 8] | 1 ≤ r ≤ 4 | **4** | closed |
| [9 9 9] | 1 ≤ r ≤ 5 | **4** | closed |
| [8 4 4] | 1 ≤ r ≤ 10 | **8** | closed |
| [8 2 2] | ≤ 13 | **11 ≤ r ≤ 12** | open |

**What was known.** The table of 2304.06751, with lower bound 1 for four of the entries (no frame lattice is free of roots) and no lower bound for [8 2 2]. We found no later work that completes the table (INSPIRE lists 15 citing papers on 22 December 2026, the newest we saw was 2612.19035). If you know one, please open an issue and it will be credited.

**New here.** The values 4, 4, 6 and 8; the upper bounds 4 for [9 9 9] (was 5), 8 for [8 4 4] (was 10) and 12 for [8 2 2] (was 13), each by an explicit lattice; and all lower bounds above 1, including 11 for [8 2 2] (version 1.1; it was 6 in version 1.0). The lower bounds glue every lattice of the genus to one fixed lattice T_0 of rank 6 inside a Niemeier lattice, use the identity Σ m mᵀ = 2h G₀ for its roots, exact linear programming certificates, exact bounds for small point configurations, and a finite case analysis that ends in an exhaustive integer search; for [8 2 2] also exact tables of the least excess of a component that holds roots of T_0. The same search also reproduces the exhaustive entries [7 0 7] = 6, [6 6 6] = 8, [4 2 4] = 11, [5 0 5] = 9 and [10 10 10] = 0.

**What it does not say.** Only these five entries. The statement is about the rank of the root sublattice, that is, of the non-abelian gauge algebra in the setting of 2304.06751; not about the global gauge group, the abelian part, the minimal tadpoles or the tadpole conjecture in general. [8 2 2] stays open: 11 or 12.

## How to check
`cd programs && python3 check_all.py` (Python 3 standard library only, about two and a half minutes, under 25 MB). It runs ten parts and ends with `ALL CHECKS PASSED`; a failure prints `FAILED` and the reason. One part at a time: `python3 check_all.py part1` (to `part10`; each part takes about a minute or less). `programs/README.txt` says what each part proves. Every test uses integers and fractions. The workflow [Checks](https://github.com/arhancanli/quantavane-k3k3-gauge-rank/actions/workflows/checks.yml) runs all parts on a GitHub machine. The certificates (Gram matrices, the lattices T_0, the linear programming certificates and the [8 2 2] tables) are in `programs/data/`. What changed in version 1.1: `RELEASE_NOTES.md`.

## Use of AI
AI tools were used for assistance in all parts of this work: finding and writing the proof, the programs, the literature search, the internal checks and the text. The author takes responsibility for the content.
Nobody outside the project has checked it yet.

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
