# A conference matrix of order 1054

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25768105.svg)](https://doi.org/10.5281/zenodo.25768105)

Dylan Plummer and Anton Kovaľ. Version 1.0, 29 December 2026. Symmetric conference matrices of order 1054, equivalently conference graphs srg(1053, 526, 262, 263); the row was open
(listed as undecided) in Brouwer's table when consulted on 27 December 2026. The note is in [`note/srg1053.pdf`](note/srg1053.pdf); the repository is
https://github.com/dylan-plummer/srg1053, archived at [doi:10.5281/zenodo.25768105](https://doi.org/10.5281/zenodo.25768105)
(all versions; version 1.0 is [doi:10.5281/zenodo.25768106](https://doi.org/10.5281/zenodo.25768106)).

## Results

| Statement | Where |
|---|---|
| A symmetric conference matrix of order 1054 and an srg(1053,526,262,263), on F_13 x F_3^4: Paley signs of F_13 along the 13 lines of PG(2,3), times +-1 blocks from ten signed ternary forms. The proof reduces to one 4x4 Eisenstein matrix K with K^2 = 13 I and a parity argument. | Theorem 1.1, Sections 2-3 |
| At least 4216 pairwise non-isomorphic srg(1053,526,262,263), each with trivial automorphism group (two inputs, both signs, all 1054 descendants); the proof uses a small certificate of four-clique counts (facts (i)-(iii)). | Theorem 1.2, Section 4 |
| Every choice of the incidence bijections at the 13 points ((4!)^13 choices) gives a conference matrix; inequivalence is not claimed. | Remark 3.3 |
| The exact template reaches exactly the orders 406, 730 and 1054 (406 and 730 were known); on three-point lines the printed shift fails and the order 730 needs the pairs oriented as a directed triangle. For any line-structured template with conference fibers, (k_L - 1)D = m_L(p - 1) and p <= D^2 - D + 1; with fibers F_3^2 this rules out the open conference rows 9p, p >= 29. | Section 5, Remark 5.1, Propositions 5.2-5.3, Corollary 5.4 |
| The same plane with fibers F_3^2 gives an explicit srg(117,58,28,29) with trivial automorphism group (row listed as known from an unpublished construction). | Proposition 5.5 |

## Layout

| Path | Contents |
|---|---|
| `construct/srg1053_526_20261227/` | The original package, unchanged: proof, generator, verifier, profile program, graphs, conference matrices, per-root four-clique totals, `SHA256SUMS`. |
| `graphs/` | `srg1053_526_262_263_A.g6`, `..._B.g6`, `srg117_58_28_29.g6` (one graph6 record each) and the bordered matrices `conference1054_A.txt`, `..._B.txt` (rows of `0`, `+`, `-`; row and column 0 are the border). |
| `verify/` | Independent scripts written from the text of the note (they do not import the package code), and their outputs. |
| `note/` | `srg1053.tex`, `srg1053.pdf`, and `figures/` (`make_fig.py` writes the TikZ files of Figure 1 from the construction data). |

## Verification

    PY=/path/to/python ./verify_all.sh            # about 15 minutes
    PROFILES=1 PY=/path/to/python ./verify_all.sh # also reruns the package's profile program (g++ with OpenMP)

- `check_graphs.py`: both graphs are srg(1053,526,262,263) and both bordered matrices satisfy C^2 = 1053 I, in exact
  arithmetic; each graph is the descendant of its matrix at the border.
- `rebuild.py`: rebuilds A and B from the construction in the note and compares them entry for entry with the stored
  graphs; checks the plane, the sign identity, condition (2), the coverage of PG(3,3), K_L^2 = 13 I on every line, and
  five random choices of the incidence bijections.
- `transversal.py`: the orbit transversal argument for forms A and the coverage of PG(3,3) by forms A and B.
- `example117.py`: rebuilds the srg(117,58,28,29) of Proposition 5.5 from its text, checks it exactly, compares it with
  the stored file and computes |Aut| = 1.
- `descendants_sample.py`: four-clique totals of descendants at twelve roots, compared with the package's lists;
  L(x,y) = L(y,x); |Aut| = 1 for both graphs (bliss).
- `other_orders.py`: the exact template over the pairs of K_5, AG(2,3) and PG(2,3), with fibers F_3^4 and F_3^2, under the
  printed and the oriented shift: orders 406, 730, 1054 and 46, 82, 118 (AG(2,3) fails with the printed shift).
- `descendants_cert.py`: the certificate (i)-(iii) of Section 4 for all roots of both inputs, written to
  `cert_descendants.json` (about 3 minutes on one core).

## License

CC BY 4.0 (see `LICENSE-CC-BY-4.0.txt`).
