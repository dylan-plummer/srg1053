# A conference matrix of order 1054

Draft (authors to be agreed). Symmetric conference matrices of order 1054, equivalently conference graphs srg(1053, 526, 262, 263); the row was open
("?") in Brouwer's table when checked on 27 December 2026. The note is in [`note/srg1053.pdf`](note/srg1053.pdf); the repository is
https://github.com/dylan-plummer/srg1053.

## Results

| Statement | Where |
|---|---|
| A symmetric conference matrix of order 1054 and an srg(1053,526,262,263), on F_13 x F_3^4: Paley signs of F_13 along the 13 lines of PG(2,3), times +-1 blocks from ten signed ternary forms. The proof reduces to one 4x4 Eisenstein matrix K with K^2 = 13 I and a parity argument. | Theorem 1.1, Sections 2-3 |
| At least 4216 pairwise non-isomorphic srg(1053,526,262,263), each with trivial automorphism group (two inputs, both signs, all 1054 descendants). | Theorem 1.2, Section 4 |
| Every choice of the incidence bijections at the 13 points ((4!)^13 choices) gives a conference matrix; inequivalence is not claimed. | Remark 3.3 |
| With the same template, orders below 1300 are only 406, 730 (both known) and 1054. For any line-structured template with conference fibres, (k_L - 1)D = m_L(p - 1) and p <= D^2 - D + 1; with fibres F_3^2 this rules out the open conference rows 9p, p >= 29. | Section 5, Proposition 5.1, Corollary 5.2 |
| The same plane with fibres F_3^2 gives an explicit srg(117,58,28,29) with trivial automorphism group (row listed as known from an unpublished construction). | Proposition 5.3 |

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
- `example117.py`: rebuilds the srg(117,58,28,29) of Proposition 5.3 from its text, checks it exactly, compares it with
  the stored file and computes |Aut| = 1.
- `descendants_sample.py`: four-clique totals of descendants at twelve roots, compared with the package's lists;
  L(x,y) = L(y,x); |Aut| = 1 for both graphs (bliss).

## License

CC BY 4.0 (see `LICENSE-CC-BY-4.0.txt`).
