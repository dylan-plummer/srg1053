# A conference graph on 1053 vertices

[Proof](proof.pdf) · [TeX](proof.tex) · [Graph A](srg1053_526_262_263.g6) · [Graph B](srg1053_526_262_263_b.g6)

The row (1053,526,262,263) was marked **?** in [Brouwer's table](https://aeb.win.tue.nl/graphs/srg/srgtab1051-1100.html) when checked on 27 December 2026. This packet gives two explicit constructions on that row. The theorem on pages 1–2 needs no search or computer verification. Page 3 uses a finite integer calculation to distinguish the 4,216 graphs obtained from the two matrices and their negatives. This is a lower bound on the number of isomorphism classes.

## The construction

The factorization 1053 = 13 × 81 suggests a Paley matrix on 13 fibres. The 13-point plane supplies four lines at each point and four points per line. The 40 ternary projective directions on each fibre split into four tens, one per line. This makes every nonconstant Fourier component a four-dimensional problem. A single Hermitian matrix over the cube roots of unity takes care of all the components.

The remaining constraint is arithmetic. Choosing ten signed forms with vanishing first and mixed second moments makes every off-diagonal entry of the resulting matrix an odd integer. The spectrum forces its absolute value to be one. Example A comes from rotating ten rows. B uses an explicit second partition of the directions. The incidence indices can be permuted independently at every point, with no claim that different choices always give different graphs.

## Contents and checks

The graph6 files contain one graph each. Vertex 81i + x has fibre i, with the four coordinates of x in base three, most significant first. Matrix indices start at zero. Row and column 0 of [conference1054.txt](conference1054.txt) and [conference1054_b.txt](conference1054_b.txt) are the added border, and the original vertices follow in order. Each row is a line of 1054 characters from 0, + and -.

Use Python 3.10 or newer with assertions enabled. The generator uses NumPy. The independent verifier needs only NetworkX and the Python standard library. It reads the graph6 files, checks every pair with integer bitsets, checks the signed matrix files and reconstructs A by a separate implementation of the ten-form rule.

~~~sh
sha256sum -c SHA256SUMS
python -B verify.py | diff -u verify.txt -
python -B construct.py
sha256sum -c SHA256SUMS
~~~

The generator rewrites the two graph6 and two conference files deterministically. Each graph has 276,939 edges. In each file, the verifier finds 276,939 adjacent pairs with 262 common neighbors and 276,939 nonadjacent pairs with 263. The ordinary matrix entries in construct.py are computed with integers. The two dense checks by matrix products there have integer inputs and all products and partial sums are exact in binary64.

## Export any descendant

Choose A or B, a border index from 0 through 1053, and a fresh output path. Add --negative for the complementary graph. The remaining vertices retain their relative order.

~~~sh
python -B export.py A 394 example.g6 --negative
python -B export.py B 1053 another.g6
~~~

## Distinguishing the graphs

The C++ calculation decodes graph6 independently. For each pair of roots x and y it counts triangles in the neighborhood of y in the graph at x. It uses the symmetry in x and y proved on page 3. All profile comparisons are between complete sorted integer arrays, without hashing. The one extra zero per array denotes the deleted root.

~~~sh
g++ -O3 -std=c++17 -march=native -fopenmp descendants.cpp -o descendants
OMP_NUM_THREADS=12 ./descendants | diff -u descendants.txt -
sha256sum -c SHA256SUMS
~~~

OpenMP is optional. Each file ending in .plus.txt or .minus.txt lists the deleted index and the total number of four-cliques in that descendant. The full profiles are compared in memory. The totals alone have collisions. Opposite signs have equal profiles at the same root, as proved on page 3. An isomorphism would preserve the profiles at every root, hence fix every point. This rules out any isomorphism reversing the triple signs.

For additional checks use NumPy, NetworkX and python-igraph. The first script counts automorphisms of the two original graphs with BLISS and recomputes their four-clique counts and those of their complements by neighborhood matrix products. The second independently switches the graph6 files at two nonzero roots and checks their full parameter identities and four-clique totals. The igraph version shown on the output line can vary.

~~~sh
OPENBLAS_NUM_THREADS=1 python -B invariants.py
OPENBLAS_NUM_THREADS=1 python -B audit_roots.py | diff -u audit_roots.txt -
~~~

Build the note with two runs of pdflatex on proof.tex.
