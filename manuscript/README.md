# Sharp centralizer bounds and proofs of Nath–Fasfous–Das–Shang's CN-energy conjectures

Haobo Ma (ChronoAI Pte Ltd, Singapore), then Wenlin Zhang (National University
of Singapore; ChronoAI Pte Ltd, Singapore). Revision 3, 21 November 2026.

## Results and conventions

For a finite simple graph, the common-neighborhood matrix is the zero-diagonal
matrix `CN = A² − D`; its energy counts every eigenvalue with multiplicity.
The complete-graph benchmark is `B(n) = 2(n−1)(n−2)` for positive order `n`.
For a finite nonabelian group or finite noncommutative associative ring `S`, put
`n = |S \ Z(S)|`, `z = |Z(S)|`, and `B_S = n(n−z−2)`. Rings need not have an identity.

The note gives complete written proofs of:

- `E_CN(H) ≤ 4m−2r`, where `r` counts positive-degree vertices, and equality
  with `4m` exactly for edgeless graphs.
- The centralizer bound, its centralizer-profile and least-prime-divisor
  refinements, strictness for every finite nonabelian group, and equality
  precisely for the two noncommutative rings of order four.
- The exact fiber spectral decomposition for enlargement by any commutative
  factor, the arbitrary-base limiting ratio, the index-two criterion for
  limit one, and the uniform error bound `3/t` for `t ≥ 2`.
- Sharp families `D8 × C_t`, `Q8 × C_t`, and `UT₂(F₂) × Z/tZ`, with ratio
  `1−1/t`; the nonunital ring family and its zero-denominator endpoint;
  dihedral, quaternion and increasing-rank extraspecial limits of one half;
  and the contrast with fixed-rank commutative enlargement.
- Non-hyperenergeticity for every graph of positive order at most seven,
  every planar or toroidal graph, and every disjoint union of cliques.
  A clique union attains `B(n)` exactly for one clique or two isolated vertices.

The order-four ring equality cases have energy and centralizer bound zero;
their ratio is undefined. The universal statements follow from written proofs,
not extrapolation from the finite examples.

## Build the PDF

Use Tectonic 0.17.0:

```sh
tectonic note.tex
```

Alternatively, use a TeX distribution with the packages in the preamble:

```sh
pdflatex -interaction=nonstopmode -halt-on-error note.tex
pdflatex -interaction=nonstopmode -halt-on-error note.tex
```

The bibliography is included in `note.tex`; no BibTeX step is needed.

## Exact finite computations

Python 3.10 or later is sufficient for the first two programs. The third uses
SymPy 1.14.0 and mpmath 1.3.0, as specified in `requirements.txt`:

```sh
python3 -m pip install -r requirements.txt
python3 verify.py --output verification.json
python3 verify_extensions.py --output extension-verification.json
python3 verify_sharpness.py --output checks.json
```

`verify.py` checks the matrix identity on 33,868 labelled graphs of orders
0–6, clique energies and equality on 7,337 partitions of orders 1–24,
and 14 named finite group models, including the exact `S4` energy `17+sqrt(145)`.

`verify_extensions.py` checks the neighborhood-clique decomposition on the same
labelled graphs, the small dense quotient spectra, and four matrix-ring models:
the four-element row ring over `F₂`, `UT₂(F₂)`, `M₂(F₂)`, and `UT₂(F₃)`.

`verify_sharpness.py` constructs multiplication tables and factors integer
characteristic polynomials for 52 named group and ring models, with group order
at most 128. It enumerates all 256 bilinear products on `F₂²`, finding 28
associative products, six noncommutative products, and exactly the two
noncommutative ring isomorphism classes. It checks the uniform enlargement
inequalities in 24 product examples. These are specified finite models, not
all isomorphism classes up to an order bound. All arithmetic is exact.

The three JSON files give the complete finite ranges and expected outputs.
`CHECKSUMS.sha256` lists every other member of `source-v3.zip`.

## Formal statement

`NoncentralBound.result` states the non-strict complete-graph comparison for
every finite nonabelian group:

https://github.com/the-omega-institute/trureturing/blob/b3bd002bc644799939f299fe6c6c26195e3bb998/D5/S3/Combinatorics/Graph/CommonNeighborhood/NoncentralBound.lean

The zero-diagonal matrix, full spectral multiplicity and energy convention are
defined in:

https://github.com/the-omega-institute/trureturing/blob/b3bd002bc644799939f299fe6c6c26195e3bb998/D5/S3/Combinatorics/Graph/SubgroupGenerating/CyclicExtensionRefutation.lean

The strict centralizer bound, rings, equality classification, enlargement limits,
uniform estimate, family spectra, prime refinements, surfaces and clique equality
cases have the written proofs in `note.tex`.

## Attribution and license

The posed conjectures and the known group-family/product formulas are credited
to Nath, Fasfous, Das and Shang, *Symmetry* 13 (2021), 1651,
DOI `10.3390/sym13091651`. The general estimate `E_CN ≤ 4m` is credited to
Jannat, Nath and Das, `arXiv:2402.15416v1`, Remark 4.7, equation (6).
The clique-union and CC-ring conclusions have prior proofs in Tak, Dutta and
Nath, `arXiv:2605.22160v1`, Theorem 5.4 and Corollary 5.5. The note gives
the equality exceptions to that theorem's strict form while preserving the
original non-strict conjecture.

The ring clique/product formulas are credited to Fasfous and Nath,
*Palestine Journal of Mathematics* 13(1) (2024), 66–76. The AC-group/CC-ring
specializations of the enlargement limit follow from the cited product formulas;
the arbitrary-base theorem removes those centralizer assumptions. The order-four
ring classification is credited to Fine, *Mathematics Magazine* 66(4) (1993),
248–252, Theorem 2, DOI `10.1080/0025570X.1993.11996133`. The extraspecial
transversal parameters are credited to Pezzott and Nakaoka,
`arXiv:1807.01821v1`, Proposition 3.3. The foundational matrix and regular
spectral conversion are credited to Alwardi, Soner and Gutman (2011).
Exact locators and complete arguments appear in the note. No absolute priority
claim is made.

The manuscript, code and metadata are licensed under Creative Commons
Attribution 4.0 International (`cc-by-4.0`); see `LICENSE.txt`.
