# Superpolynomial face bounds for centrally symmetric polytopes

**Peiwei Wu and Qian Peng** · 9 December 2026 · Version 1.0.0  
Corresponding author, Qian Peng, qianpeng@student.unimelb.edu.au. [Peiwei Wu’s ORCID](https://orcid.org/0009-0008-3096-1669) · [Qian Peng’s ORCID](https://orcid.org/0009-0009-2486-2485)

[Read the paper](paper/superpolynomial_face_bounds.pdf) · [LaTeX source](paper/superpolynomial_face_bounds.tex) · [Citation metadata](CITATION.cff)

For a centrally symmetric polytope of dimension $d$, let $s(P)$ count its nonempty faces, including the polytope itself. The paper gives a superpolynomial improvement over the Boolean face count, an exponential bound when either endpoint has few antipodal pairs, and reductions in dimension six. The unrestricted fixed-base question and Kalai’s six-dimensional bound of 729 faces remain open.

## Results

| Result | Scope |
| --- | --- |
| $(s(P)+1)/2^{d+1} \ge \exp((c-o(1))d/\log d)$ | Rank splitting and the Kuperberg–Winter bound give $c=(\log 2)\log(\pi/2)$ and face base above 2.01 for $d<2^{50}$. The 2026 sharp flag theorem gives $c=(\log 2)^2$ and the range $d<2^{80}$. |
| $s(P)\ge (3-2z)^d[z(1-2z)]^k$ | For $d+k$ antipodal vertex or facet pairs and $0<z<1/2$. The base exceeds 2.04 if $8k\le d$ and tends to three if $k=o(d)$. This uses Stanley’s simplicial theorem. |
| Density-sensitive counts of flags | Simple and simplicial polytopes, zonotopes, hypersimplices, images of products of polygons, and full two-way transportation polytopes. Joins, products, free sums and polarity preserve the estimate with a uniform constant. For order polytopes the density estimate covers bounded facet surplus relative to excess, and width proportional to dimension. The unrestricted order-polytope estimate remains unresolved. |
| $s(P)\ge729$ in dimension six | At most sixteen vertices or facets, or a simplicial four-skeleton. The reduction uses the established four- and five-dimensional face theorems. |
| Obstructions | Explicit volume products of split-graph Hansen polytopes and cube projections disprove a direct Mahler-to-face upper bound. Two graded poset constructions separate the hypotheses of the flag estimates. A formal 725-face cd-polynomial passes 452 local inequalities. |

## Reproduce the finite certificates

From the repository root, run the following with Python 3.8 or newer. All programs use the standard library, exact integer or rational comparisons, and one thread.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -B verification/verify_all.py
```

A successful run prints `PASS. All finite verification checks passed.` and reproduces the [deterministic numerical summary](verification/verification_summary.json). In its flag tables, comma-separated keys are face dimensions from zero through five. The empty key denotes the empty choice of ranks and has value one.

| Program | Computation |
| --- | --- |
| [Volume products](verification/verify_mahler_counterexamples.py) | Split-graph bin sums, projective perturbation, cube projections, clipped cubes and three-dimensional strata |
| [Flag bounds](verification/verify_flag_bounds.py) | Integer rank costs, exponential cutoffs, Segre intervals, oriented covers, hypersimplices and few-pair constants |
| [Polytope families](verification/verify_polytope_families.py) | Eleven sections by two exact algorithms, facet-support lattices, transportation and order examples, labeled cube subsets and radial deletions |
| [Six-dimensional obstructions](verification/verify_d6_obstructions.py) | Both cd-polynomials, all 64 flag counts, 63 capacities, 452 lifted inequalities and the projection of 715 endpoint pairs to 288 |

The proofs for arbitrary dimensions and real configurations are in the manuscript. The calculations above certify the finite comparisons and examples appearing in those proofs.

## Build the paper

```sh
tectonic -X compile paper/superpolynomial_face_bounds.tex
```

The compiled PDF is written beside its source. The manuscript, figures, metadata and numerical summary are distributed under CC BY 4.0. The Python programs are distributed under MIT. [License terms](LICENSE)
