# One-sided dimension reduction for absolute separability with spectral deficits

**Author:** Yuqiao Su (SuEgg1207).

Yuqiao Su initiated and directed the research. OpenAI Codex assisted with mathematical development, algebraic verification, and manuscript preparation. This research note has not been peer reviewed. OpenAI Dot assisted with the Lean 4 formalization described below.

[Research note (PDF)](note.pdf) · [LaTeX source](note.tex)

Fix one local dimension $m$ and lower $k$ eigenvalues of the identity by arbitrary amounts in $[0,1]$. Keep those deficits unchanged when passing to a smaller space. The note gives a one-sided dimension bound for testing absolute separability (AS) and, separately, absolute positivity under partial transpose (APPT).

## Qutrit systems

For $m=3$ and $k\ge 2$, the second dimension can be truncated from $n$ to $\min(n,2k-2)$. This holds for all deficit weights.

| Number of deficits | General cutoff $\lceil k^2/2\rceil$ | Qutrit cutoff |
|---:|---:|---:|
| 2 | 2 | 2 |
| 3 | 5 | 4 |
| 4 | 8 | 6 |
| 5 | 13 | 8 |
| 10 | 50 | 18 |

For three deficits, deciding AS for a given spectrum on $3\otimes4$ decides it for the corresponding spectra on all $3\otimes n$ with $n\ge4$. Whether every APPT spectrum in that reduced family is AS remains a separate question.

## General result

Theorem 1 gives a cutoff growing at most linearly in $k$ for fixed $m$.

$$
D_m(k)=\min_{1\le j<\min(m,k)}\max\{(m-j)(k-j),jk\}.
$$

For $m=2\ell+1$ and $k\ge\ell(\ell+1)$, Proposition 2 gives the exact cutoff $(\ell+1)(k-\ell)$ for the rank-one zero-compression step on the second factor. The optimal test dimension for AS itself may be smaller.

The argument uses the [bounded Schmidt rank theorem](https://arxiv.org/abs/0706.0705) on the slice space of an isometry, followed by complementary local filters as in [Su, Peng and Chen](https://doi.org/10.5281/zenodo.25825657) and [H.-M. Yu](https://github.com/hmyuuu/OP/blob/80d87e8ce0a4979fad283d853683d574389a5cc5/problems/PC-270/proof.md).

## Build

The proof is analytic. To rebuild the PDF with a standard TeX distribution, run

```sh
pdflatex -interaction=nonstopmode -halt-on-error note.tex
pdflatex -interaction=nonstopmode -halt-on-error note.tex
```

## Lean 4 verification

[Download the source package, reproduction instructions and kernel audit](one-sided-spectral-reduction-lean-20270101.zip) (2027-01-01).

All nine new Lean modules compiled and were rechecked in dependency order using Lean 4.36.0 and pinning mathlib v4.36.0. The audited declarations have no `sorryAx` or added axioms.

| Declaration | Scope |
|---|---|
| `OneSidedReduction.AS_cutoff_iff` | General AS cutoff, conditional on the cited upper-bound theorem |
| `OneSidedPPT.PPT_cutoff_iff` | General APPT cutoff, same premise |
| `OneSidedReduction.three_deficits_reduce_to_four` | Three arbitrary deficits on qutrit systems, same premise |
| `OneSidedReduction.qutrit_cutoff`, `OneSidedReduction.odd_cutoff` | Exact cutoff arithmetic, unconditional |
| `OneSidedReduction.odd_sharpness` | General odd-dimensional rank-one compression sharpness, conditional on the two external results |
| `OneSidedReduction.explicit_qutrit_sharpness` | Explicit three-deficit $3\\otimes4$ rank-one compression obstruction, unconditional |

The upper-bound and extremal-space existence parts of the [Cubitt–Montanaro–Winter theorem](https://arxiv.org/abs/0706.0705) are stated as **explicit premises**, `BoundedSliceRank` and `ExtremalRankFamily`, not introduced as axioms. Their original proofs have not yet been formalized here. The result is not an unconditional verification of those external dependencies, not a solution of AS=APPT on $3\\otimes4$, and not a reduction of unrestricted spectra. The sharpness assertion concerns the specified rank-one zero-compression step.

The archive includes the pinned upstream sources and their licenses, build instructions, and actual axiom audit. The recorded check used existing pinned dependencies; the full archive has not yet been cold-built from an empty environment.

SHA-256: `F00128F81F00B216D29936C68DAD1E6F243E937711351FCF6B89E6A526266FDD`.
