# One-sided dimension reduction for absolute separability with spectral deficits

**Author:** Yuqiao Su (SuEgg1207).

Yuqiao Su initiated and directed the research. OpenAI Codex assisted with mathematical development, algebraic verification, and manuscript preparation. This research note has not been peer reviewed or formalized in Lean. Lean 4 formalization is planned.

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



