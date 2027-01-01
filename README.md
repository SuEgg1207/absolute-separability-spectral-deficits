# Absolute separability with four spectral deficits

[Read the preprint](paper.pdf) · [LaTeX source](paper.tex) · [Exact arithmetic checks](verify.py)

When does positivity under partial transpose for every global unitary conjugate guarantee separability for every such conjugate?

## Main result

Let $x_1,\ldots,x_4$ be orthonormal vectors in $\mathbb C^m\otimes\mathbb C^n$ and let $1\ge s_1\ge s_2\ge s_3\ge s_4\ge0$. Consider the unnormalized operator

$$
Y=I-\sum_{i=1}^4 s_i x_i x_i^* .
$$

If $s_2^2+s_3^2+s_4^2\le 1/4$, then $Y$ is absolutely separable (AS) if and only if it is absolutely PPT (APPT). The condition limits the three smaller deficits. APPT is still required to conclude AS.

The proof covers every finite bipartite dimension with $mn\ge4$. Theorem 1 applies when both local dimensions are at least four. Section 7 (Theorem 6) treats the case where the smaller dimension is three. For qubit–qudit systems the implication follows from [Johnston's theorem](https://arxiv.org/abs/1309.2006).

## Further results

For $k$ ordered deficits from the identity, write $T^2=\sum_{j=2}^k s_j^2$.

- Theorem 1 gives the equivalence for $T^2\le 1/4$ when $k\le\min(m,n)$, and for $T^2\le1/6$ for arbitrary $k$.
- Sections 5 and 6 give additional conditions involving the smallest eigenvalue.
- Section 8 gives a sufficient condition for AS using the deficits alone. Section 9 treats spectra with deviations of either sign about the mean of all eigenvalues except the smallest.

## Reproduction

Run from the repository root with Python 3.10 or newer and a LaTeX distribution containing pdfLaTeX, the AMS packages, geometry and hyperref.

```sh
python verify.py
pdflatex -interaction=nonstopmode -halt-on-error paper.tex
pdflatex -interaction=nonstopmode -halt-on-error paper.tex
```

The Python program uses only the standard library. Run with assertions enabled. A successful run exits with code zero and ends with `All scalar checks passed.` The program uses fractions and integer square roots for the bounds. Printed decimals are for inspection.

Section 7 uses 440 intervals for the enlarged operator, 6 for the positive part and 210 for the dominant Schmidt coefficient. Each interval is checked by a quadratic bound over its entire range. The matrix inequalities and dimension arguments are proved in the paper.

## Related work

The [two-exceptional-eigenvalue preprint](https://doi.org/10.5281/zenodo.25825657) studies absolute separability and stability under spectral perturbations. The separate [sharp separable remainders](https://github.com/SuEgg1207/sharp-separable-remainders) repository concerns specific partial-transpose boundary configurations.

## One-sided dimension reduction

[Research note and source](one-sided-spectral-reduction/README.md) · [PDF](one-sided-spectral-reduction/note.pdf)

Yuqiao Su's companion note develops one-sided dimension bounds for AS and APPT with arbitrary spectral deficits. For three deficits in qutrit systems it reduces the test to $3\otimes4$; it does not assert the reduction for unrestricted spectra. [Lean 4 source and verification](one-sided-spectral-reduction/one-sided-spectral-reduction-lean-20270101.zip) are available. The general reduction is formally verified conditional on the cited bounded Schmidt rank theorem; the explicit three-deficit qutrit compression obstruction is verified without that premise.
