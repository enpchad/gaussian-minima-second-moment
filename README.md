# A Proof of Kunisky's Gaussian Minima Conjecture for the Second Moment

**AI-generated mathematical preprint · 20 December 2026 · Awaiting independent review**

[Article page](https://enpchad.github.io/papers/gaussian-minima/) · [Read the paper (PDF)](Paper.pdf) · [LaTeX source](Paper.tex) · [Verification](VERIFICATION.md) · [Research process](AI_DISCLOSURE.md) · [Research index](https://enpchad.github.io/)

This repository presents a proposed proof of the second-moment case
($p=2$) of [Kunisky's Gaussian minima conjecture](https://arxiv.org/abs/2605.02023)
for arbitrary dimensions and correlation ranks.

## Main result

What is the smallest possible expected minimum of the squares of
$n$ correlated standard Gaussian random variables?

For every centered jointly Gaussian vector $(X_1,\ldots,X_n)$ with
unit marginal variances and $n\geq 2$, the proposed sharp inequality is

$$
\mathbb E\left[\min_{1\leq i\leq n}X_i^2\right]
\geq 1-\frac{n}{\pi}\sin\left(\frac{\pi}{n}\right).
$$

The result includes singular correlation matrices and a complete
characterization of equality cases.

Equality is attained by the regular planar cosine configuration.

$$
X_i=G_1\cos(i\pi/n)+G_2\sin(i\pi/n),
\qquad i=1,\ldots,n,
$$

where $G_1$ and $G_2$ are independent standard Gaussian variables.

## Geometric interpretation

How should $n$ hyperplanes through the origin be arranged to minimize
the expected squared distance from a standard Gaussian point to the
nearest hyperplane?

The proposed optimal arrangement consists of equally spaced
hyperplanes whose normals lie in a common plane.

This problem connects Gaussian probability, convex geometry,
spherical geometry and Kunisky's volumetric zone conjecture.

## Scope of the result

The manuscript addresses the second moment in full generality.
It also establishes a proposed stochastic comparison at every
positive threshold for up to five variables or correlation matrices
of rank at most four.

The general all-threshold conjecture remains open.

**Related work.** In [*The Weighted Volumetric Zone Conjecture in Rank at Most Four*](https://github.com/cyclemath/weighted-volumetric-zone-conjecture/tree/761da41fdb3334606ebaf8311897f60297aa25c0) (21 December 2026), cyclemath proposes a weighted spherical comparison. Its Gaussian consequence overlaps with the rank-at-most-four case of Proposition 7. Proposition 7 also covers five variables of rank five.

### Reproduce the arithmetic

From the repository root, run [the script](check.py) with Python 3.10 or later and assertions enabled.

```sh
python -B check.py
```

The expected last line is `All checks passed.` The script checks finite inequalities in exact arithmetic. The analytical reductions and equality cases require mathematical review. The [verification guide](VERIFICATION.md) maps each check to the paper and gives instructions for building the PDF.

### Attribution and citation

I initiated and coordinated the project. OpenAI Codex generated the mathematical arguments, manuscript and code. See the [disclosure](AI_DISCLOSURE.md) for the division of work and review status.

To cite the unsigned manuscript, start with the title.

> *The minimum of squared Gaussian projections. Sharp bound and equality cases.* AI-generated mathematical preprint, manuscript dated 20 December 2026. Project coordinated by enpchad. [Repository](https://github.com/enpchad/kunisky-gaussian-minima).

The [citation metadata](CITATION.cff) cover the verification software. For a precise reference, include the commit identifier of the version you used.

To report a possible error, please give the section, equation or function, the step you question, and any calculation or example that illustrates the issue.
