# The Second-Moment Case of Kunisky's Gaussian Minima Conjecture
## Sharp bound and equality cases

**AI-generated mathematical preprint · 20 December 2026 · Awaiting independent review**

[Read the paper (PDF)](Paper.pdf) · [LaTeX source](Paper.tex) · [Check the constants](VERIFICATION.md) · [Research process](AI_DISCLOSURE.md)

How should you arrange *n* hyperplanes through the origin to minimize the mean squared distance from a standard Gaussian point to the nearest hyperplane? The proposed answer puts all the normals in one plane and spaces their lines equally.

### Main claim

For $n\ge 2$, let $X_1,\ldots,X_n$ be centered, jointly Gaussian random variables of unit variance. The correlation matrix may be singular. Theorem 1 proposes the sharp bound

$$
\mathbb{E}\left[\min_{1\le i\le n} X_i^2\right]
\ge 1-\frac{n}{\pi}\sin\left(\frac{\pi}{n}\right).
$$

The claimed equality cases, up to sign changes and permutation, have the form

$$
X_i=G_1\cos(i\pi/n)+G_2\sin(i\pi/n),\qquad i=1,\ldots,n,
$$

where $G_1$ and $G_2$ are independent standard normal variables.

### Scope

[Kunisky's Conjecture 3.1](https://arxiv.org/abs/2605.02023) asks for a comparison of the survival probabilities of the minimum absolute projection at **every** positive threshold. Integrating such a comparison would give the second-moment inequality. The converse does not follow.

This manuscript addresses the second moment in all sizes and ranks. Proposition 7 also treats the survival comparison when $n\le 5$ **or** the correlation matrix has rank at most four. The general all-threshold comparison remains outside the scope of the proposed proof.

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
