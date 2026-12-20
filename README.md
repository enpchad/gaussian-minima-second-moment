# The minimum of squared Gaussian projections
## Sharp bound and equality cases

This repository contains an AI-generated mathematical research
manuscript concerning Gaussian minima and a conjecture proposed
by Dmitriy Kunisky in 2026.

**Status — Unrefereed preprint. Independent mathematical
verification is welcome.**

## Main result

The manuscript presents a proof of the following inequality.

Let X₁, ..., Xₙ be jointly Gaussian centered random variables
with unit variances and arbitrary correlations, including
singular covariance matrices. For every n ≥ 2,

$$
\mathbb{E}\left[\min_{1\leq i\leq n} X_i^2\right]
\geq 1-\frac{n}{\pi}\sin\left(\frac{\pi}{n}\right).
$$

Equality is attained by the planar configuration of n equally
spaced lines, with a complete characterization of equality cases.

The manuscript also presents a survival probability comparison
for configurations of rank at most four or with at most five
variables.

The general stochastic domination conjecture remains open
within this research project.

## Files

- [Manuscript](Paper.pdf)
- [LaTeX source](Paper.tex)
- [Exact arithmetic verification script](check.py)
- [AI usage and research methodology](AI_DISCLOSURE.md)

## Reproducibility

The numerical certificates can be reproduced with Python 3.10
or later, using only the standard library.

Run the following command with assertions enabled.

    python -B check.py

The expected final output is `All checks passed.`

The program verifies the finite arithmetic inequalities used
in the manuscript. Independent verification of the mathematical
arguments remains necessary.

## Research methodology

The mathematical research, proof development and manuscript
preparation were primarily carried out by AI through OpenAI
Codex.

The human contributor initiated and coordinated the research
project and supervised its progression.

This repository is intended to facilitate public scrutiny,
reproducibility and the dissemination of mathematical results.

## References

Dmitriy Kunisky (2026).
A revision of Litvak's conjecture on Gaussian minima
and a volumetric zone conjecture.

https://arxiv.org/abs/2605.02023

## Feedback

Corrections, independent verification and mathematical
discussion are welcome through GitHub Issues.
