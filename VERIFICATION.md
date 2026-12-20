# Verification guide

[Paper](Paper.pdf) · [LaTeX source](Paper.tex) · [Python certificate](check.py) · [AI disclosure](AI_DISCLOSURE.md)

**Scope.** The certificate checks finite arithmetic inequalities used in the argument. A successful run leaves the mathematical derivations, coverage of the parameter ranges and characterization of equality to the reader. The manuscript has undergone internal checks only.

## 1. Run the certificate

Use Python 3.10 or later in the directory containing `check.py`. The program uses only the standard library, takes no inputs and requires no network access. Run it with assertions enabled. Omit the `-O` and `-OO` flags and leave `PYTHONOPTIMIZE` unset.

```sh
python -B check.py
```

On Windows, `py -3 -B check.py` also works with a compatible Python launcher. A successful run exits with status 0. An assertion failure interrupts the calculation.

### Expected output

```text
Fiber estimates and polynomials OK
Local bound OK
Density bound OK
Angular bounds OK
Polynomial envelope OK
Lower bound on A for sizes 6 through 39, 272 intervals OK
Upper bound for sizes 6 through 39, leaf counts [137, 136, 293]
Upper bound from size 40, blocks of five OK
All checks passed.
```

### Map from code to paper

Appendix A gives the complete list. The numbers below refer to the 20 December 2026 manuscript.

| Function | Location | Quantity checked |
| --- | --- | --- |
| `fibre` | §4, (14) and (16) | Covariance bounds on three ranges and a polynomial reduction |
| `local` | §3 | Cutoff, endpoint and probability estimates, including the final comparison of 3.89 and 3.05 |
| `densite` | §5, (19)–(21) | Constants for the linear term, density and variance estimates |
| `angular_constants` | §§6–7, (27), (28), (30), (31) | Curvature, covering multiplicity and bounds for the Fourier expansion |
| `queue` and `Dfini` | §5, (23)–(24) | Polynomial bound, large-size envelope and 272 intervals for sizes 6 through 39 |
| `Efini` | §8, sizes 6 through 39 | Three upper-bound tests covering 566 terminal intervals in total |
| `grand` | §8, sizes 40 and above | Ellipse and trace constraints, Fourier sum and final margin in (39) |

## 2. Review the mathematical argument

The following questions give starting points for an independent audit.

- **Reduction to a minimum, §1.** Does replacing a repeated line strictly decrease the objective? Does the integration by parts leading to (2) remain valid for singular correlation matrices?
- **Near a plane, §§2–3.** Check the ordering of strip endpoints, the contribution of multiple overlaps and the two excluded Fourier modes.
- **Two bounds on the same expectation, §§4–8.** Check the conditional normalization on each fiber. Then compare the estimates in Proposition 2(ii) and (iii) at the same minimizing configuration, using the same coefficient from (3). Include the shared boundaries of the parameter ranges.
- **Small systems, §9.** Check the chamber count, integration along the diagonal, the passage to singular configurations and the equality argument at small thresholds.
- **External identity, §10.** The geometric consequence concerning convex hulls uses the identity in reference [5]. Theorem 1 is independent of that identity.

For a reproducible report, include the equation number, hypotheses, first disputed inference and, where relevant, the Python version and complete error output.

## 3. Rebuild the manuscript

Use a TeX distribution with pdfLaTeX and the packages listed at the start of [Paper.tex](Paper.tex), including Latin Modern, the AMS packages, geometry, xcolor and hyperref. The bibliography is part of the source. No separate bibliography processor or external figure files are needed.

Run in a working copy so the build does not replace the supplied PDF.

```sh
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error Paper.tex
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error Paper.tex
```

If LaTeX requests a further pass, run the second command again. In the supplied PDF, Theorem 1 starts on page 1, Proposition 2 on page 3, Proposition 7 on page 25 and Appendix A on page 28. The manuscript has 29 pages. Different TeX distributions may change page breaks and PDF bytes.

## 4. Identify the checked script

The supplied script was run with CPython 3.13.5. Its SHA-256 digest for the original file bytes is

```text
b494ce76f8778e7540b0a6b89b67741c8d7ec78e40be8cf15fe3e3bd037b2990
```

To compute the digest locally, run

```sh
python -c "from hashlib import sha256; from pathlib import Path; print(sha256(Path('check.py').read_bytes()).hexdigest())"
```

Automatic line-ending conversion can change the digest. The digest identifies a file version and provides no evidence of mathematical correctness.
