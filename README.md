# Bayesian versus Strassen and the Riemann Hypothesis

Nicholas G. Polson (Booth School of Business, University of Chicago) and Vadim Sokolov (George Mason University). December 2026, version 2 (27 December 2026).

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25659276.svg)](https://doi.org/10.5281/zenodo.25659276)

Archived on Zenodo: https://doi.org/10.5281/zenodo.25659276 (all versions; this DOI resolves to the latest). Version 1 of 25 December 2026: https://doi.org/10.5281/zenodo.25659277.


## Abstract

OpenAI's preprint, released on 12 December 2026 in an edition dated 11 December, has a Lean formalisation and has not been refereed; it proves the extended Riemann hypothesis for Dedekind zeta functions through Strassen's asymptotic spectrum of tensors. The Riemann hypothesis and the generalised Riemann hypothesis for Dirichlet L functions have a proof by Alpöge and Claude, formally verified in Lean 4 and not refereed. We summarise the proof and read it through probability. Its direct sum rule is a Gibbs variational principle with the width of the placement as temperature, and its spectral point exp(H/W) is a partition function. Its pressure is a supremum of affine functions, and the step that bounds the exponent per copy is an envelope identity of convex analysis together with the manuscript's activation inequality. The excess a zero would produce, of relative size m^(-1+ξ) with m of order X^(1/2-δ), is a moderate deviation in Cramér's model, where we prove that the criterion's excess condition holds by fluctuations alone, almost surely for arbitrarily large X, for m = X^a with 0 < a < 1, exactly when a ≥ 1/2, for any fixed ξ with 0 < ξ < 1/100: the margin δ > 0 cannot be removed while ξ stays positive. On three points we write down a spectral point with the Euclidean prices; on four or more pairwise distinct points, no quantum or support functional has them. The preprint does not supply the input of our de Finetti and Thorin programme, and supplies our inequality (E) only through its main theorem. The margin δ/1000 can be raised to δ/15. As written the argument is far from effective: with q = 1009, d = |G| = 1 and δ close to 10^(-3), a heuristic comparison needs log10 X above about 8.7 × 10^6, or 1.0 × 10^5 with the margin δ/15.


## Status

The Riemann hypothesis and the generalised Riemann hypothesis for Dirichlet L functions have a proof by Alpöge and Claude, formally verified in Lean 4 and not refereed. OpenAI's preprint on the extended Riemann hypothesis for Dedekind zeta functions, released on 12 December 2026 in an edition dated 11 December, has a Lean formalisation and has not been refereed. This paper is not peer reviewed and proves no new case of the Riemann hypothesis.

## Changes in version 2

Version 2 (27 December 2026) corrects three points of version 1 and adds a remark to one paragraph; the abstract, the results and every number printed in version 1 are unchanged.

1. The claim that no weight of the OpenAI manuscript is a generalised gamma convolution is limited to the weights it uses after its Lemma 3.5: the truncated weight of the rounding, the intervals of its Section 3.4 and the bump of its Section 3.5, all of bounded support and so not infinitely divisible. For the untruncated Gaussian smoothing inside the proof of that lemma, whether it is a generalised gamma convolution is not decided (section "Generalised Gamma Convolutions and Other Dualities", subsection "Does it improve our method?", and the comparison table). The subsection "Does it improve our method?" now says that the manuscript uses, rather than contains, no Thorin measure, no generalised gamma convolution and no mixing measure.
2. In the variable p, the smoothing of the manuscript, with the factor 1/p, is now described as a multiple of a uniform mixture of lognormal densities, where version 1 said a uniform mixture of lognormal laws (sections "The Gaussian Window" and "Generalised Gamma Convolutions and Other Dualities").
3. The quasipolynomial bound exp((log m)^C) is cited to Section 5.2 of the manuscript, where it is defined and required, instead of Section 5.1 (subsection "An explicit functional").
4. The paragraph on that untruncated smoothing (section "Generalised Gamma Convolutions and Other Dualities") now explains why hyperbolic complete monotonicity, the usual route to a generalised gamma convolution, does not settle the question. Up to a dilation and a positive factor, the smoothing is the density of exp(V + G), with V uniform on [0, b] and G centred Gaussian. If the density of V + G, continued to complex arguments, vanished within distance pi of the real axis, the smoothing would not be hyperbolically completely monotone. This happens for small variances (for example b = 1 and variance 1/4), but not for the variance c log X of the manuscript when X is large: every zero lies farther than pi c log X / b from the real axis, which is at least pi once c log X >= b. Whether the smoothing is a generalised gamma convolution is still not decided.

## Contents

- `bayes_vs_strassen.pdf`: the paper.
- `src/`: the LaTeX source (`bayes_vs_strassen.tex`) and the two figures (`fig/fig_scales.pdf`, `fig/fig_effective.pdf`).
- `code/tz_figs.py`: draws the two figures.
- `code/tz_numbers.py`: recomputes every number printed in the paper, one line per identifier.

## Reproducing the figures and numbers

Python 3 with numpy and matplotlib:

```
python3 -I code/tz_figs.py --figdir src/fig --prefix fig_
python3 -I code/tz_numbers.py > tz_numbers.out
```

`tz_numbers.py` sieves the primes up to 2 x 10^7 for one check of the Gaussian window; everything else is closed forms and fixed point iterations. Nothing is read from the OpenAI repository, which is cited and not redistributed.

## Building the paper

```
cd src && pdflatex bayes_vs_strassen && pdflatex bayes_vs_strassen && pdflatex bayes_vs_strassen
```

## Citation

See `CITATION.cff`.

## License

CC BY 4.0; see `LICENSE`.
