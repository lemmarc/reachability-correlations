# Reciprocity and Reachability Covariance in Random Digraphs

Lemmarc · Version 1.0.0 · January 1, 2027

A search from one vertex sees the same distribution whether opposite arcs are forbidden or drawn independently. Can two successive searches tell the difference? A two-cycle can change which vertices communicate in both directions, even when every arc keeps its marginal probability.

## Main Results

Take independent unordered pairs with feasible probabilities. For three distinct vertices, study the covariance $F_n$ of reaching a relay and reaching the destination from it. Give each arc probability $c/n$ and both directions probability $\rho(c/n)^2$. Exclusion ($\rho=0$) recovers the orientation model with edge probability $2c/n$. At $c=1+\lambda n^{-1/3}$ the covariance scaled by $n^{4/3}$ has the same limit for bounded nonnegative $\rho$. The limit’s slope in real $\lambda$ is strictly positive. Above that window, if $s=c-1\to0^+$ and $ns^3\to\infty$, then $n\partial_c F_n\to80/3$ with bounded nonnegative $\rho$ held fixed in differentiation. The leading covariance at fixed $c>1$ depends on reciprocity. For $\rho=0$ there are exactly four simple interior stationary points of the covariance in edge density for all sufficiently large orders. The assertion for every $n\ge26$ remains open.

## Manuscript

[Preprint](manuscript/manuscript.pdf) · [One-page summary](manuscript/summary.pdf) · [LaTeX source](manuscript/manuscript.tex) · [References](manuscript/references.bib) · [BibTeX](CITATION.bib)

## Verification and Reproducibility

[Verification](VERIFICATION.md) · [Reproduction](REPRODUCE.md) · [Checksums](SHA256SUMS.txt) · [Prior work](PRIOR-ART.md)

## Formal Verification

Not formalized.

## Citation

Cite the manuscript as version 1.0.0 using the BibTeX entry above.

## Licensing

No additional reuse license is granted for the manuscript and its editable sources. Applicable research software is licensed under the Apache License 2.0. File-specific terms take precedence for `verification/code/limiting.py` (Apache License 2.0) and `verification/results/limiting.txt` (Excluded from project grants). [Full licensing guide](LICENSING.md)

## Contributions and AI Use

[Contributions, review and limitations](AI-DISCLOSURE.md)

## Contact

Research inquiries · [research@lemmarc.org](mailto:research@lemmarc.org)  
Corrections and attribution · [corrections@lemmarc.org](mailto:corrections@lemmarc.org)
