# Approximating Marked Reachability Across Critical Graph Orders

Lemmarc · Version 1.0.0 · January 1, 2027

How likely is it that specified vertices communicate with a root in both directions, or that a terminal connection succeeds with each of them on some walk between two terminals? Near the critical density these probabilities change with graph size. Direct inversion can magnify small errors. A deletion argument controls this amplification. The probabilities average over the random graph and its orientation. The supplied program illustrates examples only.

## Main Results

A deterministic algorithm approximates the probabilities that specified vertices belong to the root’s strong component or that a terminal connection succeeds with each specified vertex on some walk between the terminals in uniformly oriented $G(n,2c/n)$. These probabilities average over the random graph and its orientation. For integers $M,C\ge1$, $b\ge2$, $r\ge0$, put $N=M^3$. Rational polynomials cover all $N\le n\le2N$ with $n\ge\max(5033,r+2)$, $1\le c\le3/2$ and $(c-1)n^{1/3}\le C$. For up to $r$ marks, values admit relative error $2^{-b}$ with extra precision. Absolute errors in the first and second $c$ derivatives at fixed order, scaled by $n$ and $n^{2/3}$ respectively, are at most $2^{-b}$. Bit cost is polynomial in $\log(2N)+C^3+b+r$. The cost counts $C,b,r$ by numerical value. The general algorithm has no implementation in this collection.

## Manuscript

[Preprint](manuscript/manuscript.pdf) · [One-page summary](manuscript/summary.pdf) · [LaTeX source](manuscript/manuscript.tex) · [References](manuscript/references.bib) · [BibTeX](CITATION.bib)

## Verification and Reproducibility

[Verification](VERIFICATION.md) · [Reproduction](REPRODUCE.md) · [Checksums](SHA256SUMS.txt) · [Prior work](PRIOR-ART.md)

## Formal Verification

Not formalized.

## Citation

Cite the manuscript as version 1.0.0 using the BibTeX entry above.

## Licensing

No additional reuse license is granted for the manuscript and its editable sources. Applicable research software is licensed under the Apache License 2.0. [Full licensing guide](LICENSING.md)

## Contributions and AI Use

[Contributions, review and limitations](AI-DISCLOSURE.md)

## Contact

Research inquiries · [research@lemmarc.org](mailto:research@lemmarc.org)  
Corrections and attribution · [corrections@lemmarc.org](mailto:corrections@lemmarc.org)
