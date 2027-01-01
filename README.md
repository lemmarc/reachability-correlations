# Reachability Correlations in Random Digraphs

[![Repository version](https://img.shields.io/badge/Version-v2.0.0-blue?style=flat-square)](https://github.com/lemmarc/reachability-correlations/releases/tag/v2.0.0) · [![Academic status](https://img.shields.io/badge/Status-Preprint-grey?style=flat-square)](CITATIONS.md)

If a directed path reaches a relay, does that make a path onward more likely? Take three distinct vertices $a,o,b$ and compare the events that $a$ reaches $o$ and that $o$ reaches $b$. Their covariance measures how much the chance of both exceeds the product of their chances. A shared segment can help both paths. If they need opposite directions on the same edge, one can rule out the other.

Start with Paper I for the exact sign changes as edges become more common. Paper II asks what changes when a pair can carry both arcs. Paper III turns from limits to computation. Can one approximate a whole range of graph sizes without solving each size separately?

**Returning readers.** Paper I revises the December 29, 2026 preprint. Papers II and III are new. The [original paper, citations and arithmetic](PAPER-I/PRIOR-ART.md) remain at v1.0.0. Replaying Paper I requires that separate archive.

## Main Results

### Paper I

Orient each edge of $G(n,p)$ independently and uniformly. The covariance of successive reachability indicators starts negative and has no interior zero for $n=3,4$, one for $5\le n\le26$ and three for $n\ge27$. All are simple. The second minimum drops below zero between orders 26 and 27. A recursion for marked strong components on finite graphs yields a dependence result on complete graphs. With independent pairs on the complete host, covariance increases strictly as the probability of both arcs rises from zero to the fixed marginal $0<x<1/2$, with strict convexity for $n\ge4$.

### Paper II

Take independent unordered pairs with feasible probabilities. For three distinct vertices, study the covariance $F_n$ of reaching a relay and reaching the destination from it. Give each arc probability $c/n$ and both directions probability $\rho(c/n)^2$. Exclusion ($\rho=0$) recovers the orientation model with edge probability $2c/n$. At $c=1+\lambda n^{-1/3}$ the covariance scaled by $n^{4/3}$ has the same limit for bounded nonnegative $\rho$. The limit’s slope in real $\lambda$ is strictly positive. Above that window, if $s=c-1\to0^+$ and $ns^3\to\infty$, then $n\partial_c F_n\to80/3$ with bounded nonnegative $\rho$ held fixed in differentiation. The leading covariance at fixed $c>1$ depends on reciprocity. For $\rho=0$ there are exactly four simple interior stationary points of the covariance in edge density for all sufficiently large orders. The assertion for every $n\ge26$ remains open.

### Paper III

A deterministic algorithm approximates the probabilities that specified vertices belong to the root’s strong component or that a terminal connection succeeds with each specified vertex on some walk between the terminals in uniformly oriented $G(n,2c/n)$. These probabilities average over the random graph and its orientation. For integers $M,C\ge1$, $b\ge2$, $r\ge0$, put $N=M^3$. Rational polynomials cover all $N\le n\le2N$ with $n\ge\max(5033,r+2)$, $1\le c\le3/2$ and $(c-1)n^{1/3}\le C$. For up to $r$ marks, values admit relative error $2^{-b}$ with extra precision. Absolute errors in the first and second $c$ derivatives at fixed order, scaled by $n$ and $n^{2/3}$ respectively, are at most $2^{-b}$. Bit cost is polynomial in $\log(2N)+C^3+b+r$. The cost counts $C,b,r$ by numerical value. The general algorithm has no implementation in this collection.

## Papers

| Paper | Title | Resources |
| --- | --- | --- |
| [I](PAPER-I/README.md) | Sign Changes of Reachability Covariance in Random Orientations | [PDF](PAPER-I/manuscript/manuscript.pdf) · [Summary](PAPER-I/manuscript/summary.pdf) · [Source](PAPER-I/manuscript/manuscript.tex) · [BibTeX](PAPER-I/CITATION.bib) |
| [II](PAPER-II/README.md) | Reciprocity and Reachability Covariance in Random Digraphs | [PDF](PAPER-II/manuscript/manuscript.pdf) · [Summary](PAPER-II/manuscript/summary.pdf) · [Source](PAPER-II/manuscript/manuscript.tex) · [BibTeX](PAPER-II/CITATION.bib) |
| [III](PAPER-III/README.md) | Approximating Marked Reachability Across Critical Graph Orders | [PDF](PAPER-III/manuscript/manuscript.pdf) · [Summary](PAPER-III/manuscript/summary.pdf) · [Source](PAPER-III/manuscript/manuscript.tex) · [BibTeX](PAPER-III/CITATION.bib) |

## Scope and Limitations

Counting zeros differs from counting stationary points. When opposite arcs cannot coexist on a pair, four simple turns are proved for orders 26 through 90 and for all sufficiently large orders. The claim for every order from 26 remains open. Paper III proves a complexity bound. Its examples illustrate individual steps and give no evidence of practical speed across the full range.

## Verification and Reproducibility

The papers give mathematical proofs. See Paper II and Paper III for the code and recorded output used in the computational checks.

[Verification](VERIFICATION.md) · [Reproduction](REPRODUCE.md) · [Checksums](PUBLIC-MANIFEST.sha256) · [Prior work](PRIOR-ART.md)

## Formal Verification

Not formalized.

## Citation

Cite each paper by its own edition. [Citation guide](CITATIONS.md)

## Licensing

No additional reuse license is granted for the manuscripts and their editable sources. Applicable research software is licensed under the Apache License 2.0. File-specific terms take precedence for `PAPER-II/verification/code/limiting.py` (Apache License 2.0) and `PAPER-II/verification/results/limiting.txt` (Excluded from project grants). [Full licensing guide](LICENSING.md)

## Contributions and AI Use

See [contributions and review limitations](AI-DISCLOSURE.md) for human responsibility, AI contributions and the scope of the checks.

## Contact

Research inquiries · [research@lemmarc.org](mailto:research@lemmarc.org)  
Corrections and attribution · [corrections@lemmarc.org](mailto:corrections@lemmarc.org)
