# Verification and evidence

The sign classification concerns the covariance Δ of the two reachability events. Dividing by the positive probability of joint failure preserves the signs and zeros. It can change the stationary points. The derivative calculations concern Δ itself.

### How to check the proof

The [proof map](supplement/VERIFICATION.md) gives the acceptance conditions for each calculation. Throughout the paper c = np/2. The constant C for the second crossing is the limit of np₂, twice the limiting value of c at that crossing.

- **Interior zeros.** Section 3 uses exact polynomials for orders 3–90. Appendix C covers the middle range for 91–1000 by interpolation. Appendices G–K combine finite inequalities with analytic bounds at larger orders. The reciprocal argument in K starts at 1001. Section 13 joins the ranges.
- **Shape of the curve.** The [derivative and limiting calculations](supplement/stationary/README.md) support the finite counts in Section 14 and the analysis of global extrema in Section 15. Uniqueness of the global extrema does not rule out additional local extrema.
- **Critical window.** With c = 1 + λn^(−1/3), the limiting profile of n^(4/3)Δ in Theorem 1.5 has derivative at least 0.028 on [−0.30, 1.50] and at least 0.14 on [0.75, 1.50]. The explicit positive-slope interval in λ for n ≥ 1001 starts at −0.30 and ends at 1.50 − 7.50n^(−1/3). Appendix L uses [two integer grids](supplement/central/README.md) and an analytic tail estimate.

The paper gives a computer-assisted proof. No proof assistant checks the full argument. The calculations share some formulas, libraries and a host. They cannot establish the analytic estimates on their own.
