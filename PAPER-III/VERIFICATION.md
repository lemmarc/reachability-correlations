# Verification and evidence

How likely is it that specified vertices communicate with a root in both directions, or that a terminal connection succeeds with each of them on some walk between two terminals? Near the critical density these probabilities change with graph size. Direct inversion can magnify small errors. A deletion argument controls this amplification. The probabilities average over the random graph and its orientation. The supplied program illustrates examples only.

The proof bounds the effect of deletion, the cost of fitting observable totals and the precision needed for interpolation. The [program](verification/code/examples.py) checks Section 8 against [recorded output](verification/results/examples.txt). Both graph orders lie below the range of the general theorem. No relative accuracy for covariance follows.

The proofs have not been formally verified in a proof assistant.
