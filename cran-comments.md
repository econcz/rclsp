## Submission

This is a major update of rclsp (3.0.0, previously 2.0.1). Version 3.0.0
implements the methodology of version 5.0.0 of the Python implementation
(pyclsp): a revised and verified two-step estimator with bounds, signed
slacks, column scaling and a cross-validation of the regularization weight.
The changes, including the breaking ones, are listed in NEWS.md.

## R CMD check results

0 errors | 0 warnings | 0 notes

* Checked locally with `R CMD check --as-cran --no-manual` on macOS (arm64),
  R 4.5.3, CVXR 1.9.3, S7 1.0.0.
* rclsp now requires CVXR >= 1.9.3: CVXR 1.8.2 fails with the current S7
  1.0.0 (`CVXR::Variable()` signals an error), so that the second step of
  every fit fell back to its first-step estimate.

## Reverse dependencies

rlppinv and rtmpinv (maintained by the same author) use `rclsp::clsp()`,
and rtmpinvi uses it through rtmpinv; they are being updated to the 3.0.0
interface.
