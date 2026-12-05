## Resubmission

This resubmission of 3.1.0 fixes the ERROR and the WARNING of the incoming
pre-tests of 5 Dec 2026 (rclsp_3.1.0_20261205_001905). The help page of
`clspError` quoted two error messages with the Unicode characters U+2265
and U+2264 (greater-/less-than or equal to), which LaTeX could not typeset
in the PDF manual. They are now written as `\eqn{\ge}{>=}` and
`\eqn{\le}{<=}`; the PDF manual builds, and the local check now includes
it. The NOTE on the possibly misspelled word "Bolotov" is a false
positive: it is the author's surname in the reference in Description.

The resubmission also writes the reference in the form "authors (year)
<doi:...>", spells out NRMSE, keeps a long code span of the clsp() help page
within the PDF page, and renames internal local variables called F and T
(results unchanged).

## Submission

This is a major update of rclsp (3.1.0; the version on CRAN is 2.0.1, and
versions 3.0.0 and 3.0.1 were not submitted). Version 3.1.0 implements the
methodology of version 5.1.0 of the Python implementation (pyclsp). It
revises both steps of the estimator: bounds and non-negativity are enforced
exactly, and the second step is constrained, anchored and polished exactly.
Tolerances are componentwise, so that small values next to large ones are
estimated and checked in their own scale; connected blocks are solved apart,
exact zero rows are left out, and a warning is given outside the supported
range of row scales. The changes, including the breaking ones, are listed in
NEWS.md under 3.0.0, 3.0.1 and 3.1.0.

## R CMD check results

0 errors | 0 warnings | 0 notes (locally)

* Checked locally with `R CMD check --as-cran`, including the PDF manual,
  on macOS (arm64), R 4.5.3, CVXR 1.9.3, S7 1.0.0, highs 1.15.1.2.
* The test suite also passes with R 4.5.3 on Windows 11 and on Linux
  (aarch64).
* Changed import: CVXR (>= 1.9.3), because CVXR 1.8.2 fails with S7 1.0.0.
* New import: highs (>= 1.14), whose `highs_solve()` solves the small linear
  programs of the exact polish of the second step.
* Matrix and methods are no longer imported.

## Reverse dependencies

rlppinv and rtmpinv import rclsp, and rtmpinvi imports rtmpinv; all three
are maintained by the same author.

* The CRAN versions rlppinv 2.0.0, rtmpinv 2.0.0 and rtmpinvi 2.0.0 were
  checked with `R CMD check --as-cran` against rclsp 3.1.0 (rtmpinvi also
  against rtmpinv 3.1.0). Their examples and tests pass; the only WARNING is
  the expected "Insufficient package version" for an unchanged version.
* Versions 3.1.0 of the three packages, which follow the new methodology,
  will be submitted after rclsp 3.1.0 is accepted.
