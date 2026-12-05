# rclsp 3.1.0

Version 3.1.0 implements the methodology of pyclsp 5.1.0. The bounded first
step judges every variable against the magnitude of its own terms, and the
α = 1 polish of the second step checks every row and releases the variables
that an unmet row needs, so that small cells next to large ones are no longer
set to their bound; the diagnostic refits keep the `cond_tolerance` and the
CVXR solver and options of the fit. The second step also checks every row of
the point it returns, and it is solved in the correction from the bounded
first-step fit with every row scaled to its own terms and every bound to the
size of its variable, and the variables that a row holds at a bound are set to
it, so that its solvers meet small rows next to large ones for every α; with a
diagonal `Z`, its solution is then polished to the exact minimizer for every
α, so that small variables next to large ones are also optimal. Every
tolerance of a row or a variable is componentwise, with an absolute floor
equal to the rounding error of the quantity computed, and the least-squares
solves of the first step are refined once in the rows, so that they meet small
rows next to large ones with any BLAS. Exact zero rows are left out of A_k,
blocks of `A` with no unknown in common are solved apart when their scales
differ by more than 10⁶, and a warning reports a connected block whose rows
differ in scale by more than 10¹², the supported range.

The examples below give the results of rclsp 3.0.1 where they differ from
those of pyclsp 5.0.1 (see the CHANGELOG of pyclsp for its tests on random
tables).

## Added
* Connected blocks (README, *Connected Blocks and Row Scales*): with `r` = 1
  (or without `M` rows) and a diagonal `Z`, the connected blocks of `A`·`Z`
  (rows joined by its exact nonzeros, no threshold) are solved apart, Step 1
  and Step 2 each at its own scales (with the singular-value cutoff of the
  whole model, so that the split changes the computation, not the estimator),
  when their scales (the largest row term |b_i| + (|`A`|·|c|)_i, c the point
  of the bounds nearest 0) differ by more than 10⁶; `zhat0`, `zhat`, `z`,
  `fixed`, `fixed_at`, `rank`, `sv_discarded` and ρ = sqrt(Σ ρ_k² + Σ b_i²)
  are assembled, and the statuses combined (the first `step1` other than
  *"converged"*, the first fallback, else *"optimal_inaccurate"* if a block
  has it, the solvers that ran, the retries joined, `polish` if every block
  that ran a solver was polished, the largest `tol_v` and `kkt_error`). An
  unknown in no row takes its anchor 0 clipped to its bounds. In one solve,
  the rounding of a large block reached the rows of a small one: `C` = I₂, `b`
  = (1, 10¹⁵) with 0 ≤ x₁ ≤ 2 gave zhat = (0, 10¹⁵) with ρ = 1 instead of 0 (z
  = (1, 10¹⁵) only through the feasible anchor of Step 2). Found in an
  external review.
* A warning ("the rows of a connected block of A differ in scale by a factor
  of … (> 1e+12): its small rows are met only to the rounding of its large
  ones, and their fit may be inaccurate") when, in a connected block of A_k,
  the row scales (|`A`|·|zhat| + |`b`|)_i differ by more than 10¹² (the
  supported range; rows whose terms are rounding noise do not count): its
  small rows are met only to the rounding of the large ones (about eps times
  their terms), also when the status is *"optimal"* and `polish` `TRUE`. In an
  external review of pyclsp, the first failures appeared at about 5·10¹⁴.
  README: *Limitations*, *Connected Blocks and Row Scales*, *Warnings and
  Troubleshooting*.
* Field `solver_args` of the fitted object: the CVXR options of the fit
  (`solver`, upper-cased, and the solver settings passed in `...`; `list()` if
  none were given), reused by the refits of `corr()`, `ttest()` and
  `cv_alpha()` (pyclsp: `solver_kwargs`).
* Import of the package highs (≥ 1.14): `highs::highs_solve()` solves the
  linear programs of the exact polish of Step 2 (see *Fixed*), as scipy's
  `linprog(method = "highs")` in pyclsp.

## Changed
* Step 2 no longer compares ‖A_k z − w*‖₂ with tol_ve = sqrt(`tolerance`)·f, a
  tolerance in the scale of the largest rows (f ≈ ‖`b`‖₂), which does not see
  a small row missed by 100 %: every row is checked in its own terms instead
  (see *Fixed*). The two normwise checks left, the error in the units of z (≤
  tol_v = sqrt(`tolerance`)·s_u, reported in `status$tol_v`) and the objective
  (not worse than that of zhat), can only reject a point.
* `status$retry` lists the reasons of all retries of Step 2, separated by ";
  ", and `status$polish` is reported for every α (with a diagonal `Z`, the
  exact polish applies to every α).
* Documentation: `status$polish` `TRUE` means that the polished point passed
  the checks of every row in its own terms; it does not guarantee that every
  small total is met (outside the supported range of row scales, see *Added*).
  The README and the help page of `clsp()` describe the componentwise
  tolerances, the floors, the polishes and the blocks; the help pages of
  `corr()`, `ttest()`, `cv_alpha()` and `clspError` describe the reuse of
  `cond_tolerance` and `solver_args`, the tail probabilities of `ttest()` and
  the new errors.
* Documentation: the tie rule of `cv_alpha()` is stated as implemented (also
  in pyclsp): the largest valid α is selected if its mean RMSE lies within the
  tie tolerance of the smallest one, otherwise the α with the smallest mean
  RMSE; the former wording ("ties are resolved in favor of the largest valid
  α") also covered ties between other α, which are not resolved.
* For the CRAN submission: the DESCRIPTION cites Bolotov (2025) in the form
  `authors (year) <doi:...>` and writes out NRMSE; the reference to scipy's
  `lsq_linear()` on the help page of `clsp()` is split into short code pieces,
  so that it no longer runs off the page of the PDF manual; the local
  variables `F` of the internal solvers and of the test helpers and `T` of a
  test are renamed, so that they no longer mask the base variables `F` and `T`
  (shortcuts for `FALSE` and `TRUE`; results unchanged).

## Fixed
* The bounded first step releases a variable from its bound when its KKT
  violation exceeds the rounding level of its gradient, f_j = (|A_k|ᵀe)_j /
  w_j, made up of the rounding levels of its own rows, e_i = 10·eps·((n_i +
  1)·(|A_k|·|z| + |`b`|)_i + (|A_k|·σ)_i), plus
  30·eps·(|U_k|·Σ_k·|V_k|ᵀ·|z|)_i for a truncated A_k (n_i: the coefficients
  of row i above the rounding noise; σ_j: the size of z_j in its largest row;
  a normwise level, 10·eps·‖a_j‖₂·(‖|A_k|·|z|‖₂ + ‖`b`‖₂) / w_j ≈ 4.4, kept x
  at 0 in x = 1, y = 10¹⁵ with 0 ≤ x ≤ 2), and accepts a solution when every
  violation is ≤ tol_j = max(`tolerance`·(|A_k|ᵀ(|A_k|·|z| + |`b`|))_j / w_j,
  f_j), instead of one normwise tolerance tol_g = `tolerance`·min(max(1,
  ‖A_kᵀ`b`‖_∞), ‖A_k‖_F·‖`b`‖₂) for both. tol_g hid the violation of a small
  variable next to large ones, and the estimate was reported as *"converged"*
  and *"optimal"*: a table with row totals, column totals and a known diagonal
  all equal to (10⁸, 1, 1, 1) and bounds (0, 2·10⁸), which exclude no feasible
  table, was returned with the three unit cells at 0 (violation 3 < tol_g =
  4.47, ρ = 3.0000001 instead of 0), and `C` = I₂, `b` = (10⁸, 1) with bounds
  (0, 2·10⁸) gave zhat = (10⁸, 0). Such problems, reported as *"converged"* by
  3.0.1, can now end in the CVXR BVLS fallback with a warning or need a larger
  `iteration_limit`. A repeated active set (a cycle) whose point passes the
  verification ends with *"converged"*, and the CVXR BVLS fallback snaps a
  component to a bound within `tolerance` times its own size (3.0.1: times the
  largest component). The result no longer depends on a common rescaling of
  `C` and `b` (before, `C` = c·I₂, `b` = c·(6·10⁷, 1) and bounds (0, 1.2·10⁸)
  gave (6·10⁷, 1) for c = 1 and (6·10⁷, 0) for c = 10⁻⁶). Found in an external
  review.
* In the bounded first step, a free variable whose least-squares value lies
  beyond its bound by less than tol_b, but whose clipping changes a row of A_k
  z by more than its rounding level (|a_ij|·|z_j − bound| > e_i), is fixed at
  the bound and the free problem is solved again; before, it was clipped and
  kept free, which left the other free variables off their optimum (rows x₁ =
  −1, x₂ = 1, x₁ + x₂ = 0, x₃ = 10⁸ with x ≥ 0 gave zhat = (0, 1, 10⁸) and ρ =
  1.414 instead of (0, 0.5, 10⁸) and ρ = 1.225, *"converged"*). The bound
  tolerance is componentwise, tol_b,j = `tolerance`·min_i (|A_k|·|z| +
  |`b`|)_i / |a_ij| (the size of z_j in its smallest row), at least the
  rounding level of its rows, min_i e_i / |a_ij|, instead of
  `tolerance`·max|`b`| / max|`A`·`Z`| for every variable, which accepted a
  step that crossed the bound of a cell of 1 next to 10¹⁵ by up to 1.5·10⁷ and
  clipped it there. Found in an external review.
* The α = 1 polish of Step 2 accepts a polished point only if every row
  satisfies |A_k z − w*|_i ≤ `tolerance`·(|A_k|·|z| + |w*|)_i, plus the floor
  fl_i of the row (the rounding of its unknowns and of a truncated A_k),
  instead of the normwise check of ‖A_k z − w*‖₂, and each variable's bound
  violation within `tolerance` times its own size; a point that fails this
  check has the variables that it fixed in its unmet rows released (not those
  with equal bounds or with coefficients at the rounding noise in these rows)
  and is projected once more, until an active set repeats (at most 21 per
  detection), and a point so reached is accepted only if it meets every row
  and the sign conditions of its multipliers at the rounding level. If no
  polished point meets every row, the one closest to them is returned if it is
  closer than the verified solver solution, which is kept otherwise, with
  `polish` `FALSE`. Before, a small variable within tol_v =
  sqrt(`tolerance`)·s_u of its bound was fixed there and the result was
  accepted, *"optimal"* with `polish` `TRUE`: a 2×2 table with row totals (10⁸
  + 1, 10⁷), column totals (1, 1.1·10⁸) and x ≥ 0 was returned with the column
  total 1 fitted as 0, tables with totals (S, 1, 1, 1) and x ≥ 0 with the
  small totals fitted as 0, and a 4×4 table with a unique solution (a spanning
  tree, the other cells fixed by bounds (0, 0)) with its cells 13.13 and 8.79
  next to 6.3·10⁹ at 0. The active set is detected within sqrt(`tolerance`),
  `tolerance`^(3/4) and `tolerance` times each variable's own size (3.0.1:
  tol_v, sqrt(tol_v·`tolerance`·s_u) and `tolerance`·s_u, in the scale of the
  largest unknowns). Found in an external review.
* Step 2 checks every row of its result, not only ‖A_k z − w*‖₂: the anchor is
  returned without a solver only if each of its components lies within
  `tolerance` times its own size of its bounds and every row satisfies |A_k z
  − w*|_i ≤ (`tolerance` + 30·eps)·(|A_k|·|z| + |w*|)_i + fl_i, and the
  returned z (of a solver, the polish or the anchor) only if every row
  satisfies |A_k z − w*|_i ≤ sqrt(`tolerance`)·(|A_k|·|z| + |w*|)_i + fl_i;
  otherwise zhat, which meets every row, is returned with *"fallback:
  verification failed: a row of A_k·z = w\* is unmet by … times its
  tolerance"* and a warning (after the retries). The floor fl_i =
  10·eps·(|A_k|·σ)_i, plus 30·eps·(|U_k|·Σ_k·|V_k|ᵀ·|z|)_i if singular values
  were discarded, replaces the floor 30·eps·f of the largest rows (55 at
  ‖`b`‖₂ = 8.2·10¹⁵) in every check of a row. Before, x + y = 0, y + z = 1, t
  = 10⁸ with x ≥ 0 (exact solution (0, 0, 1, 10⁸)) was returned as (0, 1/3,
  2/3, 10⁸), which misses the first row by 100 % (but by only 1/3 normwise),
  with ρ = 1/3 from the first step and *"optimal"* for every α; with
  `tolerance` = 10⁻¹², the solvers missed that row by 0.23, 0.245, 0.28 and
  0.287 at α = 0, 0.35, 0.5 and 1, also *"optimal"*. With the rows x₁ + 2x₂ +
  x₃ + x₄ = 23 and 2(x₂ + x₃ + x₄) = 23 next to x₅ + 2x₆ + 2x₇ = 8.2·10¹⁵ (0 ≤
  x₂ ≤ 4, x₃, …, x₇ ≥ 0), every α returned the clipped anchor (4.6, 4, 2.3,
  2.3), which misses both rows by 5.8 (`residual` 8.2), *"optimal"* with
  `status$solver` *"none (anchor feasible)"* and no warning, instead of z* =
  (7.5, 4, 3.75, 3.75). Now every α returns a minimizer that meets these rows
  (the points above for α > 0; at α = 0, the Lasso minimizer is not unique),
  also with `tolerance` = 10⁻¹². Found in an external review.
* Step 2 is solved in the correction y = (u − u_hat)/s_d from the bounded Step
  1 fit u_hat, which meets every row, with s_d = min(‖u_hat − u_a‖∞, s_u), and
  every equality row is divided by its own terms at u_hat (at least
  `tolerance`·(|A_k|·σ)_i; at most s_d times its largest coefficient), instead
  of v = u/s_u with every row divided by one scale f ≈ ‖`b`‖₂; likewise, each
  bound is multiplied by s_d/v_j, v_j = |u_hat_j| (at least `tolerance`·s_u,
  at most s_d), except for OSQP and the first try of SCS, and for 0 < α < 1
  the objective is divided by 1 − α + α·s_d. The absolute tolerances of the
  solver then apply to each row and bound in its own scale. CLARABEL (the
  default solver for α < 1, the retry of OSQP or passed as `solver`) is run
  once more with `static_regularization_constant` = 1e-12 (default 1e-8) if it
  fails, returns *"optimal_inaccurate"* or fails verification, unless this
  option is passed to CLARABEL, and a given SCS is retried once with scaled
  bounds; `status$retry` lists the reasons of all retries. Before, a small row
  next to large ones was met only to about 10⁻⁹·f; a 2×2 table with row totals
  (10⁹ + 3, 10), column totals (10, 10⁹ + 3) and x ≥ 0 was returned at α = 0.5
  as x = (698, 999985768, 8487, 698), *"optimal_inaccurate"*, for (10, 10⁹ −
  7, 0, 10); a 3×4 table with one cell 10⁸ times the others had a `residual`
  of 114.6 at α = 0.5 (*"optimal_inaccurate"*), and fell back to zhat at α =
  0.35 and 0.5 in units of 10⁹; with x + y = 0.5 − 1.5·10⁻⁶ instead of x + y =
  0 in the example of the previous item, the anchor, which misses the first
  row by 10⁻⁶, was returned. These are now met to their rounding (`residual`
  4.5·10⁻⁸ for the 3×4 table at α = 0.5, at most 3.9·10⁻¹⁶ for the last
  example). The Lasso example of the README (Example 4; non-unique minimizers
  with the same objective) returns another optimal solution, and the
  `cv_alpha()` example (Example 6) selects α = 0 in 12 of 20 replications
  instead of 13.
* Step 2 sets a variable that its row holds at a bound to that bound: if w*_i
  lies within the rounding of the row's own terms (plus its floor fl_i) of the
  smallest (largest) value of row i over the bounds, counting only its
  coefficients above sqrt(eps) times its largest one, each variable with such
  a coefficient must lie at the bound that attains it, and the solver's value
  is replaced by that bound if it is within sqrt(`tolerance`) times the
  variable's own size. The solvers leave such variables at their own
  resolution, and the clipped point could miss the row (on the trade table of
  the tests, with the diagonal fixed by bounds (0, 0) and zero rows, cells
  were off their bounds by about 10⁻⁶ at α = 0, 0.35 and 0.5).
* Exact zero rows of `A`·`Z` are left out of A_k: an inconsistent one adds
  b_i² to ρ² and `residual`², and they do not count in the default cutoff,
  which a zero row appended to diag(1, 2.3·10⁻⁸) made discard 2.3·10⁻⁸ (x =
  (1, 0) and ρ = 1 for `b` = (1, 1, 0) instead of x₂ = 4.3·10⁷);
  `sv_discarded` holds min(m, n) − `rank` values, padded with zeros, so that
  it shows a zero for a zero row only while the rows kept are fewer than the
  columns. Found in an external review.
* In the residual-sign refinement (`r` > 1), an entry of e_M counts as 0 if
  |e_i| ≤ `tolerance`·(|`b`_M| + |`M`|·|x|)_i, in the terms of its own row,
  instead of `tolerance`·max(‖`b`‖₂, ‖`M`x‖₂), which zeroed the misfit of a
  small row next to large ones and left its residual sign out of `Q`.
* Step 1 refines the minimum-norm estimate zhat0 and the least-squares
  solutions on the free columns of the bounded first step once in the rows of
  A_k: the residual of every row is solved again with the same pseudoinverse,
  and the correction is kept if no row's residual grows by more than its
  rounding, 10·eps·(n_i + 1)·(|A_k|·|z| + |`b`|)_i. The SVD and the basis U_k
  mix the rows at the rounding level of the largest ones, so that the accuracy
  of small rows depended on the BLAS: with OpenBLAS, pyclsp 5.0.1 met the rows
  of 23 of the previous examples next to a row of 8.2·10¹⁴ only to x₁ = 7.440
  instead of 7.5, while rclsp 3.0.1 with the BLAS of its tests met them
  exactly at 8.2·10⁹. The correction lies in the range of the pseudoinverse,
  so that zhat0 stays the minimum-norm solution. Found in an external review.
* Step 2 with a diagonal `Z` polishes a verified solver solution (for α = 1,
  after the polish on its active set) to the exact minimizer by a primal
  active-set method whose tolerances are those of each row, variable and
  optimality condition (README, *Exact polish*; its linear programs are solved
  by `highs::highs_solve()`); the polished point is kept only if it meets
  every row in its own terms, the normwise checks of the solution, and its
  objective is not larger than that of the solver solution, else the solver
  solution is kept, with `status$polish` `FALSE`. Before, the solver met the
  optimality conditions only relative to the largest terms: x + y = 3 with 0 ≤
  x ≤ 2, y ≥ 0, next to an independent block with the total 2·10⁸, gave (x, y)
  = (1.31, 1.69) at α = 0 and (0, 2073.7) at α = 0.35 (*"optimal_inaccurate"*,
  `residual` 2075) instead of (1.5, 1.5) (found in an external review); at α =
  1, the polish on the active set fixed x₂ of `C` = [[1, 1, 0, 1], [0, 1, 1,
  0]], `b` = (S + 27, 54 − S), −20 ≤ x₂ ≤ 70, x₄ ≤ 0 at its bound −20 instead
  of 27 for S = 10¹⁰, *"optimal"* (at α = 0.35, the fit fell back to zhat).
  Both are now exact for every α.
* `cv_alpha(refit = TRUE)` refits with the `cond_tolerance` of the fit instead
  of resetting it to the default, which changed κ(`A`) and the sensitivity
  bands (e.g. 4.417 → 8.342 with `cond_tolerance = 0.2`) and later `corr()`
  refits. The refits of `ttest(simulate = TRUE)` and the fold fits of
  `cv_alpha()` pass it as well. Found in an external review.
* The refits of `corr()`, `ttest(simulate = TRUE)` and `cv_alpha()` reuse the
  CVXR solver and its options (`solver_args`); before, they used the default
  solver, so that e.g. a Lasso fit with `solver = "SCS"` was refitted by
  `cv_alpha(refit = TRUE)` with CLARABEL and could return another of its
  minimizers. Options given without `solver` are reused only at an α with the
  same default solver (OSQP for α = 1, CLARABEL for α < 1), since the settings
  of one solver are rejected by another; options that the solver of a refit
  rejects by their name (R's "unused argument", in any language of the
  session) are dropped for the refits, and `solver` is kept; other errors
  (e.g. for a value out of range) still make the refits fail.
* A complex endpoint in `bounds` at any depth of a list of pairs (also with a
  zero imaginary part) signals "bounds must be real, not complex." (before,
  only a complex `bounds` or pair was rejected, with the message for malformed
  `bounds`), and lo = `Inf` or hi = `-Inf`, which admit no finite value and
  failed later ("Pseudoinverse estimate zhat failed." or an internal R error),
  signal the message for malformed `bounds`. Found in an external review.
* `ttest()`: `p_one_right` is computed as P(T ≥ t)
  (`pt(t, df, lower.tail = FALSE)`) instead of 1 − `p_one_left`, which was 0
  for a large t (e.g. t = 12.9 with `sample_size` = 2000: 0 instead of
  6.2·10⁻³⁷, while `p_two_sided` was 1.2·10⁻³⁶); the help page and the README
  describe `p_one_left` and `p_one_right` as the tail probabilities of the t
  statistic, not as P(nrmse ≤ null mean) and P(nrmse ≥ null mean). Found in an
  external review.
* `rho`, `residual`, `status$eq_error`, `nrmse`, `r2_partial`,
  `nrmse_partial`, the sensitivity bands (`z_lower`, `z_upper`) and the norms
  of `corr()`, `ttest()` and `cv_alpha()` are computed without overflow or
  underflow, each vector scaled by the power of 2 of its largest entry
  (exactly, so that results within the usual range are unchanged bit for bit):
  with `C` = `rbind(1, 0)` and `b` = (s, s), x = s was right, but ρ =
  `residual` = 0 at s = 1e-170 and `Inf` at s = 1e155 (exact: |s|), with no
  warning, and the lower sensitivity band was `-Inf`. Found in an external
  review.
* With `scale = TRUE`, the column lengths of `A`·`Z` are computed without
  overflow or underflow, and so are the column weights of the bounded first
  step and the error in the units of z of Step 2: `C` = [s, 2s] and `b` = s,
  whose scaled minimum-norm solution is x = (0.5, 0.25) for every s > 0, gave
  (0.2, 0.4) at s = 1e-170 (*"optimal"*, no warning) and (0, 0) with `rank` 0
  at s = 1e155, and with `bounds = c(0, NA)`, scaled or not, an internal R
  error ("missing value where TRUE/FALSE needed") at s = 1e155. Found in an
  external review.
* `r2_partial`, `nrmse_partial` and `nrmse` no longer overflow through the
  mean or the standard deviation of `b` (`b`_M): with `M` = `rbind(1, 0, 0)`
  and `b` = s·(0.75, 0.6, 0.5), the three were `NaN` at s = 1e307 and 1e308
  (now −18.26, 4.389 and 4.389, as at s = 1). `b`_M and its residuals are
  divided by one power of 2 before the mean and the squares (exactly, so that
  results in range are unchanged). Found in an external review.

# rclsp 3.0.1

Version 3.0.1 fixes the defects found in an external review of version 3.0.0
(as pyclsp 5.0.1).

## Changed
* Documentation: the README, the help pages (roxygen) and the comments were
  fact-checked and restyled (shorter paragraphs and lists); the code, the
  comments and the examples are wrapped at 80 characters. No change in
  behavior.

## Fixed
* The bound tolerance of the bounded first step no longer has a floor of 1:
  it is `tolerance`·max|`b`| / max|`A`·`Z`| in the units of z (`tolerance`
  if `b` = 0) instead of `tolerance`·max(1, max|`b`| / max|`A`·`Z`|), which
  was absolute for data in small units (e.g. a table in units of 10⁻⁹), so
  that the bounded first step no longer depends on the units of the data (at
  α = 1, nor does the estimate; for 0 < α < 1, the elastic-net estimate of
  Step 2 depends on the units, since its L1 and L2 terms scale differently).
  Found in an external review.
* With `zero_diagonal = TRUE`, a `b` with more entries than the rows of `C`
  and `M` raises an error ("b must have … rows (C and M; the … zero-diagonal
  rows are appended), got ….") instead of dropping the surplus entries
  without notice. Found in an external review.
* `corr()` refits with the `cond_tolerance` of the fit (new attribute
  `cond_tolerance`) instead of the default, so that the condition numbers of
  the deletion fits use the cutoff of the baseline. Found in an external
  review.
* The error for an invalid `Z` says whether its shape is wrong or a `Z` of
  the right shape is not symmetric and idempotent (within `tolerance`).
* The check that `Z` is symmetric and idempotent is absolute, within
  `tolerance` (the entries of a projector are at most 1 in absolute value):
  a relative term of 10⁻⁵ (as in numpy's `allclose`) accepted e.g. `Z` =
  0.999995 with `tolerance` = 10⁻¹², whose fit was *'optimal'* with ρ = 0
  and a residual of 5·10⁻⁶. Found in an external review.
* Documentation: the cutoff of the Gram-matrix route is squared on the
  eigenvalues; `fixed` is the final working set of the first step (a free
  variable can also end at a bound); the t-test p-values are descriptive
  (the denominator is the Monte Carlo standard error).

# rclsp 3.0.0

Version 3.0.0 implements the methodology of pyclsp 5.0.0 (the Python
implementation of CLSP) and revises both steps of the estimator.

The preparation of version 3.0.0 — code changes, tests and documentation —
was assisted by Claude (Anthropic), an AI assistant.

## Added
* Runnable examples on the help pages of `canonize()`, `corr()`, `ttest()`
  and `cv_alpha()`. Found in an external review.
* `bounds` argument of `clsp()`: bounds on x as `c(lo, hi)`, a list of pairs
  or an n x 2 matrix (`NA`, `NULL` inside a list pair, or `Inf`/`-Inf` =
  unbounded side; `c(NA, NA)` gives the same results as no bounds). In Step
  1, they are enforced by bounded-variable least squares on A_k
  (Lawson-Hanson / Stark-Parker): from a feasible start, least-squares steps
  on the free columns (pseudoinverse of the columns of A_k in the orthonormal
  basis U_k of its range, with a machine-precision cutoff relative to these
  columns only) are taken up to the first blocking bound, and the fixed
  variable with the largest KKT violation of g = A_k'(A_k z - b) is
  released. The result is verified by the full KKT conditions
  (tol_g = `tolerance` * min(max(1, ||A_k'b||_inf), ||A_k||_F ||b||_2),
  with ||A_k||_F^2 for b = 0, so that rescaling `C` and `b` by a common
  factor does not change the estimate). A repeated free set (cycle
  guard), `iteration_limit` passes or a failed verification switch to a
  bounded least-squares fallback solved with CVXR (CLARABEL, snapped to the
  bounds and re-solved exactly on its free set) with a warning; its solution
  is verified in the same way; if that fails too, the last feasible point is
  kept with a warning. In Step 2, the bounds are imposed as constraints.
* `slack_sign` argument: restricts the slack variables of the `S` block to be
  >= 0 (S_ii = +1 encodes <=, S_ii = -1 encodes >=), enforced in the same way
  as `bounds`; the residual slacks (`Q`) are never constrained.
* `scale` argument (column equilibration, default `FALSE`): both steps are
  solved for A Z D with D = diag(1 / ||(A Z)_j||_2) in u = D^-1 z, and
  z = D u is returned; requires a diagonal (0/1) `Z`.
* Validation of `bounds` (lo <= hi, no `NaN`, 1 or n pairs); bounds or
  signed slacks require a diagonal (0/1) `Z`, and bounds that exclude 0 on a
  coordinate excluded by `Z` signal an error.
* Validation of the inputs: `NA`, `NaN` or `Inf` in `C`, `S`, `M`, `b` or
  `Z` signal an error ("C, S, M, b and Z must be finite (no NaN or inf)")
  before the SVD; `rcond` must be `NULL`, `TRUE`, `FALSE` or a finite
  number in [0, 1) and `tolerance` a finite positive number (before, `rcond =
  NaN` signaled "missing value where TRUE/FALSE needed").
* All errors are conditions of class `c("clspError", "error", "condition")`
  (documented in `?clspError`), with the messages of pyclsp's `CLSPError`.
* New fields of the fitted object: `A_base` (A without Q), `spec` (inputs of
  the fit specification), `S_idx` (column range of the `S` block), `bounds`,
  `x_lb`, `x_ub`, `slack_sign`, `scale`, `zhat0` (unbounded Step 1 estimate
  A_k^+ b, the anchor of Step 2), `rank` and `sv_discarded`, `fixed` and
  `fixed_at`, `r_max`, `rho` (smallest residual norm ||b - w*||_2 within the
  numerical range of A), `residual` (||b - A z||_2), `status`,
  `rmsa_failures`, `nrmse_ttest_key`, `nrmse_ttest_failures`,
  `cv_alpha_result`.
* `status` (named list) with the elements `step1` (`"converged"`,
  `"bvls fallback"` or `"not converged: <reason>"`), `rho` (`"pinv"`,
  `"bvls"` or `"skipped"`), `final` (solver status, `"fallback: <reason>"`
  or `"skipped"`), `solver` (`"none (anchor feasible)"` if no solver was
  needed), `retry`, `polish`, `tol_v`, `kkt_error`, `scale`, `bound_error`
  and `eq_error`.
* Verification of Step 2, with separate tolerances for the bounds and the
  equality rows: a solution is accepted only if its bound violation is
  <= tol_v = sqrt(`tolerance`) * s_u, where
  s_u = ||zhat||_inf (else ||zhat0||_inf) is the scale of the unknowns (in
  u = D^-1 z with `scale = TRUE`; 1 if both are 0), if, after clipping to
  the bounds, ||A_k z - w*||_2 <= sqrt(`tolerance`) * f, where
  f = min(max(1, ||b||_2), max(||b||_2, || |A_k| |zhat| ||_2)) is the scale
  of the terms of the equality rows (b = 0 included; the equality rows
  passed to the solver are divided by f), and if its objective does
  not exceed that of zhat (which is feasible) by more than
  sqrt(`tolerance`) * max(f(zhat), `tolerance` * (s_u + s_u^2)). The program
  is solved in v = u / s_u. The estimate thus does not depend on the units
  of `C` and `b` (README, Limitations, for the exceptions); the check is
  applied once more to the returned z on every path (solver, polish,
  feasible anchor), and `status$tol_v` reports the bound tolerance.
* Active-set polish of the Step 2 solution for alpha = 1: the variables of a
  verified solver solution at a bound are fixed, and the projection of the
  anchor on the remaining variables subject to A_k z = w* is solved exactly;
  the polished point is kept only if its bound violation, ||A_k z - w*||_2
  and the sign violations of the bound multipliers (KKT; a small linear
  program solved by HiGHS via CVXR if the multipliers are not unique) are
  <= `tolerance` * s_u (||A_k z - w*||_2: `tolerance` * f)
  (`status$polish`).
* `cv_alpha()` generic and method: K-fold cross-validation of alpha over the
  `M` rows (the `C` rows are never held out), returning the mean and standard
  deviation of the prediction RMSE for each alpha, the best alpha (ties:
  alpha = 1), whether the result is informative with a reason, the validity
  of every alpha, the failed fold fits and a log of all fold fits; a failed
  fold fit is retried once with CLARABEL; `refit = TRUE` returns the model
  refitted with the best alpha as `model`.
* `solver = ...` in `...` of `clsp()` selects another CVXR solver for Step 2.
* `summary()`: new entries `x_bounds`, `slack_sign`, `n_fixed`, `scale`,
  `rank`, `rho`, `residual`, `status` and `r_max`, printed as *Bounds (x)*,
  *Slack sign (S >= 0)*, *Fixed variables*, *Column scaling* and `rank`, and
  a *Step 2 retry* line if Step 2 was retried with CLARABEL.
* `ttest()`: validation of `sample_size` (a whole number >= 2);
  `distribution` may also be `"normal"`, `"uniform"` or `"laplace"`; `NaN`
  p-values with a warning if the null sample has zero variance or an NRMSE is
  not finite (sd(b) = 0); result element `failures`.
* `corr()`: result elements `rmsa` (total RMSA) and `failures`.
* Test suite ported from pyclsp 5.0.0 (references computed independently,
  including a BVLS benchmark against the exact bounded least-squares
  solution; fault injection with mocked solver calls).
* README with a description of the method, eleven runnable examples, a user
  reference, warnings and troubleshooting, limitations, the R-specific
  differences and citation.

## Changed
* Every error message is a full sentence ending with a period (e.g.
  "problem must be a string.", "C, S, M, b and Z must be finite (no NaN or
  inf)."), as in pyclsp 5.0.0; the README tables quote them accordingly.
  Found in an external review.
* Step 1 is computed from one SVD of A Z, as zhat0 = A_k^+ b, equivalent to
  the Bott-Duffin form (Z A'A Z)^+ Z A'b without squaring the condition
  number of A Z.
* One numerical-rank policy: A_k, A Z with the singular values
  <= `rcond` * s_max set to zero, is used in the Step 1 estimate, in the
  bounded least-squares problem and its KKT check, for w* and rho, and in the
  Step 2 constraint. `rcond = FALSE` (default) applies
  sqrt(max(dim(A)) * eps); `TRUE` applies `tolerance`.
* `Q` (for `r` > 1) is built as diag(-sign(e_M)) from the model-row residual
  e_M = b_M - M x, and entries with
  |e_i| <= `tolerance` * max(||b||_2, ||M x||_2) are treated as exact zeros.
* The fit specification and A without Q are stored; the refits of `corr()`,
  `ttest(simulate = TRUE)` and `cv_alpha()` start from `A_base` and use the
  fitted settings (`final`, `alpha`, `r`, `rcond`, `Z`, `tolerance`,
  `iteration_limit`, `bounds`, `slack_sign`, `scale`). The warnings of the
  individual refits of `corr()` and `ttest(simulate = TRUE)` remain
  suppressed, but the refits whose Step 1 did not converge or whose Step 2
  fell back to `zhat` are counted and reported by one summary warning (count
  and reasons).
* Step 2 is solved subject to A_k z = w*, the fitted vector of the (bounded)
  least-squares problem of Step 1, instead of A z = b, and is anchored at
  `zhat0`; its residual equals rho for every alpha, and for alpha = 1 and
  Z = I it is the minimum-norm (bounded) least-squares solution.
* If the anchor is feasible, i.e. the bound violation and
  ||A_k z - w*||_2 are <= `tolerance` * s_u and <= `tolerance` * f,
  respectively, both for z = zhat0
  (u0 = D^-1 zhat0 with `scale = TRUE`) and for zhat0 clipped to the bounds,
  Step 2 returns the clipped anchor without calling a solver (checking the
  clipped anchor prevents a large fit error when a bound cuts off a tiny
  component of a large column, e.g. C = [1e8, 1], b = 1, x1 = 0): the
  objective is 0 there, so it is the minimizer for every alpha (unique for
  alpha > 0). `status$final` is then `"optimal"` and `status$solver`
  `"none (anchor feasible)"`.
* Step 2 falls back to `zhat` with a warning stating the reason whenever the
  solver raises an error, returns a status other than optimal or
  optimal_inaccurate, or the solution fails verification.
* Solvers: CLARABEL for the Elastic Net (instead of SCS) and for the Lasso
  (instead of ECOS, as in pyclsp 5.0.0); OSQP for alpha = 1
  with `eps_abs = eps_rel = 1e-10` and `max_iter = 100000` (unless given),
  retried once with CLARABEL if it fails, is inaccurate or fails
  verification (not if `solver =` is given). A successful retry issues no
  warning (it is recorded in `status$retry`); if the retry fails, a verified
  `"optimal_inaccurate"` OSQP solution is kept. CVXR's warning "Solution
  may be inaccurate" is suppressed around the Step 2 solves (the solution is
  verified).
* `alpha` is a single value in [0, 1]; `NULL` means alpha = 1; the endpoints
  are exact (`alpha == 0`, `alpha == 1` instead of `all.equal()`).
* `final` and `rcond` default to `NULL` in `clsp()` (the initial values
  `TRUE` and `FALSE`).
* The rows of `C` are documented as least-squares rows; only `bounds` and the
  sign of the `S` slacks are enforced exactly.
* `ttest(partial = TRUE)` with the bootstrap resamples the model-row residual
  b_M - M x; `nrmse_partial` and `r2_partial` are `NaN` without `M` rows.
* NRMSE is `Inf` and R^2 `NaN` if sd(b) = 0 (instead of `NA`); the degeneracy
  checks use sd > 0 instead of `all.equal(., 0)`, so they are
  scale-invariant.
* Sensitivity bands are z -/+ |z| kappa(A) ||b - A z||_2 / ||b||_2 and are
  documented as heuristic.
* `ttest()` and `cv_alpha()` restore the random number generator state of
  the session after sampling.
* `print()` of a fitted object shows `x`, `y` and the main statuses.
* README: the opening paragraph no longer says that the correction "ensures
  numerical stability"; it says that `rcond`, the condition-number
  diagnostics and the verification make ill-conditioning visible and
  controllable without removing it, and a new Limitations entry shows the
  sensitivity with `M` = diag(1, 1e-6). The plain-terms description of
  Step 2 names its anchor: the unbounded pseudoinverse estimate `zhat0`, not
  the bounded Step 1 fit (found in an external review).
* Imports: `stats`, `utils`, `CVXR (>= 1.9.3)` (tested with CVXR 1.9.3
  and S7 1.0.0); Suggests: `testthat (>= 3.1.7)`.

## Fixed
* The declared `CVXR (>= 1.8.2)` admitted CVXR 1.8.2 together with the
  current S7 1.0.0, a combination in which `CVXR::Variable()` itself fails
  ("`_parent` must be an instance of <CVXR::Leaf>, not <S7_object>."), so
  that every second step fell back to zhat with a warning (e.g. x = (0,
  2.5) instead of (0.5, 2.25) for `C = matrix(c(1, 2), 1)`, `b = 5` and
  `bounds = list(c(0, .5), c(0, Inf))`). The floor is now CVXR 1.9.3,
  which works with S7 1.0.0; a regression test checks the bounded Ridge
  fit. Found in an external review.
* With an empty canonical system (no rows of `C` and `M`, or no columns),
  the second step passed an empty problem to CVXR, which signaled
  "Shape dimensions must be positive." under bounds, and the fit fell back
  to zhat with a warning. Without equality rows, the objective is
  separable and the anchor clipped to the bounds is the exact minimizer:
  it is returned without a solver (`status$solver = "none (no equality
  rows)"`), as in pyclsp. Found in an external review.
* README: the Step 2 section stated that `status$final` is never
  "optimal" with `eq_error` > `tol_v`, and the explanation of Example 4
  called `tol_v` the tolerance of the equality rows; these are verified
  against tol_ve = sqrt(tolerance)·f in the units of `b`, while `tol_v` is
  the bound and solution-space tolerance in the units of z (with `C` and `b`
  in units of 1e8, an "optimal" fit has `eq_error` = 0.030 > `tol_v` =
  3.1e-4). The three tolerances are now distinguished, Example 4 prints
  `bound_error <= tol_v`, and the `tol_v` entry of the status table names
  tol_ve. Found in an external review.
* The alpha = 1 polish accepted a point that was feasible and satisfied the
  KKT sign checks but had a larger objective than the verified solver
  solution: a near-null direction of the free columns (e.g. two almost
  equal columns) moved z_F far along it (in pyclsp with the PyPI wheels on
  macOS, a bounded Ridge objective of 0.093594 became 0.557415, reported as
  "optimal"; not reproduced in R). The polished point is now kept only if
  its objective is not larger than that of the solver solution (up to the
  tolerance of the comparison with zhat), as in pyclsp 5.0.0. Found in an
  external review.
* The checks of factors, dates and complex values looked only at the outer
  object and its elements: `b = list(list(as.Date("2026-01-01")), ...)`
  gave the days since 1970, `list(list(factor(...)))` the level codes
  (2, 1), and `list(list(1 + 2i), ...)` lost its imaginary part with only
  R's coercion warning. They now apply at any depth of a list or a data
  frame, with the same messages ("b must be numeric, not a factor.",
  "b must be numeric, not a date or time (convert it to numbers
  explicitly).", "b must be real, not complex."). Found in an external
  review.
* Step 2 left the subspace of `Z` (as in pyclsp 5.0.0): since A_k vanishes
  outside the range of `Z`, the coordinates excluded by `Z` were free in
  A_k z = w*, and the solver left them at its accuracy multiplied by s_u.
  With `C` = 1e12 * matrix(c(1, 1), 1), `b` = 1e12, `Z` = diag(c(1, 0)),
  0 <= x <= (0.5, 1), `scale = TRUE` and alpha = 0, the solver noise of
  6e-13 in v = u / s_u (s_u = 5e11, the excluded zero column has d = 1)
  gave x = (0.5, 0.3026) and `residual` = 1.97e11 instead of (0.5, 0) and
  5e11 (alpha = 0.5: x_2 = 0.4872), reported as "optimal" without a
  warning; in units of 1, x_2 was 9.8e-10. `zhat0`, `zhat` and `z` (the
  solver solution before its verification) are now projected onto the
  range of `Z` (the coordinates with Z_jj = 0 of a diagonal `Z` are set to
  exactly 0, otherwise Z u), which does not change the fit. Found in an
  external review.
* `solver` (passed in `...`) was used unchecked: `c("OSQP", "CLARABEL")`
  signaled "the condition has length > 1" and `NA` "missing value where
  TRUE/FALSE needed" (also through rtmpinv, rtmpinvi and rlppinv); a
  `solver` that is not one string now signals a `clspError` ("solver must
  be NULL or the name of a CVXR solver (a string)"). A name that is not
  installed still leads to the fallback to zhat with a warning. Found in an
  external review.
* Dates and times became their days or seconds since 1970 (`b =
  as.Date(c("2026-01-01", "2026-01-02"))` gave x = (20454, 20455), the same
  dates as `POSIXct` (1767225600, 1767312000)), and a `difftime` its count
  in its units; a `Date`, `POSIXct`, `POSIXlt` or `difftime`, also in a
  list or a data frame, as `C`, `S`, `M`, `Q`, `b` or `Z` now signals a
  `clspError` ("b must be numeric, not a date or time (convert it to
  numbers explicitly)."). Found in an external review.
* `canonize()` called directly accepted `NaN` and a `b` with fewer rows
  than `A` (it returned `A` with two rows and `b` with one); only `clsp()`
  checked them. `canonize()` now signals a `clspError` itself ("C, S, M, Q
  and b must be finite (no NaN or inf)", "The matrix A and vector b must
  have the same number of rows: ..."). Found in an external review.
* Two tolerances followed the scale of `b` but not that of `A`, so that `C`
  and `b` in large units changed the estimate (as in pyclsp 5.0.0; found in
  an external review). The bound tolerance of the bounded Step 1,
  `tolerance` * max(1, max|b|), is in the units of z only if `A` has no
  units (e.g. a table of 0/1): with `C` = rbind(c(2, 2, 1), c(-1, -1, 0)) *
  1e9, `b` = c(-3, 2) * 1e9 and -0.3 <= x <= 0.9, it was 44.7, the bound
  violations of the free-set steps went undetected, and Step 1 returned
  (-0.3, -0.3, 0.9) (squared residual 9.25 instead of 4.21) with a warning;
  it is now `tolerance` * max(1, max|b| / max|A Z|), unchanged for a matrix
  of 0/1. The equality rows of Step 2 were divided by f only for f < 1: in
  units of 1e6, the solver returned "optimal_inaccurate" with the Ridge
  objective 0.5574 instead of 0.0936 (Lasso: 1.2212 instead of 0.5739),
  and the point passed the verification and the comparison with zhat
  without a warning; they are now divided by f also for f > 1. The Lasso
  example of the README (alpha = 0, a non-unique minimizer with the same
  objective) now returns another optimal solution, as in pyclsp, the
  `cv_alpha()` example selects alpha = 0.25 in 2 of 20 replications
  instead of 1, and the test of a loose bound allows ||Ax - b|| <= 5e-9 for
  the Lasso. The nine reference comparisons of the external review that
  failed at 1e12 pass.
* `m` and `p` of a general problem (which only shape x) were used
  unchecked: `m = 3` for two variables returned a 3 x 1 `x`, `m = TRUE` a
  1 x 1 `x`, `m = 2.5` and `m = "2"` were accepted, and `m = "bad"`
  signaled "invalid 'nrow' value"; they must now be positive whole numbers
  whose product (or `m` or `p` alone, a divisor) matches the number of
  columns of `C` and `M` (else a `clspError`). A `Q` of `canonize()` with
  other rows than `M` failed in `cbind()` ("M and Q must have the same
  number of rows: 0 vs 2"), the `threshold` of `corr()` was not checked
  (`NaN`, strings and lists selected no row, a complex number failed in
  `>=`; now "threshold must be a finite number."), factors became their
  level codes (`b = factor(c("red", "blue"))` was read as 2, 1; now "b must
  be numeric, not a factor."), `iteration_limit = 1e300` became `NA` in
  `as.integer()` and failed in `seq_len()` (it is now stored as
  `.Machine$integer.max`, i.e. no practical limit, as in pyclsp), and `b` =
  0 gave sensitivity bands of `NaN` (0 * Inf; now -Inf and Inf). Found in an
  external review.
* `cv_alpha()` accepted a matrix of candidates (flattened by column, e.g.
  `matrix(c(0, 0.5, 0.25, 1), 2)` gave 0, 0.5, 0.25, 1) and a list with
  logical values (`list(TRUE, 0.5)` gave 1, 0.5); `alphas` must now be a
  flat sequence (a numeric vector, also `alphas = 0.5`, or a list of single
  numbers), and matrices, lists of vectors and logical values signal a
  `clspError`, as in pyclsp 5.0.0, which accepted nested sequences, arrays
  of other dimensions and booleans. Found in a rerun of an external stress
  test.
* Step 2 passed every finite bound to the solver, and a loose bound
  degraded its accuracy: with an upper bound of 1e12 on an inactive
  coordinate and alpha = 0.2, CLARABEL returned the objective 0.034409
  instead of 0.034395 as "optimal" (feasible and better than zhat, so the
  verification accepted it). Since every minimizer satisfies f(z) <=
  f(zhat), hence |z_j - zhat0_j| <= r = min(f(zhat) / (1 - alpha),
  sqrt(f(zhat) / alpha)), the bounds outside zhat0_j +/- (2 r + tol_v) are
  no longer passed to the solver (exact: no minimizer reaches them; the
  verification still checks all bounds). pyclsp 5.0.0 now also solves the
  Lasso with CLARABEL, so that the Lasso examples of both READMEs agree.
  The `cv_alpha()` example changes in the fourth digit (0.4969 instead of
  0.497). Found in a rerun of an external stress test.
* README, help and Limitations: the effect of 0 < alpha < 1 depends on the
  units of x, since the L1 term grows with a factor s and the squared L2
  term with s^2 (with `C` = [[3, 2, 2, -2], [-3, 3, -3, 2]], `b` = (2, -1),
  0 <= x <= 2 and alpha = 0.5, x1 = 0.3956, the Lasso estimate, but
  0.3502, close to the Ridge estimate 0.3492, with `b` and the bounds
  multiplied by 100), so that the `cv_alpha()` candidates between 0 and 1
  are comparable only within fixed units; alpha = 0 and alpha = 1 do not
  depend on the units. pyclsp 5.0.0 now also rejects a logical `alpha`, as
  rclsp does. Found in a review of the `cv_alpha()` candidates.
* In the preparation of 3.0.0, the absolute floor of the KKT tolerance
  (`tolerance` * max(1, ||A_k'b||_inf)) let the bounded Step 1 stop at a
  bound for data in small units: min over 0 <= x <= 2 of (1e-4 x - 1e-4)^2
  returned x = 0 instead of 1 with status "converged"/"optimal" and no
  warning, and Step 2 verified ||A_k z - w*||_2 against an absolute
  tolerance, also for b = 0 (1e-10 x1 - 1e-10 x2 = 0 with 1 <= x1 <= 2,
  0 <= x2 <= 2 returned (1, 0) instead of (1, 1) as "optimal"). Both are
  now relative to the scale of `C` and `b` (see Added); the results are
  unchanged whenever ||A_k||_F ||b||_2 >=
  max(1, ||A_k'b||_inf) and ||b||_2 >= 1. Found in an external review.
* In the preparation of 3.0.0, three more absolute tolerance floors made the
  estimate depend on a common rescaling of `C`, `S`, `M` and `b` (found in
  an external review and reproduced on random signed-slack problems with
  x >= 0, factors 1e-6 to 1e-12):
  - the residual-sign cutoff of `r` > 1, `tolerance` * max(1, ||b||_2),
    set every entry of e_M to zero for small data, so that `Q` changed (x
    changed by up to 1.8 with status "converged"/"optimal"); it is now
    `tolerance` * max(||b||_2, ||M x||_2);
  - with `scale = TRUE`, the bound tolerance of the bounded Step 1,
    `tolerance` * max(1, max|b|), was applied in u = D^-1 z, whose units
    follow the data, so that the bounds were ignored and Step 1 did not
    converge (x changed by up to 0.38, "not converged: KKT error ..."); it
    is now converted to u (divided by d); without `scale`, it is unchanged;
  - the bound tolerances of Step 2 (tol_v, the anchor and polish checks)
    are now relative to the scale of the unknowns,
    s_u = ||zhat||_inf (else ||zhat0||_inf), and the Step 2 program is
    solved in v = u / s_u (with the same minimizer), so that the absolute
    tolerances of OSQP and CLARABEL apply to a problem of order 1 (the
    bounds are not used: in an intermediate version, a bound of 1e12 set
    s_u = 1e12, and with alpha = 0.5 an objective of 1403.8 instead of
    0.1762 was returned as "optimal"; found in a second external review).
  The CVXR bounded least-squares fallback of Step 1 is solved in the same
  rescaled variables, with its rows divided by their scale: its fixed
  CLARABEL tolerances (1e-12) were meaningless for data of order 1e-12, so
  that its result could differ from that of scipy's BVLS in pyclsp (in the
  external review, (1, 0.2) instead of the exact (1, 0.4)). Multiplying
  `C`, `S`, `M` and `b` by a factor from 1e-12 to 1e4 now leaves x unchanged (to
  1e-6) for `r` = 1 without `scale` and, for alpha = 0 and alpha = 1,
  with `scale = TRUE` and for `r` > 1 with `scale = TRUE`, and rclsp and
  pyclsp agree to 4e-11 on these problems. For `r` > 1 and
  `scale = FALSE`, the estimate still depends on the units, since `Q` has
  entries +-1, and so does the Elastic Net (0 < alpha < 1) with
  `scale = TRUE`, whose L1 and squared L2 terms scale differently in u
  (README, Limitations). The default tol_v
  changes (e.g. 4.6e-4 -> 8.8e-5 in README Example 11), and the README
  Lasso examples (alpha = 0) return another of the equally optimal
  solutions (same L1 objective).
* A Step 2 solution that passed the verification could still be far from
  the minimum, since the verification checks only feasibility. The
  objective of the returned z is now compared with that of zhat, which is
  feasible for the program: if it is larger by more than
  sqrt(`tolerance`) * max(f(zhat), `tolerance` * (s_u + s_u^2)), the result
  is rejected (retry, then fallback to zhat with a warning). Found in a
  second external review.
* `cv_alpha()` reported `informative = TRUE` when every alpha predicted the
  held-out rows exactly: the tie threshold `tolerance` * RMSE(alpha = 1)
  was 0 for an RMSE of 0, so that rounding differences selected an alpha.
  The threshold is now `tolerance` * max(RMSE(alpha = 1), rms(b_M)). Found
  in a second external review.
* The KKT check of the bounded Step 1 compared the raw gradient
  a_j'(A_k z - b) of every column with one threshold tol_g, so that a short
  column could be overlooked although it fits `b`: with C = [1, -1e-9],
  b = -1 and 0 <= x <= 1e12, (0, 0) was returned with residual 1 and status
  "converged"/"optimal" instead of (0, 1e9). The gradient of column j is
  now divided by its length relative to the longest column,
  w_j = ||a_j||_2 / max_k ||a_k||_2, so that the check does not depend on
  the units of a single column (for columns of similar length, tol_g is
  unchanged; `status$kkt_error` reports the weighted violation). The scale
  f of the Step 2 equality rows is now max(||b||_2, || |A_k| |zhat| ||_2),
  the size of the terms of the rows, instead of the upper bound
  ||A_k||_F ||zhat||_2. Found in a third external review.
* Malformed options signaled internal R errors or were accepted after
  coercion: `cond_tolerance = "bad"`, `NaN` or `numeric(0)` (`kappaA` =
  `NA`), a matrix or `NA` for `final`, `slack_sign`, `scale` or
  `zero_diagonal`, `problem = numeric(0)` or `c(1, 2)` ("argument is of
  length zero", "the condition has length > 1"), and a complex or
  fractional `r`. They now signal a `clspError`, as in pyclsp. Found in a
  third external review.
* Step 2 checked the equality rows only in the units of `b`, so that along
  a small singular value sigma a large error delta in z, which changes
  A_k z by only sigma * delta, passed the verification: for a full-rank
  3 x 3 system with sigma_min = 8.8e-8 and 0 <= x <= 2, the unique solution
  (0, 0.663, 0) was returned with x3 far from 0 for alpha = 0 and 0.5 and
  reported as "optimal". The error is now also checked in the units of z,
  ||A_k^+ (A_k z - w*)||_2 <= tol_v (on the anchor, the solver results and
  the returned z), so that such a result is retried and falls back to zhat
  with a warning. The scale s_u of the Step 2 tolerances and variables is
  now ||zhat||_inf (else ||zhat0||_inf, else 1), since zhat0 is huge along
  a small singular value. Found in an external stress test.
* `canonize()` called directly with `problem = numeric(0)`, and
  `folds = 1e300` or `sample_size = 1e300` (`as.integer()` gave `NA`),
  signaled internal R errors; they now signal a `clspError` (`folds` and
  `sample_size` at most `.Machine$integer.max`). The score matrix of
  `cv_alpha()` is no longer allocated for more folds than M rows. Found in
  an external stress test.
* An unevaluated expression passed as an argument (e.g.
  `C = quote(x)`) was evaluated by `do.call()`: `quote(unknown_symbol)`
  signaled "object 'unknown_symbol' not found", and `C = quote(diag(2))`
  was run as code and accepted. `clsp()` now signals the `clspError` "C
  must be data, not an unevaluated expression." for every argument,
  including those in `...`. Found in the rerun of an external stress test.
* Complex `C`, `S`, `M`, `b`, `Z` or `bounds` were made real with a
  coercion warning (b = c(1+2i, 3+4i) gave x = (1, 3)); an empty bounds
  list (`list()`) was treated as "no bounds"; a ragged list for `C`
  signaled an internal R error; and `ttest()`/`cv_alpha()` passed
  `seed = "bad"` to `set.seed()` (internal error) and read `reset`,
  `partial`, `simulate` and `refit` with `isTRUE()`, so that "no" was
  silently `FALSE`. All of these now signal a `clspError`, as in pyclsp
  (also on a refit with a new `b`). Found in a fourth external review.
* README, Limitations: the default cutoff sqrt(max(dim(A)) * eps) grows
  with the number of rows, so duplicating rows can discard a direction
  near the cutoff; a numeric `rcond` compares fits of different sizes on
  the same numerical range.
* A non-numeric, non-finite, fractional or non-positive `iteration_limit`
  was coerced by `as.integer()` (`NA` led to an internal error); it now
  signals the `clspError` "iteration_limit must be a positive whole
  number.", as in pyclsp.
* `rcond = NaN` signaled the internal error "missing value where TRUE/FALSE
  needed"; invalid `rcond` and `tolerance` now signal a `clspError`.
* `r` > 1 changed the estimate of consistent systems, because rounding-level
  residuals produced arbitrary signs in `Q`.
* `zero_diagonal = TRUE` merged and sorted the rows of `M` and the rows
  x_kk = 0 by their coefficients (`duplicated()`): a known diagonal cell in
  `M` removed its soft row x_kk = 0, repeated rows of `M` were reduced to
  one, and the order of the rows of `M` and b_M changed. All rows are now
  kept in order.
* alpha values close to, but different from, 0 or 1 were treated as Lasso or
  Ridge, and out-of-range values were clipped to [0, 1] silently.
* Right-hand sides with a small scale were treated as degenerate (NRMSE
  `NA`).
* Band endpoints were reversed for negative components (z (1 -/+ dz)).
* The diagnostic refits of `corr()` and `ttest()` ignored the fitted `r`.
* The partial bootstrap resampled rows of A z - b, which include the residual
  slacks for `r` > 1, instead of b_M - M x.
* Step 2 solutions with a non-optimal status were accepted without
  verification.
* `r` > 1 with sd(b) = 0 signaled "missing value where TRUE/FALSE needed"
  (the NRMSE was `NA`); the NRMSE is now `Inf` and the iteration stops when
  it is `Inf` in two successive iterations.
* Passing `solver = ...` to `clsp()` made Step 2 fall back (the argument was
  passed to CVXR twice).
* `problem = "ap"` without `m` or `p` did not signal "Both m and p must be
  specified."; the divisibility messages lacked "=".
* Without `C` rows, `kappaC` and `kappaB` were computed from the first `M`
  row.
* Non-finite inputs raised errors of the SVD instead of a clear message.
* `corr()` of a model with a single constraint row signaled "SVD did not
  converge": deleting the only row leaves an empty system, now refitted
  as such, so that the correlogram is empty (as in pyclsp).
* Fractional, non-positive, missing or non-scalar `m`, `p`, `i` and `j`
  were truncated by `as.integer()` (e.g. `m = 2.9` was taken as 2); they
  now signal "<name> must be a positive whole number."
* A fit that called a CVXR solver advanced the session's random-number
  state; `.Random.seed` is now restored after every CVXR solve.

## Removed
* The normal-equations form of Step 1, (Z A'A Z)^+ Z A'b.
* The selection of alpha by NRMSE: vectors of `alpha` candidates and the
  error rule for `alpha = NULL` (all alpha attain the same residual); use
  `cv_alpha()`.
* SCS as the Elastic Net solver; the imports `Matrix` and `methods`.

## Breaking
* CVXR >= 1.9.3 is required (CVXR 1.8.2 fails with S7 1.0.0).
* `rcond` is applied to the singular values of A Z (previously to those of
  Z A'A Z); a numeric `rcond` therefore has a different effective cutoff.
  The default is equivalent to the previous default. The truncated A_k is
  used in both steps.
* Step 2 is constrained by A_k z = w* instead of A z = b (both coincide for
  consistent systems without bounds and discarded singular values) and is
  anchored at `zhat0`; it keeps the components outside the range of `Z` at
  the anchor.
* `alpha = NULL` means alpha = 1 instead of the NRMSE error rule, and a
  vector or list of candidates signals an error ("alpha must be a single
  value in [0, 1]; selection by NRMSE was removed in 5.0.0 — use
  cv_alpha()"); invalid values (`NA`, `NaN`, `Inf`, non-numeric, out of
  [0, 1]) signal an error instead of being clipped or skipped.
* `Q` is constructed from the model-row residual b_M - M x (with a rounding
  tolerance), which changes the results of `r` > 1.
* `zero_diagonal = TRUE` appends the rows x_kk = 0 to `M` without merging or
  sorting.
* All errors are `clspError` conditions; warnings have the texts of pyclsp.
* NRMSE and R^2 of degenerate cases are `Inf`/`NaN` instead of `NA`.
* `corr()` returns the additional elements `rmsa` and `failures`, `ttest()`
  the element `failures`; `summary()` returns the settings and statistics of
  pyclsp's summary (without the vectors `zhat`, `z`, `x`, `y`); the
  diagnostic refits use the fitted settings, so `corr()` and `ttest()`
  results can differ from 2.0.1.

# rclsp 2.0.1

## Changes
* Removed the upper bound on the CVXR version (`CVXR (< 1.9.0)`).

# rclsp 2.0.0

## Changes
* Achieved alignment of the R implementation with the Python implementation.

## Bug fixes
* Fixed a variable-shadowing bug in `.solve.instance()` where the model block
  `M` was overwritten by the internal Bott-Duffin Gram matrix during the
  pseudoinverse step.

# rclsp 1.1.0

## Changes
* Updated the minimum R version to R 4.3 to match CVXR 1.8.x requirements.
* Restricted the supported CVXR version range to 1.8.x.

## Bug fixes
* Fixed AP/TM refinement canonicalization by preserving the original problem
  type during iterative refinement.
* Reused the canonical right-hand-side vector during refinement to keep
  dimensions consistent across repeated calls to canonize.clsp().

# rclsp 1.0.0

## Changes
* Preserved rcond in stored results.
* Added custom `.cond()` function with a relative singular-value cutoff.
* Added `cond_tolerance` argument to `clsp()`.
* Used Euclidean/Frobenius norms for corr() changes in zhat, z, and x.
* Fixed a bootstrap bug in ttest().

## Bug fixes
* Improved `alpha` handling in `clsp()` to correctly support numeric scalars,
  numeric vectors, and `NULL`.
* Fixed candidate `alpha` selection when non-finite values are supplied.
* Restricted automatic `alpha` selection to cases where the final convex
  correction step is enabled.

# rclsp 0.5.0

## Bug fixes
* Updated CVXR integration for CVXR 1.8.x compatibility.

# rclsp 0.4.0

## Bug fixes
* Fixed potential projector Z dimension mismatch under repeated solve() calls.

# rclsp 0.3.0

## Bug fixes
* Achieved full numerical parity between R and Python implementations.
* Replaced MASS::ginv() with explicit SVD-based pseudoinverse logic.
* Aligned Bott–Duffin tolerance handling with NumPy semantics.
* Corrected row-wise reconstruction of X from the solution vector z.
* Fixed zero-diagonal constraint handling for allocation (TM/AP) problems.

# rclsp 0.2.0

## Bug fixes
* Removed duplicated warnings.

# rclsp 0.1.0

* Initial CRAN release.
