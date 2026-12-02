# rclsp — Convex Least Squares Programming

**Convex Least Squares Programming (CLSP)** is a two-step estimator for underdetermined, ill-posed or structurally constrained least-squares problems. It combines a pseudoinverse-based estimate with a convex-programming correction (Lasso, Ridge, Elastic Net). The package also provides numerical stability analysis and CLSP-specific diagnostics: partial R², normalized RMSE (NRMSE), Monte Carlo t-tests for the mean NRMSE and heuristic condition-number-based sensitivity bands. All calculations use double precision.

All rows of the system, the constraint rows included, are fitted in least squares; only bounds on the unknowns and the signs of the slack variables are enforced exactly (see [How CLSP Works](#how-clsp-works) and [Limitations](#limitations)). The cutoff on small singular values (`rcond`), the condition-number diagnostics and the verification of the correction make ill-conditioning visible and controllable; they do not remove the sensitivity of an ill-conditioned problem itself (see [Limitations](#limitations)).

The method is described in Bolotov (2025), see [Bibliography](#bibliography). Version 3.0.0 of rclsp implements the methodology of version 5.0.0 of the Python package [pyclsp](https://github.com/econcz/pyclsp); the [R-specific differences](#r-specific-differences) are listed below. Changes between versions are listed in [NEWS.md](NEWS.md).

## Contents

- [Installation](#installation)
- [How CLSP Works](#how-clsp-works): [Problem Types](#problem-types), [The Canonical Form](#the-canonical-form), [Notation](#notation), [Step 1](#step-1-pseudoinverse-estimate), [Step 2](#step-2-convex-correction), [Choosing α by Cross-Validation](#choosing-α-by-cross-validation), [Diagnostics](#diagnostics)
- [Examples](#examples):
  [1. CMLS (RP)](#1-quick-example-cmls-rp),
  [2. Non-Negativity Bounds](#2-ap-tm-with-non-negativity-bounds),
  [3. Inequality Constraints](#3-inequality-constraints-via-s-and-slack_sign),
  [4. Step 2](#4-step-2-α-ρ-residual-and-status),
  [5. Diagnostics](#5-diagnostics-summary-corr-ttest),
  [6. Cross-Validation](#6-choosing-α-by-cross-validation-cv_alpha),
  [7. Subspace Restriction](#7-subspace-restriction-with-z),
  [8. Residual-Sign Refinement](#8-residual-sign-refinement-r--1),
  [9. Truncation](#9-truncation-of-small-singular-values-rcond),
  [10. Grouped Totals and a Zero Diagonal](#10-ap-tm-with-grouped-totals-and-a-zero-diagonal),
  [11. Reading the Results](#11-reading-the-results),
  [12. Column Scaling](#12-column-scaling-scale)
- [User Reference](#user-reference): [`clsp()`](#estimator-clsp), [the `"clsp"` object](#the-clsp-object), [`corr()`](#correlogram-corr), [`ttest()`](#t-test-ttest), [`cv_alpha()`](#cross-validation-cv_alpha), [`summary()` and `print()`](#summary-and-print), [`canonize()`](#canonical-form-canonize), [conditions](#conditions)
- [Warnings and Troubleshooting](#warnings-and-troubleshooting)
- [Limitations](#limitations)
- [R-Specific Differences](#r-specific-differences)
- [What's New in 3.0.1](#whats-new-in-301)
- [What's New in 3.0.0](#whats-new-in-300)
- [Citing](#citing)
- [Acknowledgements](#acknowledgements) · [Bibliography](#bibliography) · [License](#license)

## Installation

```r
install.packages("rclsp")
```

The package requires R ≥ 4.3 and [CVXR](https://cran.r-project.org/package=CVXR) ≥ 1.9.3, which provides the solvers OSQP, CLARABEL and HiGHS used by rclsp (installed automatically). Earlier CVXR versions do not work with the current S7 1.0.0 (`CVXR::Variable()` fails, so that every second step falls back to zhat); if `CVXR::Variable(1)` signals an error in your library, update CVXR.

## How CLSP Works

### In Plain Terms

CLSP writes an estimation problem as one linear system `A`z = `b` and solves it in two steps. The rows of `A` are of two kinds:

- *constraint rows* (`C`), e.g. known totals or linear restrictions on the unknowns x;
- *model rows* (`M`), e.g. the observations of a regression or the known cells of a table.

An inequality is written as an equality with a slack variable (`S`). The system is usually underdetermined (more unknowns than independent equations), inconsistent (no exact solution) or both.

1. **Step 1** finds the best least-squares fit: the minimum-norm pseudoinverse solution (restricted to a subspace `Z` if one is given), or, with `bounds` on x, a bounded least-squares solution (bounded-variable least squares, BVLS, an active-set method that moves variables to and from their bounds).
2. **Step 2** (optional) keeps this fit and selects, among all solutions that attain it, the one closest to the unbounded pseudoinverse estimate `zhat0` in a Lasso (L1), Ridge (L2) or Elastic Net sense, subject to the bounds. `zhat0` is the Step 1 solution before bounds and slack signs are enforced, not the bounded Step 1 fit; without bounds and signed slacks, the two coincide.

The package then reports condition numbers, goodness-of-fit statistics, a row-deletion correlogram of the constraint rows, t-tests on the NRMSE, heuristic sensitivity bands and a cross-validation of α over the model rows.

Three properties matter most in practice:

- **All rows are least-squares rows**, the constraint rows `C` included. In an inconsistent system, the fit of the `C` rows is traded off against the fit of the `M` rows; an individual row may still be met exactly. Only `bounds` on x and the sign of the `S` slacks (`slack_sign`) are enforced exactly; a signed slack does not make its row a hard equality or inequality ([Example 3](#3-inequality-constraints-via-s-and-slack_sign)). A hard-constraint mode (`C`x + `S`y = `b`_C imposed exactly) is not implemented.
- **Both steps work with the numerical range of `A`**: singular values below a relative cutoff (`rcond`) are treated as zero. ρ measures the fit of this *retained* system; `residual` measures the fit of the returned estimate on the *original* `A` ([Step 2](#step-2-convex-correction)).
- **Ill-conditioning is made visible, not removed.** The cutoff `rcond`, the condition numbers and the verification of Step 2 make it visible and controllable; the sensitivity of an ill-conditioned problem itself remains ([Limitations](#limitations)).

### Problem Types

The argument `problem` of `clsp()` selects how `A` is built. It is matched by a substring of the lower-cased string (*"ap"*, *"tm"*, *"cmls"* or *"rp"* anywhere in it, so that e.g. *"tmp"* also selects AP).

| `problem` | How `A` and `b` are built | Examples |
|---|---|---|
| `""` (default): general problem | `A` = [`C` `S` 0; `M` 0 `Q`] from the supplied blocks, at least one of `C` and `M`; a missing block is a zero block of conformable size (no `S`: no slack columns; no `C`: no constraint rows). `b` is `b`_C followed by `b`_M. | 7–9, 12 |
| `"ap"` or `"tm"`: allocation and tabular-matrix problems, AP (TM) | The unknowns are the cells of X ∈ ℝ^{m×p}, stored row by row in x and returned as an `m` × `p` matrix. The constraint rows are built from `m`, `p`, `i` and `j`: `m`/`i` row-sum rows (each covering `i` consecutive rows of X) and `p`/`j` column-sum rows (each covering `j` consecutive columns), and `b` starts with these totals. A supplied `C` (with `m`·`p` columns) is appended below them; `M` holds the model rows, e.g. the selection of known cells. | 2, 4, 6, 10 |
| `"cmls"` or `"rp"`: regression-type problems, CMLS (RP) | As for a general problem, but both `C` and `M` are required, e.g. `M` = a regression design matrix with `b`_M = y and `C` = linear restrictions on the coefficients. | 1, 3, 5, 11 |

`zero_diagonal = TRUE` (AP (TM) only) adds the min(`m`, `p`) model rows x_kk = 0 and appends the zeros to `b` itself. These rows are least-squares rows like all others; an exact zero requires `bounds` with lo = hi = 0 ([Example 10](#10-ap-tm-with-grouped-totals-and-a-zero-diagonal)).

The companion packages `rtmpinv` (tabular matrix problems) and `rlppinv` (linear programming via regularized least squares) are documented separately.

### The Canonical Form

```text
A z = b,      A = [ C  S  0 ]      z = [ x     ]      b = [ b_C ]
                  [ M  0  Q ]          [ y     ]          [ b_M ]
                                       [ y_res ]
```

- x ∈ ℝⁿ are the unknowns of interest, returned as `x` (for AP (TM), the m × p matrix X stored row by row, n = m·p).
- `C` (k × n) are the constraint rows with right-hand side `b`_C. For AP (TM), the row- and column-sum rows are built from `m`, `p`, `i` and `j`, and a supplied `C` is appended below them.
- `S` (k × s) holds the coefficients of the slacks y of the constraint rows, e.g. S_ii = +1 for a "≤" row and S_ii = −1 for a "≥" row. It restricts the fit only if the slacks are signed (`slack_sign = TRUE`).
- `M` (l × n) are the model rows with right-hand side `b`_M, e.g. a regression design matrix or the selection of known cells.
- `Q` (l × l) holds the coefficients of the residual slacks y_res. It is empty (no columns) unless `r` > 1 and is rebuilt by every fit ([Residual-Sign Refinement](#residual-sign-refinement-r--1)).
- `Z` is a symmetric idempotent matrix (a projector) on the space of z. With `Z` = I (the default), Step 1 uses the Moore–Penrose inverse; otherwise, the Bott–Duffin inverse restricts the estimate to the range of `Z` (a supplied `Z` is checked for symmetry and idempotency within `tolerance`, see [`clsp()`](#estimator-clsp)).

The slacks (y, y_res) are returned together as `y`; `S_idx` gives the column range of y in `A`.

### Notation

| Symbol | Meaning | In the package (`model <- clsp(...)`) |
|---|---|---|
| `A` | canonical design matrix [`C` `S` 0; `M` 0 `Q`] | `model$A`; `model$A_base` without `Q` |
| `b` = (`b`_C, `b`_M) | right-hand side: constraint rows, then model rows | `model$b` |
| `C` | constraint rows, k × n | `model$A[1:k, 1:n]`, `model$C_idx` = c(k, n) |
| `S` | coefficients of the slacks y of the constraint rows, k × s | columns `model$S_idx[1]:model$S_idx[2]` of `A` (none if the second index is smaller) |
| `M` | model rows, l × n | `model$A[(k + 1):(k + l), 1:n]` |
| `Q` | coefficients of the residual slacks y_res, l × l (only for `r` > 1) | last l columns of `model$A` |
| `Z` | projector on the space of z (`Z` = I: Moore–Penrose; otherwise Bott–Duffin) | `model$Z` |
| z = (x, y, y_res) | all unknowns: x (n), the slacks y (s) and the residual slacks y_res | `model$z`; `model$x`; `model$y` = (y, y_res) |
| `A`_k | `A`·`Z` with the singular values σ ≤ `rcond`·σ_max set to zero (SVD `A`·`Z` = UΣVᵀ; U_k, Σ_k, V_k are the retained parts); `A`·`Z`·D with `scale = TRUE` | `model$rank`, `model$sv_discarded` |
| zhat0 | unbounded Step 1 estimate `A`_k⁺`b` (D·`A`_k⁺`b` with `scale = TRUE`), the anchor of Step 2 | `model$zhat0` |
| zhat | Step 1 estimate: zhat0 without bounds, otherwise the BVLS solution on `A`_k | `model$zhat` |
| w* | fitted vector `A`_k·zhat, the target of Step 2 (`A`_k z = w*) | not stored; see `model$rho` and `model$status$eq_error` |
| ρ | ‖`b` − w*‖₂, the smallest residual norm of the retained system `A`_k under the bounds | `model$rho` |
| α | weight of the Step 2 objective (0: Lasso, 1: Ridge, in between: Elastic Net) | `model$alpha` |
| m, p | dimensions of X in AP (TM) problems (n = m·p) | `model$x` is `m` × `p` |
| k | number of constraint rows (for AP (TM), the built totals plus the rows of a supplied `C`); the subscript k of `A`_k, U_k, Σ_k, V_k refers to the retained singular values, not to this number | `model$C_idx[1]` |
| n, s, l | numbers of unknowns x, of slacks y and of model rows | `model$C_idx[2]`, `model$S_idx`, `nrow(model$A)` − k |

### Step 1: Pseudoinverse Estimate

```text
A_k   = U_k Σ_k V_kᵀ   (SVD of A·Z, σ ≤ rcond·σ_max set to zero)
zhat0 = A_k⁺ b
```

For `Z` = I, zhat0 is the minimum-norm least-squares solution of `A`_k z = `b`, which is that of `A`z = `b` when no singular value is discarded. One numerical-rank policy holds throughout: `A`_k, computed from one SVD, replaces `A`·`Z` in the Step 1 estimate, in the bounded least-squares problem (including its reduced free-column problems) and its KKT check, in the target w* and ρ and in the Step 2 constraint. No second `rcond`-type cutoff is applied: a direction kept in `A`_k is kept in every reduced problem, which uses only a machine-precision cutoff, and the condition numbers use `cond_tolerance` ([Diagnostics](#diagnostics)).

- **Cutoff.** The default (`rcond = FALSE`, also for `NULL`) is sqrt(max(dim(`A`))·eps). It reproduces the effective cutoff of the normal-equations form, is robust to the structural rank deficiency of AP (TM) problems and grows with the number of rows ([Limitations](#limitations)). `rcond = TRUE` uses `tolerance`; a number is used as given. The effective rank is reported in `rank` and the discarded singular values in `sv_discarded` (empty if none).
- **A discarded singular value is an exact zero.** With `A` = diag(1, 10⁻⁹) and `b` = (1, 2), the default cutoff gives x = (1, 0) and ρ = 2, although (1, 2·10⁹) fits `b` exactly ([Example 9](#9-truncation-of-small-singular-values-rcond)).
- **Bounds.** If `bounds` with a finite side are set or `slack_sign = TRUE` (with `S` columns), Step 1 solves the bounded problem below. Unbounded variables (`bounds = c(NA, NA)`) are the same problem as no bounds and give identical results.

#### Bounds and Signed Slacks (Bounded-Variable Least Squares)

```text
min ‖b − A_k z‖₂   subject to   lb ≤ z ≤ ub
                   (z restricted to the coordinates admitted by Z)
```

The problem is solved by bounded-variable least squares, the Lawson–Hanson active-set method in the bounded form of Stark and Parker. Its iterates are always feasible, and a bound-violating estimate is never returned.

- **Outcome.** `status$step1` is *"converged"*, *"bvls fallback"* (the CVXR fallback described below, after a failure, with a warning) or *"not converged: \<reason\>"* (the last feasible point is kept, with a warning). On convergence (*"converged"* or *"bvls fallback"*), zhat satisfies the KKT conditions of the bounded problem on `A`_k within the tolerance tol_g, i.e. it is a minimizer up to this tolerance.
- **Uniqueness.** The fitted vector `A`_k·zhat is unique; zhat itself is unique only if the free columns have full column rank (the pseudoinverse then takes the minimum-norm free part).
- **Working set.** `fixed` (a logical vector over z) reports the final working set, i.e. the variables the method fixed at a bound, and `fixed_at` the pass at which each was fixed (0 = free). It is not the set of binding bounds: with `C` = I₂, `b` = (2, 1) and bounds (0, 2), x = (2, 1) with no variable fixed. Count binding bounds from x and the bounds with an explicit tolerance.
- **Requirements.** Bounds require a diagonal (0/1) `Z`, and the coordinates excluded by `Z` (Z_jj = 0) must admit 0.

The algorithm in detail:

1. **Start** from a feasible point. A variable with an infinite side, or with 0 strictly inside its bounds, is free at the point of [lb, ub] nearest to 0; any other variable is fixed at the bound nearest to 0. A variable with lo = hi is fixed throughout.
2. **Solve** the least-squares problem on the free columns F, with the fixed values v moved to the right-hand side: z_F = (U_kᵀ`A`_k,F)⁺ U_kᵀ(`b` − `A`_k,B v). The columns are expressed in the orthonormal basis U_k of the range of `A`_k, which is exact (`A`_k = U_k Σ_k V_kᵀ) and keeps rounding noise outside that range out of the reduced problem. If z_F lies within the bounds up to tol_b, it is accepted; otherwise, the method steps toward z_F up to the first blocking bound, fixes the blocking variables and repeats 2.
3. **Check** the KKT conditions with the column-weighted gradient g_j = a_jᵀ(`A`_k z − `b`) / w_j, where a_j is column j of `A`_k and w_j = ‖a_j‖₂ / max_k ‖a_k‖₂ (w_j = 1 for a zero column). A variable at its lower bound with g_j < −tol_g, or at its upper bound with g_j > tol_g, could improve the fit by moving into the interior: the one with the largest violation is released, and the method returns to 2.
4. **Verify** the full KKT conditions: |g_j| ≤ tol_g for the free variables, g_j ≥ −tol_g at a lower and g_j ≤ tol_g at an upper bound. The largest violation is reported in `status$kkt_error` (without bounds, the unweighted max_j |a_jᵀ(`A`_k zhat0 − `b`)|).

Each pass of 2 and 3 counts against `iteration_limit`. Details of the steps:

- **Reduced pseudoinverse.** The pseudoinverse of step 2 uses only a machine-precision cutoff, max(dim)·eps relative to the largest singular value of U_kᵀ`A`_k,F itself, not a cutoff tied to σ_max of `A`. With `A` = [[1, 10⁻⁸], [0, 0]], `b` = (1, 0) and x₁ fixed at 0 (`bounds = list(c(0, 0), c(0, NA))`), the remaining column (singular value 10⁻⁸) belongs to the retained direction, and x₂ = 10⁸ fits `b` exactly.
- **Column weights.** The weight w_j makes the check of step 3 independent of the units of a single column. With `C` = [1, −10⁻⁹], `b` = −1 and 0 ≤ x ≤ 10¹², the raw gradient of x₂ at (0, 0) is only 10⁻⁹, yet x₂ = 10⁹ fits `b` exactly; in the preparation of 3.0.0, (0, 0) was returned as *"converged"* with residual 1.
- **Fallback.** A repeated free set (a cycle), `iteration_limit` passes or a failed verification lead to a bounded least-squares fallback with a warning. CLARABEL (via CVXR, with tolerances of 10⁻¹²) solves the same problem (`A`_k, bounds), components within `tolerance` of a bound are set to the bound, and the free components are re-solved exactly by a pseudoinverse. The result is verified in the same way (pyclsp uses `scipy.optimize.lsq_linear(..., method = "bvls")` here, see [R-Specific Differences](#r-specific-differences)). If that fails too, the last feasible point is kept with a warning.

The two tolerances follow the scale of the problem:

- **Bound tolerance** tol_b = `tolerance`·max|`b`| / max|`A`·`Z`| in the units of z (max|`b`| for a matrix of 0/1 such as a table, `tolerance` if `b` = 0; with `scale = TRUE`, divided by the column factor d_j in u = D⁻¹z). It has no floor of 1, so the bounded first step does not depend on the units of the data. The earlier forms failed: with `tolerance`·max(1, max|`b`|), `C` and `b` in units of 10⁹ gave tol_b = 44.7 for the bounds −0.3 ≤ x ≤ 0.9, and the active set returned x₃ = 0.9 instead of −0.3; with a floor of 1, tol_b was absolute for data in small units, e.g. a table in units of 10⁻⁹. The Elastic Net of Step 2 still depends on the units for 0 < α < 1 ([Step 2](#step-2-convex-correction)).
- **KKT tolerance** tol_g = `tolerance`·min(max(1, ‖`A`_kᵀ`b`‖_∞), ‖`A`_k‖_F·‖`b`‖₂) (‖`A`_k‖_F² for `b` = 0). Rescaling `C` and `b` by a common factor does not change the result, and a tighter `tolerance` is enforced on the free variables as well.

zhat0 equals the Bott–Duffin form (`Z`·`A`ᵀ`A`·`Z`)⁺`Z`·`A`ᵀ`b` with the cutoff squared on its eigenvalues (a cutoff τ on the singular values of `A`·`Z` is τ² on the eigenvalues of the Gram matrix), but does not square the condition number of `A`·`Z`. The same numeric cutoff on the eigenvalues would discard more: for `A` = diag(1, 10⁻⁵), `b` = (1, 1) and τ = 10⁻⁸, the SVD gives (1, 10⁵), whereas 10⁻⁸ on the eigenvalues gives (1, 0).

#### Residual-Sign Refinement (r > 1)

If `r` > 1 and the problem has model rows, Step 1 is repeated with

```text
Q = diag(−sign(e_M)),   e_M = b_M − M x,
```

which moves the misfit of the model rows into the residual slacks y_res.

- **When it acts.** Only if e_M ≠ 0, i.e. when the model rows cannot be fitted exactly together with the constraint rows; in a consistent system, the estimate equals that of `r` = 1. The signs of the residual slacks do not affect x, because y_res is unrestricted.
- **What it changes.** For `Z` = I and nonzero residuals in all model rows, (x, y) minimizes ‖x‖² + ‖y‖² + ‖`b`_M − `M`x‖² subject to `C`x + `S`y = `b`_C (if these rows are consistent): the constraint rows are then met exactly, and x is a Ridge-type compromise rather than the least-squares fit of `M` ([Example 8](#8-residual-sign-refinement-r--1)).
- **What the statistics refer to.** `nrmse` and `residual` refer to the augmented system and may be close to 0; `nrmse_partial` and `r2_partial` still measure `b`_M − `M`x.
- **Stopping.** Entries of e_M with |e_i| ≤ `tolerance`·max(‖`b`‖₂, ‖`M`x‖₂) count as exact zeros, so rounding noise does not trigger the iteration. It stops when the NRMSE changes by less than `tolerance` (or is *Inf* twice in a row, i.e. sd(`b`) = 0), after `r` iterations or once the iterations exceed `iteration_limit` (at most `iteration_limit` + 1); `r` in the fitted object reports the iterations performed and `r_max` the requested number.
- **Reproducibility.** `Q` is appended anew by every fit, the diagnostic refits included, to `A` without `Q` (the stored specification `A_base`).

### Step 2: Convex Correction

If `final = TRUE` (the default), Step 2 computes

```text
w*  = A_k zhat,   zhat ∈ argmin ‖b − A_k z‖₂  subject to  lb ≤ z ≤ ub  (Step 1)
ρ   = ‖b − w*‖₂
z*  = argmin (1 − α)‖z − z_a‖₁ + α‖z − z_a‖₂²
      subject to   A_k z = w*,   lb ≤ z ≤ ub
```

with the anchor z_a = `zhat0` (which equals `zhat` without bounds). w* is unique: it is the projection of `b` onto the convex set {`A`_k z : lb ≤ z ≤ ub}, equal to `A`_k`A`_k⁺`b` without bounds. Step 2 thus "corrects only the correctable deviance": in a consistent, unbounded system, `A`_k z = w* coincides with `A`z = `b`.

Since `A`_k vanishes outside the range of `Z`, those components are free in `A`_k z = w*, so `zhat0`, `zhat` and `z` are projected onto that range (the coordinates with Z_jj = 0 of a diagonal `Z` are set to exactly 0; the fit is unchanged). Without the projection, Step 2 left them at the accuracy of the solver, multiplied by s_u: with `C` = 10¹²·[1, 1], `b` = 10¹², `Z` = diag(1, 0), 0 ≤ x ≤ (0.5, 1), `scale = TRUE` and α = 0, the solver noise of 6·10⁻¹³ in v = u/s_u (s_u = 5·10¹¹) gave x₂ = 0.30 and `residual` = 1.97·10¹¹ instead of 5·10¹¹, reported as *"optimal"* (x₂ = 9.8·10⁻¹⁰ in units of 1).

**ρ and `residual`.** ρ (`rho`) is the smallest residual norm of the *retained* system `A`_k under the bounds, i.e. within the numerical range of `A` (singular values above `rcond`). `residual` = ‖`b` − `A`z‖₂ uses the *original* `A`; it equals ρ (up to solver accuracy) unless singular values were discarded; a fallback to zhat has the same fitted vector w*. Two consequences follow:

- a fit can be *"optimal"* with ρ > 0, in an inconsistent system ([Example 4](#4-step-2-α-ρ-residual-and-status)) or when `rcond` discarded a direction needed for an exact solution ([Example 9](#9-truncation-of-small-singular-values-rcond));
- ρ = 0 means feasibility within the numerical rank, not that `A`z = `b` holds exactly. With `C` = diag(1, 10⁻⁹), `b` = (1, 0) and 1 ≤ x₂ ≤ 2, the default cutoff discards 10⁻⁹, and the fit is *"optimal"* with x = (1, 1), ρ = 0 and `residual` = 10⁻⁹.

Properties of the program:

- it is always feasible, since zhat satisfies its constraints;
- for α > 0 the objective is strictly convex and z* is unique; for α = 0 (Lasso), several minimizers may exist, and the solver returns one of them;
- the residual ‖`b` − `A`_k z*‖₂ = ρ is identical for all α, which only selects among the equally well-fitting solutions;
- for α = 1 and `Z` = I, z* is the minimum-norm solution among all (bounded) least-squares solutions, since zᵀ·zhat0 is constant on {z : `A`_k z = w*};
- for 0 < α < 1, the L1 term grows linearly with the magnitude of the values of z and the squared L2 term quadratically, so the effect of a given α depends on the units of x; α = 0 and α = 1 do not ([Limitations](#limitations));
- without active `bounds` or `slack_sign` and with a diagonal `Z`, zhat already satisfies `A`_k z = w* and is the anchor, so z* = zhat for every α (the feasible anchor, returned without a solver), in consistent and inconsistent systems alike. Step 2 changes the estimate only when bounds or signed slacks are present.

**Default α.** If α is not given, α = 1 (Ridge) is used: z* is then unique and, for `Z` = I, the minimum-norm (bounded) least-squares solution, which needs no tuning. α must be a single value in [0, 1]. The selection of α by NRMSE (a vector of candidates or `alpha = NULL` with an error rule) was removed in rclsp 3.0.0 (pyclsp 5.0.0), because all α attain the same residual; α can instead be chosen by cross-validation over the model rows with `cv_alpha()`.

#### Solvers and Verification

In brief: Step 2 returns the anchor without a solver if it is already feasible; otherwise, a convex solver is run via CVXR, and its solution is verified, polished for α = 1 and replaced by zhat (with a warning) if it fails.

Two scales make the tolerances independent of the units of `C` and `b`: s_u = ‖zhat‖_∞ (else ‖zhat0‖_∞; 1 if all are 0) is the scale of the unknowns, and f = min(max(1, ‖`b`‖₂), max(‖`b`‖₂, ‖|`A`_k|·|zhat|‖₂)) the scale of the equality rows (`b` = 0 included; f = 1 if both norms are 0). With `scale = TRUE`, both are taken in u = D⁻¹z.

- **Feasible anchor.** The clipped anchor is returned without a solver if three conditions hold: the bound violation of z_a is ≤ `tolerance`·s_u; ‖`A`_k z − w*‖₂ of z_a and of z_a clipped to the bounds is ≤ `tolerance`·f; and the same error of the clipped anchor in the units of z, ‖`A`_k⁺(`A`_k z − w*)‖₂, is ≤ `tolerance`·s_u. `status$final` is then *"optimal"* and `status$solver` *"none (anchor feasible)"*. An anchor that the bounds leave unchanged has objective 0, so it is the minimizer for every α (the unique one for α > 0). If clipping moves the anchor, the objective can be positive, and the returned point is optimal only within these tolerances: with `C` = I₂, `b` = (−10⁻¹⁰, 1), x ≥ 0 and α = 0, the clipped anchor (0, 1) is returned at distance 10⁻¹⁰ from z_a. Step 2 is thus exact without bounds and whenever the bounds do not cut off the anchor.
- **The clipped anchor is checked as well.** With `C` = [10⁸, 1], `b` = 1 and x₁ = 0, z_a ≈ (10⁻⁸, 10⁻¹⁶) is within the tolerance of the bound, but clipping x₁ to 0 removes 10⁸·10⁻⁸ = 1 from the fit, so the anchor is not used. If the anchor is not feasible and the canonical system has no rows or no columns, the clipped anchor is the exact minimizer and is returned with *"none (no equality rows)"*.
- **Solver.** The program is solved by CLARABEL for α < 1 and by OSQP for α = 1, unless `solver =` is passed in `...` (as in pyclsp 5.0.0, which used ECOS for α = 0 before: ECOS returned x₆ = 1.99833 instead of 2 on a column of order 10⁻⁶, a deviation that changes `A`_k z by only 10⁻⁸ and passes the verification below). OSQP runs with `eps_abs` = `eps_rel` = 10⁻¹⁰ and `max_iter` = 100000 (solution polishing is on by default in CVXR), unless these options are passed. If OSQP (as the default solver) fails, returns *"optimal_inaccurate"* or fails verification, the problem is solved once more by CLARABEL (without the options passed in `...`); if the retry fails, a verified *"optimal_inaccurate"* OSQP solution is kept. `status$solver` reports the solver actually used and `status$retry` the reason of the retry (`NULL` without one).
- **Scaling of the program.** It is solved in v = u/s_u, with the equality rows divided by f, so that the absolute tolerances of the solver apply to a problem of order 1 and the result does not depend on the units of `C` and `b` (for 0 < α < 1 with the objective (1 − α)‖v − v_a‖₁ + α·s_u·‖v − v_a‖₂², which has the same minimizer). The rows are divided by f whether f < 1 or f > 1: when they were divided only for f < 1, `C` and `b` in units of 10⁶ gave the Ridge objective 0.5574 instead of 0.0936 with the status *"optimal_inaccurate"*, and the point passed all checks below.
- **Unreachable bounds.** Bounds that no minimizer can reach are left out: every minimizer satisfies f(z) ≤ f(zhat) for the objective value f(·) (not the row scale f), hence |z_j − z_a,j| ≤ r = min(f(zhat)/(1 − α), sqrt(f(zhat)/α)), and a bound outside z_a,j ± (2r + tol_v) is not passed to the solver. A loose bound far from the solution degrades the solver: with a bound of 10¹² on an inactive coordinate and α = 0.2, CLARABEL returned the objective 0.034409 instead of 0.034395 as *"optimal"*. The verification checks all bounds.
- **Verification.** With tol_v = sqrt(`tolerance`)·s_u (≈ 1.2·10⁻⁴·s_u by default) and tol_ve = sqrt(`tolerance`)·f, the solver output must satisfy four conditions:
  - its bound violation is ≤ tol_v;
  - after clipping to the bounds, ‖`A`_k z − w*‖₂ ≤ tol_ve;
  - the same error in the units of z, ‖`A`_k⁺(`A`_k z − w*)‖₂, is ≤ tol_v, since along a small singular value σ a large error δ in z changes `A`_k z by only σ·δ (with σ = 8.8·10⁻⁸ and 0 ≤ x ≤ 2, the Lasso moved a coordinate of the unique solution (0, 0.663, 0) to 1.98 within tol_ve, and the result was reported as *"optimal"*; it now falls back to zhat with a warning);
  - its objective does not exceed that of zhat, which is feasible for the program, by more than sqrt(`tolerance`)·max(f(zhat), `tolerance`·(s_u + s_u²)); a larger objective shows that the solver stopped at a feasible but not minimal point (in the preparation of 3.0.0, with 0 ≤ x ≤ 10¹² and α = 0.5, an objective of 1403.8 instead of 0.1762 was returned as *"optimal"*).

  If the solver (and the retry) fails, returns a status other than *"optimal"* or *"optimal_inaccurate"* or fails verification, z = zhat is returned with a warning stating the reason. The bound, equality-row and z-units checks are applied once more to the returned z on every path (solver, polish and feasible anchor), so `status$final` is never *"optimal"* with `status$bound_error` > tol_v, `status$eq_error` > tol_ve or ‖`A`_k⁺(`A`_k z − w*)‖₂ > tol_v (*"fallback: final verification failed: …"* otherwise).
- **Units of the tolerances.** tol_v (bounds and the solution space, units of z) is reported as `status$tol_v`; tol_ve (equality rows, units of `b`) is not stored. With `C` = [10⁸, 2·10⁸], `b` = 5·10⁸, 0 ≤ x₁ ≤ 0.5, x₂ ≥ 0 and α = 0.5, the fit is *"optimal"* with `eq_error` ≈ 0.030 > `tol_v` ≈ 3.1·10⁻⁴, since tol_ve ≈ 6.1·10⁴ there.
- **Inaccurate solutions.** CVXR's warning "Solution may be inaccurate" is suppressed: an *"optimal_inaccurate"* solution is verified like any other, and other inaccurate statuses lead to the retry or the fallback. The verification establishes approximate feasibility, not optimality of the Step 2 objective; for α = 1, optimality is established by the polish.

The outcome is reported in `status`, together with tol_v and the achieved errors of the returned z (`bound_error`, `eq_error` = ‖`A`_k z − w*‖₂), and the residual of the returned z in `residual`.

**Polish (α = 1).** A verified solver solution is polished on its active set (in u = D⁻¹z with `scale = TRUE`):

1. the variables within tol_v of a finite bound (the signed slacks at 0 included) are fixed at the bound;
2. the remaining projection, min ‖z_F − z_a,F‖₂ subject to `A`_k[, F] z_F = w* − `A`_k[, ¬F] z_¬F, is solved exactly in the basis U_k: z_F = z_a,F + P⁺(r − P z_a,F) with P = U_kᵀ`A`_k[, F], r = U_kᵀ(w* − `A`_k[, ¬F] z_¬F) and the pseudoinverse cutoff of the reduced problems of Step 1;
3. the polished point is accepted only if its bound violation and ‖`A`_k z − w*‖₂ (after clipping) are ≤ `tolerance`·s_u and ≤ `tolerance`·f, the KKT sign conditions hold for the fixed variables within the same tolerance (the bound multipliers must be ≥ 0 at a lower and ≤ 0 at an upper bound; if the equality multipliers are not unique, a small linear program, solved by HiGHS via CVXR or by CLARABEL if HiGHS is not installed, searches for multipliers with the correct signs), and its objective does not exceed that of the solver solution by more than the tolerance of the comparison with zhat. The last check matters along a near-null direction of `A`_k[, F], e.g. two almost equal columns, which can otherwise move z_F far while all other checks pass.

Otherwise, the active set is detected once more with the tolerance `tolerance`·s_u; if this fails as well, the verified solver solution is kept. An accepted point satisfies the optimality conditions of the Step 2 program up to rounding errors, so that the α = 1 solutions of rclsp and pyclsp agree to rounding errors (about 10⁻¹² and below, see [R-Specific Differences](#r-specific-differences)). `status$polish` reports the outcome (`TRUE` or `FALSE`; `NULL` if Step 2 is skipped); the polish is not applied for α < 1 or to a feasible anchor, which is already exact.

### Choosing α by Cross-Validation

`cv_alpha()` splits the model rows (`M`) at random into K folds; the constraint rows `C` are never held out. For every candidate α, it refits the model without each fold (with the fitted settings), predicts the held-out `b`_M by `M`x and reports the mean and standard deviation of the prediction RMSE over the folds. Ties are resolved in favor of the largest valid α (α = 1 if it is a candidate).

- **When the comparison is uninformative.** α can change the estimate only with active bounds or signed slacks. No refit is made, and `informative` is `FALSE` (with `best` = 1 and a warning), if there are no model rows, fewer model rows than folds, `final = FALSE` or no active bounds or signed slacks with a diagonal `Z`. After the refits, the result is also uninformative if all α give the same mean RMSE (relative difference ≤ `tolerance`).
- **Failed fold fits.** A fold fit is valid only if Step 1 converged (`status$step1` *"converged"* or *"bvls fallback"*) and Step 2 returned a verified solution, not a fallback to zhat. A failed fit is retried once with CLARABEL. An α with a failed fold is excluded from the selection (mean and standard deviation `NaN`) and reported in `valid` and `failures` (α, fold, reason) with a warning; candidates are never averaged over different fold subsets, so all compared means rest on the same folds. If fewer than two α remain valid, the result is not informative (`best` = 1, or `NaN` if no α or α = 1 itself is invalid).
- **What the scores mean.** They are prediction diagnostics under the chosen fold design. Random folds assume that holding out rows suits the application: time-dependent data need a blocked or forward design, which `cv_alpha()` does not provide, and constraint rows derived from the outcomes (e.g. totals computed from the observed `b`_M) leak the held-out outcomes into the fit and should be avoided or rebuilt per fold. The candidates between 0 and 1 also depend on the units of x, so the same data in other units can select another α ([Limitations](#limitations)).

### Diagnostics

All diagnostics below are heuristic: none of them has a demonstrated statistical coverage or significance level.

- **Condition numbers.** `kappaC` = κ(C_canon), where C_canon = [`C` `S` 0] are the constraint rows of `A`; `kappaB` = κ(`A`·C_canon⁺); `kappaA` = κ(`A`). κ = σ_max / σ_min over the singular values σ > `cond_tolerance`·σ_max (default 1e-14), which keeps the results reproducible across platforms. They are computed from `A` itself and do not depend on `rcond`.
- **Goodness of fit.** NRMSE = ‖`b` − `A`z‖₂ / (√N·sd(`b`)), with N the number of rows of `A` and the population standard deviation; `nrmse_partial` and `r2_partial` = 1 − ‖`b`_M − `M`x‖² / ‖`b`_M − mean(`b`_M)‖² use the model rows only. A zero standard deviation yields `Inf` (NRMSE) or `NaN` (R²); both partial statistics are `NaN` without model rows.
- **RMSA and correlogram.** The total root mean square alignment of the constraint rows c_i of C_canon is RMSA = sqrt(2 / (k(k−1)) · Σ_{i<j} cos²(c_i, c_j)), and the row-wise one RMSA_i = sqrt(1 / (k−1) · Σ_{j≠i} cos²(c_i, c_j)). `corr()` deletes each constraint row in turn, refits the model with the fitted settings and reports the changes of κ, NRMSE and the norms of zhat, z and x (k refits, which can be slow). Refits whose Step 1 did not converge or whose Step 2 fell back to zhat are counted (`failures` in the result) and reported by one summary warning (count and reasons) after the loop; the same applies to the refits of `ttest(simulate = TRUE)`.
- **t-test.** `ttest()` builds a sample of `sample_size` NRMSE values under H₀ and runs a one-sample t-test of H₀: *mean of the sampled NRMSE = observed NRMSE*, t = (NRMSE − mean) / (sd/√B), df = B − 1, with B = `sample_size`.
  - The bootstrap (default) resamples the fitted residuals with replacement. Their expected sum of squares equals the observed one, so the null mean is close to the observed NRMSE by construction: the test checks the resampling variability, not the goodness of fit.
  - The simulation (`simulate = TRUE`) replaces `b` (or only `b`_M, with `partial = TRUE`) by draws from a standard normal, a uniform (on (−1, 1)) or a Laplace (scale 1) distribution, or from a user-supplied function, and re-estimates the model with the fitted settings; it tests whether the observed NRMSE equals the mean NRMSE of a pure-noise right-hand side.
  - The test compares the observed value with the mean of the sampled values, not with their spread, i.e. it does not locate the observed value within the null sample. Its denominator sd/√B is the Monte Carlo standard error, which shrinks as `sample_size` grows, so any nonzero difference becomes significant with enough draws, whereas a zero difference does not tend to significance; finite-sample p-values need not decrease monotonically with `sample_size`. The p-values are therefore descriptive: they measure the precision of the resampling given the fitted data, not the goodness of fit.
- **Sensitivity bands.** z ∓ |z|·κ(`A`)·‖`b` − `A`z‖₂ / ‖`b`‖₂ (and the corresponding parts for x and y, `z_lower`, `z_upper` etc.) are a condition-weighted measure of sensitivity. They have zero width for exact fits or zero components, are unbounded (`-Inf`, `Inf`) for `b` = 0 (previously `NaN` = 0·`Inf`) and imply no statistical coverage.

## Examples

Each example below is self-contained; the output shown was produced by running it with rclsp 3.0.1 (R 4.5.3, CVXR 1.9.3, S7 1.0.0, macOS arm64). The random data are drawn with R's random number generator, so they differ from those of the corresponding pyclsp examples; the last digits of solver-dependent values may differ across platforms and solver versions.

### 1. Quick Example: CMLS (RP)

```r
library(rclsp)

# CMLS (RP), based on known stationary points and curvature signs of y = D
# %*% x + e, x to be estimated

set.seed(123456789)

# sample (dataset): a cubic trend on an ordered grid
k        <- 100L                              # number of observations in D
# known value f(1), the sum of coefficients
c0       <- 3
t        <- seq(-1, 1, length.out = k)        # ordered grid, t_1 < ... < t_k
D        <- cbind(1, t, t^2, t^3)             # D = [1, t, t^2, t^3]
b_true   <- c(2, -3, 0, 4)                    # f(t) = 2 - 3 t + 4 t^3
# known stationary points, f'(t_s) = 0
t_s      <- c(-0.5, 0.5)
# y_t = D %*% b_true + e_t, e ~ N(0, 0.5^2)
y        <- as.numeric(D %*% b_true) + rnorm(k, sd = 0.5)

# model
b        <- c(c0,                              # c (the sum of coefficients)
              rep(0, k),                       # zeros (curvature rows)
              rep(0, length(t_s)),             # zeros (stationary points)
              y)                               # values of y_t
C        <- rbind(matrix(1, 1L, 4L),           # a row of ones, f(1)
                  cbind(0, 0, 2, 6 * t),       # the 2nd derivatives f''(t_i)
                  # the 1st derivatives f'(t_s)
                  cbind(0, 1, 2 * t_s, 3 * t_s^2))
S        <- rbind(matrix(0, 1L, k),            # a zero vector
                  # S_ii = +1: f''(t_i) <= 0 (t_i < 0),
                  # S_ii = -1: f''(t_i) >= 0 (t_i > 0)
                  diag(-sign(t)),
                  matrix(0, length(t_s), k))   # a zero matrix
model    <- clsp(problem = "cmls", b = b, C = C, S = S, M = D,
                 r = 1,                    # a solution without refinement
                 alpha = 1,                # unique, minimum-norm (alpha = 1)
                 # s >= 0: the curvature rows are inequalities
                 slack_sign = TRUE)

# results
x        <- as.numeric(model$x)
cat("true beta (x_M):\n");   print(round(b_true, 4))
cat("beta hat (x_M hat):\n"); print(round(x, 4))
cat("f(1) = sum of beta hat (c = 3 in the first row of C):\n")
print(round(sum(x), 4))
cat("f'(t_s) at the stationary points t_s = -0.5, 0.5:\n")
print(round(as.numeric(C[k + 2:3, ] %*% x), 4))
cat("share of points with the known sign of f''(t_i):\n")
print(round(mean(sign(as.numeric(C[2:(k + 1), ] %*% x)) == sign(t)), 4))

print(summary(model))

cat("  Bootstrap t-test (NRMSE_partial):\n")
tt       <- ttest(model, sample_size = 30,             # NRMSE_partial sample
                  # seed and distribution
                  seed = 123456789, distribution = "normal",
                  partial = TRUE)
for (kw in names(tt)) cat(sprintf("    %s: %.6f\n", kw, tt[[kw]]))
```

Output:

```text
true beta (x_M):
[1]  2 -3  0  4
beta hat (x_M hat):
[1]  2.0052 -2.6393  0.0205  3.6509
f(1) = sum of beta hat (c = 3 in the first row of C):
[1] 3.0373
f'(t_s) at the stationary points t_s = -0.5, 0.5:
[1] 0.0784 0.1193
share of points with the known sign of f''(t_i):
[1] 1
Estimator Configuration:
  Generalized inverse:   Moore-Penrose
  Iterations (r):                    1
  Tolerance:                 1.490e-08
  Final correction:               TRUE
  Regularization (α):           1.0000
  Bounds (x):                     none
  Slack sign (S ≥ 0):             TRUE
  Column scaling:                FALSE
  Fixed variables:                   0

Numerical Stability:
  kappaC:                     497.9235
  kappaB:                      13.3661
  kappaA:                     767.1142
  rank:                            104

Goodness of Fit:
  r2_partial:                   0.6354
  nrmse:                        0.2852
  nrmse_partial:                0.6038
  z_lower:        min=-3591.8586  max=   -3.3498  mean=-1754.1821  sd= 1069.1494
  z_upper:        min=    3.3907  max= 3635.7515  mean= 1775.5163  sd= 1082.3421
  x_lower:        min= -597.5265  max=   -3.3498  mean= -341.5750  sd=  251.1569
  x_upper:        min=    3.3907  max=  604.8283  mean=  343.0936  sd=  252.9296
  y_lower:        min=-3591.8586  max=  -29.5141  mean=-1810.6864  sd= 1050.4782
  y_upper:        min=   29.8748  max= 3635.7515  mean= 1832.8132  sd= 1063.3152
  Bootstrap t-test (NRMSE_partial):
    p_one_left: 0.058048
    p_one_right: 0.941952
    p_two_sided: 0.116096
    nrmse: 0.603834
    mean_null: 0.615392
    std_null: 0.039081
    failures: 0.000000
```

The model rows are the 100 observations; the constraint rows carry the prior information: the first row (a row of ones with right-hand side c = 3) gives f(1) = 3, the next 100 rows the signs of the curvature f''(t_i) (negative for t_i < 0, positive for t_i > 0), and the last two rows the stationary points f'(±0.5) = 0. Like all rows of `A`, the constraint rows are fitted in least squares together with the observations rather than imposed: here, f(1) = 3.0373 and f'(t_s) = (0.0784, 0.1193).

With `slack_sign = TRUE`, the curvature rows are inequalities (S_ii = +1 encodes ≤ 0, S_ii = −1 encodes ≥ 0). A row whose sign holds is free, since its slack takes up the gap; a violated row becomes a least-squares row with its slack fixed at 0, which pulls the estimate toward the known sign without enforcing it (here, all points have the known sign, so no slack is fixed). Without `slack_sign`, the slacks are free, and the curvature rows have no effect (see Example 3). To impose a restriction exactly, use `bounds` (sign and box restrictions on x).

### 2. AP (TM) with Non-Negativity Bounds

```r
library(rclsp)

# AP (TM), based on known row and column sums of X (3 x 3), X to be estimated

# model
m        <- 3; p <- 3                                       # dimensions of X
b        <- c(1, 10, 10,                                    # row sums
              1, 10, 10)                                    # column sums
model_u  <- clsp(problem = "ap", b = b, m = m, p = p)       # x unbounded
model_b  <- clsp(problem = "ap", b = b, m = m, p = p,
                 bounds = c(0, NA))                          # x >= 0

# results
cat("X hat (unbounded):\n");                print(round(model_u$x, 4))
cat("X hat (bounds = c(0, NA)):\n");        print(round(model_b$x, 4))
cat("fixed components of z:", which(model_b$fixed),
    "at pass", model_b$fixed_at[model_b$fixed], "\n")
cat("row sums:   ", round(rowSums(model_b$x), 4), "\n")
cat("column sums:", round(colSums(model_b$x), 4), "\n")
cat("residual:   ", sprintf("%.6f", model_b$residual), "\n")
```

Output:

```text
X hat (unbounded):
        [,1]   [,2]   [,3]
[1,] -1.6667 1.3333 1.3333
[2,]  1.3333 4.3333 4.3333
[3,]  1.3333 4.3333 4.3333
X hat (bounds = c(0, NA)):
     [,1] [,2] [,3]
[1,]  0.0 0.50 0.50
[2,]  0.5 4.75 4.75
[3,]  0.5 4.75 4.75
fixed components of z: 1 at pass 1 
row sums:    1 10 10 
column sums: 1 10 10 
residual:    0.000000 
```

Without bounds, the minimum-norm estimate contains a negative cell (x[1, 1] = −1.6667). With `bounds = c(0, NA)`, x[1, 1] (component 1 of z) is fixed at 0 in the first pass of Step 1 and the remaining cells are re-estimated, so that the estimate is non-negative and reproduces the row and column sums (1, 10, 10) exactly. Step 2 (with the default α = 1) returns the same matrix here, which is the minimum-norm non-negative solution of the row and column sums.

### 3. Inequality Constraints via `S` and `slack_sign`

```r
library(rclsp)

# CMLS (RP) with an inequality restriction beta_1 + beta_2 <= 1 encoded in S

set.seed(1)

# sample (dataset)
k        <- 50L                               # number of observations
D        <- cbind(1, rnorm(k))                # constant, regressor ~ N(0, 1)
b_true   <- c(0.8, 0.6)                       # beta_1 + beta_2 = 1.4
y        <- as.numeric(D %*% b_true) + 0.1 * rnorm(k)

# model: beta_1 + beta_2 + s = 1, where S_11 = +1 encodes <= if s >= 0
C        <- matrix(c(1, 1), 1L)
S        <- matrix(1)
for (cs in list(list("free slack     ", 1,   FALSE),
                list("s >= 0         ", 1,   TRUE),
                list("s >= 0, row x1e3", 1e3, TRUE))) {
  model  <- clsp(problem = "cmls", C = cs[[2]] * C, S = cs[[2]] * S, M = D,
                 b = c(cs[[2]] * 1, y), slack_sign = cs[[3]], alpha = 1)
  cat(sprintf("%s: beta hat = [%s], sum = %.4f, s = %.4f, kappaA = %.1f\n",
              cs[[1]], paste(round(as.numeric(model$x), 4), collapse = " "),
              sum(model$x), model$y[1], model$kappaA))
}
```

Output:

```text
free slack     : beta hat = [0.8122 0.5954], sum = 1.4076, s = -0.4076, kappaA = 7.4
s >= 0         : beta hat = [0.8054 0.5851], sum = 1.3905, s = 0.0000, kappaA = 7.4
s >= 0, row x1e3: beta hat = [0.6512 0.3488], sum = 1.0000, s = 0.0000, kappaA = 449.8
```

With a free slack (`slack_sign = FALSE`), the inequality row is absorbed by s and has no effect: the estimate equals ordinary least squares, and s < 0 means that the row is satisfied as "≥". With `slack_sign = TRUE`, s is fixed at 0 in Step 1, and the row becomes an equality *least-squares* row on its violated side: it pulls the sum toward 1 but, as all rows of `A`, is traded off against the 50 model rows (sum = 1.3905). An inequality row is thus free on its feasible side and soft on its infeasible side. Scaling the row (`C`, `S` and `b`_C) by a large weight makes it nearly binding (sum ≈ 1), at the cost of a larger κ(`A`); this is a penalty approach, not a hard constraint.

### 4. Step 2: α, ρ, Residual and Status

```r
library(rclsp)

# AP (TM) with inconsistent totals (row sums: 21, column sums: 22) and x >= 0

b        <- c(1, 10, 10,                          # row sums
              1, 10, 11)                          # column sums
for (alpha in c(0, 0.5, 1)) {                     # Lasso, Elastic Net, Ridge
  model  <- clsp(problem = "ap", b = b, m = 3, p = 3,
                 bounds = c(0, NA), alpha = alpha)
  st     <- model$status
  cat(sprintf(paste0("alpha = %.1f: step1 = %s, final = %s, solver = %s, ",
                     "bound_error <= tol_v: %s\n"), alpha, st$step1,
              st$final, st$solver, st$bound_error <= st$tol_v))
  cat(sprintf("  rho = %.4f, residual = %.4f\n", model$rho, model$residual))
  print(round(model$x, 4))
}
cat("anchor zhat0 (unbounded Step 1 estimate):\n")
print(round(matrix(model$zhat0[1:9], 3L, byrow = TRUE), 4))
```

Output:

```text
alpha = 0.0: step1 = converged, final = optimal, solver = CLARABEL, bound_error <= tol_v: TRUE
  rho = 0.4082, residual = 0.4082
       [,1]   [,2]   [,3]
[1,] 0.0000 0.4851 0.6816
[2,] 0.4167 4.6741 5.0759
[3,] 0.4167 4.6741 5.0759
alpha = 0.5: step1 = converged, final = optimal, solver = CLARABEL, bound_error <= tol_v: TRUE
  rho = 0.4082, residual = 0.4082
       [,1]   [,2]   [,3]
[1,] 0.0000 0.4167 0.7500
[2,] 0.4167 4.7083 5.0417
[3,] 0.4167 4.7083 5.0417
alpha = 1.0: step1 = converged, final = optimal, solver = OSQP, bound_error <= tol_v: TRUE
  rho = 0.4082, residual = 0.4082
       [,1]   [,2]   [,3]
[1,] 0.0000 0.4167 0.7500
[2,] 0.4167 4.7083 5.0417
[3,] 0.4167 4.7083 5.0417
anchor zhat0 (unbounded Step 1 estimate):
        [,1]   [,2]   [,3]
[1,] -1.7222 1.2778 1.6111
[2,]  1.2778 4.2778 4.6111
[3,]  1.2778 4.2778 4.6111
```

The row sums (21) and column sums (22) cannot both be met, so the smallest achievable residual under x ≥ 0 is ρ = 0.4082. All three values of α attain it (`residual` = `rho`); α only selects among the equally well-fitting non-negative solutions by their L1 and/or L2 distance to the unbounded anchor `zhat0`, which is why the Lasso solution (α = 0) differs from the others. The Lasso minimizer is not unique here; CLARABEL, the default solver for α = 0 in rclsp and pyclsp, returns the one shown.

`status` reports:

- the outcome of the bounded first step (`step1`), the source of w* (`rho`) and the largest KKT violation of the first step (`kkt_error`);
- the second-step outcome (`final`), the solver used (`solver`), the reason of a CLARABEL retry (`retry`, `NULL` here) and whether the α = 1 solution was polished on its active set (`polish`);
- the largest bound violation of z (`bound_error`), which is checked against the bound tolerance `tol_v` (in the units of z), and the achieved error ‖`A`_k z − w*‖₂ (`eq_error`, in the units of `b`).

`eq_error` is verified against the separate equality tolerance tol_ve = sqrt(`tolerance`)·f, which is not stored (see [Solvers and Verification](#solvers-and-verification)), so an *"optimal"* status may come with `eq_error` > `tol_v` when `C` and `b` carry large units.

### 5. Diagnostics: `summary()`, `corr()`, `ttest()`

```r
library(rclsp)

# CMLS (RP) with three linear restrictions on beta, followed by diagnostics

set.seed(42)

# sample (dataset)
k        <- 40L                                      # number of observations
# constant, regressors ~ N(0, 1)
D        <- cbind(1, matrix(rnorm(2 * k), k))
b_true   <- c(1.0, 0.7, 0.3)
y        <- as.numeric(D %*% b_true) + 0.5 * rnorm(k)

# model
C        <- rbind(c(0, 1, 1),                  # beta_2 + beta_3 = 1
                  c(1, 1, 0),                  # beta_1 + beta_2 = 1.7
                  c(1, 1, 1))                  # beta_1 + beta_2 + beta_3 = 2
b        <- c(1.0, 1.7, 2.0, y)
model    <- clsp(problem = "cmls", C = C, M = D, b = b, alpha = 1)

# results
cat("beta hat:    ", round(as.numeric(model$x), 4), "\n")
cat("C %*% beta hat:", round(as.numeric(C %*% model$x), 4), "\n")
cat("x_lower:     ", round(as.numeric(model$x_lower), 4), "\n")
cat("x_upper:     ", round(as.numeric(model$x_upper), 4), "\n")

cat("Correlogram:\n")
cr       <- corr(model)                                 # one refit per C row
for (kw in names(cr)) cat(sprintf("  %-13s", kw), round(cr[[kw]], 4), "\n")

print(summary(model))

for (cs in list(list("bootstrap, NRMSE         ", list()),
                list("bootstrap, NRMSE_partial ", list(partial = TRUE)),
                list("simulation, NRMSE_partial", list(partial = TRUE,
                                                       simulate = TRUE)))) {
  res    <- do.call(ttest, c(list(model, sample_size = 50, seed = 42),
                             cs[[2]]))
  cat(sprintf("%s: nrmse = %.4f, mean_null = %.4f, p_two_sided = %.4g\n",
              cs[[1]], res$nrmse, res$mean_null, res$p_two_sided))
}

cat("rows with RMSA_i >= 0.7:", corr(model, threshold = 0.7)$constraint,
    "\n")
res      <- ttest(model, sample_size = 50, seed = 42, partial = TRUE,
                  simulate = TRUE, distribution = "laplace")
cat(sprintf(
  "simulation (Laplace), NRMSE_partial: mean_null = %.4f, p_two_sided = %.4g\n",
  res$mean_null, res$p_two_sided))
```

Output:

```text
beta hat:     1.0102 0.7552 0.4247 
C %*% beta hat: 1.1799 1.7654 2.19 
x_lower:      0.6057 0.4528 0.2546 
x_upper:      1.4147 1.0576 0.5947 
Correlogram:
  constraint    1 2 3 
  rmsa_i        0.677 0.677 0.8165 
  rmsa_dkappaC  -2.6029 -2.6029 -4.0964 
  rmsa_dkappaB  -3.174 -2.9142 -4.4362 
  rmsa_dkappaA  0.0051 -0.0066 -0.0064 
  rmsa_dnrmse   -8e-04 0.0017 0.0029 
  rmsa_dzhat    0.003 0.0018 0.0067 
  rmsa_dz       0.003 0.0018 0.0067 
  rmsa_dx       0.003 0.0018 0.0067 
  rmsa          0.7265 
  failures      0 
Estimator Configuration:
  Generalized inverse:   Moore-Penrose
  Iterations (r):                    1
  Tolerance:                 1.490e-08
  Final correction:               TRUE
  Regularization (α):           1.0000
  Bounds (x):                     none
  Slack sign (S ≥ 0):            FALSE
  Column scaling:                FALSE
  Fixed variables:                   0

Numerical Stability:
  kappaC:                       5.8284
  kappaB:                       5.8265
  kappaA:                       1.3641
  rank:                              3

Goodness of Fit:
  r2_partial:                   0.8263
  nrmse:                        0.4128
  nrmse_partial:                0.4168
  z_lower:        min=    0.2546  max=    0.6057  mean=    0.4377  sd=    0.1760
  z_upper:        min=    0.5947  max=    1.4147  mean=    1.0223  sd=    0.4111
  x_lower:        min=    0.2546  max=    0.6057  mean=    0.4377  sd=    0.1760
  x_upper:        min=    0.5947  max=    1.4147  mean=    1.0223  sd=    0.4111
  y_lower:        min=       NaN  max=       NaN  mean=       NaN  sd=       NaN
  y_upper:        min=       NaN  max=       NaN  mean=       NaN  sd=       NaN
bootstrap, NRMSE         : nrmse = 0.4128, mean_null = 0.4063, p_two_sided = 0.3106
bootstrap, NRMSE_partial : nrmse = 0.4168, mean_null = 0.4091, p_two_sided = 0.245
simulation, NRMSE_partial: nrmse = 0.4168, mean_null = 0.9494, p_two_sided = 9.226e-26
rows with RMSA_i >= 0.7: 3 
simulation (Laplace), NRMSE_partial: mean_null = 0.9788, p_two_sided = 2.977e-69
```

The true coefficients satisfy all three restrictions, but the estimate does not satisfy them exactly (`C %*% beta hat`), since the constraint rows are least-squares rows. `corr()` returns the row-wise correlogram together with the total RMSA (`rmsa`) and the number of failed refits (`failures`); unlike pyclsp, rclsp does not modify the fitted object, so the RMSA block is not added to `summary()`. The `y_lower`/`y_upper` lines are `NaN` because the model has no slack variables.

The bootstrap t-tests have null means close to the observed values by construction. The simulated test compares the observed NRMSE_partial with the mean NRMSE_partial obtained when `b`_M is pure N(0, 1) noise (0.95): the observed fit is better than that, and the test says nothing more. `corr(model, threshold = 0.7)` limits the output to the constraint rows with RMSA_i ≥ 0.7 (here, the third row), and `distribution = "laplace"` draws the simulated `b`_M from the standard Laplace distribution (`"uniform"`: from U(−1, 1)).

### 6. Choosing α by Cross-Validation: `cv_alpha()`

```r
library(rclsp)

# AP (TM) 4 x 4 with known totals and 8 noisy known cells, alpha chosen by
# cross-validation

set.seed(7)

# data: true X with empty cells, its row and column sums and 8 known cells
m        <- 4; p <- 4                                       # dimensions of X
X_true   <- matrix(runif(m * p, 0, 3), m, byrow = TRUE)
X_true[matrix(runif(m * p), m) < 0.3] <- 0                   # empty cells
cells    <- sample.int(m * p, 8L)                            # known cells
M        <- diag(m * p)[cells, ]                             # selection rows
draw_b   <- function() c(rowSums(X_true),                    # row sums
                         colSums(X_true),                    # column sums
                         as.numeric(t(X_true))[cells] +      # noisy cells
                           0.3 * rnorm(8))

# not informative: without bounds, Step 2 returns zhat for every alpha (no
# refits)
model    <- clsp(problem = "ap", m = m, p = p, M = M, b = draw_b())
# "not informative"
res      <- suppressWarnings(cv_alpha(model, folds = 4, seed = 7))
cat("unbounded:", res$informative, "-", res$reason, "\n")

# x >= 0: a small Monte Carlo study, alpha chosen by 4-fold CV in each
# replication
selected <- numeric(0); informative <- 0; err_cv <- err_1 <- numeric(0)
for (rep in 1:20) {
  model  <- clsp(problem = "ap", m = m, p = p, M = M, b = draw_b(),
                 bounds = c(0, NA))                     # alpha = 1 (default)
  x_1    <- model$x
  res    <- suppressWarnings(cv_alpha(model, folds = 4, seed = rep,
                                      refit = TRUE))  # refit with best alpha
  if (res$informative && informative == 0) {          # first informative
    cat(sprintf("x >= 0, replication %d: %s\n", rep, res$reason))
    cat("  alpha:       ", res$alpha, "\n")
    cat("  cv_rmse_mean:", round(res$cv_rmse_mean, 4), "\n")
    cat("  best:        ", res$best, "\n")
  }
  informative <- informative + res$informative
  selected    <- c(selected, res$model$alpha)
  err_cv      <- c(err_cv, sqrt(mean((res$model$x - X_true)^2)))
  err_1       <- c(err_1,  sqrt(mean((x_1         - X_true)^2)))
}
cat("informative replications:", informative, "of 20\n")
cat("selected alpha:\n"); print(table(selected))
cat(sprintf("RMSE of X hat: alpha by CV = %.4f, alpha = 1 = %.4f\n",
            mean(err_cv), mean(err_1)))
```

Output:

```text
unbounded: FALSE - no bounds or slack signs and a diagonal Z, Step 2 returns zhat for every α
x >= 0, replication 1: smallest mean RMSE
  alpha:        0 0.25 0.5 0.75 1
  cv_rmse_mean: 0.4966 0.5022 0.5022 0.5022 0.503
  best:         0
informative replications: 20 of 20
selected alpha:
selected
   0 0.25 0.75    1
  13    2    1    4
RMSE of X hat: alpha by CV = 0.3662, alpha = 1 = 0.3698
```

Without bounds, `cv_alpha()` makes no refit: the second step returns zhat for every α, so the folds cannot distinguish them, and the result is marked as not informative with `best` = 1. With x ≥ 0, α can change the estimate, but only in the directions left free by the totals, the known cells and the bounds; here, the mean RMSEs differ in all replications, but only slightly, and the α selected by cross-validation changes the error of the estimate of X only marginally compared with the default α = 1.

In a simulation, `informative` and `reason` should be recorded together with `best`, since a result that is not informative returns α = 1 by construction. With `refit = TRUE`, the refitted model is returned as `res$model` (the input model is not modified).

### 7. Subspace Restriction with `Z`

```r
library(rclsp)

# Linear regression with 4 regressors, the 4th coefficient excluded by a
# diagonal Z

set.seed(3)

# sample (dataset)
k        <- 30L                                      # number of observations
# constant, regressors ~ N(0, 1)
D        <- cbind(1, matrix(rnorm(3 * k), k))
y        <- as.numeric(D %*% c(1.0, 0.5, -0.5, 0.0)) + 0.2 * rnorm(k)

# model: M = D only (a general problem without C rows)
Z        <- diag(c(1, 1, 1, 0))                  # Z_44 = 0 excludes x_4
model_I  <- clsp(M = D, b = y)                   # Z = I (Moore-Penrose)
model_Z  <- clsp(M = D, b = y, Z = Z)            # Bott-Duffin
ols      <- qr.solve(D[, 1:3], y)                # OLS without the 4th column

# results
for (cs in list(list("Z = I               ", model_I),
                list("Z = diag(1, 1, 1, 0)", model_Z)))
  cat(sprintf("%s: x = [%s], rank = %d, residual = %.4f, inverse = %s\n",
              cs[[1]],
              paste(round(as.numeric(cs[[2]]$x), 4), collapse = " "),
              cs[[2]]$rank, cs[[2]]$residual, summary(cs[[2]])$inverse))
cat("OLS on columns 1-3  : x = [", paste(round(ols, 4), collapse = " "),
    "]\n", sep = "")
```

Output:

```text
Z = I               : x = [0.998 0.4791 -0.5357 -0.0031], rank = 4, residual = 0.7798, inverse = Moore-Penrose
Z = diag(1, 1, 1, 0): x = [0.9973 0.4796 -0.5359 0], rank = 3, residual = 0.7799, inverse = Bott-Duffin
OLS on columns 1-3  : x = [0.9973 0.4796 -0.5359]
```

A diagonal `Z` with `Z`_jj = 0 excludes component j of z from the estimation: here, x_4 is exactly 0, the effective rank drops from 4 to 3, the residual is slightly larger, and the other coefficients equal the ordinary least-squares estimate without the fourth column, i.e. a diagonal 0/1 `Z` acts like deleting columns of `A` while keeping the dimension of z.

`summary()` reports the Bott–Duffin inverse for any `Z` ≠ I. A non-diagonal projector restricts the Step 1 estimate to a general subspace (the range of `Z`), but cannot be combined with `bounds`, `slack_sign` or `scale`. Without bounds and with a diagonal `Z`, Step 2 returns zhat for every α (see [Step 2](#step-2-convex-correction)).

### 8. Residual-Sign Refinement (`r` > 1)

```r
library(rclsp)

# General problem: the constraint row x_1 + x_2 = 1 conflicts with the model
# rows x_1 = 1, x_2 = 2

C        <- matrix(c(1, 1), 1L)                            # x_1 + x_2 = 1
M        <- diag(2)                                        # x_1 = 1, x_2 = 2
b        <- c(1, 1, 2)
for (r in c(1, 3, 10)) {
  model  <- clsp(C = C, M = M, b = b, r = r)
  cat(sprintf(
    "r = %-2d: iterations = %d, x = [%s], y_res = [%s], C %%*%% x = %.4f\n",
    r, model$r, paste(round(as.numeric(model$x), 4), collapse = " "),
    paste(round(as.numeric(model$y), 4), collapse = " "),
    C %*% model$x))
  cat(sprintf("        nrmse = %.4f, nrmse_partial = %.4f, step1 = %s\n",
              model$nrmse, model$nrmse_partial, model$status$step1))
}

# the signs of the residual slacks do not affect x: flip Q and solve by SVD
A_flip   <- model$A
A_flip[2:3, 3:4] <- -A_flip[2:3, 3:4]                        # Q -> -Q
s        <- svd(A_flip)
cat("x with -Q:", round((s$v %*% (crossprod(s$u, b) / s$d))[1:2], 4), "\n")
```

Output:

```text
r = 1 : iterations = 1, x = [0.3333 1.3333], y_res = [], C %*% x = 1.6667
        nrmse = 1.4142, nrmse_partial = 1.3333, step1 = converged
r = 3 : iterations = 3, x = [0.25 0.75], y_res = [-0.75 -1.25], C %*% x = 1.0000
        nrmse = 0.0000, nrmse_partial = 2.0616, step1 = converged
r = 10: iterations = 3, x = [0.25 0.75], y_res = [-0.75 -1.25], C %*% x = 1.0000
        nrmse = 0.0000, nrmse_partial = 2.0616, step1 = converged
x with -Q: 0.25 0.75 
```

With `r` = 1, all three rows are fitted in least squares, and the constraint row is not met (`C %*% x` = 1.6667). With `r` > 1, the residual slacks `Q` absorb the misfit of the model rows: the constraint row is met exactly, x = (0.25, 0.75) minimizes ‖x‖² + ‖`b`_M − `M`x‖² subject to x_1 + x_2 = 1, `nrmse` (of the augmented system) is 0.0000, and `nrmse_partial` of the model rows increases from 1.3333 to 2.0616.

The iteration stops after 3 iterations, when the NRMSE no longer changes, also for `r` = 10 (`model$r`). Flipping the signs of `Q` leaves x unchanged, since y_res is unrestricted. The refinement is thus not a better fit of the model rows but a different estimator, in which x is a Ridge-type compromise (see [Residual-Sign Refinement](#residual-sign-refinement-r--1)).

### 9. Truncation of Small Singular Values: `rcond`

```r
library(rclsp)

# General problem with two nearly collinear constraint rows (singular values
# ~ 2 and 5e-7)

C        <- rbind(c(1, 1),
                  c(1, 1 + 1e-6))
b        <- c(2, 2.001)
for (cs in list(list("default", NULL),       # cutoff sqrt(max(dim(A)) * eps)
                list("1e-4   ", 1e-4))) {    # cutoff 1e-4 * s_max
  model  <- clsp(C = C, b = b, rcond = cs[[2]])
  cat(sprintf("rcond = %s: rank = %d, sv_discarded = [%s], x = [%s]\n",
              cs[[1]], model$rank, paste(signif(model$sv_discarded, 9),
                                         collapse = " "),
              paste(round(as.numeric(model$x), 4), collapse = " ")))
  cat(sprintf("  rho = %.6f, residual = %.6f, kappaA = %.4g\n", model$rho,
              model$residual, model$kappaA))
}
```

Output:

```text
rcond = default: rank = 2, sv_discarded = [], x = [-998 1000]
  rho = 0.000000, residual = 0.000000, kappaA = 4e+06
rcond = 1e-4   : rank = 1, sv_discarded = [4.99999875e-07], x = [1.0002 1.0003]
  rho = 0.000706, residual = 0.000706, kappaA = 4e+06
```

With the default cutoff (sqrt(max(dim(`A`))·eps) ≈ 2.1·10⁻⁸ relative to σ_max ≈ 2), the small singular value 5·10⁻⁷ is kept, and the exact solution x = (−998, 1000) of the nearly singular system is returned (ρ = 0); it changes by about 1000 per 0.001 change of `b`_2.

With `rcond = 1e-4`, the singular value is discarded (`rank` = 1, `sv_discarded`), and x ≈ (1, 1) is the minimum-norm solution of the truncated system `A`_k z = `b`, with ρ = 0.000706 > 0, although `A`z = `b` has an exact solution. Here, `residual` equals `rho`, because z lies in the retained row space; both refer to the cutoff in use, so ρ is "the smallest residual" only within the numerical range of `A` defined by `rcond`. `kappaA` is computed from `A` itself with `cond_tolerance` and is not affected by `rcond`.

### 10. AP (TM) with Grouped Totals and a Zero Diagonal

```r
library(rclsp)

# AP (TM) 4 x 4 with grouped totals: sums of row pairs (i = 2) and column
# pairs (j = 2)

b        <- c(10, 20,                           # sums of rows 1-2 and 3-4
              12, 20)                           # sums of columns 1-2 and 3-4
model    <- clsp(problem = "ap", m = 4, p = 4, i = 2, j = 2, b = b)
cat("C rows x columns:", model$C_idx, "\n")
cat("X hat (grouped totals, unbounded):\n"); print(round(model$x, 4))
cat("row-pair sums:   ",
    round(c(sum(model$x[1:2, ]), sum(model$x[3:4, ])), 4), "\n")
cat("column-pair sums:",
    round(c(sum(model$x[, 1:2]), sum(model$x[, 3:4])), 4), "\n")

# AP (TM) 3 x 3 with x >= 0: a zero diagonal as soft model rows vs. exact
# zeros via bounds
b        <- c(10, 1, 1,                                      # row sums
              10, 1, 1)                                      # column sums
model_s  <- clsp(problem = "ap", m = 3, p = 3, b = b, bounds = c(0, NA),
                 zero_diagonal = TRUE)                       # soft x_kk = 0
lohi     <- lapply(0:8, function(v) if (v %/% 3 == v %% 3) c(0, 0) else
                                    c(0, NA))                # exact x_kk = 0
model_h  <- clsp(problem = "ap", m = 3, p = 3, b = b, bounds = lohi)
for (cs in list(list("zero_diagonal = TRUE", model_s),
                list("bounds lo = hi = 0  ", model_h))) {
  cat(cs[[1]], ":\n", sep = ""); print(round(cs[[2]]$x, 4))
  cat("  row sums:", round(rowSums(cs[[2]]$x), 4),
      "column sums:", round(colSums(cs[[2]]$x), 4), "\n")
}
```

Output:

```text
C rows x columns: 4 16 
X hat (grouped totals, unbounded):
       [,1]   [,2]   [,3]   [,4]
[1,] 0.8125 0.8125 1.8125 1.8125
[2,] 0.8125 0.8125 1.8125 1.8125
[3,] 2.0625 2.0625 3.0625 3.0625
[4,] 2.0625 2.0625 3.0625 3.0625
row-pair sums:    10.5 20.5 
column-pair sums: 11.5 19.5 
zero_diagonal = TRUE:
     [,1] [,2] [,3]
[1,]  3.2  2.6  2.6
[2,]  2.6  0.0  0.0
[3,]  2.6  0.0  0.0
  row sums: 8.4 2.6 2.6 column sums: 8.4 2.6 2.6 
bounds lo = hi = 0  :
       [,1]   [,2]   [,3]
[1,] 0.0000 3.6667 3.6667
[2,] 3.6667 0.0000 0.0000
[3,] 3.6667 0.0000 0.0000
  row sums: 7.3333 3.6667 3.6667 column sums: 7.3333 3.6667 3.6667 
```

With `i` = `j` = 2, `C` consists of two row-pair sums and two column-pair sums (4 rows for 16 cells), and `b` starts with these four totals. The totals are inconsistent (30 vs. 32), so they are fitted in least squares (10.5, 20.5 and 11.5, 19.5) like all rows of `A`.

In the 3 × 3 problem, non-negative cells cannot meet the totals with a zero diagonal (row 1 must sum to 10 without x_11, but its other cells lie in columns 2 and 3, which sum to 1 each). `zero_diagonal = TRUE` adds the rows x_kk = 0 as model rows (with zeros appended to `b` automatically), which are traded off against the totals: x_11 = 3.2. Exact zeros require bounds with lo = hi = 0 on the diagonal cells; the misfit is then carried by the totals alone.

### 11. Reading the Results

```r
library(rclsp)

# CMLS (RP) with non-negative coefficients and a (soft) sum of 1, followed by
# the results

set.seed(11)

# sample (dataset)
k        <- 25L                                      # number of observations
D        <- matrix(rnorm(3 * k), k)                  # regressors ~ N(0, 1)
y        <- as.numeric(D %*% c(0.7, 0.4, -0.1)) + 0.1 * rnorm(k)

# model
model    <- clsp(problem = "cmls", C = matrix(1, 1L, 3L), M = D, b = c(1, y),
                 bounds = c(0, NA))

# results
# final estimate (x part of z)
cat("x     :", round(as.numeric(model$x),     4), "\n")
cat("zhat  :", round(as.numeric(model$zhat),  4), "\n")    # Step 1 (bounded)
# Step 1 (unbounded), the anchor
cat("zhat0 :", round(as.numeric(model$zhat0), 4), "\n")
# components of z at a bound
cat("fixed :", which(model$fixed),
    "at pass", model$fixed_at[model$fixed], "\n")
cat(sprintf("rho = %.4f, residual = %.4f, rank = %d of %d\n", model$rho,
            model$residual, model$rank, ncol(model$A)))
for (key in c("step1", "rho", "final", "solver", "retry", "polish",
              "tol_v", "kkt_error", "bound_error", "eq_error")) {
  val    <- model$status[[key]]
  cat(sprintf("  %-12s", key), if (is.null(val)) "NULL" else
      if (is.double(val)) sprintf("%.1e", val) else as.character(val), "\n")
}
```

Output:

```text
x     : 0.7188 0.4034 0 
zhat  : 0.7188 0.4034 0 
zhat0 : 0.7197 0.3852 -0.1071 
fixed : 3 at pass 1 
rho = 0.6934, residual = 0.6934, rank = 3 of 3
  step1        converged 
  rho          bvls 
  final        optimal 
  solver       OSQP 
  retry        NULL 
  polish       TRUE 
  tol_v        8.8e-05 
  kkt_error    4.8e-15 
  bound_error  0.0e+00 
  eq_error     1.3e-15 
```

| Field | Meaning |
|---|---|
| `x` | final estimate of the unknowns, the first n components of `z` (an `m` × `p` matrix for AP (TM) problems); the slacks are in `y` |
| `zhat` | Step 1 estimate; with `bounds` or `slack_sign`, a bounded least-squares minimizer on `A`_k (here equal to `x`: with full column rank, the bounded least-squares minimizer is unique, so Step 2 has no other solution to choose) |
| `zhat0` | unbounded Step 1 estimate `A`_k⁺`b`, the anchor of Step 2 (here, it violates the bound: −0.1071) |
| `fixed`, `fixed_at` | components of z in the final working set of Step 1 (fixed at a bound; a free component can also end at a bound) (logical), and the pass at which they were fixed (0 = free) |
| `rho` | ‖`b` − w*‖₂, the smallest residual norm of the retained system `A`_k under the bounds (`NULL` if `final = FALSE`) |
| `residual` | ‖`b` − `A`z‖₂ of the returned z with the original `A` (equal to `rho` up to solver accuracy unless singular values were discarded; a fallback to zhat has the fit w* as well) |
| `rank` | effective rank of `A`·`Z` (the rank of `A`_k), out of the number of columns of `A` |
| `status$step1` | *"converged"*, *"bvls fallback"* (the CVXR fallback solved the bounded problem) or *"not converged: \<reason\>"* (the last feasible point was kept) |
| `status$rho` | source of w*: *"pinv"* (no bounds), *"bvls"* (bounds) or *"skipped"* (`final = FALSE`) |
| `status$final` | solver status of Step 2 (*"optimal"* or *"optimal_inaccurate"*; *"optimal"* for a feasible anchor), *"fallback: \<reason\>"* (z = zhat) or *"skipped"* |
| `status$solver`, `status$retry` | Step 2 solver actually used (*"none (anchor feasible)"* if the feasible anchor was returned without a solver, *"none (no equality rows)"* if the anchor is not feasible and the canonical system has no rows or no columns, so that the anchor clipped to the bounds is the exact minimizer), and the reason of a retry with CLARABEL (`NULL` without a retry) |
| `status$polish` | whether the α = 1 solution was polished on its active set, i.e. is the exact Step 2 solution up to rounding (`FALSE` if not applied or rejected, `NULL` if Step 2 is skipped) |
| `status$tol_v` | bound and solution-space tolerance sqrt(`tolerance`)·s_u of Step 2 (s_u: the scale of the unknowns, see [Step 2](#step-2-convex-correction)); `eq_error` is verified against tol_ve = sqrt(`tolerance`)·f instead, which is not stored |
| `status$kkt_error` | largest column-weighted KKT violation of zhat on `A`_k (at most tol_g on convergence; see Step 1); without bounds or signed slacks, the unweighted max\|`A`_kᵀ(`A`_k zhat0 − `b`)\| |
| `status$scale` | whether the columns were scaled (`scale = TRUE`; `kkt_error` and `eq_error` are then computed in u = D⁻¹z) |
| `status$bound_error`, `status$eq_error` | largest bound violation of the returned z, and ‖`A`_k z − w*‖₂ |

Values at the level of rounding errors (`kkt_error`, `eq_error`) differ across platforms. A fit is usable as intended if `status$step1` is *"converged"* or *"bvls fallback"* and `status$final` does not start with *"fallback"*; this is the check applied to the refits of `corr()`, `ttest(simulate = TRUE)` and `cv_alpha()`.

### 12. Column Scaling: `scale`

```r
library(rclsp)

# General problem: one budget row whose columns differ in magnitude by a
# factor of 1000

C        <- matrix(c(1000, 1), 1L)            # 1000 x_1 + x_2 = 1000
b        <- 1000                              # (two goods priced 1000 and 1)
for (sc in c(FALSE, TRUE)) {
  model  <- clsp(C = C, b = b, scale = sc)
  x      <- as.numeric(model$x)
  cat(sprintf(
    "scale = %-5s: x = %s, C_j x_j = %s, residual = %.1e, status$scale = %s\n",
    sc, paste(round(x, 6), collapse = " "),
    paste(round(as.numeric(C) * x, 4), collapse = " "),
    model$residual, model$status$scale))
}

# with bounds: at most 300 units of good 2
for (sc in c(FALSE, TRUE)) {
  model  <- clsp(C = C, b = b, bounds = list(c(0, NA), c(0, 300)),
                 scale = sc)
  x      <- as.numeric(model$x)
  cat(sprintf(
    "scale = %-5s, 0 <= x_2 <= 300: x = %s, C_j x_j = %s, final = %s\n",
    sc, paste(round(x, 6), collapse = " "),
    paste(round(as.numeric(C) * x, 4), collapse = " "),
    model$status$final))
}
```

Output:

```text
scale = FALSE: x = 0.999999 0.001, C_j x_j = 999.999 0.001, residual = 1.1e-13, status$scale = FALSE
scale = TRUE : x = 0.5 500, C_j x_j = 500 500, residual = 4.5e-13, status$scale = TRUE
scale = FALSE, 0 <= x_2 <= 300: x = 0.999999 0.001, C_j x_j = 999.999 0.001, final = optimal
scale = TRUE , 0 <= x_2 <= 300: x = 0.7 300, C_j x_j = 700 300, final = optimal
```

Both estimates fit the row exactly; they differ in which of the many exact solutions is chosen. The minimum-norm solution minimizes x_1² + x_2² and therefore uses almost only the column with the large coefficient: a small x_1 already contributes a lot to the row (good 1 accounts for 999.999 of the budget). With `scale = TRUE`, the columns of `A`·`Z` are equilibrated to unit norm (u = D⁻¹z, d_j = 1/‖`A`·`Z`_j‖₂), and the minimum norm is taken in u, i.e. ‖u‖² = Σ_j ‖`A`·`Z`_j‖₂²·z_j²: every variable is measured in units of its own column, and the two goods contribute equally (500 each).

The bounds are rescaled with the columns and enforced exactly in both cases (x_2 ≤ 300: 700 and 300). Scaling thus changes the estimate only where the problem leaves a choice (an underdetermined or rank-deficient `A`, or Step 2); it can also change the effective rank, since the `rcond` cutoff is applied to the singular values of `A`·`Z`·D (see [Notation](#notation)), whereas `kappaC`, `kappaB` and `kappaA` are computed from `A` itself. It requires a diagonal (0/1) `Z`.

## User Reference

For comprehensive information on the estimator's capabilities, advanced configuration options and implementation details, please refer to the help pages (`?clsp`, `?corr`, `?ttest`, `?cv_alpha`, `?canonize`, `?clspError`), which contain complete descriptions of the functions, their arguments, expected input formats and output structures.

To ensure cross-platform reproducibility, all CLSP implementations use a modified condition number function based on singular values, with a relative cutoff equal to `cond_tolerance` times the largest singular value.

### Estimator: `clsp()`

```r
clsp(problem = "", C = NULL, S = NULL, M = NULL, b = NULL, m = NULL, p = NULL,
     i = 1L, j = 1L, zero_diagonal = FALSE, r = 1L, Z = NULL, rcond = NULL,
     tolerance = NULL, iteration_limit = NULL, final = NULL, alpha = NULL,
     cond_tolerance = NULL, bounds = NULL, slack_sign = NULL, scale = NULL, ...)
```

Solves the Convex Least Squares Programming (CLSP) problem and returns an object of class `"clsp"`. The arguments correspond by name to those of `CLSP().solve()` in pyclsp (the positional order differs).

This function performs a two-step estimation:<br>
(1) a pseudoinverse-based solution using either the Moore–Penrose or Bott–Duffin inverse, optionally iterated for refinement and, if `bounds` or `slack_sign` are set, computed by bounded-variable least squares;<br>
(2) a convex-programming correction using Lasso, Ridge or Elastic Net regularization (if enabled).

Please note that the rows of `C` are least-squares rows (soft), like the rows of `M`: in an inconsistent system, the fit of the `C` rows is traded off against the fit of the `M` rows. Only `bounds` and the sign of the `S` slacks (`slack_sign`) are enforced exactly; a signed slack does not make its row a hard equality or inequality. A hard-constraint mode (`C`x + `S`y = `b`_C imposed exactly) is not implemented. See [How CLSP Works](#how-clsp-works) for the mathematical details.

**Arguments:**

`problem` : *character*, optional<br>
    Structural template for matrix construction: *"ap"* or *"tm"* (allocation/tabular matrix problem), *"cmls"* or *"rp"* (constrained-model least squares, requires both `C` and `M`) or anything else (general problem with user-defined `C` and/or `M`). The type is recognized by a substring of the lower-cased string.

`C`, `S`, `M` : *numeric matrix* or `NULL`<br>
    Blocks of the design matrix `A` = [`C` | `S`; `M` | `Q`]. For AP, `C` is constructed automatically and known values are specified in `M`; a supplied `C` with `m`·`p` columns is appended below the row and column sums.

`b` : *numeric vector*<br>
    Right-hand side, one entry per row of `A` (for AP: the row sums, the column sums, the rows of a supplied `C` and the rows of `M`; the zeros of `zero_diagonal` are appended automatically). Required.

`m`, `p` : *integer* or `NULL`<br>
    Dimensions of X ∈ ℝ^{m×p}, relevant for AP. `x` is the row-major vectorization of X and is returned as an `m` × `p` matrix. In other problems, they only set the shape of `x`: `m`·`p` (or `m` or `p` alone, a divisor) must match the number of columns of `C` and `M`, and both must be positive whole numbers (else a `clspError`; `m = 3` for two variables returned a 3 × 1 `x`, and `m = TRUE` a 1 × 1 `x`).

`i`, `j` : *integer*, default = *1*<br>
    Grouping sizes for row and column sum constraints in AP (each row-sum row covers `i` consecutive rows of X, each column-sum row covers `j` consecutive columns; `m` and `p` must be divisible by `i` and `j`).

`zero_diagonal` : *logical*, default = `FALSE`<br>
    If `TRUE`, adds model rows x_kk = 0 for the diagonal of X in AP (least-squares rows, appended to `M` and `b`_M in this order; no row is merged or removed, so a known diagonal cell in `M` and its row x_kk = 0 are both fitted, e.g. x₁₁ = 3 and x₁₁ = 0 are traded off like any two observations). For an exact zero, use `bounds` with lo = hi = 0 for these cells.

`r` : *integer*, default = *1*<br>
    Number of refinement iterations for the pseudoinverse-based estimator (≥ 1; used only if `M` rows are present). When `r` > 1, the slack block `Q` is set to diag(−sign(e_M)), where e_M = `b`_M − `M`x is the model-row residual, whose entries with |e_i| ≤ `tolerance`·max(‖`b`‖₂, ‖`M`x‖₂) are treated as exact zeros (see [Residual-Sign Refinement](#residual-sign-refinement-r--1)).

`Z` : *numeric matrix* or `NULL`<br>
    A symmetric idempotent matrix (projector) defining the subspace for Bott–Duffin pseudoinversion, of size (n + s) × (n + s). If `NULL`, the identity matrix is used (Moore–Penrose). With `bounds`, `slack_sign` or `scale`, `Z` must be diagonal (0/1).

`rcond` : *numeric*, *logical* or `NULL`, default = `NULL`<br>
    Relative cutoff on the singular values of `A`·`Z` that defines `A`_k, used in the first step, for w* and ρ, and in the constraint of the second step. `FALSE` (the initial value, used when `NULL`): sqrt(max(dim(`A`))·eps); `TRUE`: `tolerance`; a number: the given cutoff, finite and in [0, 1) (`NaN`, `NA`, `Inf`, a negative value or a value ≥ 1, which would discard every singular value, signal a `clspError`).

`tolerance` : *numeric* or `NULL`, default = `NULL` (sqrt(`.Machine$double.eps`))<br>
    Convergence tolerance for the NRMSE change between refinement iterations. It also scales the rounding threshold for e_M, the bound and KKT tolerances of the bounded first step, the tie threshold of `cv_alpha()` and the tolerances of the second step: `tolerance`·s_u and `tolerance`·f for the feasible anchor, tol_v = sqrt(`tolerance`)·s_u and tol_ve = sqrt(`tolerance`)·f for the verification (see [Solvers and Verification](#solvers-and-verification)). It must be a finite positive number (else a `clspError`).

`iteration_limit` : *integer* or `NULL`, default = `NULL` (*50*)<br>
    Limit of the refinement loop (`r` > 1), which stops as soon as the number of iterations exceeds `iteration_limit`; with `bounds` or `slack_sign`, also the maximum number of passes of the bounded first step (in each refinement iteration), after which the CVXR fallback is used. A positive whole number; values above `.Machine$integer.max` (e.g. 1e300, for which `as.integer()` gave `NA`) are stored as `.Machine$integer.max`, i.e. no practical limit, as in pyclsp.

`final` : *logical* or `NULL`, default = `NULL` (`TRUE`)<br>
    If `TRUE`, the convex program of the second step is solved (see [Step 2](#step-2-convex-correction)): `z` minimizes a weighted L1/L2 norm around `zhat0` subject to `A`_k`z` = w* and to `bounds` and `slack_sign`; a feasible anchor is returned without a solver; the solution is verified with tol_v, and for α = 1 it is polished on its active set. On failure, `z` = `zhat` is returned with a warning.

`alpha` : *numeric* or `NULL`, default = `NULL` (*1*)<br>
    Regularization parameter (weight) of the second step, a single value in [0, 1]: α = 0 Lasso (L1 norm), α = 1 Tikhonov regularization/Ridge (L2 norm), 0 < α < 1 Elastic Net, whose effect depends on the units of x (see [Limitations](#limitations)). A vector of length > 1 or a list raises a `clspError` (the selection by NRMSE was removed, since all α attain the same residual; use `cv_alpha()`), as do `NA`, `NaN`, `Inf`, non-numeric and out-of-range values. The endpoints are exact (no rounding to 0 or 1). The program is solved with CLARABEL (α = 0 and 0 < α < 1) or OSQP (α = 1; `eps_abs` = `eps_rel` = 1e-10, `max_iter` = 100000 unless given; retried once with CLARABEL if it fails, is inaccurate or fails verification), unless the anchor is feasible; another CVXR solver can be selected via `solver =` in `...`. `alpha` is not used if `final` is `FALSE`.

`cond_tolerance` : *numeric* or `NULL`, default = `NULL` (*1e-14*)<br>
    Relative singular-value cutoff of the condition number function (`kappaC`, `kappaB`, `kappaA`), `NULL` or a finite number in [0, 1) (else a `clspError`); it does not depend on `rcond`.

`bounds` : `NULL`, *numeric vector of length 2*, *list of pairs* or *n × 2 matrix*, default = `NULL`<br>
    Bounds on the variables `x`, enforced in the first step by bounded-variable least squares on `A`_k (see [Bounds and Signed Slacks](#bounds-and-signed-slacks-bounded-variable-least-squares)) and imposed as constraints in the second step. One of: `NULL` (no bounds); `c(lo, hi)` (the same bounds for all `x`); `list(c(lo, hi), ...)` or a matrix with one row per variable (one pair per `x` variable, or a single pair). `NA` (or `NULL` inside a list pair, or ±`Inf`) denotes an unbounded side, and `c(NA, NA)` gives the same results as no bounds; lo ≤ hi is required and `NaN` is rejected. Bounds require a diagonal (0/1) `Z`. The coordinates excluded by `Z` (`Z`_jj = 0) are 0 in the first step, so their bounds must admit 0 (lo ≤ 0 ≤ hi), otherwise a `clspError` is raised.

`slack_sign` : *logical* or `NULL`, default = `NULL` (`FALSE`)<br>
    If `TRUE`, the slack variables of the `S` block must be ≥ 0, i.e. S_ii = +1 encodes ≤ and S_ii = −1 encodes ≥ (enforced in the same way as `bounds`, requiring a diagonal (0/1) `Z`). The constraint rows remain least-squares rows, fitted exactly on their feasible side and in least squares on their infeasible side (see Example 3). The residual slacks (`Q`) are never constrained. Without `S` columns, `slack_sign` has no effect.

`scale` : *logical* or `NULL`, default = `NULL` (`FALSE`)<br>
    If `TRUE`, the columns of `A`·`Z` are equilibrated: both steps are solved for `A`·`Z`·D with D = diag(1/‖(`A`·`Z`)_j‖₂) (1 for zero columns) in the variables u = D⁻¹`z` (with the bounds divided accordingly), and `z` = D·u is returned. `rcond`, `rank` and `sv_discarded` then refer to the singular values of `A`·`Z`·D, and the minimum-norm selection (`zhat0`, Step 2 with α = 1) and the Step 2 norms are taken in u, i.e. in ‖D⁻¹`z`‖₂, so that the estimate of an underdetermined problem can differ from the unscaled one. Requires a diagonal (0/1) `Z`. The setting is stored and used by the diagnostic refits. See [Limitations](#limitations).

`...` : optional<br>
    Arguments passed to the CVXR solver of the second step: `solver =` (a CVXR solver name; disables the CLARABEL retry) and solver-specific options (e.g. `eps_abs`, `max_iter`, `tol_gap_abs`). The options are passed to the first solver only; the CLARABEL retry uses its defaults.

    `solver` must be `NULL` or one solver name, a string in any case (e.g. `"clarabel"`); a vector, `NA` or a number signals a `clspError`, and a name that is not installed leads to the fallback to `zhat` with a warning.

The settings `final`, `rcond`, `tolerance`, `iteration_limit`, `cond_tolerance`, `Z`, `bounds`, `slack_sign` and `scale` and the fit specification (`problem`, `C`, `S`, `M`, `m`, `p`, `i`, `j`, `zero_diagonal`, stored in `spec`, and `A` without `Q`, stored in `A_base`) are kept in the returned object and reused by the refits of `corr()`, `ttest(simulate = TRUE)` and `cv_alpha()`; `alpha` is not kept (`NULL` means 1). Since `clsp()` always creates a new fit, a `NULL` argument means the initial value given above.

**Errors and warnings:**<br>
A `clspError` is signaled for malformed or inconsistent inputs (see [Conditions](#conditions)), including complex, ragged or non-numeric data (also on a refit with a new `b`), empty `bounds`, options that are not a single `TRUE`/`FALSE`, invalid `seed` or flags of the diagnostics, and unevaluated expressions as arguments (e.g. `C = quote(x)`, which `do.call()` would otherwise run as code); errors raised by user-supplied functions are passed through unchanged. A warning is issued if the bounded first step does not converge (cycle, `iteration_limit` or failed KKT verification; the CVXR fallback is then used) or if the second step falls back to `zhat`.

### The `"clsp"` Object

The object returned by `clsp()` is a named list; its fields have the names of the attributes of the pyclsp class:

| Field | Content |
|---|---|
| `A`, `A_base` | design matrix [`C` `S` 0; `M` 0 `Q`], where `Q` is empty (`r` = 1) or diag(−sign(e_M)) (`r` > 1), and the same matrix without `Q`, from which every refit starts |
| `spec` | inputs of the fit specification: `problem`, `C`, `S`, `M`, `m`, `p`, `i`, `j`, `zero_diagonal` |
| `C_idx`, `S_idx` | size c(rows, columns) of the `C` block, and the column range c(first, last) (1-based) of the `S` block in `A` (empty if last < first) |
| `b`, `Z` | right-hand side (one-column matrix) and projector |
| `rcond`, `tolerance`, `iteration_limit`, `final`, `alpha`, `bounds`, `slack_sign`, `scale` | settings of the fit (`bounds` as supplied) |
| `cond_tolerance` | relative cutoff of the condition numbers as supplied (`NULL`: the internal cutoff 1e-14), reused by the refits of the diagnostics |
| `x_lb`, `x_ub` | normalized lower and upper bounds on `x` (−`Inf`/`Inf` if unbounded) |
| `zhat`, `zhat0` | first-step estimate and the unbounded first-step estimate `A`_k⁺`b` (for the final `Q` if `r` > 1), the anchor of the second step |
| `r`, `r_max` | number of refinement iterations performed and requested |
| `rank`, `sv_discarded` | effective rank of `A`·`Z` (of `A`·`Z`·D if `scale` is `TRUE`) and the singular values at or below the cutoff (empty if none) |
| `fixed`, `fixed_at` | logical vector over `z` of the components in the final working set of the first step (fixed at a bound; a free component can also end at a bound), and the first-step pass at which each was fixed (0 = free) |
| `z`, `x`, `y` | final solution (equal to `zhat` if the second step is disabled or falls back), its variable part (`m` × `p` matrix or column vector) and its slack part (the `S` slacks followed by the residual slacks of `Q`) |
| `rho` | ‖`b` − w*‖₂, the smallest residual norm of the retained system `A`_k under the bounds, i.e. within the numerical rank (`NULL` if `final = FALSE`) |
| `residual` | ‖`b` − `A``z`‖₂ of the returned `z` with the original `A`; it agrees with `rho` up to solver accuracy unless singular values were discarded |
| `status` | named list: `step1`, `rho`, `final`, `solver`, `retry`, `polish`, `tol_v`, `kkt_error`, `scale`, `bound_error`, `eq_error` (see Example 11; `solver`, `retry`, `polish`, `tol_v` and `eq_error` are `NULL` if the second step is skipped) |
| `kappaC`, `kappaB`, `kappaA` | spectral κ() of C_canon, of `A`·C_canon⁺ and of `A` |
| `nrmse`, `nrmse_partial`, `r2_partial` | NRMSE of the full system, NRMSE and R² of the `M` block (`NaN` without `M` rows) |
| `z_lower`, `z_upper`, `x_lower`, `x_upper`, `y_lower`, `y_upper` | heuristic condition-weighted sensitivity bands, `z` ∓ |`z`|·κ(`A`)·‖`b` − `A``z`‖₂ / ‖`b`‖₂; no statistical coverage is implied |
| `seed`, `distribution` | random seed of the Monte Carlo and bootstrap diagnostics (*123456789*); `distribution` (`rnorm`) is kept from rclsp 2.0.x and not used, since `ttest(distribution = ...)` selects the distribution (default: normal); there is no `rng` field (R's random number generator is seeded with `seed`) |
| `rmsa`, `rmsa_i`, …, `rmsa_failures`, `nrmse_ttest`, `nrmse_ttest_key`, `nrmse_ttest_failures`, `cv_alpha_result` | fields of the diagnostics (empty in a fitted object; `cv_alpha_result` is set in the `model` returned by `cv_alpha()`) |

### Correlogram: `corr()`

```r
corr(object, reset = FALSE, threshold = 0)
```

Computes the structural correlogram of the CLSP constraint part: a row-deletion sensitivity analysis on the canonical constraint matrix [`C` | `S`], denoted as *C_canon*, which evaluates the marginal effect of each constraint row on numerical stability, angular alignment and estimator sensitivity.

For each row i of C_canon, it computes the Root Mean Square Alignment RMSA_i with all other rows, the changes in the condition numbers κ(`C`), κ(`B`) and κ(`A`) when row i is deleted, and the changes in `nrmse` and in the norms of `zhat`, `z` and `x`. Each deletion is followed by a refit with the fitted settings (`final`, `alpha`, `r`, `rcond`, `Z`, `tolerance`, `iteration_limit`, `cond_tolerance`, `bounds`, `slack_sign`, `scale`), i.e. k refits for k constraint rows. Warnings of the individual refits are suppressed; the refits whose first step did not converge or whose second step fell back to `zhat` are counted and reported by one summary warning with their count and reasons.

`reset` is accepted for compatibility (the values are computed for every call); `threshold`, if positive, limits the output to constraints with RMSA_i ≥ `threshold`; it must be a finite number (else a `clspError`; `NaN`, strings and lists selected no row).

**Returns** a named list: `constraint` (1-based indices), `rmsa_i`, `rmsa_dkappaC`, `rmsa_dkappaB`, `rmsa_dkappaA`, `rmsa_dnrmse`, `rmsa_dzhat`, `rmsa_dz`, `rmsa_dx` (per-row values), `rmsa` (total RMSA) and `failures` (number of failed refits).

### t-Test: `ttest()`

```r
ttest(object, reset = FALSE, sample_size = 50L, seed = NULL,
      distribution = NULL, partial = FALSE, simulate = FALSE)
```

Performs bootstrap or Monte Carlo t-tests on the NRMSE statistic: it either (a) resamples residuals via a nonparametric bootstrap to generate an empirical NRMSE sample, or (b) produces synthetic right-hand side vectors `b` from a given distribution and re-estimates the model with the fitted settings. It then runs a one-sample t-test of whether the mean of the resampled or simulated NRMSE values equals the observed NRMSE (see [Diagnostics](#diagnostics)).

`sample_size` is the size of the sample under H₀ (a whole number ≥ 2). `seed` overrides the stored seed (*123456789*); the seed is set with `set.seed()` before sampling, and the random number generator state of the session is restored afterwards. `distribution` is used only if `simulate` is `TRUE`: a function of one integer argument `n` (e.g. `rnorm`), or one of *"normal"* (default), *"uniform"* (on (−1, 1)) and *"laplace"* (scale 1). With `partial = TRUE`, the test is run on the partial NRMSE: during simulation, the C-block entries are preserved and the M-block entries are simulated; the bootstrap resamples the model-row residual e_M = `b`_M − `M`x. Without `M` rows, a warning is issued and the full NRMSE is used. `reset` is accepted for compatibility (the sample is computed for every call).

**Returns** a named list: `p_one_left` (P(nrmse ≤ null mean)), `p_one_right` (P(nrmse ≥ null mean)), `p_two_sided`, `nrmse` (observed value), `mean_null`, `std_null` and `failures` (number of failed refits, 0 for the bootstrap). The p-values are `NaN` (with one warning) if the observed NRMSE or the null sample is not finite (sd(`b`) = 0, or sd(`b`_M) = 0 for `partial = TRUE`; `mean_null` and `std_null` are then `NaN` for a non-finite null sample) or if the null sample has zero variance. A `clspError` is raised for an invalid `sample_size` or `distribution`.

### Cross-Validation: `cv_alpha()`

```r
cv_alpha(object, alphas = c(0, 0.25, 0.5, 0.75, 1), folds = 5L, seed = NULL,
         refit = FALSE, ...)
```

Selects α for the second step by K-fold cross-validation over the `M` rows (see [Choosing α by Cross-Validation](#choosing-α-by-cross-validation)). For each fold and each candidate α, the model is refitted without the held-out rows with the fitted settings (`final`, `r`, `rcond`, `Z`, `tolerance`, `iteration_limit`, `cond_tolerance`, `bounds`, `slack_sign`, `scale`), `b`_M of the held-out rows is predicted by `M`x and the root mean squared prediction error (RMSE) is recorded (`length(alphas)`·`folds` refits).

`alphas` is a flat sequence of values in [0, 1] (a numeric vector or a list of single numbers); matrices, lists of vectors and logical values signal a `clspError`, as in pyclsp. The candidates between 0 and 1 are comparable only for the units of the fitted data (see [Limitations](#limitations)). Every fold fit is checked, a failed one is retried once with CLARABEL, and an α with a failed fold is invalid. `seed` is handled as in `ttest()`. If `refit` is `TRUE` and the result is informative, the model is refitted with the best α.

**Returns** a named list: `alpha` (candidates), `cv_rmse_mean` and `cv_rmse_sd` (mean and standard deviation of the RMSE over the folds for each α, `NaN` if no refit was made or α is invalid), `best` (α with the smallest mean RMSE among the valid α, ties up to the relative difference `tolerance` going to the largest valid α; 1 if the result is not informative; `NaN` if no α or α = 1 is invalid), `informative`, `reason`, `valid` (whether all folds of each α are valid), `failures` (list of the failed fold fits, `list(alpha, fold, reason)`, folds 1-based), `fits` (list of all fold fits, `list(alpha, fold, solver, retry, valid)`) and `model`: the model refitted with the best α (if `refit` is `TRUE` and the result is informative) or the unchanged model, whose field `cv_alpha_result` holds the other elements of the result. A `clspError` is raised for a model that is not fitted, invalid `alphas` or invalid `folds`.

### `summary()` and `print()`

```r
summary(object)
print(summary(object))
print(object)
```

`summary()` returns an object of class `"summary.clsp"`: a named list of the estimator configuration, numerical stability and goodness-of-fit statistics (`inverse` (*"Bott-Duffin"* or *"Moore-Penrose"*), `rcond`, `tolerance`, `iteration_limit`, `slack_sign`, `scale`, `r`, `r_max`, `rank`, `final`, `alpha`, `rho`, `residual`, `status`, `kappaC`, `kappaB`, `kappaA`, `r2_partial`, `nrmse`, `nrmse_partial`, the bands reduced to min, max, mean and sd, `seed`, `x_bounds` (*"none"*, *"[lo, hi]"* or the ranges of the lower and upper bounds) and `n_fixed` (number of components of z fixed at a bound in the first step)). Its print method shows the lines of Examples 1 and 5, including *Bounds (x)*, *Slack sign (S ≥ 0)*, *Column scaling*, *Fixed variables* and `rank`, and *Step 2 retry* if the fit retried Step 2 with CLARABEL. `print(object)` shows `x`, `y` and the main statuses.

### Canonical Form: `canonize()`

```r
canonize(object, problem = "", C = NULL, S = NULL, M = NULL, Q = NULL, b = NULL,
         m = NULL, p = NULL, i = 1L, j = 1L, zero_diagonal = FALSE)
```

Constructs the canonical design matrix `A` = [`C` | `S`; `M` | `Q`], `b`, `C_idx`, `S_idx`, `A_base` and `spec` of a `"clsp"` object; it is called by `clsp()` and is exported for advanced use (e.g. a user-supplied `Q`).

### Conditions

rclsp reports problems in two ways. Invalid inputs signal an error condition of class `c("clspError", "error", "condition")` (the counterpart of `CLSPError` in pyclsp), which can be caught selectively with `tryCatch(..., clspError = function(e) ...)`. A numerical step that does not reach its target issues a warning, and the result is still returned: the fallback is recorded in `status` (see Example 11), which is the reliable way to check a fit programmatically. `options(warn = 2)` turns these warnings into errors. `corr()`, `ttest(simulate = TRUE)` and `cv_alpha()` suppress the warnings of their individual refits and issue one summary warning instead.

## Warnings and Troubleshooting

### Warnings of `clsp()`

| Warning | Meaning | What to do |
|---|---|---|
| Bounded least-squares active set did not converge (*reason*); using CVXR BVLS | The active-set method of the bounded Step 1 cycled (*cycle*), reached `iteration_limit` passes (*iteration_limit*) or its solution failed the KKT verification (*KKT error … > tol_g = …*). The CVXR fallback solved the same problem, and its solution passed the same verification; `status$step1` = *"bvls fallback"*. | Usually nothing: the result is a verified bounded least-squares solution. If it occurs often, check the scaling of the columns (`scale = TRUE`, see [Limitations](#limitations)) or, for *iteration_limit*, increase `iteration_limit`. |
| Bounded least-squares active set did not converge (*reason*; CVXR BVLS: *error*); the last feasible estimate is kept | Both methods failed. zhat is the last feasible point of the active-set method: it satisfies the bounds but is not a verified minimizer; `status$step1` = *"not converged: \<reason\>"*, and `status$kkt_error` gives its KKT violation. Step 2 is still run, but its target w* is then not the bounded least-squares fit. | Do not use the estimate as a least-squares solution. Equilibrate the columns with `scale = TRUE` (or rescale the columns of `C`, `S` and `M` and the bounds yourself), or discard near-null directions with a larger `rcond` (Example 9). |
| Step 2 failed (*reason*); falling back to zhat | Step 2 was not accepted: the solver raised an error (*SolverError: …*), returned a status other than *"optimal"* or *"optimal_inaccurate"* (*status …*) or its solution failed the verification (*verification failed: ‖A_k·z - w\*‖₂ = …, bound violation = …, tol_v = …*; *final verification failed: …* for the check of the returned z); with the default solver for α = 1 (OSQP), this happens only after a retry with CLARABEL. z = zhat, `status$final` = *"fallback: \<reason\>"*, and `residual` is that of zhat. | The Step 1 estimate remains a (bounded) least-squares solution; only the selection by α is lost. Try `scale = TRUE`, another solver (`clsp(..., solver = "CLARABEL")` or `"SCS"`) or solver options passed in `...`. Without active bounds or signed slacks and with a diagonal `Z`, Step 2 does not change zhat, and `final = FALSE` skips it. |

CVXR's warning "Solution may be inaccurate" is not passed on: an *"optimal_inaccurate"* solution is accepted only if it passes the verification (`status$final` = *"optimal_inaccurate"*), and any other inaccurate status leads to the retry with CLARABEL (default OSQP, α = 1) or to the fallback above. With sd(`b`) = 0, `clsp()` issues no warning: NRMSE is `Inf`, R² is `NaN`, and for `r` > 1 the iteration stops after the second iteration.

### Warnings of the Diagnostics

| Warning | Meaning | What to do |
|---|---|---|
| corr(): *N* of *k* refits failed (*reasons*) | *N* of the *k* row-deletion refits had a Step 1 that did not converge (*step1: …*) or a Step 2 fallback (*final: …*); counted in `failures`. Their values are still included in the correlogram. | Interpret the affected rows with care; the causes are those of the `clsp()` warnings above. |
| ttest(): *N* of *S* refits failed (*reasons*) | The same for the refits of `ttest(simulate = TRUE)`; counted in `failures`. Their NRMSE values are still included in the null sample. | As above. |
| No M-block present in A; falling back to full NRMSE t-test. | `partial = TRUE` for a model without model rows. | Use `partial = FALSE`. |
| The NRMSE is not finite (sd(b) = 0); p-values are undefined (nan). | The observed NRMSE or a value of the null sample is `Inf`, i.e. sd(`b`) = 0 (sd(`b`_M) = 0 for `partial = TRUE`); the p-values are `NaN`, and so are `mean_null` and `std_null` if the null sample is not finite. | Expected for a constant right-hand side; use `residual` instead of the normalized statistics. |
| The null NRMSE sample has zero variance; p-values are undefined (nan). | All values of the (finite) null sample are equal, e.g. for an exact fit, so no t-statistic exists. | Check the model; no test is possible. |
| cv_alpha(): α = [*…*] invalid, *N* failed fold fits (*reasons*) | Fold fits that failed also after the retry with CLARABEL; these α are excluded from the selection (`valid`, `failures`). | Inspect `failures`; the causes are those of the `clsp()` warnings above. |
| cv_alpha() is not informative (*reason*); best = *…* | *reason* is one of *no M rows*, *fewer M rows (l) than folds (K)*, *final is False, α is not used*, *no bounds or slack signs and a diagonal Z, Step 2 returns zhat for every α* (no refits are made in these four cases), *no valid α*, *one valid α* or *all α give the same predictions*. `best` is 1 (`NaN` if no α or α = 1 itself is invalid) and `informative` is `FALSE`. | Expected when α cannot change the estimate: keep α = 1. Otherwise, reduce `folds` or inspect `failures`. |

### Errors (`clspError`)

| Message | Cause and remedy |
|---|---|
| Right-hand side vector b must be provided. | `b` is missing. |
| At least one of C, M, m, or p must be provided. / At least one of C or M must be provided. | No specification is given (a fit needs `C` and/or `M`, or `m` and `p` for AP (TM)). |
| Both m and p must be specified. | An AP (TM) problem without `m` or `p`; note that any `problem` string containing *"ap"* or *"tm"* selects AP (TM). |
| m = … must be divisible by i = …. / p = … must be divisible by j = …. | Group sizes that do not divide the dimensions of X. |
| m must be a positive whole number. (likewise `p`, `i`, `j`) | `m`, `p`, `i` or `j` is fractional (e.g. 2.9), ≤ 0, `NA`, infinite, non-numeric or not a single value; it is no longer truncated. |
| C must have … columns. | A `C` supplied to an AP (TM) problem must have `m`·`p` columns. |
| Both C and M must be provided. | A CMLS (RP) problem requires both blocks. |
| C and S must have the same number of rows: …. / C and M must have the same number of columns: …. | Non-conformable blocks. |
| M and Q must have the same number of rows: …. | A `Q` passed to `canonize()` whose rows do not match those of `M` (also a `Q` without `M`, which has 0 rows); it failed in `cbind()`. |
| m = … and p = … do not match the … columns of C and M (x is m × p). | In a general problem, `m`·`p` (or `m` or `p` alone, a divisor) must equal the number of columns; `m = 3` for two variables returned a 3 × 1 `x`. |
| C must be numeric, not a factor. / C must be real, not complex. (likewise `S`, `M`, `Q`, `b`, `Z`) | A factor, which would become its level codes (`factor(c("red", "blue"))` was read as 2, 1), or a complex number, which would lose its imaginary part; also at any depth of a list or a data frame (`list(list(factor(…)))` and `list(list(1 + 2i))` bypassed the check of the outer object: the level codes were used, and the imaginary part was dropped with only R's coercion warning). |
| C must be numeric, not a date or time (convert it to numbers explicitly). (likewise `S`, `M`, `Q`, `b`, `Z`) | A `Date`, `POSIXct`, `POSIXlt` or `difftime`, also at any depth of a list or a data frame (`list(list(Date))` was read as days before), which would become its days or seconds since 1970 (the same dates gave x = (20454, 20455) as `Date` and (1767225600, 1767312000) as `POSIXct`) or a count in the units of a `difftime`. |
| The matrix A and vector b must have the same number of rows: …. | `b` must have one entry per row of `A`: the constraint rows (for AP (TM), the totals and then the rows of a supplied `C`), then the model rows (the zeros of `zero_diagonal` are appended automatically). Checked by `canonize()` itself, so also if it is called directly (it returned `A` with two rows and `b` with one). |
| b must have … rows (C and M; the … zero-diagonal rows are appended), got …. | With `zero_diagonal`, `b` holds the rows of `C` and `M` only, and the zeros are appended; a surplus entry was dropped without notice. |
| C must be a numeric matrix (not ragged). / b must be a numeric vector. (likewise `S`, `M`, `Q`, `Z`) | A ragged or non-numeric list that cannot be converted to a real matrix or vector. |
| C must be data, not an unevaluated expression. (likewise the other arguments of `clsp()`) | An unevaluated expression (e.g. `quote(x)`), which `do.call()` would evaluate as code. |
| C, S, M, Q and b must be finite (no NaN or inf). | Non-finite entries in the blocks or in `b`, checked by `canonize()` (also if called directly, which accepted `NaN`); `clsp()` checks `Z` with the message below. |
| problem must be a string. | A `problem` that is not a single string. |
| solver must be NULL or the name of a CVXR solver (a string). | A `solver` that is not one string, e.g. `c("OSQP", "CLARABEL")` (it signaled "the condition has length > 1"), `NA` or a number; the case does not matter (`"clarabel"`), and a name that is not installed leads to the fallback to zhat with a warning. |
| Number of refinement iterations r must be ≥ 1. | Invalid `r`. |
| iteration_limit must be a positive whole number. | An `iteration_limit` that is not a single, finite whole number ≥ 1 (e.g. `0`, `1.5`, `NA`, `"a"`); values above `.Machine$integer.max` are stored as `.Machine$integer.max`. |
| Matrix Z must be symmetric, idempotent and match the number of columns in A: …. | `Z` acts on all columns of `A` (x and the slacks of `S`), so it is (n + s) × (n + s). The message gives the expected and the actual shape, or says that a `Z` of the right shape is not symmetric and idempotent (within `tolerance`). |
| bounds must be NULL, a (lo, hi) pair, or a sequence of … (or 1) (lo, hi) pairs with lo ≤ hi. | Malformed `bounds`, `NaN` or lo > hi. |
| bounds require a diagonal (0/1) Z. / scale requires a diagonal (0/1) Z. | `bounds`, `slack_sign = TRUE` or `scale = TRUE` combined with a non-diagonal `Z`. |
| bounds conflict with Z: a coordinate excluded by Z (Z_jj = 0) is 0, but its bounds exclude 0. | A coordinate excluded by `Z` must admit 0. |
| alpha must be a single value in [0, 1]; selection by NRMSE was removed in 5.0.0 — use cv_alpha(). / alpha must be a single value in [0, 1], got …. | A vector or list of α, or a non-numeric, non-finite or out-of-range α (the message refers to the pyclsp version in which the selection was removed, i.e. rclsp 3.0.0). |
| cond_tolerance must be NULL or a finite number in [0, 1). | An invalid cutoff of the condition numbers. |
| final must be NULL, TRUE or FALSE. (likewise `slack_sign`, `scale`) | A flag of `clsp()` that is not `NULL` or a single logical value. |
| C, S, M, b and Z must be finite (no NaN or inf). | Non-finite (`NA`, `NaN` or `Inf`) entries in the inputs; they are rejected before the SVD. |
| rcond must be NULL, TRUE, FALSE or a finite number in [0, 1). / tolerance must be a finite positive number. | An invalid cutoff (e.g. `NaN`, which signaled "missing value where TRUE/FALSE needed" before) or tolerance. |
| Pseudoinverse estimate zhat failed: SVD did not converge. | The SVD of `A`·`Z` failed (rare for finite inputs). |
| Pseudoinverse estimate zhat failed. | The Step 1 estimate is not finite (e.g. by overflow for extremely large entries). |
| reset must be TRUE or FALSE. (likewise `partial`, `simulate`, `refit`) | A flag of `corr()`, `ttest()` or `cv_alpha()` that is not a single logical value or 0 or 1 (e.g. the string `"no"`). |
| seed must be NULL or a non-negative integer, got …. | A `seed` of `ttest()` or `cv_alpha()` that is not a single whole number from 0 to `.Machine$integer.max`. |
| sample_size must be an integer ≥ 2, got …. / Unsupported distribution: …. | Invalid arguments of `ttest()`. |
| cv_alpha() requires a fitted model. / alphas must be a sequence of values in [0, 1], got …. / folds must be an integer ≥ 2, got …. | Invalid use or arguments of `cv_alpha()`. |
| threshold must be a finite number. | A `threshold` of `corr()` that is not a single finite number (`NaN`, strings and lists selected no row, a complex number failed in `>=`). |

## Limitations

- **Soft constraint rows.** The rows of `C` are least-squares rows like those of `M`: in an inconsistent system, they are traded off against the model rows, and individual rows need not be met exactly (Examples 1, 5 and 10). A hard-constraint mode is not implemented. Exact restrictions are available only as `bounds` on x (box and sign restrictions, lo = hi to fix a value, Examples 2 and 10). A large row weight approximates a linear restriction at the cost of a larger κ(`A`) (Example 3), and `r` > 1 meets the constraint rows exactly only under the conditions stated in [Residual-Sign Refinement](#residual-sign-refinement-r--1), by changing the estimator (Example 8).
- **Signed slacks are not hard inequalities.** `slack_sign = TRUE` restricts the sign of the slacks of `S`, so that an inequality row is free on its feasible side; on its infeasible side, it remains a least-squares row (Example 3).
- **Step 2 needs active bounds.** Without active `bounds` or `slack_sign` and with a diagonal `Z` (in particular `Z` = I), Step 2 returns zhat for every α (the feasible anchor, without a solver), for consistent and inconsistent systems alike; α and `cv_alpha()` then have no effect (Example 6).
- **Numerical range.** All steps use `A`_k, so ρ, `rank` and the estimate depend on the cutoff `rcond`: a discarded singular value is treated as exactly zero, even if the full system has an exact solution, and ρ is the smallest residual only within the numerical range of `A` (Example 9). `kappaA` and the sensitivity bands are computed from `A` itself. The default cutoff sqrt(max(dim(`A`))·eps) grows with the number of rows, so duplicating rows can discard a direction near the cutoff: `C` = diag(1, 2.5·10⁻⁸) with `b` = (1, 1) gives x = (1, 4·10⁷), but the same rows stacked twice give (1, 0). Pass a numeric `rcond` to compare fits of different sizes on the same numerical range.
- **Ill-conditioning is reported, not removed.** A singular value above the cutoff is kept, and the estimate inherits its sensitivity: for `M` = diag(1, 10⁻⁶), changing b₂ from 10⁻⁶ to 2·10⁻⁶ changes x₂ from 1 to 2. `rcond = 1e-5` discards that direction (x₂ = 0 in both cases) at the cost of a larger residual. Step 2 selects among solutions with the same fit and does not regularize this sensitivity away; `kappaA` and the sensitivity bands show it.
- **Which minimizer.** With bounds, Step 1 returns a bounded least-squares minimizer on `A`_k: its fitted vector is unique, but zhat itself is unique only if the free columns have full column rank. The minimum-norm (bounded) least-squares solution is obtained only by Step 2 with α = 1 and `Z` = I (exact up to rounding if `status$polish` is `TRUE` or the anchor is feasible, otherwise within the solver accuracy); other α select by the L1/L2 distance to the unbounded anchor zhat0, not by the norm of z. For α = 0, the Lasso minimizer need not be unique, and the one returned depends on the solver (CLARABEL by default in rclsp and pyclsp).
- **Units and `r` > 1.** Multiplying `C`, `S`, `M` and `b` by a common factor leaves the estimate unchanged for `r` = 1 without `scale`, and with `scale = TRUE` for α = 0 and α = 1 (tested for factors from 10⁻¹² to 10⁴, and without `scale` up to 10⁹), since the tolerances follow the scale of the problem. Before the bound tolerance of Step 1 and the rows of Step 2 followed the scale of `A`, a factor of 10⁹ changed the Step 1 estimate and one of 10⁶ the Step 2 estimate.
  - With `scale = TRUE` and 0 < α < 1, the estimate depends on the factor by the definition of the Elastic Net: the scaled displacement u − u_a changes with the factor s, the L1 term by s and the squared L2 term by s², so that their relative weight depends on the units (with `C` = [[3, 2, 2, −2], [−3, 3, −3, 2]], `b` = (2, −1), 0 ≤ x ≤ 2 and α = 0.5, multiplying `C` and `b` by 0.01 moves x₁ from 0.3195 to 0.3956).
  - For `r` > 1 and `scale = FALSE`, it also depends on the factor: the refinement block `Q` = diag(−sign(e_M)) has entries ±1 in any units, so the minimum-norm trade-off between x and the `Q` slacks depends on the units of `M` and `b` (for `C`, `M`, `b` multiplied by 10⁻⁹, x can change by the order of x itself). With `scale = TRUE`, the columns of `Q` are equilibrated like the others, and the estimate does not depend on a common factor.
- **Units of x and 0 < α < 1.** The Elastic Net weighs the L1 distance ‖z − zhat0‖₁, which grows linearly with the magnitude of the values of x, against the squared L2 distance ‖z − zhat0‖₂², which grows quadratically, so that a given α in (0, 1) acts differently in different units of x (e.g. a table in thousands instead of units of a currency): in large units, every α > 0 acts nearly like Ridge, in small units every α < 1 nearly like Lasso. α = 0 and α = 1 select the same solution in any units.
  - With `C` = [[3, 2, 2, −2], [−3, 3, −3, 2]], `b` = (2, −1), 0 ≤ x ≤ 2 and α = 0.5, x₁ = 0.3956 equals the Lasso estimate, but with `b` and the bounds multiplied by 100 (x in a unit 100 times smaller), x₁/100 = 0.3502, close to the Ridge estimate 0.3492.
  - The candidates between 0 and 1 of `cv_alpha()` are therefore comparable only within fixed units: for a 4 × 4 AP problem with x ≥ 0 and eight noisy known cells, the mean RMSE of α = 0.25 (relative to the units) was 0.7648 with the totals and cells in thousandths and in units, but 0.7492, nearly that of α = 1 (0.7491), in thousands.

  Fix the units of the data before choosing α, or use α = 0 or α = 1.
- **Scaling.** The tolerances are relative (to max|`b`| / max|`A`·`Z`|, ‖`A`_kᵀ`b`‖_∞, ‖`b`‖₂, the scale s_u of the unknowns and σ_max), but by default the columns are not scaled, and columns of very different magnitude are hard for both steps: the bounded Step 1 may then fall back or not converge, and Step 2 may fall back to zhat. With `scale = TRUE` (or with columns rescaled to unit norm before the fit), such failures are rare. The fallbacks keep a feasible Step 1 estimate and are reported (see [Warnings and Troubleshooting](#warnings-and-troubleshooting)). If no singular values are discarded, scaling does not change the (bounded) least-squares fit, but it changes the minimum-norm selection of underdetermined problems, which is then made in the scaled variables (see `scale` in [`clsp()`](#estimator-clsp)).
- **Heuristic diagnostics.** The t-tests compare the observed NRMSE with the mean of a resampled or simulated null sample (for the bootstrap, close to the observed value by construction); the sensitivity bands are condition-weighted heuristics without statistical coverage; the RMSA and the correlogram describe the geometry of the constraint rows and the effect of deleting them, not statistical significance. The diagnostic refits that failed are counted but still included (see [Diagnostics](#diagnostics)).
- **Cross-validation assumptions.** `cv_alpha()` holds out random model rows and never constraint rows: this assumes that random row splits suit the application (blocked or forward folds for time-dependent data are not provided), and constraint rows computed from the observed `b`_M leak the held-out outcomes. Small differences between the candidates need not translate into a better estimate (Example 6).
- **Dense linear algebra and problem size.** All matrices are dense R matrices, including the projector `Z` of size (n + s) × (n + s), which is stored also when it is the identity. Every fit computes an SVD of `A`·`Z` (in every refinement iteration), checks the idempotency of `Z` by the dense product `Z`·`Z` and passes `A`_k to CVXR (which compiles the problem anew for every solve), so time and memory grow quickly with the number of unknowns. `corr()` (k refits), `ttest(simulate = TRUE)` (`sample_size` refits) and `cv_alpha()` (`length(alphas)`·`folds` refits) multiply the cost.

## R-Specific Differences

rclsp 3.0.0 follows pyclsp 5.0.0 in its algorithm, defaults, statuses, warnings and errors. The differences are:

- **Lasso solver.** α = 0 is solved with CLARABEL, as in pyclsp 5.0.0 (`status$solver` = *"CLARABEL"*), and is not retried. The Lasso minimizer can be non-unique; the CLARABEL interfaces of CVXR and CVXPY usually return the same one, but need not (same residual).
- **BVLS fallback.** scipy's `lsq_linear(method = "bvls")` is replaced by a bounded least-squares fallback solved with CVXR (CLARABEL, tolerances 10⁻¹²), snapped to the bounds and re-solved exactly on its free set; it is verified by the same KKT check, and its warnings name "CVXR BVLS" instead of "scipy BVLS". The main path is the same Lawson–Hanson/Stark–Parker active-set method as in pyclsp.
- **Polish LP.** The small linear program of the α = 1 polish is solved by HiGHS via CVXR, or by CLARABEL if HiGHS is not installed (scipy's `linprog(method = "highs")` in pyclsp).
- **Conditions.** Errors are conditions of class `clspError`; warnings are ordinary R warnings with the texts of pyclsp's *RuntimeWarning*s.
- **Functional interface.** `clsp()` returns a new object; the R objects are not modified in place. pyclsp's refits of an existing object (`solve()` without `C`, `M` or (`m`, `p`), `solve(b = ...)`) are internal and used by `corr()`, `ttest(simulate = TRUE)` and `cv_alpha()`; a new fit is made by calling `clsp()` again. Hence `corr()` and `ttest()` compute their results for every call (`reset` is accepted for compatibility), `corr()` additionally returns `rmsa` and `failures` (stored as attributes in pyclsp), `summary()` does not show the RMSA block, and `cv_alpha()` returns the (refitted) model as `model`. `summary()` has no `display` argument, and there is no `summarize()` alias: `print(summary(model))` prints the summary.
- **Random numbers.** The bootstrap, the simulations and the folds of `cv_alpha()` use R's random number generator, seeded with `set.seed()` with the stored or given seed for every call (the session's generator state is restored afterwards), so the samples and folds differ from those of pyclsp. There is no `rng` field (pyclsp's `self.rng`): the stored seed, or the `seed` argument, initializes R's random number generator. For simulated t-tests, `ttest(distribution = ...)` selects the distribution (default: normal, as in pyclsp); it may also be an R function. The `distribution` field of the fitted object is not consulted (it is kept from rclsp 2.0.x).
- **Random-number state.** Every CVXR solve is wrapped so that the session's random-number state (`.Random.seed`) is restored afterwards: a fit does not change later random draws (CVXR's solvers would otherwise advance the generator).
- **What matches pyclsp.** The fitted vector, ρ, the residual and the Step 2 estimate match the Python results (within numerical tolerance; for α = 0, up to the non-uniqueness of the Lasso). `zhat` (and `fixed`/`fixed_at`) need not match coefficient by coefficient when the free columns are rank-deficient: the bounded least-squares minimizer of Step 1 is then not unique, and both implementations return one of them with the same fitted vector.
- **Validation (as in pyclsp).** For AP (TM) problems, `m`, `p`, `i` and `j` must be positive whole numbers; otherwise a `clspError` "… must be a positive whole number." is signaled (e.g. "m must be a positive whole number."). pyclsp 5.0.0 applies the same check with the same message (a *CLSPError*); whole doubles such as 2 are accepted in both.
- **Indexing and types.** Indices are 1-based (`S_idx` is c(first, last), `fold`), `fixed` is a logical vector, `NULL`, `NA`/`NaN` and `TRUE`/`FALSE` replace *None*, *nan* and *True*/*False*, and `bounds` are given as `c(lo, hi)`, a list of pairs or an n × 2 matrix with `NA` for an unbounded side.

A cross-check of rclsp 3.0.0 against pyclsp 5.0.0 on 133 random problems (unbounded, bounded, signed slacks, AP (TM) with a zero diagonal, `r` > 1, badly scaled columns with and without `scale`, and cross-validated AP problems; α ∈ {0, 0.5, 1}; 399 fits, 198 of them with a Step 2 solver) gave identical statuses (`step1`, `rho`, `final`, `polish`; `solver` up to CLARABEL vs. ECOS for α = 0), fixed sets, warnings and `cv_alpha()` reasons. The maximum absolute differences were 4·10⁻¹² for zhat (5·10⁻¹³ for zhat0), 4·10⁻¹⁰ for rho and residual (in the problems with badly scaled columns; relative differences at most 3·10⁻¹⁵) and 7·10⁻¹² for z with α = 0.5 and α = 1 (4·10⁻¹³ without the badly scaled problems); for α = 0, z differed by up to 1.6·10⁻³ (non-unique Lasso minimizers, CLARABEL vs. ECOS), with residuals within 4·10⁻⁸.

The cross-check was run while pyclsp used ECOS for α = 0; with CLARABEL in both packages, the Lasso examples of the two READMEs agree to the printed digits.

## What's New in 3.0.1

Version 3.0.1 fixes the defects found in an external review of version 3.0.0 (as pyclsp 5.0.1); the full list of changes is in [NEWS.md](NEWS.md).

- The bound tolerance of the bounded first step no longer has a floor of 1: it is `tolerance`·max|`b`| / max|`A`·`Z`| in the units of z (`tolerance` if `b` = 0) instead of `tolerance`·max(1, max|`b`| / max|`A`·`Z`|), which was absolute for data in small units (e.g. a table in units of 10⁻⁹), so that the bounded first step no longer depends on the units of the data (at α = 1, nor does the estimate; for 0 < α < 1, the elastic-net estimate of Step 2 depends on the units, since its L1 and L2 terms scale differently). Found in an external review.
- With `zero_diagonal = TRUE`, a `b` with more entries than the rows of `C` and `M` raises an error ("b must have … rows (C and M; the … zero-diagonal rows are appended), got ….") instead of dropping the surplus entries without notice. Found in an external review.
- `corr()` refits with the `cond_tolerance` of the fit (new attribute `cond_tolerance`) instead of the default, so that the condition numbers of the deletion fits use the cutoff of the baseline. Found in an external review.
- The error for an invalid `Z` says whether its shape is wrong or a `Z` of the right shape is not symmetric and idempotent (within `tolerance`).
- The check that `Z` is symmetric and idempotent is absolute, within `tolerance` (the entries of a projector are at most 1 in absolute value): a relative term of 10⁻⁵ (as in numpy's `allclose`) accepted e.g. `Z` = 0.999995 with `tolerance` = 10⁻¹², whose fit was *'optimal'* with ρ = 0 and a residual of 5·10⁻⁶. Found in an external review.
- Documentation: the cutoff of the Gram-matrix route is squared on the eigenvalues; `fixed` is the final working set of the first step (a free variable can also end at a bound); the t-test p-values are descriptive (the denominator is the Monte Carlo standard error).

## What's New in 3.0.0

Version 3.0.0 implements the methodology of pyclsp 5.0.0 and revises both steps of the estimator; the full list of changes is in [NEWS.md](NEWS.md).

- Stable first step by SVD of `A`·`Z`, with one numerical-rank policy: `A`_k is used in both steps and in the reduced problems of the bounded first step; new fields `rank` and `sv_discarded`.
- New `bounds` (on x) and `slack_sign` (S-slacks ≥ 0), enforced by bounded-variable least squares (Lawson–Hanson, Stark–Parker) in the first step, verified by the full KKT conditions (`status$kkt_error`), with a CVXR fallback, and as constraints in the second step; new fields `fixed`, `fixed_at`, `zhat0`, `x_lb`, `x_ub`, `S_idx`.
- Reformulated and verified second step, `A`_k`z` = w* anchored at `zhat0`, with the new fields `rho`, `residual` and `status`, explicit warnings for fallbacks, the anchor returned without a solver when it is feasible, tight OSQP tolerances with a CLARABEL retry for α = 1, CLARABEL for the Elastic Net and the Lasso and, for α = 1, an exact polish of the solver solution on its active set, checked by the KKT conditions (`status$polish`).
- α = 1 by default; a single α in [0, 1]; new `cv_alpha()` for the cross-validation of α over the model rows.
- `corr()` and `ttest(simulate = TRUE)` refit with the fitted settings and count failed refits; with sd(`b`) = 0, `ttest()` returns `NaN` p-values with one warning.
- Optional column equilibration `scale = TRUE`.
- `Q` built from the model-row residual with a rounding tolerance; `r` > 1 no longer alters consistent systems.
- Non-finite entries in `C`, `S`, `M`, `b` or `Z` signal a `clspError` before the SVD; all errors are conditions of class `clspError`.
- `zero_diagonal = TRUE` appends the rows x_kk = 0 to `M` without merging or sorting.
- Heuristic sensitivity bands with ordered endpoints, scale-invariant degeneracy checks (`Inf`/`NaN` instead of `NA`), stricter `alpha` validation and a test suite ported from pyclsp.

**Breaking changes:** CVXR ≥ 1.9.3 (S7 1.0.0 breaks earlier versions); the meaning of `rcond` and its use in both steps; the second-step constraint (`A`_k`z` = w* instead of `Az` = `b`); `alpha = NULL` means 1 instead of an error rule, and vectors of α signal an error; the construction of `Q`; the rows of `zero_diagonal`; the return values of `corr()`, `ttest()` and `summary()`. See [NEWS.md](NEWS.md).

## Citing

If you use CLSP in your work, please cite the method:

Bolotov, I. (2025). CLSP: Linear Algebra Foundations of a Modular Two-Step Convex Optimization-Based Estimator for Ill-Posed Problems. *Mathematics*, *13*(21), 3476. [https://doi.org/10.3390/math13213476](https://doi.org/10.3390/math13213476)

and the version of the package you used (`packageVersion("rclsp")`, `citation("rclsp")`):

rclsp, version 3.0.1: A Modular Two-Step Convex Optimization Estimator for Ill-Posed Problems [R package]. [https://github.com/econcz/rclsp](https://github.com/econcz/rclsp)

```bibtex
@article{bolotov2025clsp,
  author  = {Bolotov, I.},
  title   = {{CLSP}: Linear Algebra Foundations of a Modular Two-Step Convex
             Optimization-Based Estimator for Ill-Posed Problems},
  journal = {Mathematics},
  year    = {2025},
  volume  = {13},
  number  = {21},
  pages   = {3476},
  doi     = {10.3390/math13213476}
}

@manual{rclsp,
  title   = {rclsp: A Modular Two-Step Convex Optimization Estimator for
             Ill-Posed Problems},
  note    = {R package version 3.0.1},
  url     = {https://github.com/econcz/rclsp}
}
```

## Acknowledgements

The preparation of versions 3.0.0 and 3.0.1 — code changes, tests and documentation — was assisted by Claude (Anthropic), an AI assistant.

## Bibliography
Bolotov, I. (2025). CLSP: Linear Algebra Foundations of a Modular Two-Step Convex Optimization-Based Estimator for Ill-Posed Problems. *Mathematics*, *13*(21), 3476. [https://doi.org/10.3390/math13213476](https://doi.org/10.3390/math13213476)

## License
MIT License — see the [LICENSE](LICENSE) file.
