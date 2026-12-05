#' Convex Least Squares Programming (CLSP) estimator
#'
#' @description
#' The Convex Least Squares Programming (CLSP) estimator solves
#' underdetermined, ill-posed or structurally constrained least-squares
#' problems using a modular two-step approach:
#' (1) a pseudoinverse-based solution using either the Moore–Penrose or
#'     Bott–Duffin inverse, optionally iterated for refinement and, if
#'     \code{bounds} or \code{slack_sign} are set, computed by
#'     bounded-variable least squares;
#' (2) a convex-programming correction using Lasso, Ridge or Elastic Net
#'     regularization (if enabled).
#'
#' @details
#' The problem is written as one linear system
#' \eqn{\mathbf{A}\mathbf{z} = \mathbf{b}} with constraint rows
#' \eqn{\mathbf{C}} (e.g. known totals or linear restrictions) and model
#' rows \eqn{\mathbf{M}} (e.g. observations or known cells); an inequality
#' is an equality with a slack variable (\eqn{\mathbf{S}}).
#'
#' \strong{All rows are least-squares rows.} The rows of \eqn{\mathbf{C}}
#' are fitted in the least-squares sense (soft), like the rows of
#' \eqn{\mathbf{M}}: in an inconsistent system, the fit of the
#' \eqn{\mathbf{C}} rows is traded off against the fit of the
#' \eqn{\mathbf{M}} rows, although an individual row may still be met
#' exactly. Only \code{bounds} and the sign of the \eqn{\mathbf{S}} slacks
#' (\code{slack_sign}) are enforced exactly; a signed slack does not make
#' its row a hard equality or inequality. A hard-constraint mode is not
#' implemented.
#'
#' \strong{Step 1.} \eqn{\mathbf{A}_k} is \eqn{\mathbf{A}\mathbf{Z}} with
#' the singular values \eqn{\sigma \le} \code{rcond}
#' \eqn{\cdot\,\sigma_{\max}} set to zero (one SVD); it is used throughout.
#' The unbounded estimate is
#' \eqn{\hat{\mathbf{z}}_0 = \mathbf{A}_k^{+}\mathbf{b}} (\code{zhat0}).
#' \itemize{
#'   \item \strong{Bott–Duffin form.} \code{zhat0} equals
#'     \eqn{(\mathbf{Z}\mathbf{A}^\top\mathbf{A}\mathbf{Z})^{+}
#'     \mathbf{Z}\mathbf{A}^\top\mathbf{b}} without squaring the condition
#'     number of \eqn{\mathbf{A}\mathbf{Z}}.
#'   \item \strong{Exact zero rows.} A row of \eqn{\mathbf{A}\mathbf{Z}}
#'     whose coefficients are all exactly 0 is left out of
#'     \eqn{\mathbf{A}_k}: with \eqn{b_i \ne 0}, it adds \eqn{b_i^2} to
#'     \eqn{\rho^2} and \code{residual}\eqn{^2}; it does not count in the
#'     default cutoff (a zero row appended to diag(1, 2.3e-8) discarded
#'     2.3e-8).
#'   \item \strong{Iterative refinement.} \code{zhat0} and the least-squares
#'     solutions on the free columns of the bounded Step 1 are refined once
#'     in the rows of \eqn{\mathbf{A}_k}: the residual of every row is solved
#'     again with the same pseudoinverse, and the correction is kept if no
#'     row's residual grows by more than its rounding,
#'     \eqn{10\,\epsilon\,(n_i + 1)(|\mathbf{A}_k||\mathbf{z}| +
#'     |\mathbf{b}|)_i} (\eqn{n_i}: the nonzero coefficients of row
#'     \eqn{i}). The SVD mixes the rows at the rounding level of the
#'     largest ones; the correction solves each row in its own scale and
#'     keeps \code{zhat0} the minimum-norm solution.
#'   \item \strong{Bounds.} With \code{bounds} and/or \code{slack_sign},
#'     \code{zhat} solves \eqn{\min \|\mathbf{b} - \mathbf{A}_k\mathbf{z}\|_2}
#'     subject to the bounds by bounded-variable least squares (BVLS), the
#'     Lawson–Hanson active-set method in the bounded form of Stark and
#'     Parker. From a feasible start, least-squares steps on the free
#'     columns (expressed in the orthonormal basis \eqn{\mathbf{U}_k} of the
#'     range of \eqn{\mathbf{A}_k}) are taken up to the first blocking
#'     bound, and the fixed variable with the largest violation of the KKT
#'     conditions above the rounding level of its gradient is released
#'     until none is left.
#'   \item \strong{KKT check.} The gradient of column \eqn{j} is weighted by
#'     its length relative to the longest column,
#'     \eqn{g_j = \mathbf{a}_j^\top(\mathbf{A}_k\mathbf{z} - \mathbf{b}) /
#'     w_j}, \eqn{w_j = \|\mathbf{a}_j\|_2 / \max_k \|\mathbf{a}_k\|_2}, so
#'     that a short column with a small gradient that can still fit
#'     \eqn{\mathbf{b}} is not overlooked. A fixed variable is released if
#'     its violation exceeds \eqn{f_j = (|\mathbf{A}_k|^\top\mathbf{e})_j /
#'     w_j}, the rounding level of \eqn{g_j} made up of the rounding levels
#'     \eqn{e_i} of its own rows, and the result is verified by the full
#'     KKT conditions of every variable within its own tolerance
#'     \eqn{tol_j = \max(}\code{tolerance}
#'     \eqn{\cdot (|\mathbf{A}_k|^\top(|\mathbf{A}_k||\mathbf{z}| +
#'     |\mathbf{b}|))_j / w_j, f_j)}, so that a small variable next to
#'     large ones is checked in its own scale and rescaling \code{C} and
#'     \code{b} by a common factor does not change the estimate. A repeated
#'     active set (a cycle) whose point passes this verification ends with
#'     \code{"converged"}.
#'   \item \strong{Bound tolerance.} One per variable: \code{tolerance}
#'     times the size of \eqn{z_j} in its smallest row,
#'     \eqn{\min_i (|\mathbf{A}_k||\mathbf{z}| + |\mathbf{b}|)_i /
#'     |a_{ij}|} (in \eqn{\mathbf{u}} with \code{scale = TRUE}), at least
#'     the rounding level of its rows. A least-squares step beyond a bound
#'     by more than this tolerance is interpolated to the first blocking
#'     bound; within it, the step is clipped, and a variable whose clipping
#'     changes a row of \eqn{\mathbf{A}_k\mathbf{z}} by more than its
#'     rounding level is fixed at the bound and the free problem is solved
#'     again.
#'   \item \strong{Fallback.} A cycle at a point that fails the
#'     verification, \code{iteration_limit} passes or a failed verification
#'     switch, with a warning, to a bounded least-squares fallback solved by
#'     \pkg{CVXR} (CLARABEL), whose solution is verified in the same way
#'     (the Python package uses the function \code{lsq_linear()} from
#'     \code{scipy.optimize} here, with \code{method = "bvls"} and
#'     \code{tol = 1e-15}).
#'     If the fallback fails too, the last feasible point is kept with a
#'     warning.
#'   \item \strong{Refinement.} If \eqn{r > 1} and the problem has model
#'     rows, Step 1 is repeated with
#'     \eqn{\mathbf{Q} = \mathrm{diag}(-\mathrm{sign}(\mathbf{e}_M))},
#'     \eqn{\mathbf{e}_M = \mathbf{b}_M - \mathbf{M}\mathbf{x}}, whose
#'     entries with \eqn{|e_i| \le} \code{tolerance}
#'     \eqn{\cdot (|\mathbf{b}_M| + |\mathbf{M}||\mathbf{x}|)_i}, within the
#'     tolerance of the row's own terms, are set to zero.
#' }
#'
#' \strong{Step 2.} If \code{final} is \code{TRUE}, \eqn{\mathbf{z}}
#' minimizes \eqn{(1 - \alpha)\|\mathbf{z} - \hat{\mathbf{z}}_0\|_1 +
#' \alpha\|\mathbf{z} - \hat{\mathbf{z}}_0\|_2^2} subject to
#' \eqn{\mathbf{A}_k\mathbf{z} = \mathbf{w}^*}, the bounds and the slack
#' signs, where \eqn{\mathbf{w}^* = \mathbf{A}_k\hat{\mathbf{z}}} is the
#' fitted vector of Step 1. For \eqn{\mathbf{Z} = \mathbf{I}} and
#' \eqn{\alpha = 1}, \eqn{\mathbf{z}} is the minimum-norm (bounded)
#' least-squares solution.
#' \itemize{
#'   \item \strong{rho and residual.}
#'     \eqn{\rho = \|\mathbf{b} - \mathbf{w}^*\|_2} (\code{rho}) is the
#'     smallest residual of the retained system \eqn{\mathbf{A}_k} under
#'     the bounds (with the exact zero rows of \eqn{\mathbf{A}\mathbf{Z}},
#'     \eqn{w^*_i = 0}); \code{residual} is that of the returned
#'     \eqn{\mathbf{z}} on the original \eqn{\mathbf{A}}. They agree up to
#'     solver accuracy unless singular values were discarded.
#'     \eqn{\rho = 0} is feasibility within the numerical rank, not
#'     exactness.
#'   \item \strong{Componentwise tolerances.} Every tolerance of a row or a
#'     variable is in its own terms: a row is held to
#'     \eqn{(|\mathbf{A}_k||\mathbf{z}| + |\mathbf{w}^*|)_i} plus its floor
#'     \eqn{fl_i = 10\,\epsilon\,(|\mathbf{A}_k|\boldsymbol{\sigma})_i},
#'     the rounding of its unknowns (\eqn{\sigma_j}: the size of \eqn{z_j}
#'     in its largest row,
#'     \eqn{\max_i (|\mathbf{A}_k||\hat{\mathbf{z}}| + |\mathbf{w}^*|)_i /
#'     |a_{ij}|} over the coefficients above \eqn{\sqrt{\epsilon}} of the
#'     largest of column \eqn{j}), plus
#'     \eqn{30\,\epsilon\,(|\mathbf{U}_k|\boldsymbol{\Sigma}_k
#'     |\mathbf{V}_k|^\top|\mathbf{z}|)_i} if singular values were
#'     discarded; a bound is held to the size of its own variable. Two
#'     normwise checks, which can only reject a point, use
#'     \eqn{s_u = \|\hat{\mathbf{z}}\|_\infty} (else
#'     \eqn{\|\hat{\mathbf{z}}_0\|_\infty}, else 1; in \eqn{\mathbf{u}}
#'     with \code{scale = TRUE}): the error in the units of
#'     \eqn{\mathbf{z}} and the objective.
#'   \item \strong{Feasible anchor.} If every component of the anchor
#'     \code{zhat0} lies within \code{tolerance} times its own size of its
#'     bounds (plus the rounding of \code{zhat0}), the error of the clipped
#'     anchor in the units of \eqn{\mathbf{z}},
#'     \eqn{\|\mathbf{A}_k^+(\mathbf{A}_k\mathbf{z} - \mathbf{w}^*)\|_2},
#'     is \eqn{\le} \code{tolerance} \eqn{\cdot s_u} and every row is met
#'     within (\code{tolerance} \eqn{+ 30\,\epsilon}) times its terms plus
#'     \eqn{fl_i}, the clipped anchor is returned without a solver
#'     (\code{status$solver = "none (anchor feasible)"}).
#'   \item \strong{Solver.} Otherwise, the program is solved by CLARABEL
#'     (\eqn{\alpha < 1}) or OSQP (\eqn{\alpha = 1};
#'     \code{eps_abs = eps_rel = 1e-10}, \code{max_iter = 100000} unless
#'     given), unless \code{solver} is passed in \code{...}. Retries: the
#'     default OSQP with CLARABEL; CLARABEL (the default, this retry or
#'     \code{solver = "CLARABEL"}) with
#'     \code{static_regularization_constant = 1e-12} (default 1e-8) and the
#'     other options passed, unless this option is given to CLARABEL; a
#'     given SCS with its bounds scaled. A try is retried if it fails,
#'     returns \code{"optimal_inaccurate"} or fails verification;
#'     \code{status$retry} lists the reasons, separated by "; ". Bounds
#'     that no minimizer can reach (outside
#'     \eqn{\hat{\mathbf{z}}_0 \pm (2r + tol_v)},
#'     \eqn{r = \min(f(\hat{\mathbf{z}}) / (1 - \alpha),
#'     \sqrt{f(\hat{\mathbf{z}}) / \alpha})} for the objective value
#'     \eqn{f(\cdot)}) are not passed to the solver, since a loose bound
#'     (e.g. 1e12) degrades its accuracy.
#'   \item \strong{Scales.} The program is solved in the correction
#'     \eqn{\mathbf{y} = (\mathbf{u} - \hat{\mathbf{u}}) / s_d} from the
#'     bounded Step 1 fit \eqn{\hat{\mathbf{u}}} (\code{zhat} in
#'     \eqn{\mathbf{u}}), which meets every row, with
#'     \eqn{s_d = \min(\|\hat{\mathbf{u}} - \mathbf{u}_a\|_\infty, s_u)}:
#'     each equality row is divided by its own terms at
#'     \eqn{\hat{\mathbf{u}}} (at least \code{tolerance}
#'     \eqn{\cdot (|\mathbf{A}_k|\boldsymbol{\sigma})_i}, at most
#'     \eqn{s_d} times its largest coefficient), each bound is multiplied
#'     by \eqn{s_d / v_j}, \eqn{v_j = |\hat{u}_j|} (at least
#'     \code{tolerance} \eqn{\cdot s_u}, at most \eqn{s_d}; not for OSQP
#'     and the first SCS try), and for \eqn{0 < \alpha < 1} the objective
#'     is divided by \eqn{1 - \alpha + \alpha s_d}. The absolute tolerances
#'     of the solver then apply to every row and bound in its own scale.
#'   \item \strong{Held variables.} If a row's target \eqn{w^*_i} lies
#'     within the rounding of its terms (plus \eqn{fl_i}) of the smallest
#'     or largest value that the row can take over the bounds (e.g. a zero
#'     total of cells \eqn{\ge 0}), every variable of the row must lie at
#'     the bound that attains it, and a solver value within the bound
#'     tolerance of that variable is set to the bound.
#'   \item \strong{Verification.} The solver output must cross each bound
#'     by at most \eqn{\sqrt{tolerance}} times the size of its variable,
#'     \eqn{\max(|\hat{u}_j|, v_j)}; after clipping to the bounds, every
#'     row must satisfy \eqn{|\mathbf{A}_k\mathbf{z} - \mathbf{w}^*|_i \le
#'     \sqrt{tolerance}\,(|\mathbf{A}_k||\mathbf{z}| +
#'     |\mathbf{w}^*|)_i + fl_i} (after the polishes below), the error in
#'     the units of \eqn{\mathbf{z}},
#'     \eqn{\|\mathbf{A}_k^+(\mathbf{A}_k\mathbf{z} - \mathbf{w}^*)\|_2},
#'     must be \eqn{\le tol_v = \sqrt{tolerance} \cdot s_u}, and the
#'     objective must not be larger than that of \eqn{\hat{\mathbf{z}}},
#'     which is feasible. \eqn{\|\mathbf{A}_k\mathbf{z} - \mathbf{w}^*\|_2}
#'     is not compared with a tolerance in the scale of the largest rows,
#'     which does not see a small row missed by 100 %.
#'   \item \strong{Polish (alpha = 1).} A verified solver solution is
#'     polished on its active set: the variables within their bound
#'     tolerance of a bound (then within the geometric mean of it and
#'     \code{tolerance} times their size, then within the latter) are
#'     fixed at it, and the anchor is projected exactly onto the rows on
#'     the free set. The polished point is accepted only if every row is
#'     met in its own terms, the KKT sign conditions hold and its objective
#'     is not larger than that of the solver solution; the variables that
#'     it fixed in an unmet row are released and the point is projected
#'     again (a point so reached must meet the rows and the sign conditions
#'     at the rounding level), at most 21 active sets per detection. If no
#'     polished point meets every row, the one closest to the rows is kept
#'     if it is closer than the solver solution (\code{status$polish}
#'     \code{FALSE}). The sign conditions are checked by a small linear
#'     program, solved by HiGHS via \pkg{CVXR} if it is installed, else by
#'     CLARABEL.
#'   \item \strong{Exact polish.} With a diagonal \code{Z}, a verified
#'     solver solution (for \eqn{\alpha = 1}, after the polish above) is
#'     replaced by the exact minimizer of the Step 2 program, found by a
#'     primal active-set method started from it, with the tolerances of
#'     each row, variable and optimality condition (its linear programs are
#'     solved by HiGHS, package \pkg{highs}). It is accepted if it meets
#'     every row in its own terms (plus \eqn{fl_i}), its error in the units
#'     of \eqn{\mathbf{z}} is \eqn{\le tol_v} and its objective is not
#'     larger than that of the solver solution; otherwise the solver
#'     solution is kept with \code{status$polish} \code{FALSE}.
#'   \item \strong{Final check.} The row and \eqn{\mathbf{z}}-units checks
#'     are applied to the returned \eqn{\mathbf{z}} on every path (solver,
#'     polish and feasible anchor); on failure, and after the retries if a
#'     solver solution misses a row, \eqn{\mathbf{z} = \hat{\mathbf{z}}},
#'     which meets every row, is returned with a warning stating the
#'     reason.
#' }
#'
#' \strong{Connected blocks.} If \eqn{r = 1} (or there are no \code{M}
#' rows) and \code{Z} is diagonal, the connected blocks of
#' \eqn{\mathbf{A}\mathbf{Z}} (its rows and columns joined by its exact
#' nonzeros) are solved apart, Step 1 and Step 2 each at its own scales,
#' when the scales of two blocks (the largest term
#' \eqn{|b_i| + (|\mathbf{A}||\mathbf{c}|)_i} of their rows,
#' \eqn{\mathbf{c}} the point of the bounds nearest 0) differ by more than
#' 1e6; otherwise the model is solved whole. The cutoff
#' \code{rcond} \eqn{\cdot\,\sigma_{\max}} is that of the whole
#' \eqn{\mathbf{A}\mathbf{Z}} (\code{rank} adds up), so that the split
#' changes the computation, not the estimator. An unknown in no row takes
#' its anchor 0 clipped to its bounds, and the statuses of the blocks are
#' combined (see \code{status} below). \strong{Supported range:} in a
#' connected block, the rows are met to their own terms only while their
#' scales \eqn{(|\mathbf{A}||\hat{\mathbf{z}}| + |\mathbf{b}|)_i} differ
#' by at most 1e12; beyond it, a warning says that the small rows may be
#' inaccurate (also when the status is \code{"optimal"} and
#' \code{status$polish} is \code{TRUE}).
#'
#' To ensure cross-platform reproducibility, all CLSP implementations use a
#' modified condition number function based on singular values, with a
#' relative cutoff equal to \code{cond_tolerance} times the largest
#' singular value; it does not depend on \code{rcond}.
#'
#' Version 3.1.0 of \pkg{rclsp} implements the methodology of version 5.1.0
#' of the Python package \pkg{pyclsp}.
#'
#' @param problem character scalar, optional.
#'   Structural template for matrix construction, recognized by a substring
#'   of the lower-cased string. One of:
#'   - \code{"ap"} or \code{"tm"}: allocation or tabular matrix problem
#'     (the unknowns are the cells of
#'     \eqn{\mathbf{X} \in \mathbb{R}^{m \times p}} stored row by row; the
#'     row- and column-sum rows are built from \code{m}, \code{p},
#'     \code{i}, \code{j}, and a supplied \code{C} with \eqn{m \cdot p}
#'     columns is appended below them);
#'   - \code{"cmls"} or \code{"rp"}: constrained-model least squares or
#'     RP-type (requires both \code{C} and \code{M});
#'   - \code{""} or other: general CLSP problems (user-defined
#'     \eqn{\mathbf{C}} and/or \eqn{\mathbf{M}}).
#'
#' @param C,S,M numeric matrix or \code{NULL}.
#'   Blocks of the design matrix
#'   \eqn{\mathbf{A} = \begin{bmatrix} \mathbf{C} & \mathbf{S} \\
#'                                     \mathbf{M} & \mathbf{Q}
#'                     \end{bmatrix}}.
#'   If \eqn{\mathbf{C}} and/or \eqn{\mathbf{M}} are provided, the
#'   matrix \eqn{\mathbf{A}} is constructed accordingly. The rows of
#'   \eqn{\mathbf{C}} and \eqn{\mathbf{M}} are both fitted in the
#'   least-squares sense.
#'
#' @param b numeric vector or \code{NULL}.
#'   Right-hand-side vector, required. It must have as many rows as
#'   \eqn{\mathbf{A}} (for AP: the row sums, the column sums, the rows of a
#'   supplied \code{C}, then the rows of \code{M}).
#'
#' @param m,p integer scalar or \code{NULL}.
#'   Dimensions of \eqn{\mathbf{X} \in \mathbb{R}^{m \times p}}, relevant
#'   for allocation problems (\code{"ap"}); \code{x} is then returned as an
#'   \eqn{m \times p} matrix. For AP problems, \code{m} and \code{p} must
#'   be positive whole numbers (otherwise a \code{clspError}
#'   "m must be a positive whole number." or "p must be ..."). In other
#'   problems, they only set the shape of \code{x}: positive whole numbers
#'   whose product (or \code{m} or \code{p} alone, a divisor) matches the
#'   number of columns of \code{C} and \code{M} (else a \code{clspError}).
#'
#' @param i,j integer scalar, default = \code{1}.
#'   Grouping sizes of the row- and column-sum rows in AP problems:
#'   positive whole numbers (otherwise a \code{clspError}
#'   "i must be a positive whole number." or "j must be ...") that divide
#'   \code{m} and \code{p}, respectively.
#'
#' @param zero_diagonal logical scalar, default = \code{FALSE}.
#'   If \code{TRUE}, adds soft model rows \eqn{x_{kk} = 0} for the diagonal
#'   of \eqn{\mathbf{X}} in AP problems (with zeros appended to \code{b}).
#'   The rows are appended to \code{M} without merging: a known diagonal
#'   cell in \code{M} and its row \eqn{x_{kk} = 0} are both fitted in least
#'   squares. For exact zeros, use \code{bounds} with lo = hi = 0.
#'
#' @param r integer scalar, default = \code{1}.
#'   Number of refinement iterations of the pseudoinverse-based estimator
#'   (\eqn{\ge 1}, used only if \code{M} rows are present). For
#'   \eqn{r > 1}, the slack block \eqn{\mathbf{Q}} is set to
#'   \eqn{\mathrm{diag}(-\mathrm{sign}(\mathbf{e}_M))},
#'   \eqn{\mathbf{e}_M = \mathbf{b}_M - \mathbf{M}\mathbf{x}}, with the
#'   entries \eqn{|e_i| \le} \code{tolerance}
#'   \eqn{\cdot (|\mathbf{b}_M| + |\mathbf{M}||\mathbf{x}|)_i}, within the
#'   tolerance of the row's own terms, set to zero (a normwise threshold
#'   zeroed the misfit of a small row next to large ones). With
#'   \code{scale = FALSE}, \eqn{\mathbf{Q}} has entries
#'   \eqn{\pm 1} in any units, so a common rescaling of \code{C}, \code{S},
#'   \code{M} and \code{b} can change the estimate for \eqn{r > 1}; with
#'   \code{scale = TRUE}, it does not.
#'
#'   The iteration stops when the NRMSE changes by less than
#'   \code{tolerance} (or is \code{Inf} twice), after \code{r} iterations
#'   or when the number of iterations exceeds \code{iteration_limit}.
#'
#' @param Z numeric matrix or \code{NULL}.
#'   A symmetric idempotent matrix (projector) that defines the subspace of
#'   the Bott–Duffin pseudoinverse, of size \eqn{(n + s) \times (n + s)}
#'   (all columns of \eqn{\mathbf{A}} without \eqn{\mathbf{Q}}). If
#'   \code{NULL}, the identity matrix is used, which reduces to the
#'   Moore–Penrose case. \code{bounds}, \code{slack_sign} and \code{scale}
#'   require a diagonal (0/1) \code{Z}.
#'
#'   \code{zhat0}, \code{zhat} and \code{z} lie in the subspace of \code{Z}
#'   (projected by \code{Z}; the coordinates with \eqn{Z_{jj} = 0} of a
#'   diagonal \code{Z} are exactly 0, also in Step 2).
#'
#' @param rcond numeric scalar, logical scalar or \code{NULL},
#'   default = \code{NULL}.
#'   Relative cutoff on the singular values of \eqn{\mathbf{A}\mathbf{Z}}
#'   that defines \eqn{\mathbf{A}_k} (used in Step 1, for
#'   \eqn{\mathbf{w}^*} and in Step 2):
#'   - \code{FALSE}: \eqn{\sqrt{\max(m, n) \cdot \epsilon}} (the default
#'     cutoff), \eqn{m} the rows of \eqn{\mathbf{A}} that are not exactly
#'     zero, \eqn{n} its columns;
#'   - \code{TRUE}: \code{tolerance};
#'   - numeric: the given cutoff, finite and in \eqn{[0, 1)};
#'   - \code{NULL}: as \code{FALSE}.
#'
#'   Any other value (e.g. \code{NaN}, \code{NA}, a negative number or a
#'   value \eqn{\ge 1}, which would discard every singular value) signals a
#'   \code{clspError}.
#'
#' @param tolerance numeric scalar or \code{NULL}, default = \code{NULL}.
#'   Convergence tolerance for the NRMSE change between iterations (if
#'   \code{NULL}, \code{sqrt(.Machine$double.eps)}). It also scales the
#'   rounding threshold of \eqn{\mathbf{e}_M}, the bound and KKT tolerances
#'   of Step 1, the tie threshold of \code{\link{cv_alpha}} and the
#'   verification tolerances of Step 2 (in the terms of each row and the
#'   size of each variable; \eqn{tol_v = \sqrt{tolerance} \cdot s_u} in
#'   the solution space). It must be a finite positive number (otherwise a
#'   \code{clspError}).
#'
#' @param iteration_limit integer scalar or \code{NULL},
#'   default = \code{NULL}.
#'   Maximum number of iterations of the refinement loop and of active-set
#'   passes in the bounded Step 1, a positive whole number (else a
#'   \code{clspError}; if \code{NULL}, \code{50}). Values above
#'   \code{.Machine$integer.max} are stored as \code{.Machine$integer.max}.
#'
#' @param final logical scalar or \code{NULL}, default = \code{NULL}.
#'   If \code{TRUE}, the convex program of Step 2 is solved to refine
#'   \code{zhat}: a feasible anchor is returned without a solver; otherwise
#'   the solver solution is verified row by row, retried, its variables
#'   that a row holds at a bound are set to it, and it is polished
#'   (\eqn{\alpha = 1} on its active set; every \eqn{\alpha} with a
#'   diagonal \code{Z} exactly). \code{NULL} means \code{TRUE}.
#'
#' @param alpha numeric scalar or \code{NULL}, default = \code{NULL}.
#'   Regularization parameter, a single value in \eqn{[0, 1]}:
#'   - \eqn{\alpha = 0}: Lasso (\eqn{\ell_1} norm);
#'   - \eqn{\alpha = 1}: Ridge (\eqn{\ell_2} norm);
#'   - \eqn{0 < \alpha < 1}: Elastic Net (its effect depends on the units
#'     of \eqn{\mathbf{x}}).
#'
#'   If \code{NULL}, \eqn{\alpha = 1}: the Step 2 solution is unique and,
#'   for \eqn{\mathbf{Z} = \mathbf{I}}, the minimum-norm (bounded)
#'   least-squares solution. A vector of length > 1 or a list (the
#'   selection of \eqn{\alpha} by NRMSE was removed), \code{NA},
#'   \code{NaN}, \code{Inf}, non-numeric and out-of-range values signal a
#'   \code{clspError}; see \code{\link{cv_alpha}} for the selection of
#'   \eqn{\alpha}.
#'
#' @param cond_tolerance numeric scalar or \code{NULL},
#'   default = \code{NULL}.
#'   Relative singular-value cutoff of the condition number function, a
#'   finite number in \eqn{[0, 1)} (otherwise a \code{clspError}). If
#'   \code{NULL}, the implementation uses an internal relative cutoff of
#'   1e-14.
#'
#' @param bounds \code{NULL}, a numeric vector of length 2, a list of pairs
#'   or an \eqn{n \times 2} matrix, default = \code{NULL}.
#'   Bounds on \eqn{\mathbf{x}}, enforced in Step 1 by bounded-variable
#'   least squares on \eqn{\mathbf{A}_k} and imposed as constraints in
#'   Step 2:
#'   - \code{NULL}: no bounds;
#'   - \code{c(lo, hi)}: the same bounds for all \eqn{\mathbf{x}};
#'   - \code{list(c(lo, hi), ...)} or a matrix with one row per variable:
#'     one pair per \eqn{\mathbf{x}} variable (or a single pair).
#'
#'   \code{NA}, \code{NULL} (inside a list pair) or \eqn{\pm}\code{Inf}
#'   denote an unbounded side; \code{c(NA, NA)} gives the same results as
#'   no bounds; lo \eqn{\le} hi is required, and \code{NaN} is rejected.
#'   Bounds require a diagonal (0/1) \code{Z} and must admit 0 where
#'   \eqn{Z_{jj} = 0}.
#'
#' @param slack_sign logical scalar or \code{NULL}, default = \code{NULL}.
#'   If \code{TRUE}, the slack variables of the \code{S} block must be
#'   \eqn{\ge 0} (\eqn{S_{ii} = +1} encodes \eqn{\le}, \eqn{S_{ii} = -1}
#'   encodes \eqn{\ge}); the residual slacks (\code{Q}) are never
#'   constrained. Without \code{S} columns, it has no effect. \code{NULL}
#'   means \code{FALSE}.
#'
#' @param scale logical scalar or \code{NULL}, default = \code{NULL}.
#'   If \code{TRUE}, the columns of \eqn{\mathbf{A}\mathbf{Z}} are
#'   equilibrated, \eqn{\mathbf{A}\mathbf{Z}\mathbf{D}} with
#'   \eqn{\mathbf{D} = \mathrm{diag}(1/\|(\mathbf{A}\mathbf{Z})_j\|_2)}
#'   (1 for zero columns; the column lengths are computed without overflow
#'   or underflow), and Steps 1 and 2 are solved in
#'   \eqn{\mathbf{u} = \mathbf{D}^{-1}\mathbf{z}} (the minimum-norm
#'   selection is then made in \eqn{\mathbf{u}}). Requires a diagonal (0/1)
#'   \code{Z}. \code{NULL} means \code{FALSE}.
#'
#' @param ... optional.
#'   Additional arguments passed to the \pkg{CVXR} solver of Step 2, e.g.
#'   \code{solver = "CLARABEL"} (another \pkg{CVXR} solver; the retry of
#'   the default OSQP with CLARABEL is then not made) or solver-specific
#'   options such as \code{eps_abs}. The options are passed to the solver
#'   given or the default one and to its retries with the same solver
#'   (CLARABEL with \code{static_regularization_constant = 1e-12}, SCS with
#'   scaled bounds), not to the retry of the default OSQP with CLARABEL;
#'   for OSQP, given explicitly or by default,
#'   \code{eps_abs = eps_rel = 1e-10} and \code{max_iter = 100000} apply
#'   unless given. They are stored in \code{solver_args} and reused by the
#'   refits of \code{\link{corr}}, \code{\link{ttest}} and
#'   \code{\link{cv_alpha}}.
#'
#'   \code{solver} must be \code{NULL} (the default) or one solver name, a
#'   string in any case (e.g. \code{"clarabel"}); a vector, \code{NA} or a
#'   number signals a \code{clspError}, and a name that is not installed
#'   falls back to \code{zhat} with a warning.
#'
#' @return
#' An object of class \code{"clsp"}: a named list with the fields (named as
#' the attributes of the Python class):
#' \describe{
#'   \item{\code{A}, \code{A_base}}{Canonical design matrix
#'     \eqn{[\mathbf{C}\ \mathbf{S}\ \mathbf{0}; \mathbf{M}\ \mathbf{0}\
#'     \mathbf{Q}]} and the same matrix without \eqn{\mathbf{Q}}.}
#'   \item{\code{spec}}{Inputs of the fit specification (\code{problem},
#'     \code{C}, \code{S}, \code{M}, \code{m}, \code{p}, \code{i}, \code{j},
#'     \code{zero_diagonal}).}
#'   \item{\code{C_idx}, \code{S_idx}}{Size (rows, columns) of the
#'     \code{C} block, and the column range (first, last; 1-based, empty if
#'     last < first) of the \code{S} block in \code{A}.}
#'   \item{\code{b}, \code{Z}}{Right-hand side and projector.}
#'   \item{\code{rcond}, \code{tolerance}, \code{iteration_limit},
#'     \code{final}, \code{alpha}, \code{bounds}, \code{slack_sign},
#'     \code{scale}}{The settings of the fit.}
#'   \item{\code{cond_tolerance}}{The relative cutoff of the condition
#'     numbers as supplied (\code{NULL} = the default), reused by the refits
#'     of \code{corr()}, \code{ttest()} and \code{cv_alpha()}.}
#'   \item{\code{solver_args}}{The \pkg{CVXR} options of the fit
#'     (\code{solver}, upper-cased, and the solver settings passed in
#'     \code{...}; \code{list()} if none were given), reused by the refits
#'     of \code{corr()}, \code{ttest()} and \code{cv_alpha()}; at an
#'     alpha with another default solver (OSQP for alpha = 1, CLARABEL for
#'     alpha < 1), only if \code{solver} was given. Options that the solver
#'     of a refit rejects by their name (R's "unused argument") are dropped
#'     there, and \code{solver} is kept.}
#'   \item{\code{x_lb}, \code{x_ub}}{Lower and upper bounds on \code{x}
#'     (\eqn{\mp}\code{Inf} if unbounded).}
#'   \item{\code{zhat}, \code{zhat0}}{Step 1 estimate and the unbounded
#'     Step 1 estimate \eqn{\mathbf{A}_k^{+}\mathbf{b}}, the anchor of
#'     Step 2.}
#'   \item{\code{rank}, \code{sv_discarded}}{Effective rank of
#'     \eqn{\mathbf{A}\mathbf{Z}} (the rank of \eqn{\mathbf{A}_k}; of a
#'     model split into blocks, the sum over the blocks) and the discarded
#'     singular values (of \eqn{\mathbf{A}\mathbf{Z}\mathbf{D}} if
#'     \code{scale} is \code{TRUE}), padded with zeros to
#'     \eqn{\min(m, n) -} \code{rank} values (\eqn{m \times n} the size of
#'     \eqn{\mathbf{A}\mathbf{Z}}; empty if \code{rank} =
#'     \eqn{\min(m, n)}, e.g. for a tall matrix of full column rank, also
#'     with exact zero rows appended).}
#'   \item{\code{fixed}, \code{fixed_at}}{Final working set of Step 1, i.e.
#'     the components of \eqn{\mathbf{z}} that the active-set method (or,
#'     after a fallback, the CVXR fallback) fixed at a bound (a logical
#'     vector), and the pass of fixing (0 = free). It is not the set of
#'     binding bounds: a free component can also end at a bound.}
#'   \item{\code{r}, \code{r_max}}{Number of refinement iterations performed
#'     and requested.}
#'   \item{\code{z}, \code{x}, \code{y}}{Final estimate, its variable part
#'     (an \eqn{m \times p} matrix for AP problems) and its slack part (the
#'     \code{S} slacks followed by the residual slacks of \code{Q}).}
#'   \item{\code{rho}, \code{residual}}{\eqn{\|\mathbf{b} -
#'     \mathbf{w}^*\|_2}, the smallest residual of the retained system
#'     \eqn{\mathbf{A}_k} under the bounds (\code{NULL} if \code{final} is
#'     \code{FALSE}; an exact zero row adds \eqn{b_i^2} to
#'     \eqn{\rho^2}), and \eqn{\|\mathbf{b} - \mathbf{A}\mathbf{z}\|_2}
#'     with the original \eqn{\mathbf{A}}. Both norms (like
#'     \code{eq_error}, the NRMSE, the partial \eqn{R^2} and the
#'     sensitivity bands) are computed without overflow or underflow:
#'     with \code{C} = \code{rbind(1, 0)} and \code{b} = (s, s),
#'     \code{rho} = \code{residual} = |s| also at s = 1e-170 and 1e155.}
#'   \item{\code{status}}{Named list: \code{step1} (\code{"converged"},
#'     \code{"bvls fallback"} or \code{"not converged: <reason>"}),
#'     \code{rho} (\code{"pinv"}, \code{"bvls"} or \code{"skipped"}),
#'     \code{final} (solver status, \code{"fallback: <reason>"} or
#'     \code{"skipped"}), \code{solver} (the Step 2 solver used,
#'     \code{"none (anchor feasible)"}, \code{"none (no equality rows)"}
#'     for a system without rows or columns whose anchor is not feasible,
#'     or \code{NULL}), \code{retry}
#'     (reasons of the Step 2 retries, separated by \code{"; "}, or
#'     \code{NULL}), \code{polish} (whether the Step 2 solution was
#'     polished: on its active set for alpha = 1, by the exact polish for
#'     every alpha with a diagonal \code{Z}; \code{TRUE}, \code{FALSE},
#'     or \code{NULL} if Step 2 is skipped), \code{tol_v} (the
#'     solution-space tolerance; the bounds and the rows are verified in the
#'     size of each variable and the terms of each row instead),
#'     \code{kkt_error} (KKT violation of Step 1, at most its componentwise
#'     tolerance on convergence; without bounds the unweighted
#'     \eqn{\max|\mathbf{A}_k^\top(\mathbf{A}_k\hat{\mathbf{z}}_0 -
#'     \mathbf{b})|}), \code{scale}, \code{bound_error} and
#'     \code{eq_error} (\eqn{\|\mathbf{A}_k\mathbf{z} - \mathbf{w}^*\|_2},
#'     \code{NULL} if skipped). Of a model split into blocks, the statuses
#'     of the blocks are combined: \code{step1} is the first one other than
#'     \code{"converged"}, \code{final} the first fallback (else
#'     \code{"optimal_inaccurate"} if a block has it, else
#'     \code{"optimal"}), \code{solver} the solvers that ran, joined by
#'     \code{", "} (else the first \code{"none (...)"}), \code{retry} the
#'     retries joined by \code{"; "}, \code{polish} \code{TRUE} if every
#'     block that ran a solver was polished, \code{tol_v} and
#'     \code{kkt_error} the largest; \code{residual}, \code{bound_error}
#'     and \code{eq_error} are those of the whole model.}
#'   \item{\code{kappaC}, \code{kappaB}, \code{kappaA}}{Condition numbers of
#'     the constraint rows, of \eqn{\mathbf{A}\mathbf{C}^{+}_{canon}} and of
#'     \eqn{\mathbf{A}}.}
#'   \item{\code{nrmse}, \code{nrmse_partial}, \code{r2_partial}}{NRMSE over
#'     the full system and NRMSE and \eqn{R^2} over the \code{M} block
#'     (\code{NaN} without \code{M} rows).}
#'   \item{\code{z_lower}, \code{z_upper}, \code{x_lower}, \code{x_upper},
#'     \code{y_lower}, \code{y_upper}}{Heuristic condition-weighted
#'     sensitivity bands \eqn{\mathbf{z} \mp |\mathbf{z}| \kappa(\mathbf{A})
#'     \|\mathbf{b} - \mathbf{A}\mathbf{z}\|_2 / \|\mathbf{b}\|_2} (no
#'     statistical coverage).}
#'   \item{\code{rmsa}, \code{rmsa_i}, ..., \code{nrmse_ttest},
#'     \code{cv_alpha_result}}{Fields used by the diagnostics (empty after
#'     a fit).}
#'   \item{\code{seed}}{Random seed of the diagnostics (123456789).}
#'   \item{\code{distribution}}{Kept from rclsp 2.0.x and not used:
#'     \code{ttest(distribution = ...)} selects the distribution (default:
#'     normal).}
#' }
#' Class-specific methods such as \code{summary.clsp()},
#' \code{corr.clsp()}, \code{ttest.clsp()} and \code{cv_alpha.clsp()} can be
#' used to extract, analyze and summarize the results.
#'
#' A condition of class \code{"clspError"} (see \code{\link{clspError}}) is
#' signaled for malformed or inconsistent inputs: a \code{problem} that is
#' not a string; a missing \code{b};
#' neither \code{C}, \code{M} nor (\code{m}, \code{p}); for AP, a missing
#' \code{m} or \code{p}, an \code{m}, \code{p}, \code{i} or \code{j} that
#' is not a positive whole number ("m must be a positive whole number.",
#' likewise for \code{p}, \code{i}, \code{j}) or an indivisible \code{i} or
#' \code{j}; a missing \code{C} or \code{M} for CMLS; non-conformable
#' blocks; non-finite (\code{NA}, \code{NaN} or \code{Inf}) entries in
#' \code{C}, \code{S}, \code{M}, \code{b} or \code{Z}; \eqn{r < 1}; an
#' invalid \code{Z}; invalid \code{bounds}; \code{bounds},
#' \code{slack_sign} or \code{scale} with a non-diagonal \code{Z}; bounds
#' excluding 0 on a coordinate excluded by \code{Z}; an invalid
#' \code{alpha}, \code{rcond}, \code{tolerance}, \code{iteration_limit},
#' \code{cond_tolerance}, \code{solver} or flag; a failed pseudoinverse. A
#' warning is issued if the bounded Step 1 does not converge (a cycle at a
#' point that fails the KKT verification, \code{iteration_limit} passes or
#' a failed KKT verification; the CVXR BVLS is then used), if the rows of a
#' connected block of \eqn{\mathbf{A}} differ in scale by more than 1e12,
#' or if Step 2 falls back to \code{zhat}.
#'
#' @section Warnings and troubleshooting:
#' \strong{Warnings of \code{clsp()}}
#' \itemize{
#'   \item \strong{Bounded least-squares active set did not converge
#'     (\emph{reason}); using CVXR BVLS.} The active-set method of the
#'     bounded Step 1 cycled at a point that failed the KKT verification
#'     (\emph{cycle}), reached \code{iteration_limit} passes
#'     (\emph{iteration_limit}) or its solution failed the KKT
#'     verification (\emph{KKT error ..., ... times its componentwise
#'     tolerance}). The CVXR fallback solved the same problem, and its
#'     solution passed the same verification; \code{status$step1} =
#'     \code{"bvls fallback"}. Usually nothing is to be done: the result is
#'     a verified bounded least-squares solution. If it occurs often, check
#'     the scaling of the columns (\code{scale = TRUE}, see Limitations)
#'     or, for \emph{iteration_limit}, increase \code{iteration_limit}.
#'   \item \strong{Bounded least-squares active set did not converge
#'     (\emph{reason}; CVXR BVLS: \emph{error}); the last feasible
#'     estimate is kept.} Both methods failed. zhat is the last feasible
#'     point of the active-set method: it satisfies the bounds but is not
#'     a verified minimizer; \code{status$step1} =
#'     \code{"not converged: <reason>"}, and \code{status$kkt_error} gives
#'     its KKT violation. Step 2 is still run, but its target w* is then
#'     not the bounded least-squares fit. Do not use the estimate as a
#'     least-squares solution. Equilibrate the columns with
#'     \code{scale = TRUE} (or rescale the columns of \code{C}, \code{S}
#'     and \code{M} and the bounds yourself), or discard near-null
#'     directions with a larger \code{rcond}.
#'   \item \strong{the rows of a connected block of A differ in scale by a
#'     factor of ... (> 1e+12): its small rows are met only to the rounding
#'     of its large ones, and their fit may be inaccurate.} In a connected
#'     block of \eqn{\mathbf{A}_k}, the row scales
#'     \eqn{(|\mathbf{A}||\hat{\mathbf{z}}| + |\mathbf{b}|)_i} differ by
#'     more than the supported range, 1e12 (see Details, Connected blocks):
#'     the SVD, the least-squares solves and the solvers meet the small rows
#'     only to about eps times the large ones. The result is still
#'     returned, also as \code{"optimal"} with \code{status$polish}
#'     \code{TRUE}. Check the small rows of the block
#'     (\code{b - A \%*\% z}). Measure the large and the small quantities
#'     in units closer to each other, or model them as separate blocks (no
#'     unknown in common), which are solved apart.
#'   \item \strong{Step 2 failed (\emph{reason}); falling back to zhat.}
#'     Step 2 was not accepted: the solver raised an error
#'     (\emph{SolverError: ...}), returned a status other than
#'     \code{"optimal"} or \code{"optimal_inaccurate"} (\emph{status ...})
#'     or its solution failed the verification (\emph{verification failed:
#'     a bound is crossed by ... times its tolerance}, \emph{...
#'     ||A_k+ (A_k z - w*)||_2 = ... > tol_v = ...}, \emph{... a row of
#'     A_k z = w* is unmet by ... times its tolerance} for a row missed in
#'     its own terms, e.g. a small row next to large ones, or
#'     \emph{objective ... exceeds that of zhat}; \emph{final verification
#'     failed: ...} for the check of the returned z). With the default
#'     solvers or \code{solver = "CLARABEL"}, this happens only after the
#'     retries (with CLARABEL, and with CLARABEL at
#'     \code{static_regularization_constant = 1e-12}), with
#'     \code{solver = "SCS"} after its retry on scaled bounds. z = zhat,
#'     \code{status$final} = \code{"fallback: <reason>"}, and
#'     \code{residual} is that of zhat. The Step 1 estimate remains a
#'     (bounded) least-squares solution; only the selection by alpha is
#'     lost. Try \code{scale = TRUE}, another solver
#'     (\code{clsp(..., solver = "CLARABEL")} or the less accurate
#'     first-order \code{"SCS"}) or solver options passed in \code{...};
#'     for an unmet row, alpha = 1 (whose polish usually meets every row)
#'     or tighter solver tolerances. Without active bounds or signed slacks
#'     and with a diagonal \code{Z}, Step 2 does not change zhat, and
#'     \code{final = FALSE} skips it.
#' }
#' CVXR's warning "Solution may be inaccurate" is not passed on: an
#' \code{"optimal_inaccurate"} solution is accepted only if it passes the
#' verification (\code{status$final} = \code{"optimal_inaccurate"}), and
#' any other inaccurate status leads to the retries or to the fallback
#' above. With sd(\code{b}) = 0, i.e. all entries of \code{b} (of
#' \eqn{\mathbf{b}_M} for \eqn{R^2} and the partial NRMSE) exactly equal,
#' \code{clsp()} issues no warning: NRMSE is \code{Inf}, \eqn{R^2} is
#' \code{NaN}, the p-values of \code{ttest()} are \code{NaN} (with a
#' warning) and for \code{r} > 1 the iteration stops after the second
#' iteration.
#'
#' \strong{Warnings of the diagnostics}
#' \itemize{
#'   \item \strong{corr(): \emph{N} of \emph{k} refits failed
#'     (\emph{reasons}).} \emph{N} of the \emph{k} row-deletion refits had
#'     a Step 1 that did not converge (\emph{step1: ...}) or a Step 2
#'     fallback (\emph{final: ...}); they are counted in \code{failures},
#'     and their values are still included in the correlogram. Interpret
#'     the affected rows with care; the causes are those of the
#'     \code{clsp()} warnings above.
#'   \item \strong{ttest(): \emph{N} of \emph{S} refits failed
#'     (\emph{reasons}).} The same for the refits of
#'     \code{ttest(simulate = TRUE)}, counted in \code{failures}; their
#'     NRMSE values are still included in the null sample.
#'   \item \strong{No M-block present in A; falling back to full NRMSE
#'     t-test.} \code{partial = TRUE} for a model without model rows. Use
#'     \code{partial = FALSE}.
#'   \item \strong{The NRMSE is not finite (sd(b) = 0); p-values are
#'     undefined (nan).} The observed NRMSE or a value of the null sample
#'     is \code{Inf}, i.e. sd(\code{b}) = 0 (sd(b_M) = 0 for
#'     \code{partial = TRUE}); the p-values are \code{NaN}, and so are
#'     \code{mean_null} and \code{std_null} if the null sample is not
#'     finite. This is expected for a constant right-hand side; use
#'     \code{residual} instead of the normalized statistics.
#'   \item \strong{The null NRMSE sample has zero variance; p-values are
#'     undefined (nan).} All values of the (finite) null sample are equal,
#'     e.g. for an exact fit, so no t-statistic exists. Check the model; no
#'     test is possible.
#'   \item \strong{cv_alpha(): alpha = \[...\] invalid, \emph{N} failed fold
#'     fits (\emph{reasons}).} Fold fits that failed also after the retry
#'     with CLARABEL; these alpha are excluded from the selection
#'     (\code{valid}, \code{failures}). Inspect \code{failures}; the
#'     causes are those of the \code{clsp()} warnings above.
#'   \item \strong{cv_alpha() is not informative (\emph{reason}); best =
#'     ...} The \emph{reason} is one of \emph{no M rows}, \emph{fewer M
#'     rows (l) than folds (K)}, \emph{final is False, alpha is not used},
#'     \emph{no bounds or slack signs and a diagonal Z, Step 2 returns zhat
#'     for every alpha} (no refits are made in these four cases), \emph{no
#'     valid alpha}, \emph{one valid alpha} or \emph{all alpha give the
#'     same predictions}. \code{best} is 1 (\code{NaN} if no alpha or
#'     alpha = 1 itself is invalid) and \code{informative} is
#'     \code{FALSE}. This is expected when alpha cannot change the
#'     estimate: keep alpha = 1. Otherwise, reduce \code{folds} or inspect
#'     \code{failures}.
#' }
#'
#' @section Limitations:
#' \itemize{
#'   \item \strong{Soft constraint rows.} The rows of \code{C} are
#'     least-squares rows like those of \code{M}: in an inconsistent
#'     system, they are traded off against the model rows, and individual
#'     rows need not be met exactly. A hard-constraint mode is not
#'     implemented; exact restrictions are available only as \code{bounds}
#'     on x (box and sign restrictions, lo = hi to fix a value). A large
#'     row weight approximates a linear restriction at the cost of a larger
#'     kappa(\code{A}), and \code{r} > 1 meets the constraint rows exactly
#'     only under the conditions stated in Residual-Sign Refinement (README),
#'     by changing the estimator.
#'   \item \strong{Signed slacks are not hard inequalities.}
#'     \code{slack_sign = TRUE} restricts the sign of the slacks of
#'     \code{S}, so that an inequality row is free on its feasible side; on
#'     its infeasible side, it remains a least-squares row.
#'   \item \strong{Step 2 needs active bounds.} Without active
#'     \code{bounds} or \code{slack_sign} and with a diagonal \code{Z} (in
#'     particular \code{Z} = I), Step 2 returns zhat for every alpha (the
#'     feasible anchor, without a solver), for consistent and inconsistent
#'     systems alike; alpha and \code{cv_alpha()} then have no effect.
#'   \item \strong{Numerical range.} All steps use \eqn{\mathbf{A}_k}, so
#'     rho, \code{rank} and the estimate depend on the cutoff
#'     \code{rcond}: a discarded singular value is treated as exactly zero,
#'     even if the full system has an exact solution, and rho is the
#'     smallest residual only within the numerical range of \code{A}.
#'     \code{kappaA} and the sensitivity bands are computed from \code{A}
#'     itself. The default cutoff sqrt(max(dim(\code{A})) \eqn{\cdot} eps)
#'     grows with the number of rows (exact zero rows do not count), so
#'     duplicating rows can discard a direction near the cutoff:
#'     \code{C} = diag(1, 2.5e-8) with
#'     \code{b} = (1, 1) gives x = (1, 4e7), but the same rows stacked
#'     twice give (1, 0). Pass a numeric \code{rcond} to compare fits of
#'     different sizes on the same numerical range.
#'   \item \strong{Rows of very different scales.} Blocks of \code{A} with
#'     no unknown in common are solved apart when their scales differ by
#'     more than 1e6, but within a connected block the rows are met to their
#'     own terms only while their scales
#'     \eqn{(|\mathbf{A}||\hat{\mathbf{z}}| + |\mathbf{b}|)_i} differ by
#'     at most 1e12 (see Details, Connected blocks). Beyond that, a warning
#'     is issued, and small rows (e.g. totals of 1 in a table with totals of
#'     1e14) may be inaccurate although the status is \code{"optimal"} and
#'     \code{status$polish} is \code{TRUE}. Within the range, a variable
#'     whose own rows differ in scale by more than about 1e5 can still stop
#'     short of its minimizer in Step 1 (see the KKT tolerances in Details).
#'   \item \strong{Ill-conditioning is reported, not removed.} A singular
#'     value above the cutoff is kept, and the estimate inherits its
#'     sensitivity: for \code{M} = diag(1, 1e-6), changing b_2 from 1e-6 to
#'     2e-6 changes x_2 from 1 to 2. \code{rcond = 1e-5} discards that
#'     direction (x_2 = 0 in both cases) at the cost of a larger residual.
#'     Step 2 selects among solutions with the same fit and does not
#'     regularize this sensitivity away; \code{kappaA} and the sensitivity
#'     bands show it.
#'   \item \strong{Which minimizer.} With bounds, Step 1 returns a bounded
#'     least-squares minimizer on \eqn{\mathbf{A}_k}: its fitted vector is
#'     unique, but zhat itself is unique only if the free columns have full
#'     column rank. The minimum-norm (bounded) least-squares solution is
#'     obtained only by Step 2 with alpha = 1 and \code{Z} = I (exact up to
#'     rounding if \code{status$polish} is \code{TRUE} or the anchor is
#'     feasible, within the supported range of row scales, otherwise within
#'     the solver accuracy); other alpha select
#'     by the L1/L2 distance to the unbounded anchor zhat0, not by the norm
#'     of z. For alpha = 0, the Lasso minimizer need not be unique, and the
#'     one returned depends on the solver (CLARABEL by default in rclsp and
#'     pyclsp).
#'   \item \strong{Units and \code{r} > 1.} Multiplying \code{C}, \code{S},
#'     \code{M} and \code{b} by a common factor leaves the estimate
#'     unchanged for \code{r} = 1 without \code{scale}, and with
#'     \code{scale = TRUE} for alpha = 0 and alpha = 1 (tested for factors
#'     from 1e-12 to 1e4, and without \code{scale} up to 1e9), since the
#'     tolerances follow the scale of the problem. Before the bound
#'     tolerance of Step 1 and the rows of Step 2 followed the scale of
#'     \code{A}, a factor of 1e9 changed the Step 1 estimate and one of 1e6
#'     the Step 2 estimate.
#'     \itemize{
#'       \item With \code{scale = TRUE} and 0 < alpha < 1, the estimate
#'         depends on the factor by the definition of the Elastic Net: the
#'         scaled displacement u - u_a changes with the factor s, the L1
#'         term by s and the squared L2 term by s^2, so that their relative
#'         weight depends on the units (with \code{C} = \[\[3, 2, 2, -2\],
#'         \[-3, 3, -3, 2\]\], \code{b} = (2, -1), 0 <= x <= 2 and
#'         alpha = 0.5, multiplying \code{C} and \code{b} by 0.01 moves x_1
#'         from 0.3195 to 0.3956).
#'       \item For \code{r} > 1 and \code{scale = FALSE}, it also depends
#'         on the factor: the refinement block \code{Q} = diag(-sign(e_M))
#'         has entries +-1 in any units, so the minimum-norm trade-off
#'         between x and the \code{Q} slacks depends on the units of
#'         \code{M} and \code{b} (for \code{C}, \code{M}, \code{b}
#'         multiplied by 1e-9, x can change by the order of x itself). With
#'         \code{scale = TRUE}, the columns of \code{Q} are equilibrated
#'         like the others, and the estimate does not depend on a common
#'         factor.
#'     }
#'   \item \strong{Units of x and 0 < alpha < 1.} The Elastic Net weighs
#'     the L1 distance ||z - zhat0||_1, which grows linearly with the
#'     magnitude of the values of x, against the squared L2 distance
#'     ||z - zhat0||_2^2, which grows quadratically, so that a given alpha
#'     in (0, 1) acts differently in different units of x (e.g. a table in
#'     thousands instead of units of a currency): in large units, every
#'     alpha > 0 acts nearly like Ridge, in small units every alpha < 1
#'     nearly like Lasso. alpha = 0 and alpha = 1 select the same solution
#'     in any units.
#'     \itemize{
#'       \item With \code{C} = \[\[3, 2, 2, -2\], \[-3, 3, -3, 2\]\],
#'         \code{b} = (2, -1), 0 <= x <= 2 and alpha = 0.5, x_1 = 0.3956
#'         equals the Lasso estimate, but with \code{b} and the bounds
#'         multiplied by 100 (x in a unit 100 times smaller),
#'         x_1/100 = 0.3502, close to the Ridge estimate 0.3492.
#'       \item The candidates between 0 and 1 of \code{cv_alpha()} are
#'         therefore comparable only within fixed units: for a 4 x 4 AP
#'         problem with x >= 0 and eight noisy known cells (four folds),
#'         the mean RMSE of alpha = 0.25 (relative to the units) was 0.5406
#'         with the totals and cells in thousandths and in units, but
#'         0.5636, nearly that of alpha = 1 (0.5639), in thousands, and
#'         \code{cv_alpha()} selected alpha = 0.25, 0.5 and 0, respectively.
#'     }
#'     Fix the units of the data before choosing alpha, or use alpha = 0 or
#'     alpha = 1.
#'   \item \strong{Scaling.} The tolerances are relative (to the terms of
#'     each row and of each gradient component
#'     \eqn{(|\mathbf{A}_k|^\top(|\mathbf{A}_k||\mathbf{z}| +
#'     |\mathbf{b}|))_j}, the size of each unknown, the scale s_u of the
#'     unknowns and sigma_max), but by default the columns are not scaled,
#'     and columns of very different magnitude are hard for both steps: the
#'     bounded Step 1 may then fall back or not converge, and Step 2 may
#'     fall back to zhat. With \code{scale = TRUE} (or with columns
#'     rescaled to unit norm before the fit), such failures are rare. The
#'     fallbacks keep a feasible Step 1 estimate and are reported (see
#'     Warnings and troubleshooting). If no singular values are discarded,
#'     scaling does not change the (bounded) least-squares fit, but it
#'     changes the minimum-norm selection of underdetermined problems,
#'     which is then made in the scaled variables (see \code{scale}).
#'   \item \strong{Heuristic diagnostics.} The t-tests compare the observed
#'     NRMSE with the mean of a resampled or simulated null sample (for the
#'     bootstrap, close to the observed value by construction); the
#'     sensitivity bands are condition-weighted heuristics without
#'     statistical coverage; the RMSA and the correlogram describe the
#'     geometry of the constraint rows and the effect of deleting them, not
#'     statistical significance. The diagnostic refits that failed are
#'     counted but still included.
#'   \item \strong{Cross-validation assumptions.} \code{cv_alpha()} holds
#'     out random model rows and never constraint rows: this assumes that
#'     random row splits suit the application (blocked or forward folds for
#'     time-dependent data are not provided), and constraint rows computed
#'     from the observed b_M leak the held-out outcomes. Small differences
#'     between the candidates need not translate into a better estimate.
#'   \item \strong{Dense linear algebra and problem size.} All matrices are
#'     dense R matrices, including the projector \code{Z} of size
#'     (n + s) x (n + s), which is stored also when it is the identity.
#'     Every fit computes an SVD of \code{A Z} (in every refinement
#'     iteration), checks the idempotency of \code{Z} by the dense product
#'     \code{Z Z} and passes \eqn{\mathbf{A}_k} to CVXR (which compiles the
#'     problem anew for every solve), so time and memory grow quickly with
#'     the number of unknowns. \code{corr()} (k refits),
#'     \code{ttest(simulate = TRUE)} (\code{sample_size} refits) and
#'     \code{cv_alpha()} (\code{length(alphas)} \eqn{\cdot} \code{folds}
#'     refits) multiply the cost.
#' }
#'
#' @references
#' Bolotov, I. (2025). CLSP: Linear Algebra Foundations of a Modular
#' Two-Step Convex Optimization-Based Estimator for Ill-Posed Problems.
#' \emph{Mathematics}, \emph{13}(21), 3476. \doi{10.3390/math13213476}
#'
#' @seealso \code{\link{corr}}, \code{\link{ttest}}, \code{\link{cv_alpha}},
#'   \code{\link{clspError}}, \link[CVXR]{CVXR}
#'
#' @examples
#' # CMLS (RP), based on known stationary points and curvature signs of y = D
#' # %*% x + e, x to be
#' # estimated
#'
#' set.seed(123456789)
#'
#' # sample (dataset): a cubic trend on an ordered grid
#' k        <- 100L                                # number of observations in D
#' # known value f(1), the sum of coefficients
#' c0       <- 3
#' t        <- seq(-1, 1, length.out = k)        # ordered grid, t_1 < ... < t_k
#' D        <- cbind(1, t, t^2, t^3)             # D = [1, t, t^2, t^3]
#' b_true   <- c(2, -3, 0, 4)                    # f(t) = 2 - 3 t + 4 t^3
#' # known stationary points, f'(t_s) = 0
#' t_s      <- c(-0.5, 0.5)
#' # y_t = D %*% b_true + e_t, e ~ N(0, 0.5^2)
#' y        <- as.numeric(D %*% b_true) + rnorm(k, sd = 0.5)
#'
#' # model
#' b        <- c(c0,                              # c (the sum of coefficients)
#'               rep(0, k),                       # zeros (curvature rows)
#'               rep(0, length(t_s)),             # zeros (stationary points)
#'               y)                               # values of y_t
#' C        <- rbind(matrix(1, 1L, 4L),           # a row of ones, f(1)
#'                   cbind(0, 0, 2, 6 * t),       # the 2nd derivatives f''(t_i)
#'                   # the 1st derivatives f'(t_s)
#'                   cbind(0, 1, 2 * t_s, 3 * t_s^2))
#' S        <- rbind(matrix(0, 1L, k),            # a zero vector
#'                   # S_ii = +1: f''(t_i) <= 0 (t_i < 0),
#'                   # S_ii = -1: f''(t_i) >= 0 (t_i > 0)
#'                   diag(-sign(t)),
#'                   matrix(0, length(t_s), k))   # a zero matrix
#' model    <- clsp(problem = "cmls", b = b, C = C, S = S, M = D,
#'                  r = 1,                    # a solution without refinement
#'                  alpha = 1,                # unique, minimum-norm (alpha = 1)
#'                  # s >= 0: the curvature rows are inequalities
#'                  slack_sign = TRUE)
#'
#' # results
#' x        <- as.numeric(model$x)
#' cat("true beta (x_M):\n");   print(round(b_true, 4))
#' cat("beta hat (x_M hat):\n"); print(round(x, 4))
#' cat("f(1) = sum of beta hat (c = 3 in the first row of C):\n")
#' print(round(sum(x), 4))
#' cat("f'(t_s) at the stationary points t_s = -0.5, 0.5:\n")
#' print(round(as.numeric(C[k + 2:3, ] %*% x), 4))
#' cat("share of points with the known sign of f''(t_i):\n")
#' print(round(mean(sign(as.numeric(C[2:(k + 1), ] %*% x)) == sign(t)), 4))
#'
#' print(summary(model))
#'
#' cat("  Bootstrap t-test (NRMSE_partial):\n")
#' tt       <- ttest(model, sample_size = 30,             # NRMSE_partial sample
#'                   # seed and distribution
#'                   seed = 123456789, distribution = "normal",
#'                   partial = TRUE)
#' for (kw in names(tt)) cat(sprintf("    %s: %.6f\n", kw, tt[[kw]]))
#'
#' # AP (TM), based on known row and column sums of X (3 x 3), X to be estimated
#'
#' # model
#' m        <- 3; p <- 3                                       # dimensions of X
#' b        <- c(1, 10, 10,                                    # row sums
#'               1, 10, 10)                                    # column sums
#' model_u  <- clsp(problem = "ap", b = b, m = m, p = p)       # x unbounded
#' model_b  <- clsp(problem = "ap", b = b, m = m, p = p,
#'                  bounds = c(0, NA))                          # x >= 0
#'
#' # results
#' cat("X hat (unbounded):\n");                print(round(model_u$x, 4))
#' cat("X hat (bounds = c(0, NA)):\n");        print(round(model_b$x, 4))
#' cat("fixed components of z:", which(model_b$fixed),
#'     "at pass", model_b$fixed_at[model_b$fixed], "\n")
#' cat("row sums:   ", round(rowSums(model_b$x), 4), "\n")
#' cat("column sums:", round(colSums(model_b$x), 4), "\n")
#' cat("residual:   ", sprintf("%.6f", model_b$residual), "\n")
#'
#' # CMLS (RP) with an inequality restriction beta_1 + beta_2 <= 1 encoded in S
#'
#' set.seed(1)
#'
#' # sample (dataset)
#' k        <- 50L                               # number of observations
#' D        <- cbind(1, rnorm(k))                # constant, regressor ~ N(0, 1)
#' b_true   <- c(0.8, 0.6)                       # beta_1 + beta_2 = 1.4
#' y        <- as.numeric(D %*% b_true) + 0.1 * rnorm(k)
#'
#' # model: beta_1 + beta_2 + s = 1, where S_11 = +1 encodes <= if s >= 0
#' C        <- matrix(c(1, 1), 1L)
#' S        <- matrix(1)
#' for (cs in list(list("free slack     ", 1,   FALSE),
#'                 list("s >= 0         ", 1,   TRUE),
#'                 list("s >= 0, row x1e3", 1e3, TRUE))) {
#'   model  <- clsp(problem = "cmls", C = cs[[2]] * C, S = cs[[2]] * S, M = D,
#'                  b = c(cs[[2]] * 1, y), slack_sign = cs[[3]], alpha = 1)
#'   cat(sprintf("%s: beta hat = [%s], sum = %.4f, s = %.4f, kappaA = %.1f\n",
#'               cs[[1]], paste(round(as.numeric(model$x), 4), collapse = " "),
#'               sum(model$x), model$y[1], model$kappaA))
#' }
#'
#' # AP (TM) with inconsistent totals (row sums: 21, column sums: 22) and x >= 0
#'
#' b        <- c(1, 10, 10,                          # row sums
#'               1, 10, 11)                          # column sums
#' for (alpha in c(0, 0.5, 1)) {                     # Lasso, Elastic Net, Ridge
#'   model  <- clsp(problem = "ap", b = b, m = 3, p = 3,
#'                  bounds = c(0, NA), alpha = alpha)
#'   st     <- model$status
#'   cat(sprintf(paste0("alpha = %.1f: step1 = %s, final = %s, solver = %s, ",
#'                      "bound_error <= tol_v: %s\n"), alpha, st$step1,
#'               st$final, st$solver, st$bound_error <= st$tol_v))
#'   cat(sprintf("  rho = %.4f, residual = %.4f\n", model$rho, model$residual))
#'   print(round(model$x, 4))
#' }
#' cat("anchor zhat0 (unbounded Step 1 estimate):\n")
#' print(round(matrix(model$zhat0[1:9], 3L, byrow = TRUE), 4))
#'
#' # Linear regression with 4 regressors, the 4th coefficient excluded by a
#' # diagonal Z
#'
#' set.seed(3)
#'
#' # sample (dataset)
#' k        <- 30L                                      # number of observations
#' # constant, regressors ~ N(0, 1)
#' D        <- cbind(1, matrix(rnorm(3 * k), k))
#' y        <- as.numeric(D %*% c(1.0, 0.5, -0.5, 0.0)) + 0.2 * rnorm(k)
#'
#' # model: M = D only (a general problem without C rows)
#' Z        <- diag(c(1, 1, 1, 0))                  # Z_44 = 0 excludes x_4
#' model_I  <- clsp(M = D, b = y)                   # Z = I (Moore-Penrose)
#' model_Z  <- clsp(M = D, b = y, Z = Z)            # Bott-Duffin
#' ols      <- qr.solve(D[, 1:3], y)                # OLS without the 4th column
#'
#' # results
#' for (cs in list(list("Z = I               ", model_I),
#'                 list("Z = diag(1, 1, 1, 0)", model_Z)))
#'   cat(sprintf("%s: x = [%s], rank = %d, residual = %.4f, inverse = %s\n",
#'               cs[[1]],
#'               paste(round(as.numeric(cs[[2]]$x), 4), collapse = " "),
#'               cs[[2]]$rank, cs[[2]]$residual, summary(cs[[2]])$inverse))
#' cat("OLS on columns 1-3  : x = [", paste(round(ols, 4), collapse = " "),
#'     "]\n", sep = "")
#'
#' # General problem: the constraint row x_1 + x_2 = 1 conflicts with the model
#' # rows x_1 = 1, x_2 = 2
#'
#' C        <- matrix(c(1, 1), 1L)                            # x_1 + x_2 = 1
#' M        <- diag(2)                                        # x_1 = 1, x_2 = 2
#' b        <- c(1, 1, 2)
#' for (r in c(1, 3, 10)) {
#'   model  <- clsp(C = C, M = M, b = b, r = r)
#'   cat(sprintf(
#'     paste0("r = %-2d: iterations = %d, x = [%s], y_res = [%s], ",
#'            "C %%*%% x = %.4f\n"),
#'     r, model$r, paste(round(as.numeric(model$x), 4), collapse = " "),
#'     paste(round(as.numeric(model$y), 4), collapse = " "),
#'     C %*% model$x))
#'   cat(sprintf("        nrmse = %.4f, nrmse_partial = %.4f, step1 = %s\n",
#'               model$nrmse, model$nrmse_partial, model$status$step1))
#' }
#'
#' # the signs of the residual slacks do not affect x: flip Q and solve by SVD
#' A_flip   <- model$A
#' A_flip[2:3, 3:4] <- -A_flip[2:3, 3:4]                        # Q -> -Q
#' s        <- svd(A_flip)
#' cat("x with -Q:", round((s$v %*% (crossprod(s$u, b) / s$d))[1:2], 4), "\n")
#'
#' # General problem with two nearly collinear constraint rows (singular values
#' # ~ 2 and 5e-7)
#'
#' C        <- rbind(c(1, 1),
#'                   c(1, 1 + 1e-6))
#' b        <- c(2, 2.001)
#' for (cs in list(list("default", NULL),       # cutoff sqrt(max(dim(A)) * eps)
#'                 list("1e-4   ", 1e-4))) {    # cutoff 1e-4 * s_max
#'   model  <- clsp(C = C, b = b, rcond = cs[[2]])
#'   cat(sprintf("rcond = %s: rank = %d, sv_discarded = [%s], x = [%s]\n",
#'               cs[[1]], model$rank, paste(signif(model$sv_discarded, 9),
#'                                          collapse = " "),
#'               paste(round(as.numeric(model$x), 4), collapse = " ")))
#'   cat(sprintf("  rho = %.6f, residual = %.6f, kappaA = %.4g\n", model$rho,
#'               model$residual, model$kappaA))
#' }
#'
#' # AP (TM) 4 x 4 with grouped totals: sums of row pairs (i = 2) and column
#' # pairs (j = 2)
#'
#' b        <- c(10, 20,                           # sums of rows 1-2 and 3-4
#'               12, 20)                           # sums of columns 1-2 and 3-4
#' model    <- clsp(problem = "ap", m = 4, p = 4, i = 2, j = 2, b = b)
#' cat("C rows x columns:", model$C_idx, "\n")
#' cat("X hat (grouped totals, unbounded):\n"); print(round(model$x, 4))
#' cat("row-pair sums:   ",
#'     round(c(sum(model$x[1:2, ]), sum(model$x[3:4, ])), 4), "\n")
#' cat("column-pair sums:",
#'     round(c(sum(model$x[, 1:2]), sum(model$x[, 3:4])), 4), "\n")
#'
#' # AP (TM) 3 x 3 with x >= 0: a zero diagonal as soft model rows vs. exact
#' # zeros via bounds
#' b        <- c(10, 1, 1,                                      # row sums
#'               10, 1, 1)                                      # column sums
#' model_s  <- clsp(problem = "ap", m = 3, p = 3, b = b, bounds = c(0, NA),
#'                  zero_diagonal = TRUE)                       # soft x_kk = 0
#' lohi     <- lapply(0:8, function(v) if (v %/% 3 == v %% 3) c(0, 0) else
#'                                     c(0, NA))                # exact x_kk = 0
#' model_h  <- clsp(problem = "ap", m = 3, p = 3, b = b, bounds = lohi)
#' for (cs in list(list("zero_diagonal = TRUE", model_s),
#'                 list("bounds lo = hi = 0  ", model_h))) {
#'   cat(cs[[1]], ":\n", sep = ""); print(round(cs[[2]]$x, 4))
#'   cat("  row sums:", round(rowSums(cs[[2]]$x), 4),
#'       "column sums:", round(colSums(cs[[2]]$x), 4), "\n")
#' }
#'
#' # CMLS (RP) with non-negative coefficients and a (soft) sum of 1, followed by
#' # the results
#'
#' set.seed(11)
#'
#' # sample (dataset)
#' k        <- 25L                                      # number of observations
#' D        <- matrix(rnorm(3 * k), k)                  # regressors ~ N(0, 1)
#' y        <- as.numeric(D %*% c(0.7, 0.4, -0.1)) + 0.1 * rnorm(k)
#'
#' # model
#' model    <- clsp(problem = "cmls", C = matrix(1, 1L, 3L), M = D, b = c(1, y),
#'                  bounds = c(0, NA))
#'
#' # results
#' # final estimate (x part of z)
#' cat("x     :", round(as.numeric(model$x),     4), "\n")
#' cat("zhat  :", round(as.numeric(model$zhat),  4), "\n")    # Step 1 (bounded)
#' # Step 1 (unbounded), the anchor
#' cat("zhat0 :", round(as.numeric(model$zhat0), 4), "\n")
#' # components of z at a bound
#' cat("fixed :", which(model$fixed),
#'     "at pass", model$fixed_at[model$fixed], "\n")
#' cat(sprintf("rho = %.4f, residual = %.4f, rank = %d of %d\n", model$rho,
#'             model$residual, model$rank, ncol(model$A)))
#' for (key in c("step1", "rho", "final", "solver", "retry", "polish",
#'               "tol_v", "kkt_error", "bound_error", "eq_error")) {
#'   val    <- model$status[[key]]
#'   cat(sprintf("  %-12s", key), if (is.null(val)) "NULL" else
#'       if (is.double(val)) sprintf("%.1e", val) else as.character(val), "\n")
#' }
#'
#' # General problem: one budget row whose columns differ in magnitude by a
#' # factor of 1000
#'
#' C        <- matrix(c(1000, 1), 1L)            # 1000 x_1 + x_2 = 1000
#' b        <- 1000                              # (two goods priced 1000 and 1)
#' for (sc in c(FALSE, TRUE)) {
#'   model  <- clsp(C = C, b = b, scale = sc)
#'   x      <- as.numeric(model$x)
#'   cat(sprintf(
#'     paste0("scale = %-5s: x = %s, C_j x_j = %s, residual = %.1e, ",
#'            "status$scale = %s\n"),
#'     sc, paste(round(x, 6), collapse = " "),
#'     paste(round(as.numeric(C) * x, 4), collapse = " "),
#'     model$residual, model$status$scale))
#' }
#'
#' # with bounds: at most 300 units of good 2
#' for (sc in c(FALSE, TRUE)) {
#'   model  <- clsp(C = C, b = b, bounds = list(c(0, NA), c(0, 300)),
#'                  scale = sc)
#'   x      <- as.numeric(model$x)
#'   cat(sprintf(
#'     "scale = %-5s, 0 <= x_2 <= 300: x = %s, C_j x_j = %s, final = %s\n",
#'     sc, paste(round(x, 6), collapse = " "),
#'     paste(round(as.numeric(C) * x, 4), collapse = " "),
#'     model$status$final))
#' }
#'
#' @importFrom stats rnorm runif rexp pt sd setNames
#'
#' @export
clsp <- function(problem="", C=NULL, S=NULL, M=NULL, b=NULL, m=NULL, p=NULL,
                 i=1L, j=1L, zero_diagonal=FALSE, r=1L, Z=NULL, rcond=NULL,
                 tolerance=NULL, iteration_limit=NULL, final=NULL, alpha=NULL,
                 cond_tolerance=NULL, bounds=NULL, slack_sign=NULL,
                 scale=NULL, ...) {
  .no.language(c(mget(setdiff(names(formals()), "..."), environment()),
                 list(...)))                           # data, not code
  object <- .clsp.object()

  # solve the CLSP problem
  dots   <- list(...)
  object <- do.call(.solve, c(list(object, problem=problem,
                                   C=C, S=S, M=M, b=b, m=m, p=p, i=i, j=j,
                                   zero_diagonal=zero_diagonal,
                                   r=r, Z=Z, rcond=rcond,
                                   tolerance=tolerance,
                                   iteration_limit=iteration_limit,
                                   final=final, alpha=alpha,
                                   cond_tolerance=cond_tolerance),
                              list(bounds=bounds, slack_sign=slack_sign,
                                   scale=scale),
                              dots))
  object
}
# an extra line to even the total number
