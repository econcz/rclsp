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
#'   \item \strong{Bounds.} With \code{bounds} and/or \code{slack_sign},
#'     \code{zhat} solves \eqn{\min \|\mathbf{b} - \mathbf{A}_k\mathbf{z}\|_2}
#'     subject to the bounds by bounded-variable least squares (BVLS), the
#'     Lawson–Hanson active-set method in the bounded form of Stark and
#'     Parker. From a feasible start, least-squares steps on the free
#'     columns (expressed in the orthonormal basis \eqn{\mathbf{U}_k} of the
#'     range of \eqn{\mathbf{A}_k}) are taken up to the first blocking
#'     bound, and the fixed variable with the largest violation of the KKT
#'     conditions is released until none is left.
#'   \item \strong{KKT check.} The gradient of column \eqn{j} is weighted by
#'     its length relative to the longest column,
#'     \eqn{g_j = \mathbf{a}_j^\top(\mathbf{A}_k\mathbf{z} - \mathbf{b}) /
#'     w_j}, \eqn{w_j = \|\mathbf{a}_j\|_2 / \max_k \|\mathbf{a}_k\|_2}, so
#'     that a short column with a small gradient that can still fit
#'     \eqn{\mathbf{b}} is not overlooked. The result is verified by the
#'     full KKT conditions with \eqn{tol_g =} \code{tolerance}
#'     \eqn{\cdot \min(\max(1, \|\mathbf{A}_k^\top\mathbf{b}\|_\infty),
#'     \|\mathbf{A}_k\|_F \|\mathbf{b}\|_2)}
#'     (\eqn{\|\mathbf{A}_k\|_F^2} for \eqn{\mathbf{b} = 0}), so that
#'     rescaling \code{C} and \code{b} by a common factor does not change
#'     the estimate.
#'   \item \strong{Bound tolerance.} It is \code{tolerance}
#'     \eqn{\cdot \max|\mathbf{b}| / \max|\mathbf{A}\mathbf{Z}|}
#'     (\eqn{\max|\mathbf{b}|} if \eqn{\mathbf{A}\mathbf{Z} = 0},
#'     \code{tolerance} if \eqn{\mathbf{b} = 0}) in the units of
#'     \eqn{\mathbf{z}} (divided by \eqn{d_j} with \code{scale = TRUE}).
#'   \item \strong{Fallback.} A cycle, \code{iteration_limit} passes or a
#'     failed verification switch, with a warning, to a bounded
#'     least-squares fallback solved by \pkg{CVXR} (CLARABEL), whose
#'     solution is verified in the same way (the Python package uses
#'     \code{scipy.optimize.lsq_linear(method = "bvls")} here). If the
#'     fallback fails too, the last feasible point is kept with a warning.
#'   \item \strong{Refinement.} If \eqn{r > 1} and the problem has model
#'     rows, Step 1 is repeated with
#'     \eqn{\mathbf{Q} = \mathrm{diag}(-\mathrm{sign}(\mathbf{e}_M))},
#'     \eqn{\mathbf{e}_M = \mathbf{b}_M - \mathbf{M}\mathbf{x}}, whose
#'     entries with \eqn{|e_i| \le} \code{tolerance}
#'     \eqn{\cdot \max(\|\mathbf{b}\|_2, \|\mathbf{M}\mathbf{x}\|_2)} are
#'     set to zero.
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
#'     the bounds; \code{residual} is that of the returned \eqn{\mathbf{z}}
#'     on the original \eqn{\mathbf{A}}. They agree up to solver accuracy
#'     unless singular values were discarded. \eqn{\rho = 0} is
#'     feasibility within the numerical rank, not exactness.
#'   \item \strong{Feasible anchor.} If the anchor \code{zhat0} and its
#'     version clipped to the bounds satisfy the constraints within
#'     \code{tolerance} \eqn{\cdot s_u} (bounds and the error in the units
#'     of \eqn{\mathbf{z}}) and \code{tolerance} \eqn{\cdot f} (equality
#'     rows), the clipped anchor is returned without a solver
#'     (\code{status$solver = "none (anchor feasible)"}).
#'   \item \strong{Solver.} Otherwise, the program is solved by CLARABEL
#'     (\eqn{\alpha < 1}) or OSQP (\eqn{\alpha = 1};
#'     \code{eps_abs = eps_rel = 1e-10}, \code{max_iter = 100000} unless
#'     given), unless \code{solver} is passed in \code{...}. The default
#'     OSQP is retried once with CLARABEL if it fails, is inaccurate or
#'     fails verification. Bounds that no minimizer can reach (outside
#'     \eqn{\hat{\mathbf{z}}_0 \pm (2r + tol_v)},
#'     \eqn{r = \min(f(\hat{\mathbf{z}}) / (1 - \alpha),
#'     \sqrt{f(\hat{\mathbf{z}}) / \alpha})} for the objective value
#'     \eqn{f(\cdot)}) are not passed to the solver, since a loose bound
#'     (e.g. 1e12) degrades its accuracy.
#'   \item \strong{Scales.} The program is solved in
#'     \eqn{\mathbf{v} = \mathbf{u} / s_u} with the same minimizer, where
#'     \eqn{s_u = \|\hat{\mathbf{z}}\|_\infty} (else
#'     \eqn{\|\hat{\mathbf{z}}_0\|_\infty}, else 1; in \eqn{\mathbf{u}}
#'     with \code{scale = TRUE}). The equality rows are divided by
#'     \eqn{f = \min(\max(1, \|\mathbf{b}\|_2), \max(\|\mathbf{b}\|_2,
#'     \||\mathbf{A}_k| |\hat{\mathbf{z}}|\|_2))} (1 if both norms are 0),
#'     whether \eqn{f < 1} or \eqn{f > 1}, also for \eqn{\mathbf{b} = 0}.
#'   \item \strong{Verification.} With
#'     \eqn{tol_v = \sqrt{tolerance} \cdot s_u} and
#'     \eqn{tol_{ve} = \sqrt{tolerance} \cdot f}, the solver output must
#'     have a bound violation \eqn{\le tol_v},
#'     \eqn{\|\mathbf{A}_k\mathbf{z} - \mathbf{w}^*\|_2 \le tol_{ve}}
#'     after clipping, the same error in the units of \eqn{\mathbf{z}},
#'     \eqn{\|\mathbf{A}_k^+(\mathbf{A}_k\mathbf{z} - \mathbf{w}^*)\|_2
#'     \le tol_v}, and an objective not larger than that of
#'     \eqn{\hat{\mathbf{z}}}, which is feasible.
#'   \item \strong{Polish.} For \eqn{\alpha = 1}, a verified solver
#'     solution is polished on its active set (an exact projection,
#'     accepted only if the KKT sign conditions hold and the objective is
#'     not larger than that of the solver solution). The sign conditions
#'     are checked by a small linear program, solved by HiGHS via
#'     \pkg{CVXR} if it is installed, else by CLARABEL.
#'   \item \strong{Final check.} The bound, equality-row and
#'     \eqn{\mathbf{z}}-units checks are applied to the returned
#'     \eqn{\mathbf{z}} on every path; on failure,
#'     \eqn{\mathbf{z} = \hat{\mathbf{z}}} is returned with a warning
#'     stating the reason.
#' }
#'
#' To ensure cross-platform reproducibility, all CLSP implementations use a
#' modified condition number function based on singular values, with a
#' relative cutoff equal to \code{cond_tolerance} times the largest
#' singular value; it does not depend on \code{rcond}.
#'
#' Version 3.0.0 of \pkg{rclsp} implements the methodology of version 5.0.0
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
#'   \eqn{\cdot \max(\|\mathbf{b}\|_2, \|\mathbf{M}\mathbf{x}\|_2)} set to
#'   zero. With \code{scale = FALSE}, \eqn{\mathbf{Q}} has entries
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
#'   - \code{FALSE}: \eqn{\sqrt{\max(\dim \mathbf{A}) \cdot \epsilon}}
#'     (the default cutoff);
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
#'   verification tolerances of Step 2. It must be a finite positive number
#'   (otherwise a \code{clspError}).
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
#'   \code{zhat}. \code{NULL} means \code{TRUE}.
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
#'   (1 for zero columns), and Steps 1 and 2 are solved in
#'   \eqn{\mathbf{u} = \mathbf{D}^{-1}\mathbf{z}} (the minimum-norm
#'   selection is then made in \eqn{\mathbf{u}}). Requires a diagonal (0/1)
#'   \code{Z}. \code{NULL} means \code{FALSE}.
#'
#' @param ... optional.
#'   Additional arguments passed to the \pkg{CVXR} solver of Step 2, e.g.
#'   \code{solver = "CLARABEL"} (another \pkg{CVXR} solver, which disables
#'   the CLARABEL retry) or solver-specific options such as
#'   \code{eps_abs}. The options are passed to the first solver only (the
#'   CLARABEL retry uses its defaults); for OSQP, given explicitly or by
#'   default, \code{eps_abs = eps_rel = 1e-10} and
#'   \code{max_iter = 100000} apply unless given.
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
#'     of \code{corr()}.}
#'   \item{\code{x_lb}, \code{x_ub}}{Lower and upper bounds on \code{x}
#'     (\eqn{\mp}\code{Inf} if unbounded).}
#'   \item{\code{zhat}, \code{zhat0}}{Step 1 estimate and the unbounded
#'     Step 1 estimate \eqn{\mathbf{A}_k^{+}\mathbf{b}}, the anchor of
#'     Step 2.}
#'   \item{\code{rank}, \code{sv_discarded}}{Effective rank of
#'     \eqn{\mathbf{A}\mathbf{Z}} (the rank of \eqn{\mathbf{A}_k}) and the
#'     discarded singular values (of \eqn{\mathbf{A}\mathbf{Z}\mathbf{D}} if
#'     \code{scale} is \code{TRUE}).}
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
#'     \code{FALSE}), and \eqn{\|\mathbf{b} - \mathbf{A}\mathbf{z}\|_2} with
#'     the original \eqn{\mathbf{A}}.}
#'   \item{\code{status}}{Named list: \code{step1} (\code{"converged"},
#'     \code{"bvls fallback"} or \code{"not converged: <reason>"}),
#'     \code{rho} (\code{"pinv"}, \code{"bvls"} or \code{"skipped"}),
#'     \code{final} (solver status, \code{"fallback: <reason>"} or
#'     \code{"skipped"}), \code{solver} (the Step 2 solver used,
#'     \code{"none (anchor feasible)"}, \code{"none (no equality rows)"}
#'     for a system without rows or columns whose anchor is not feasible,
#'     or \code{NULL}), \code{retry}
#'     (reason of a CLARABEL retry or \code{NULL}), \code{polish}
#'     (\code{TRUE}, \code{FALSE}, or \code{NULL} if Step 2 is skipped),
#'     \code{tol_v}, \code{kkt_error} (KKT violation of Step 1; without
#'     bounds the unweighted
#'     \eqn{\max|\mathbf{A}_k^\top(\mathbf{A}_k\hat{\mathbf{z}}_0 -
#'     \mathbf{b})|}), \code{scale}, \code{bound_error} and
#'     \code{eq_error} (\eqn{\|\mathbf{A}_k\mathbf{z} - \mathbf{w}^*\|_2},
#'     \code{NULL} if skipped).}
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
#' warning is issued if the bounded Step 1 does not converge or if Step 2
#' falls back to \code{zhat}.
#'
#' @section Warnings and troubleshooting:
#' \strong{Warnings of \code{clsp()}}
#' \itemize{
#'   \item \strong{Bounded least-squares active set did not converge
#'     (\emph{reason}); using CVXR BVLS.} The active-set method of the
#'     bounded Step 1 cycled (\emph{cycle}), reached
#'     \code{iteration_limit} passes (\emph{iteration_limit}) or its
#'     solution failed the KKT verification (\emph{KKT error ... > tol_g =
#'     ...}). The CVXR fallback solved the same problem, and its solution
#'     passed the same verification; \code{status$step1} =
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
#'   \item \strong{Step 2 failed (\emph{reason}); falling back to zhat.}
#'     Step 2 was not accepted: the solver raised an error
#'     (\emph{SolverError: ...}), returned a status other than
#'     \code{"optimal"} or \code{"optimal_inaccurate"} (\emph{status ...})
#'     or its solution failed the verification (\emph{verification failed:
#'     ||A_k z - w*||_2 = ..., bound violation = ..., tol_v = ...};
#'     \emph{final verification failed: ...} for the check of the returned
#'     z). With the default solver for alpha = 1 (OSQP), this happens only
#'     after a retry with CLARABEL. z = zhat, \code{status$final} =
#'     \code{"fallback: <reason>"}, and \code{residual} is that of zhat.
#'     The Step 1 estimate remains a (bounded) least-squares solution; only
#'     the selection by alpha is lost. Try \code{scale = TRUE}, another
#'     solver (\code{clsp(..., solver = "CLARABEL")} or \code{"SCS"}) or
#'     solver options passed in \code{...}. Without active bounds or signed
#'     slacks and with a diagonal \code{Z}, Step 2 does not change zhat, and
#'     \code{final = FALSE} skips it.
#' }
#' CVXR's warning "Solution may be inaccurate" is not passed on: an
#' \code{"optimal_inaccurate"} solution is accepted only if it passes the
#' verification (\code{status$final} = \code{"optimal_inaccurate"}), and
#' any other inaccurate status leads to the retry with CLARABEL (default
#' OSQP, alpha = 1) or to the fallback above. With sd(\code{b}) = 0,
#' \code{clsp()} issues no warning: NRMSE is \code{Inf}, \eqn{R^2} is
#' \code{NaN}, and for \code{r} > 1 the iteration stops after the second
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
#'     grows with the number of rows, so duplicating rows can discard a
#'     direction near the cutoff: \code{C} = diag(1, 2.5e-8) with
#'     \code{b} = (1, 1) gives x = (1, 4e7), but the same rows stacked
#'     twice give (1, 0). Pass a numeric \code{rcond} to compare fits of
#'     different sizes on the same numerical range.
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
#'     feasible, otherwise within the solver accuracy); other alpha select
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
#'         problem with x >= 0 and eight noisy known cells, the mean RMSE
#'         of alpha = 0.25 (relative to the units) was 0.7648 with the
#'         totals and cells in thousandths and in units, but 0.7492, nearly
#'         that of alpha = 1 (0.7491), in thousands.
#'     }
#'     Fix the units of the data before choosing alpha, or use alpha = 0 or
#'     alpha = 1.
#'   \item \strong{Scaling.} The tolerances are relative (to max|\code{b}|
#'     / max|\code{A Z}|, ||A_k' b||_Inf, ||b||_2, the scale s_u of the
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
################################################################################
# Ancillary functions
################################################################################
.clsp.object <- function() {
  structure(list(
    A                    = NULL,                       # design, [C|S;M|Q]
    A_base               = NULL,                       # design without Q
    spec                 = NULL,                       # fit specification
    C_idx                = c(NA_integer_, NA_integer_),# size of the C block
    S_idx                = c(NA_integer_, NA_integer_),# columns of the S block
    b                    = NULL,                       # right-hand side
    Z                    = NULL,                       # B-D subspace matrix
    rcond                = FALSE,                      # regularization
    tolerance            = sqrt(.Machine$double.eps),  # tolerance
    iteration_limit      = 50L,                        # limit of iterations
    bounds               = NULL,                       # bounds on x
    x_lb                 = NULL,                       # lower bounds on x
    x_ub                 = NULL,                       # upper bounds on x
    slack_sign           = FALSE,                      # S slacks >= 0
    scale                = FALSE,                      # column scaling
    r                    = 0L,                         # number of iterations
    r_max                = 1L,                         # requested iterations
    zhat                 = NULL,                       # first-step estimate
    zhat0                = NULL,                       # unbounded estimate
    rank                 = NULL,                       # effective rank of A·Z
    sv_discarded         = NULL,                       # discarded sing. values
    fixed                = NULL,                       # fixed components of z
    fixed_at             = NULL,                       # pass of fixing
    final                = TRUE,                       # inclusion of Step 2
    alpha                = NULL,                       # regularization (alpha)
    z                    = NULL,                       # final solution
    rho                  = NULL,                       # min. residual norm
    residual             = NULL,                       # residual norm of z
    status               = NULL,                       # solver statuses
    x                    = NULL,                       # variable part of z
    y                    = NULL,                       # slack part of z
    kappaC               = NA_real_,                   # spectral kappa(C)
    kappaB               = NA_real_,                   # spectral kappa(B^(r))
    kappaA               = NA_real_,                   # spectral kappa(A^(r))
    rmsa                 = NULL,                       # total RMSA
    rmsa_i               = NULL,                       # list of row RMSA
    rmsa_dkappaC         = NULL,                       # list of d kappa(C)
    rmsa_dkappaB         = NULL,                       # list of d kappa(B)
    rmsa_dkappaA         = NULL,                       # list of d kappa(A)
    rmsa_dnrmse          = NULL,                       # list of d NRMSE
    rmsa_dzhat           = NULL,                       # list of d ||zhat||_2
    rmsa_dz              = NULL,                       # list of d ||z||_2
    rmsa_dx              = NULL,                       # list of d ||x||_F|2
    rmsa_failures        = 0L,                         # failed refits
    r2_partial           = NA_real_,                   # R^2   for the M block
    nrmse                = NA_real_,                   # NRMSE for A
    nrmse_partial        = NA_real_,                   # NRMSE for the M block
    nrmse_ttest          = NULL,                       # list of NRMSE
    nrmse_ttest_key      = NULL,                       # key of nrmse_ttest
    nrmse_ttest_failures = 0L,                         # failed refits
    cv_alpha_result      = NULL,                       # result of cv_alpha()
    z_lower              = NULL,                       # lower band
    z_upper              = NULL,                       # upper band
    x_lower              = NULL,                       # lower band
    x_upper              = NULL,                       # upper band
    y_lower              = NULL,                       # lower band
    y_upper              = NULL,                       # upper band
    seed                 = 123456789L,                 # Monte Carlo
    distribution         = rnorm
  ), class="clsp")
}
.solve.instance <- function(object, problem="", C=NULL, S=NULL, M=NULL, b=NULL,
                            m=NULL, p=NULL, i=1L, j=1L, zero_diagonal=FALSE,
                            r=1L, Z=NULL, rcond=NULL, tolerance=NULL,
                            iteration_limit=NULL, final=NULL, alpha=NULL,
                            cond_tolerance=NULL, bounds=NULL, slack_sign=NULL,
                            scale=NULL, ...) {
  # (rmsa), (nrmse_ttest), (cv_alpha_result) Reset previous diagnostics
  for (key in c("rmsa", "rmsa_i", "rmsa_dkappaC", "rmsa_dkappaB",
                "rmsa_dkappaA", "rmsa_dnrmse", "rmsa_dzhat", "rmsa_dz",
                "rmsa_dx", "nrmse_ttest", "nrmse_ttest_key",
                "cv_alpha_result"))
    object[key]                 <- list(NULL)
  object$rmsa_failures          <- 0L
  object$nrmse_ttest_failures   <- 0L

  # (controls) Scalar options, validated before any use
  if (!(is.character(problem) && length(problem) == 1L && !is.na(problem)))
    stop(.error("problem must be a string."))
  flags <- list(final=final, slack_sign=slack_sign, scale=scale,
                zero_diagonal=zero_diagonal)
  for (name in names(flags)) {
    v <- flags[[name]]
    if (!(is.null(v) || (is.logical(v) && length(v) == 1L && !is.na(v)) ||
          (is.numeric(v) && length(v) == 1L && v %in% c(0, 1))))
      stop(.error(sprintf("%s must be NULL, TRUE or FALSE.", name)))
  }
  if (!is.null(cond_tolerance) &&
      !(is.numeric(cond_tolerance) && length(cond_tolerance) == 1L &&
        is.finite(cond_tolerance) && cond_tolerance >= 0 &&
        cond_tolerance < 1))
    stop(.error("cond_tolerance must be NULL or a finite number in [0, 1)."))
  # kept for the refits of corr() (NULL: the internal cutoff)
  object["cond_tolerance"] <- list(if (is.null(cond_tolerance)) NULL else
                                     as.numeric(cond_tolerance))
  solver <- list(...)$solver                           # NULL: the default
  # one name, e.g. not c("OSQP", ...); a name that is not installed: fallback
  if (!is.null(solver) &&
      !(is.character(solver) && length(solver) == 1L &&
        !is.na(solver)))
    stop(.error(paste0("solver must be NULL or the name of a CVXR solver ",
                       "(a string).")))

  # (A), (b) Construct a conformable canonical form for the CLSP estimator
  if (!is.null(C) || !is.null(M) || (!is.null(m) && !is.null(p))) {
    object <- canonize.clsp(object, problem, C, S, M, NULL, b,
                            m, p, i, j, zero_diagonal)
  } else if (is.null(object$A_base)) {
    stop(.error("At least one of C, M, m, or p must be provided."))
  } else if (!is.null(b)) {                            # stored A, new b
    b <- .as.real(b, "b")
    if (nrow(object$A_base) != nrow(b))
      stop(.error(sprintf(paste0("The matrix A and vector b must have the ",
                                 "same number of rows: A has %d, but b has ",
                                 "%d."), nrow(object$A_base), nrow(b))))
    object$b <- b
  }
  object$A <- object$A_base                            # A without Q
  m        <- object$spec$m                            # dimensions of X
  p        <- object$spec$p
  if (nrow(object$A) != nrow(object$b))
    stop(.error(sprintf(paste0("The matrix A and vector b must have the same ",
                               "number of rows: A has %d, but b has %d."),
                        nrow(object$A), nrow(object$b))))
  k        <- object$C_idx[1]                          # rows    of C
  n_x      <- object$C_idx[2]                          # columns of C

  # (zhat) (Iterated if r > 1) first-step estimate
  if (!(is.numeric(r) && length(r) == 1L && is.finite(r) && r >= 1 &&
        r == round(r)))                                # not complex, whole
    stop(.error("Number of refinement iterations r must be \u2265 1."))
  r        <- as.integer(r)
  n_col    <- ncol(object$A)
  if      (!is.null(Z))                 object$Z <- .as.double(Z, "Z")
  else if (is.null(object$Z))           object$Z <- diag(1, nrow=n_col)
  else    object$Z <- object$Z[seq_len(min(n_col, nrow(object$Z))),
                               seq_len(min(n_col, ncol(object$Z))),
                               drop=FALSE]
  if (!(all(is.finite(object$A)) && all(is.finite(object$b)) &&
        all(is.finite(object$Z))))
    stop(.error("C, S, M, b and Z must be finite (no NaN or inf)."))
  if (!is.null(rcond)) {
    if (!((is.logical(rcond) && length(rcond) == 1L && !is.na(rcond)) ||
          (is.numeric(rcond) && length(rcond) == 1L && is.finite(rcond) &&
           rcond >= 0 && rcond < 1)))
      stop(.error(paste0("rcond must be NULL, TRUE, FALSE or a finite ",
                         "number in [0, 1).")))
    object$rcond <- rcond
  }
  if (!is.null(tolerance)) {
    if (!(is.numeric(tolerance) && length(tolerance) == 1L &&
          is.finite(tolerance) && tolerance > 0))
      stop(.error("tolerance must be a finite positive number."))
    object$tolerance <- as.numeric(tolerance)
  }
  if (!is.null(iteration_limit)) {
    if (!(is.numeric(iteration_limit) && length(iteration_limit) == 1L &&
          is.finite(iteration_limit) && iteration_limit >= 1 &&
          iteration_limit == round(iteration_limit)))
      stop(.error("iteration_limit must be a positive whole number."))
    # 1e300: no NA (as.integer), no limit (as in pyclsp)
    object$iteration_limit <-
      as.integer(min(iteration_limit, .Machine$integer.max))
  }
  if (!is.null(bounds))          object$bounds          <- bounds
  if (!is.null(slack_sign))      object$slack_sign      <- isTRUE(slack_sign)
  if (!is.null(scale))           object$scale           <- isTRUE(scale)
  tol <- object$tolerance
  if (nrow(object$Z) != ncol(object$Z) || nrow(object$Z) != n_col)
    stop(.error(sprintf(paste0("Matrix Z must be symmetric, idempotent and ",
                               "match the number of columns in A: expected ",
                               "(%d, %d), got (%d, %d)."), n_col, n_col,
                        nrow(object$Z), ncol(object$Z))))
  # an absolute test (rtol = 0): the entries of a projector are at most 1
  # in absolute value, and rtol = 1e-5 accepted, e.g. Z = 0.999995 for
  # tolerance = 1e-12
  if (!.allclose(object$Z, t(object$Z),           atol=tol, rtol=0) ||
      !.allclose(object$Z %*% object$Z, object$Z, atol=tol, rtol=0))
    stop(.error(sprintf(paste0("Matrix Z must be symmetric, idempotent and ",
                               "match the number of columns in A: Z is ",
                               "(%d, %d) but not symmetric and idempotent ",
                               "(within tolerance)."), n_col, n_col)))
  # (x_lb), (x_ub) Bounds on x and, if signed, on the S-block slacks
  lohi        <- .bounds(object$bounds, n_x)
  object$x_lb <- lohi$lb
  object$x_ub <- lohi$ub
  S_idx       <- object$S_idx
  lb_z        <- rep(-Inf, n_col)                      # bounds on z
  ub_z        <- rep( Inf, n_col)
  lb_z[seq_len(n_x)] <- object$x_lb
  ub_z[seq_len(n_x)] <- object$x_ub
  if (isTRUE(object$slack_sign) && S_idx[2] >= S_idx[1])
    lb_z[S_idx[1]:S_idx[2]] <- 0
  bounded     <- any(is.finite(lb_z)) || any(is.finite(ub_z))
  Z_diag      <- .allclose(object$Z, diag(diag(object$Z), nrow=n_col),
                           atol=tol)
  if (bounded && !Z_diag)
    stop(.error("bounds require a diagonal (0/1) Z."))
  if (bounded && any((diag(object$Z) < 0.5) & ((lb_z > 0) | (ub_z < 0))))
    stop(.error(paste0("bounds conflict with Z: a coordinate excluded by Z ",
                       "(Z_jj = 0) is 0, but its bounds exclude 0.")))
  if (isTRUE(object$scale) && !Z_diag)
    stop(.error("scale requires a diagonal (0/1) Z."))

  # (zhat) Bounded least squares on A_k, iterated if r > 1
  eps_cut      <- function(A) sqrt(max(dim(A)) * .Machine$double.eps)
  rtol         <- function(A) if (isFALSE(object$rcond)) eps_cut(A) else
                              if (isTRUE(object$rcond))  object$tolerance else
                              as.numeric(object$rcond)
  to_z         <- function(u) matrix(pmin(pmax(.in.Z(object$Z, d *
                                                 as.numeric(u)), lb_z),
                                          ub_z), ncol=1L)
  object$r_max <- r
  r_max        <- if (nrow(object$A) > k) r else 1L
  for (n_iter in seq_len(r_max)) {
    # save NRMSE from the previous step, construct Q and Z
    if (n_iter > 1L) {
      nrmse_prev <- .nrmse(object$b - object$A %*% object$zhat, object$b)
      rows       <- (k + 1L):nrow(object$A)
      Mx         <- (object$A[rows, seq_len(n_x), drop=FALSE] %*%
                     object$zhat[seq_len(n_x), , drop=FALSE])
      e          <- object$b[rows, , drop=FALSE] - Mx  # e_M = b_M - M·x
      # rounding noise, relative to the scale of b and M·x
      e[abs(e) <= object$tolerance *
                  max(.norm2(object$b), .norm2(Mx))] <- 0
      Q          <- diag(-sign(as.numeric(e)), nrow=length(e))
      object$A   <- cbind(object$A_base[, seq_len(S_idx[2]), drop=FALSE],
                          rbind(matrix(0, nrow=k, ncol=ncol(Q)), Q))
      Z_delta    <- ncol(object$A) - nrow(object$Z)
      if (Z_delta > 0L) {                              # augment Z by I
        object$Z <- rbind(cbind(object$Z,
                                matrix(0, nrow(object$Z), Z_delta)),
                          cbind(matrix(0, Z_delta, ncol(object$Z)),
                                diag(1, nrow=Z_delta)))
        lb_z     <- c(lb_z, rep(-Inf, Z_delta))
        ub_z     <- c(ub_z, rep( Inf, Z_delta))
      }
    }
    # (optional) column scaling D = diag(d), u = D^-1·z
    AZ                  <- object$A %*% object$Z
    d                   <- if (isTRUE(object$scale))
                           (function(n) 1 / ifelse(n > 0, n, 1))(
                             sqrt(colSums(AZ^2))) else
                           rep(1, ncol(object$A))
    lb_u                <- lb_z / d                    # bounds on u
    ub_u                <- ub_z / d
    # A_k: A·Z·D with the singular values below the cutoff set to zero
    AZd                 <- t(t(AZ) * d)
    sv                  <- tryCatch(.svd(AZd), error=function(e)
                             stop(.error(paste0("Pseudoinverse estimate zhat ",
                                                "failed: SVD did not ",
                                                "converge."))))
    keep                <- sv$d > rtol(object$A) * max(c(sv$d, 0))
    U_k                 <- sv$u[, keep, drop=FALSE]
    V_k                 <- sv$v[, keep, drop=FALSE]
    A_k                 <- if (all(keep)) AZd else
                           (U_k * rep(sv$d[keep], each=nrow(U_k))) %*% t(V_k)
    object$rank         <- as.integer(sum(keep))
    object$sv_discarded <- sv$d[!keep]
    u0                  <- matrix(.in.Z(object$Z, V_k %*% (crossprod(U_k,
                                  object$b) / sv$d[keep])), ncol=1L)
    object$zhat0        <- d * u0
    # solve the bounded least-squares problem on A_k (BVLS); the bound
    # tolerance tolerance·max|b| / max|A·Z| is in the units of z (max|b| if
    # A is of 0/1, e.g. a table; 1 if b = 0) and converted to u (divided by
    # d); no floor of 1, so that a table in units of 1e-9 is fitted as in
    # units of 1
    a_max      <- max(c(abs(object$A %*% object$Z), 0))
    # A may carry units: C, b in 1e9 leave z as it is
    s_z        <- max(c(abs(object$b), 0)) / (if (a_max > 0) a_max else 1)
    if (!is.finite(s_z) || s_z <= 0) s_z <- 1
    if (bounded) {
      step1    <- .bvls(A_k, object$b, lb_u, ub_u, diag(object$Z) > 0.5,
                        object$tolerance, object$iteration_limit, U_k,
                        tol_b=object$tolerance * s_z / d)
      u_hat    <- step1$z
      fixed    <- step1$fixed
      fixed_at <- step1$fixed_at
      s_step1  <- step1$status
      e_step1  <- step1$kkt_error
    } else {
      u_hat    <- u0
      fixed    <- rep(FALSE, ncol(object$A))
      fixed_at <- integer(ncol(object$A))
      s_step1  <- "converged"
      e_step1  <- max(c(abs(crossprod(A_k, A_k %*% u_hat - object$b)), 0))
    }
    object$zhat  <- to_z(u_hat)
    object$nrmse <- .nrmse(object$b - object$A %*% object$zhat, object$b)
    # break on convergence (NRMSE = Inf in both steps if sd(b) = 0)
    object$r     <- n_iter
    if (n_iter > 1L) {
      if (object$nrmse == nrmse_prev ||
          isTRUE(abs(object$nrmse - nrmse_prev) < object$tolerance) ||
          n_iter > object$iteration_limit)
        break
    }
  }
  object$fixed    <- fixed
  object$fixed_at <- as.integer(fixed_at)
  if (!all(is.finite(object$zhat))) {
    object$zhat   <- matrix(NaN, nrow=ncol(object$A), ncol=1L)
    stop(.error("Pseudoinverse estimate zhat failed."))
  }

  # (z) Final solution (if available), or set object$z = object$zhat
  if (!is.null(final)) object$final <- isTRUE(final)
  object$alpha <- if (is.null(alpha)) 1 else as.numeric(alpha)
  w            <- NULL
  if (isTRUE(object$final)) {
    # select the solver (s_cvx) and its arguments (kw) around zhat0
    dots                <- list(...)                   # pass arguments
    dots$rcond          <- NULL
    dots$cond_tolerance <- NULL
    s_cvx    <- if      (object$alpha == 0) "CLARABEL" # Lasso (as in pyclsp)
                else if (object$alpha == 1) "OSQP"     # Ridge
                else                        "CLARABEL" # Elastic Net
    user     <- !is.null(dots$solver)
    if (user) s_cvx <- toupper(as.character(dots$solver))
    dots$solver <- NULL
    kw       <- if (s_cvx == "OSQP")                   # tight OSQP
                utils::modifyList(list(eps_abs=1e-10, eps_rel=1e-10,
                                       max_iter=100000L), dots) else dots
    s_all    <- c(s_cvx, if (s_cvx == "OSQP" && !user) "CLARABEL")
    # (bounded) least-squares fitted vector (w) and its residual (rho)
    w          <- A_k %*% u_hat                        # A_k·u0 if unbounded
    s_rho      <- if (bounded) "bvls" else "pinv"
    s_ok       <- c("optimal", "optimal_inaccurate")   # accepted statuses
    object$rho <- .norm2(object$b - w)
    # anchor: a feasible u0 has f_obj = 0, i.e. is optimal
    n_b    <- .norm2(object$b)
    # scale of the terms
    f_eq   <- max(n_b, .norm2(abs(A_k) %*% abs(u_hat)))
    f_b    <- if (f_eq > 0) min(max(1, n_b), f_eq)     # equality rows
              else          max(1, n_b)               # (b = 0 included)
    # scale of the unknowns u for the Step 2 tolerances and variables:
    # ||u_hat||_inf of the bounded Step 1 fit (else ||u0||_inf, else 1), so
    # that they follow a common rescaling of A and b (also with `scale`);
    # not the bounds (a loose bound, e.g. 1e12, says nothing about the
    # solution) and not u0 (huge along a small singular value)
    s_u    <- Find(function(v) is.finite(v) && v > 0,
                   c(max(c(abs(as.numeric(u_hat)), 0)),
                     max(c(abs(as.numeric(u0)),    0))), nomatch=1)
    f_val  <- function(u) {                            # Step 2 objective
      d_u  <- as.numeric(u) - as.numeric(u0)
      (1 - object$alpha) * sum(abs(d_u)) + object$alpha * sum(d_u^2)
    }
    # zhat is feasible, so z must not be worse
    f_hat  <- f_val(pmin(pmax(as.numeric(u_hat), lb_u), ub_u))
    f_tol  <- sqrt(object$tolerance) *
              max(f_hat, object$tolerance * (s_u + s_u^2))
    tol_v  <- sqrt(object$tolerance) * s_u             # bounds (units of u)
    tol_a  <- object$tolerance       * s_u
    # ||A_k·z - w*||_2 (units of b)
    tol_ve <- sqrt(object$tolerance) * f_b
    tol_ae <- object$tolerance       * f_b
    # the same error in units of u, ||A_k^+ (A_k u - w*)||: a small sv hides a
    # large error
    s_k    <- sv$d[keep]
    e_sol  <- function(u) if (length(s_k) == 0L) 0 else
      .norm2(crossprod(U_k, A_k %*% u - w) / s_k)
    u_c    <- matrix(pmin(pmax(as.numeric(u0), lb_u), ub_u), ncol=1L)
    e_b    <- max(c(lb_u - as.numeric(u0), as.numeric(u0) - ub_u, 0))
    e_w    <- max(.norm2(A_k %*% u0  - w),             # verify the clipped
                  .norm2(A_k %*% u_c - w))             # anchor, not only u0
    retry  <- NULL
    kept   <- NULL                                     # verified solution
    reason <- NULL
    if (e_w <= tol_ae && e_b <= tol_a &&               # no solver is called
        e_sol(u_c) <= tol_a) {
      kept  <- list(u_c, "optimal", "none (anchor feasible)")
      s_all <- character(0)
    } else if (nrow(A_k) == 0L || ncol(A_k) == 0L) {
      # no equality rows or no unknowns: the objective is separable, the clipped
      # anchor is the exact minimizer (CVXR rejects empty shapes)
      kept  <- list(u_c, "optimal", "none (no equality rows)")
      s_all <- character(0)
    }
    # bounds that no minimizer can reach are not passed to the solver:
    # f(u) <= f(zhat) gives |u_j - u0_j| <= r_u, and a loose bound far
    # outside u0 +/- r_u (e.g. 1e12) degrades the solver's accuracy; the
    # verification below checks all bounds
    r_u    <- min(if (object$alpha < 1) f_hat / (1 - object$alpha)  else Inf,
                  if (object$alpha > 0) sqrt(f_hat / object$alpha)  else Inf)
    r_b    <- 2 * r_u + tol_v                          # with a margin
    lb_s   <- ifelse(lb_u >= as.numeric(u0) - r_b, lb_u, -Inf)
    ub_s   <- ifelse(ub_u <= as.numeric(u0) + r_b, ub_u,  Inf)
    # solve and verify, else retry with CLARABEL or fall back to zhat
    for (n_try in seq_along(s_all)) {
      s_cvx  <- s_all[n_try]
      res    <- tryCatch(.step2.solve(A_k, w, u0, lb_s, ub_s, object$alpha,
                                      s_cvx, if (n_try == 1L) kw else list(),
                                      f_b=f_b, s_u=s_u),
                         error=function(e) list(error=paste0("SolverError: ",
                           gsub("\\s+", " ", conditionMessage(e)))))
      p_stat <- res$status
      if (!is.null(res$error)) {
        reason <- res$error
      } else if (is.null(p_stat) || !(p_stat %in% s_ok) ||
                 is.null(res$value) || !all(is.finite(res$value))) {
        reason <- paste("status", if (is.null(p_stat)) "unknown" else p_stat)
      } else {
        z_fin  <- as.numeric(res$value)
        e_b    <- max(c(lb_u - z_fin, z_fin - ub_u, 0))
        # in the subspace of Z: an excluded u_j is free in A_k·u = w*, and
        # s_u·(solver noise) is not 0
        z_fin  <- matrix(.in.Z(object$Z, pmin(pmax(z_fin, lb_u),
                                              ub_u)), ncol=1L)
        e_w    <- .norm2(A_k %*% z_fin - w)
        reason <- if (e_w <= tol_ve && e_b <= tol_v) NULL else
                  sprintf(paste0("verification failed: \u2016A_k\u00b7z - ",
                                 "w*\u2016\u2082 = %.3e (tol %.3e), bound ",
                                 "violation = %.3e, tol_v = %.3e"),
                          e_w, tol_ve, e_b, tol_v)
        e_s    <- e_sol(z_fin)                         # in units of u
        if (is.null(reason) && e_s > tol_v)
          reason <- sprintf(paste0("verification failed: \u2016A_k\u207a",
                                   "\u00b7(A_k\u00b7z - w*)\u2016\u2082 = ",
                                   "%.3e > tol_v = %.3e"), e_s, tol_v)
        f_fin  <- f_val(z_fin)                         # not worse than zhat
        if (is.null(reason) && f_fin > f_hat + f_tol)
          reason <- sprintf("objective %.6g exceeds that of zhat, %.6g",
                            f_fin, f_hat)
      }
      if (is.null(reason)) {
        kept   <- list(z_fin, p_stat, s_cvx)
        if (p_stat == "optimal") break
      }
      if (n_try < length(s_all))                       # inaccurate or failed
        retry  <- paste0(s_cvx, ": ", if (!is.null(reason)) reason else
                                      paste("status", p_stat))
    }
    if (!is.null(kept)) {                              # last verified
      z_fin  <- kept[[1L]]
      s_fin  <- kept[[2L]]
      s_cvx  <- kept[[3L]]
      reason <- NULL
    }
    polish <- FALSE
    if (is.null(reason) && length(s_all) > 0L && object$alpha == 1) {
      pol    <- .polish(A_k, U_k, w, u0, z_fin, lb_u, ub_u, tol_a, tol_v,
                        tol_ae, f_tol)                 # not worse than z_fin
      z_fin  <- pol$u
      polish <- pol$polished
    }
    if (is.null(reason)) {                             # common final check
      e_b    <- max(c(lb_u - as.numeric(z_fin), as.numeric(z_fin) - ub_u, 0))
      e_w    <- .norm2(A_k %*% z_fin - w)
      e_s    <- e_sol(z_fin)
      reason <- if (e_w <= tol_ve && e_b <= tol_v && e_s <= tol_v) NULL else
                sprintf(paste0("final verification failed: \u2016A_k\u00b7z ",
                               "- w*\u2016\u2082 = %.3e (tol %.3e), ",
                               "\u2016A_k\u207a\u00b7(A_k\u00b7z - w*)",
                               "\u2016\u2082 = %.3e, bound violation = ",
                               "%.3e, tol_v = %.3e"),
                        e_w, tol_ve, e_s, e_b, tol_v)
    }
    if (is.null(reason)) {
      object$z     <- to_z(z_fin)
      object$nrmse <- .nrmse(object$b - object$A %*% object$z, object$b)
    } else {
      warning(sprintf("Step 2 failed (%s); falling back to zhat", reason),
              call.=FALSE)
      object$z     <- object$zhat
    }
    status <- list(step1  = s_step1,
                   rho    = s_rho,
                   final  = if (is.null(reason)) s_fin else
                            paste0("fallback: ", reason),
                   solver = as.character(s_cvx),
                   retry  = retry,
                   polish = polish,
                   tol_v  = as.numeric(tol_v))
  } else {
    object$z <- object$zhat
    object["rho"] <- list(NULL)
    status <- list(step1  = s_step1,   rho    = "skipped",
                   final  = "skipped", solver = NULL,
                   retry  = NULL,      polish = NULL,
                   tol_v  = NULL)
  }
  object$residual       <- .norm2(object$b - object$A %*% object$z)
  status$kkt_error      <- e_step1
  status$scale          <- isTRUE(object$scale)
  status$bound_error    <- max(c(lb_z - as.numeric(object$z),
                                 as.numeric(object$z) - ub_z, 0))
  status["eq_error"]    <- list(if (isTRUE(object$final))
                                .norm2(A_k %*% (object$z / d) - w) else
                                NULL)
  object$status         <- status

  # (x), (y) Variable and slack components of z
  object$x <- .reshape(object$z[seq_len(n_x), , drop=FALSE], m, p)
  object$y <- object$z[setdiff(seq_len(nrow(object$z)), seq_len(n_x)), ,
                       drop=FALSE]

  # (kappaC), (kappaB), (kappaA) Condition numbers
  C_canon       <- object$A[seq_len(k), , drop=FALSE]
  object$kappaC <- .cond(C_canon,                       "e", cond_tolerance)
  object$kappaB <- .cond(object$A %*% .pinv(C_canon),   "e", cond_tolerance)
  object$kappaA <- .cond(object$A,                      "e", cond_tolerance)

  # (r2_partial), (nrmse_partial) M-block-based statistics
  object$r2_partial    <- NaN                          # no M rows
  object$nrmse_partial <- NaN
  if (nrow(object$A) > k) {
    rows                 <- (k + 1L):nrow(object$A)
    M_blk                <- object$A[rows, seq_len(n_x), drop=FALSE]
    b_M                  <- object$b[rows, , drop=FALSE]
    residuals_M          <- b_M - M_blk %*% object$z[seq_len(n_x), ,
                                                     drop=FALSE]
    object$r2_partial    <- .r2(residuals_M,    b_M)
    object$nrmse_partial <- .nrmse(residuals_M, b_M)
  }

  # (z_lower), (z_upper) Condition-weighted sensitivity band
  b_norm         <- .norm2(object$b)
  dz             <- if (b_norm > 0) object$kappaA *
                                    .norm2(object$b - object$A %*% object$z) /
                                    b_norm else
                    Inf
  # b = 0: unbounded, not NaN
  dz_abs         <- if (is.finite(dz)) abs(object$z) * dz else
                    array(Inf, dim(object$z))
  object$z_lower <- object$z - dz_abs                  # = 0·Inf
  object$z_upper <- object$z + dz_abs

  # (x_lower), (x_upper), (y_lower), (y_upper)
  idx_y          <- setdiff(seq_len(nrow(object$z)), seq_len(n_x))
  object$x_lower <- .reshape(object$z_lower[seq_len(n_x), , drop=FALSE], m, p)
  object$x_upper <- .reshape(object$z_upper[seq_len(n_x), , drop=FALSE], m, p)
  object$y_lower <- object$z_lower[idx_y, , drop=FALSE]
  object$y_upper <- object$z_upper[idx_y, , drop=FALSE]

  object
}
.solve <- function(object, ..., tolerance=NULL, final=NULL, alpha=NULL,
                   bounds=NULL, slack_sign=NULL) {
  # process alpha
  if (is.list(alpha) || (!is.null(alpha) && length(alpha) > 1L))
    stop(.error(paste0("alpha must be a single value in [0, 1]; selection ",
                       "by NRMSE was removed in 5.0.0 \u2014 use ",
                       "cv_alpha().")))
  if (!is.null(alpha) && !(is.numeric(alpha) && length(alpha) == 1L &&
                           is.finite(alpha) && alpha >= 0 && alpha <= 1))
    stop(.error(sprintf("alpha must be a single value in [0, 1], got %s.",
                        paste(deparse(alpha), collapse=""))))

  .solve.instance(object, tolerance=tolerance, final=final, alpha=alpha,
                  bounds=bounds, slack_sign=slack_sign, ...)
}
.step2.solve <- function(A, w, u0, lb, ub, alpha, solver, args=list(),
                         f_b=1, s_u=1) {
  # min f(z - u0) s.t. A·z = w, lb <= z <= ub, solved with `solver` in
  # v = z / s_u (of order 1); the minimizer is that of the problem in z
  z_cvx <- CVXR::Variable(ncol(A))
  d_cvx <- z_cvx - as.numeric(u0) / s_u                # u = D^-1·z
  f_obj <- if      (alpha == 0) CVXR::norm1(d_cvx)     # Lasso
           else if (alpha == 1) CVXR::sum_squares(d_cvx)
           else    (1 - alpha) * CVXR::norm1(d_cvx) +
                   alpha * s_u * CVXR::sum_squares(d_cvx)
  # Elastic Net, the objective / s_u
  i_lb  <- which(is.finite(lb))
  i_ub  <- which(is.finite(ub))
  A_v   <- A * s_u                                     # A·z = A_v·v
  # rows rescaled to order 1, small and large (an inaccurate solver status in
  # 1e6)
  c_eq  <- (A_v / f_b) %*% z_cvx == as.numeric(w) / f_b
  c_cvx <- c(list(c_eq),
             if (length(i_lb)) list(z_cvx[i_lb] >= lb[i_lb] / s_u),
             if (length(i_ub)) list(z_cvx[i_ub] <= ub[i_ub] / s_u))
  p_cvx <- CVXR::Problem(CVXR::Minimize(f_obj), c_cvx)
  .keep.rng(withCallingHandlers(                       # status is verified
    do.call(CVXR::psolve, c(list(p_cvx, solver=solver),
                            utils::modifyList(list(verbose=FALSE), args))),
    warning=function(w) if (grepl("Solution may be inaccurate",
                                  conditionMessage(w)))
                          invokeRestart("muffleWarning")))
  v     <- CVXR::value(z_cvx)
  list(status=CVXR::status(p_cvx), value=if (is.null(v)) v else s_u * v)
}
.bvls <- function(A, b, lb, ub, free, tolerance, iteration_limit=50L,
                  U=NULL, tol_b=NULL) {
  # Solve min ||b - A·z||_2 s.t. lb <= z <= ub (bounded-variable least
  # squares, Lawson-Hanson / Stark-Parker), verified by the KKT conditions
  b        <- as.numeric(b)
  n        <- ncol(A)
  U        <- if (is.null(U)) diag(1, nrow=nrow(A)) else U
  var      <- free & (lb < ub)                         # movable components
  # free set
  F        <- var & (is.infinite(lb) | is.infinite(ub) |
                     ((lb < 0) & (ub > 0)))
  z        <- ifelse(free, pmin(pmax(0, lb), ub), 0)
  z        <- ifelse(var & !F, ifelse(abs(lb) <= abs(ub), lb, ub),
                     z)                                # feasible start
  fixed_at <- ifelse(free & !F, 1L, 0L)
  if (is.null(tol_b))                                  # units of u, one
    # value per column or a scalar
    tol_b  <- tolerance * max(1, max(c(abs(b), 0)))
  tol_b    <- rep_len(tol_b, n)
  # scale of A'(Az - b)
  s_g      <- if (any(b != 0)) .norm2(A) * .norm2(b) else
              .norm2(A)^2
  tol_g    <- tolerance * min(max(1, max(c(abs(crossprod(A, b)), 0))), s_g)
  # column lengths and their ratio to the longest column
  c_n      <- sqrt(colSums(A^2))
  c_w      <- ifelse(c_n > 0, c_n / max(c(c_n, .Machine$double.xmin)), 1)
  # gradient per unit length of column j, relative to the longest column (a
  # short column with a small gradient can still fit b)
  grad     <- function(z)
    as.numeric(crossprod(A, A %*% z - b)) / c_w
  e_kkt    <- function(z, g) max(c(ifelse(!var, 0,
                                   ifelse(z <= lb, -g,
                                   ifelse(z >= ub,  g, abs(g)))),
                                   0))                 # largest violation
  visited  <- character(0)
  reason   <- "iteration_limit"
  broke    <- FALSE
  k_rel    <- NA_integer_
  for (n_pass in seq_len(max(1L, iteration_limit))) {
    # least-squares step on F, up to the first blocking bound
    while (any(F)) {
      zs     <- z
      zs[F]  <- .pinv(crossprod(U, A[, F, drop=FALSE])) %*%
                crossprod(U, b - A[, !F, drop=FALSE] %*% z[!F])
      lo     <- F & (zs < lb - tol_b)
      hi     <- F & (zs > ub + tol_b)
      if (!any(lo | hi)) {
        z[F] <- pmin(pmax(zs[F], lb[F]), ub[F])
        break
      }
      t      <- rep(Inf, n)
      t[lo]  <- (lb[lo] - z[lo]) / (zs[lo] - z[lo])
      t[hi]  <- (ub[hi] - z[hi]) / (zs[hi] - z[hi])
      t_min  <- max(0, min(t))
      hit    <- t <= t_min + tolerance                 # blocking bounds
      z[F]   <- pmin(pmax(z[F] + t_min * (zs[F] - z[F]), lb[F]), ub[F])
      z[hit & lo]   <- lb[hit & lo]
      z[hit & hi]   <- ub[hit & hi]
      F[hit]        <- FALSE
      fixed_at[hit] <- n_pass
    }
    # KKT conditions, else release the largest violation
    g      <- grad(z)
    kkt    <- ifelse(var & !F & (z == lb), -g,
              ifelse(var & !F & (z == ub),  g, -Inf)) - tol_g
    if (!any(kkt > 0)) {
      e_z    <- e_kkt(z, g)                            # full KKT check
      if (e_z <= tol_g)
        return(list(z=matrix(z, ncol=1L), fixed=free & !F,
                    fixed_at=as.integer(fixed_at), status="converged",
                    kkt_error=e_z))
      reason <- sprintf("KKT error %.3e > tol_g = %.3e", e_z, tol_g)
      broke  <- TRUE
      break
    }
    k_rel           <- which.max(kkt)
    F[k_rel]        <- TRUE
    fixed_at[k_rel] <- 0L
    key             <- paste(c(as.integer(F), sprintf("%a", ifelse(F, 0, z))),
                             collapse=",")
    if (key %in% visited) {
      reason          <- "cycle"
      F[k_rel]        <- FALSE                         # last feasible point
      fixed_at[k_rel] <- n_pass
      broke           <- TRUE
      break
    }
    visited         <- c(visited, key)
  }
  if (!broke) {
    F[k_rel]        <- FALSE                           # last feasible point
    fixed_at[k_rel] <- n_pass
  }
  e_z      <- e_kkt(z, grad(z))

  # CVXR bounded least squares on the movable components, else the last
  # feasible point (scipy's BVLS in the Python package)
  out      <- tryCatch({
    fb                 <- .bvls.fallback(A[, var, drop=FALSE],
                                         b - A[, !var, drop=FALSE] %*% z[!var],
                                         lb[var], ub[var], tolerance, U,
                                         s_x=tol_b[var] / tolerance)
    z_s                <- z
    z_s[var]           <- pmin(pmax(as.numeric(fb$x), lb[var]), ub[var])
    e_s                <- e_kkt(z_s, grad(z_s))
    if (e_s > tol_g)
      stop(sprintf("KKT error %.3e > tol_g = %.3e", e_s, tol_g))
    fixed              <- free & !var
    fixed[which(var)[fb$active != 0L]] <- TRUE
    fixed_at[fixed & fixed_at == 0L]   <- n_pass + 1L
    fixed_at[!fixed]   <- 0L
    list(z=matrix(z_s, ncol=1L), fixed=fixed, fixed_at=as.integer(fixed_at),
         status="bvls fallback", kkt_error=e_s)
  }, error=function(e) list(error=conditionMessage(e)))
  if (is.null(out$error)) {
    warning(sprintf(paste0("Bounded least-squares active set did not ",
                           "converge (%s); using CVXR BVLS"), reason),
            call.=FALSE)
    return(out)
  }
  warning(sprintf(paste0("Bounded least-squares active set did not converge ",
                         "(%s; CVXR BVLS: %s); the last feasible estimate is ",
                         "kept"), reason, out$error), call.=FALSE)
  list(z=matrix(z, ncol=1L), fixed=free & !F, fixed_at=as.integer(fixed_at),
       status=paste0("not converged: ", reason), kkt_error=e_z)
}
.bvls.fallback <- function(A, b, lb, ub, tolerance, U=NULL, s_x=NULL) {
  # bounded least squares by CVXR (CLARABEL), snapped to the bounds and
  # re-solved on the free set; returns the estimate and its active mask.
  # The program is solved in v = x / s_x (s_x: the scale of each column,
  # max|b| / max|A·Z| / d, 1 / d if b = 0) with the rows divided by f_r, so that
  # CLARABEL's absolute tolerances (1e-12) apply to an order-1 problem
  b     <- as.numeric(b)
  U     <- if (is.null(U)) diag(1, nrow=nrow(A)) else U
  s_x   <- if (is.null(s_x)) rep(1, ncol(A)) else rep_len(s_x, ncol(A))
  s_x[!is.finite(s_x) | s_x <= 0] <- 1
  if (all(abs(s_x - s_x[1]) <= 1e-12 * s_x[1]) && s_x[1] >= 1)
    s_x <- rep(1, ncol(A))                             # as before 3.0.0
  As    <- t(t(A) * s_x)                               # A·diag(s_x)
  f_r   <- max(.norm2(b), .norm2(As))
  if (!is.finite(f_r) || f_r <= 0 || (f_r >= 1 && all(s_x == 1))) f_r <- 1
  x_cvx <- CVXR::Variable(ncol(A))
  i_lb  <- which(is.finite(lb))
  i_ub  <- which(is.finite(ub))
  c_cvx <- c(if (length(i_lb)) list(x_cvx[i_lb] >= lb[i_lb] / s_x),
             if (length(i_ub)) list(x_cvx[i_ub] <= ub[i_ub] / s_x))
  p_cvx <- CVXR::Problem(CVXR::Minimize(CVXR::sum_squares(
                           (As / f_r) %*% x_cvx - b / f_r)), c_cvx)
  .keep.rng(suppressWarnings(CVXR::psolve(p_cvx, solver="CLARABEL",
                                          verbose=FALSE, tol_gap_abs=1e-12,
                                          tol_gap_rel=1e-12, tol_feas=1e-12,
                                          max_iter=500L)))
  if (!(CVXR::status(p_cvx) %in% c("optimal", "optimal_inaccurate")))
    stop(sprintf("status %s", CVXR::status(p_cvx)))
  x     <- pmin(pmax(s_x * as.numeric(CVXR::value(x_cvx)), lb), ub)
  tol_x <- tolerance * pmax(s_x, max(c(abs(x[is.finite(x)]), 0)))
  at_lb <- is.finite(lb) & (x - lb <= tol_x)
  at_ub <- is.finite(ub) & (ub - x <= tol_x) & !at_lb
  x[at_lb] <- lb[at_lb]
  x[at_ub] <- ub[at_ub]
  F     <- !(at_lb | at_ub)
  if (any(F)) {                                        # exact free part
    x_r    <- x
    x_r[F] <- .lstsq(crossprod(U, A[, F, drop=FALSE]),
                     crossprod(U, b - A[, !F, drop=FALSE] %*% x[!F]))
    if (all(is.finite(x_r)) &&
        all(x_r[F] >= lb[F] - tol_x) && all(x_r[F] <= ub[F] + tol_x))
      x    <- pmin(pmax(x_r, lb), ub)
  }
  list(x=x, active=ifelse(is.finite(lb) & x == lb, -1L,
                          ifelse(is.finite(ub) & x == ub, 1L, 0L)))
}
.in.Z <- function(Z, u) {
  # Project u onto the subspace of Z: the coordinates with Z_jj <= 0.5 of a
  # diagonal (0/1) Z are set to exactly 0 (the mask of Step 1), else Z·u;
  # A·Z·(Z·u) = A·Z·u, so the fit is unchanged
  u <- as.numeric(u)
  if (!any(Z - diag(diag(Z), nrow=nrow(Z)) != 0))      # diagonal: a 0/1 mask
    return(ifelse(diag(Z) > 0.5, u, 0))
  as.numeric(Z %*% u)
}
.polish <- function(A, U, w, u0, u, lb, ub, tolerance, tol_set,
                    tol_eq=tolerance, tol_f=0) {
  # Polish a Step 2 solution u (alpha = 1): fix the components within
  # `tol_set` (then `tolerance`) of a finite bound and project u0 onto
  # A·u = w on the free set; keep the result if its bound violation and
  # KKT sign violation are <= `tolerance`, ||A·u - w||_2 is <= `tol_eq`
  # and its objective ||u - u0||_2^2 exceeds that of u by at most `tol_f`
  u_s   <- as.numeric(u)
  u0    <- as.numeric(u0)
  w     <- as.numeric(w)
  f_max <- sum((u_s - u0)^2) + tol_f                   # not worse than u
  B     <- crossprod(U, A)                             # A in the U_k basis
  for (tol_s in c(tol_set, tolerance)) {
    # active set and the projection on F; a near-null direction of
    # B[, F] (e.g. two almost equal columns) can move u_F far along it,
    # so the objective is checked as well
    at_lb  <- is.finite(lb) & (u_s - lb <= tol_s)
    at_ub  <- is.finite(ub) & (ub - u_s <= tol_s) & !at_lb
    F      <- !(at_lb | at_ub)                         # free set
    I      <- !F & (lb < ub)                           # sign conditions
    u_p    <- ifelse(at_lb, lb, ifelse(at_ub, ub, u_s))
    B_F    <- B[, F, drop=FALSE]
    sv     <- .svd(B_F)
    k_F    <- sv$d > (max(dim(B_F)) * .Machine$double.eps *
                      max(c(sv$d, 0)))                 # cutoff of .pinv
    U_F    <- sv$u[, k_F, drop=FALSE]
    V_F    <- sv$v[, k_F, drop=FALSE]
    P_inv  <- t(t(V_F) / sv$d[k_F]) %*% t(U_F)
    u_p[F] <- u0[F] + P_inv %*% (crossprod(U, w - A[, !F, drop=FALSE] %*%
                                              u_p[!F]) - B_F %*% u0[F])
    u_c    <- pmin(pmax(u_p, lb), ub)                  # verify the clipped
    if (max(c(lb - u_p, u_p - ub, 0)) > tolerance ||
        .norm2(A %*% u_c - w)         > tol_eq    ||
        sum((u_c - u0)^2)             > f_max)
      next
    # bound multipliers mu = h - G·t >= 0 (t: free equality multipliers)
    y      <- crossprod(P_inv, u_p[F] - u0[F])         # u_F - u0_F = P'·y
    N      <- .null.space(t(U_F))                      # B_F'·N = 0
    s      <- ifelse(at_lb, 1, -1)[I]
    h      <- s * (u_p - u0 - as.numeric(crossprod(B, y)))[I]
    G      <- s * (crossprod(B[, I, drop=FALSE], N))
    t_lp   <- rep(0, ncol(N))
    if (any(I) && ncol(N) > 0L && min(h) < -tolerance)
      t_lp <- .polish.lp(G, h, t_lp)
    if (max(c(G %*% t_lp - h, 0)) <= tolerance)
      return(list(u=matrix(u_c, ncol=1L), polished=TRUE))
  }
  list(u=u, polished=FALSE)
}
.polish.lp <- function(G, h, t0) {
  # min max(-mu): min s subject to G·t - s <= h, s >= 0 (HiGHS via CVXR)
  t_cvx  <- CVXR::Variable(ncol(G))
  s_cvx  <- CVXR::Variable(1L)
  p_cvx  <- CVXR::Problem(CVXR::Minimize(s_cvx),
                          list(G %*% t_cvx - s_cvx <= h, s_cvx >= 0))
  solver <- if ("HIGHS" %in% CVXR::installed_solvers()) "HIGHS" else
            "CLARABEL"
  tryCatch({
    .keep.rng(suppressWarnings(CVXR::psolve(p_cvx, solver=solver,
                                            verbose=FALSE)))
    if (identical(CVXR::status(p_cvx), "optimal"))
      as.numeric(CVXR::value(t_cvx)) else t0
  }, error=function(e) t0)
}
.cond <- function(x=matrix(NaN, nrow=0, ncol=0), norm="e", tolerance=NULL) {
  x         <- as.matrix(x)
  norm      <- substr(tolower(trimws(as.character(norm))), 1L, 1L)
  norm      <- if (!is.na(norm) && norm != "") norm  else  "e"
  tolerance <- if (is.null(tolerance))         1e-14 else  as.numeric(tolerance)

  if (length(dim(x)) != 2L || nrow(x) == 0L || ncol(x) == 0L)
    return(NaN)
  s    <- svd(x, nu=0L, nv=0L)$d
  smax <- max(s)
  s    <- s[s > tolerance * smax]
  if (length(s) == 0L)
    return(NaN)
  if (norm == "e")
    return(as.numeric(smax / min(s)))
  else
    as.numeric(sqrt(sum(s^2)) * sqrt(sum((1.0 / s)^2)))
}
# an extra line to even the total number
