#' Conditions signaled by CLSP
#'
#' @description
#' Invalid inputs and internal failures of the Convex Least Squares
#' Programming (CLSP) routines are signaled as R conditions of class
#' \code{c("clspError", "error", "condition")} (the counterpart of
#' \code{CLSPError} in the Python package \pkg{pyclsp}). They can be caught
#' selectively, e.g. \code{tryCatch(clsp(...), clspError = function(e) ...)}.
#' The condition carries the elements \code{message} and \code{code}
#' (\code{NULL} unless an error code is given).
#'
#' Numerical steps that do not reach their target issue ordinary warnings
#' (the counterpart of Python's \code{RuntimeWarning}) and still return a
#' result; the outcome is recorded in the \code{status} element of the fitted
#' object (see \code{\link{clsp}}).
#'
#' @section Messages:
#' Each item gives the message (or messages) and its cause and remedy.
#' \itemize{
#'   \item \strong{Right-hand side vector b must be provided.} \code{b} is
#'     missing.
#'   \item \strong{At least one of C, M, m, or p must be provided. / At
#'     least one of C or M must be provided.} No specification is given (a
#'     fit needs \code{C} and/or \code{M}, or \code{m} and \code{p} for AP
#'     (TM)).
#'   \item \strong{Both m and p must be specified.} An AP (TM) problem
#'     without \code{m} or \code{p}; note that any \code{problem} string
#'     containing \emph{"ap"} or \emph{"tm"} selects AP (TM).
#'   \item \strong{m = ... must be divisible by i = .... / p = ... must be
#'     divisible by j = ....} Group sizes that do not divide the dimensions
#'     of X.
#'   \item \strong{m must be a positive whole number.} (likewise \code{p},
#'     \code{i}, \code{j}) \code{m}, \code{p}, \code{i} or \code{j} is
#'     fractional (e.g. 2.9), <= 0, \code{NA}, infinite, non-numeric or not
#'     a single value; it is no longer truncated.
#'   \item \strong{C must have ... columns.} A \code{C} supplied to an AP
#'     (TM) problem must have \code{m} \eqn{\cdot} \code{p} columns.
#'   \item \strong{b must have ... rows (C and M; the ... zero-diagonal rows
#'     are appended), got ....} With \code{zero_diagonal}, \code{b} holds
#'     the rows of \code{C} and \code{M} only, and the zeros are appended; a
#'     surplus entry was dropped without notice.
#'   \item \strong{Both C and M must be provided.} A CMLS (RP) problem
#'     requires both blocks.
#'   \item \strong{C and S must have the same number of rows: .... / C and M
#'     must have the same number of columns: ....} Non-conformable blocks.
#'   \item \strong{M and Q must have the same number of rows: ....} A
#'     \code{Q} passed to \code{canonize()} whose rows do not match those of
#'     \code{M} (also a \code{Q} without \code{M}, which has 0 rows); it
#'     failed in \code{cbind()}.
#'   \item \strong{m = ... and p = ... do not match the ... columns of C and
#'     M (x is m x p).} In a general problem, \code{m} \eqn{\cdot} \code{p}
#'     (or \code{m} or \code{p} alone, a divisor) must equal the number of
#'     columns; \code{m = 3} for two variables returned a 3 x 1 \code{x}.
#'   \item \strong{C must be numeric, not a factor. / C must be real, not
#'     complex.} (likewise \code{S}, \code{M}, \code{Q}, \code{b},
#'     \code{Z}) A factor, which would become its level codes
#'     (\code{factor(c("red", "blue"))} was read as 2, 1), or a complex
#'     number, which would lose its imaginary part; also at any depth of a
#'     list or a data frame (\code{list(list(factor(...)))} and
#'     \code{list(list(1 + 2i))} bypassed the check of the outer object: the
#'     level codes were used, and the imaginary part was dropped with only
#'     R's coercion warning).
#'   \item \strong{C must be numeric, not a date or time (convert it to
#'     numbers explicitly).} (likewise \code{S}, \code{M}, \code{Q},
#'     \code{b}, \code{Z}) A \code{Date}, \code{POSIXct}, \code{POSIXlt} or
#'     \code{difftime}, also at any depth of a list or a data frame
#'     (\code{list(list(Date))} was read as days before), which would become
#'     its days or seconds since 1970 (the same dates gave
#'     x = (20454, 20455) as \code{Date} and (1767225600, 1767312000) as
#'     \code{POSIXct}) or a count in the units of a \code{difftime}.
#'   \item \strong{The matrix A and vector b must have the same number of
#'     rows: ....} \code{b} must have one entry per row of \code{A}: the
#'     constraint rows (for AP (TM), the totals and then the rows of a
#'     supplied \code{C}), then the model rows (the zeros of
#'     \code{zero_diagonal} are appended automatically). Checked by
#'     \code{canonize()} itself, so also if it is called directly (it
#'     returned \code{A} with two rows and \code{b} with one).
#'   \item \strong{C must be a numeric matrix (not ragged). / b must be a
#'     numeric vector.} (likewise \code{S}, \code{M}, \code{Q},
#'     \code{Z}) A ragged or non-numeric list that cannot be converted to a
#'     real matrix or vector.
#'   \item \strong{C must be data, not an unevaluated expression.}
#'     (likewise the other arguments of \code{clsp()}) An unevaluated
#'     expression (e.g. \code{quote(x)}), which \code{do.call()} would
#'     evaluate as code.
#'   \item \strong{C, S, M, Q and b must be finite (no NaN or inf).}
#'     Non-finite entries in the blocks or in \code{b}, checked by
#'     \code{canonize()} (also if called directly, which accepted
#'     \code{NaN}); \code{clsp()} checks \code{Z} with the message below.
#'   \item \strong{problem must be a string.} A \code{problem} that is not
#'     a single string.
#'   \item \strong{solver must be NULL or the name of a CVXR solver (a
#'     string).} A \code{solver} that is not one string, e.g.
#'     \code{c("OSQP", "CLARABEL")} (it signaled "the condition has length
#'     > 1"), \code{NA} or a number; the case does not matter
#'     (\code{"clarabel"}), and a name that is not installed leads to the
#'     fallback to zhat with a warning.
#'   \item \strong{Number of refinement iterations r must be \eqn{\ge}{>=} 1.}
#'     Invalid \code{r}.
#'   \item \strong{iteration_limit must be a positive whole number.} An
#'     \code{iteration_limit} that is not a single, finite whole number
#'     >= 1 (e.g. \code{0}, \code{1.5}, \code{NA}, \code{"a"}); values
#'     above \code{.Machine$integer.max} are stored as
#'     \code{.Machine$integer.max}.
#'   \item \strong{Matrix Z must be symmetric, idempotent and match the
#'     number of columns in A: ....} \code{Z} acts on all columns of
#'     \code{A} (x and the slacks of \code{S}), so it is (n + s) x (n + s).
#'   \item \strong{bounds must be NULL, a (lo, hi) pair, or a sequence of
#'     ... (or 1) (lo, hi) pairs with lo \eqn{\le}{<=} hi.} Malformed
#'     \code{bounds}, \code{NaN}, lo > hi, lo = \code{Inf} or hi =
#'     \code{-Inf} (which admit no finite value and failed later, with
#'     "Pseudoinverse estimate zhat failed." or an internal R error).
#'   \item \strong{bounds must be real, not complex.} A complex endpoint in
#'     \code{bounds} (also with a zero imaginary part, and at any depth of a
#'     list of pairs), which would lose its imaginary part.
#'   \item \strong{bounds must be NULL, a (lo, hi) pair, or a non-empty
#'     sequence of (lo, hi) pairs.} An empty \code{bounds} (e.g.
#'     \code{list()}, which meant no bounds) or an array of more than 2
#'     dimensions.
#'   \item \strong{bounds require a diagonal (0/1) Z. / scale requires a
#'     diagonal (0/1) Z.} \code{bounds}, \code{slack_sign = TRUE} or
#'     \code{scale = TRUE} combined with a non-diagonal \code{Z}.
#'   \item \strong{bounds conflict with Z: a coordinate excluded by Z
#'     (Z_jj = 0) is 0, but its bounds exclude 0.} A coordinate excluded by
#'     \code{Z} must admit 0.
#'   \item \strong{alpha must be a single value in \[0, 1\]; selection by
#'     NRMSE was removed in 5.0.0 — use cv_alpha(). / alpha must be a
#'     single value in \[0, 1\], got ....} A vector or list of alpha, or a
#'     non-numeric, non-finite or out-of-range alpha (the message refers to
#'     the pyclsp version in which the selection was removed, i.e. rclsp
#'     3.0.0).
#'   \item \strong{cond_tolerance must be NULL or a finite number in \[0,
#'     1).} An invalid cutoff of the condition numbers.
#'   \item \strong{final must be NULL, TRUE or FALSE.} (likewise
#'     \code{slack_sign}, \code{scale}) A flag that is not \code{NULL} or a
#'     single logical value.
#'   \item \strong{C, S, M, b and Z must be finite (no NaN or inf).}
#'     Non-finite (\code{NA}, \code{NaN} or \code{Inf}) entries in the
#'     inputs; they are rejected before the SVD.
#'   \item \strong{rcond must be NULL, TRUE, FALSE or a finite number in
#'     \[0, 1). / tolerance must be a finite positive number.} An invalid
#'     cutoff (e.g. \code{NaN}, which signaled "missing value where
#'     TRUE/FALSE needed" before) or tolerance.
#'   \item \strong{Pseudoinverse estimate zhat failed: SVD did not
#'     converge.} The SVD of \code{A} \eqn{\cdot} \code{Z} failed (rare for
#'     finite inputs).
#'   \item \strong{Pseudoinverse estimate zhat failed.} The Step 1 estimate
#'     is not finite (e.g. by overflow for extremely large entries).
#'   \item \strong{reset must be TRUE or FALSE.} (likewise \code{partial},
#'     \code{simulate}, \code{refit}) A flag of \code{corr()},
#'     \code{ttest()} or \code{cv_alpha()} that is not a single logical
#'     value or 0 or 1 (e.g. the string \code{"no"}).
#'   \item \strong{seed must be NULL or a non-negative integer, got ....} A
#'     \code{seed} of \code{ttest()} or \code{cv_alpha()} that is not a
#'     single whole number from 0 to \code{.Machine$integer.max}.
#'   \item \strong{sample_size must be an integer >= 2, got .... /
#'     Unsupported distribution: ....} Invalid arguments of \code{ttest()}.
#'   \item \strong{cv_alpha() requires a fitted model. / alphas must be a
#'     sequence of values in \[0, 1\], got .... / folds must be an integer
#'     >= 2, got ....} Invalid use or arguments of \code{cv_alpha()}.
#'   \item \strong{threshold must be a finite number.} A \code{threshold}
#'     of \code{corr()} that is not a single finite number (\code{NaN},
#'     strings and lists selected no row, a complex number failed in
#'     \code{>=}).
#' }
#'
#' @examples
#' e <- tryCatch(clsp(problem = "ap", b = c(1, 2, 3, 3), m = 2, p = 2, i = 3),
#'               clspError = function(e) e)
#' class(e)
#' conditionMessage(e)
#'
#' @name clspError
#' @aliases clspError
NULL
.error <- function(message="An error occurred in CLSP", code=NULL) {
  full <- if (is.null(code)) message else sprintf("%s [Code: %s]", message,
                                                  as.character(code))
  structure(class=c("clspError", "error", "condition"),
            list(message=full, call=NULL, code=code))
}
# an extra line to even the total number
