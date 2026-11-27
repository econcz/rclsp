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
#' | Message | Cause and remedy |
#' |---|---|
#' | Right-hand side vector b must be provided. | `b` is missing. |
#' | At least one of C, M, m, or p must be provided. / At least one of C or M must be provided. | No specification is given (a fit needs `C` and/or `M`, or `m` and `p` for AP (TM)). |
#' | Both m and p must be specified. | An AP (TM) problem without `m` or `p`; note that any `problem` string containing *"ap"* or *"tm"* selects AP (TM). |
#' | m = ... must be divisible by i = .... / p = ... must be divisible by j = .... | Group sizes that do not divide the dimensions of X. |
#' | m must be a positive whole number. (likewise `p`, `i`, `j`) | `m`, `p`, `i` or `j` is fractional (e.g. 2.9), <= 0, `NA`, infinite, non-numeric or not a single value; it is no longer truncated. |
#' | C must have ... columns. | A `C` supplied to an AP (TM) problem must have `m`*`p` columns. |
#' | Both C and M must be provided. | A CMLS (RP) problem requires both blocks. |
#' | C and S must have the same number of rows: .... / C and M must have the same number of columns: .... | Non-conformable blocks. |
#' | M and Q must have the same number of rows: .... | A `Q` passed to `canonize()` whose rows do not match those of `M` (also a `Q` without `M`, which has 0 rows); it failed in `cbind()`. |
#' | m = ... and p = ... do not match the ... columns of C and M (x is m x p). | In a general problem, `m`*`p` (or `m` or `p` alone, a divisor) must equal the number of columns; `m = 3` for two variables returned a 3 x 1 `x`. |
#' | C must be numeric, not a factor. / C must be real, not complex. (likewise `S`, `M`, `Q`, `b`, `Z`) | A factor, which would become its level codes (`factor(c("red", "blue"))` was read as 2, 1), or a complex number, which would lose its imaginary part; also at any depth of a list or a data frame (`list(list(factor(...)))` and `list(list(1 + 2i))` bypassed the check of the outer object: the level codes were used, and the imaginary part was dropped with only R's coercion warning). |
#' | C must be numeric, not a date or time (convert it to numbers explicitly). (likewise `S`, `M`, `Q`, `b`, `Z`) | A `Date`, `POSIXct`, `POSIXlt` or `difftime`, also at any depth of a list or a data frame (`list(list(Date))` was read as days before), which would become its days or seconds since 1970 (the same dates gave x = (20454, 20455) as `Date` and (1767225600, 1767312000) as `POSIXct`) or a count in the units of a `difftime`. |
#' | The matrix A and vector b must have the same number of rows: .... | `b` must have one entry per row of `A`: the constraint rows (for AP (TM), the totals and then the rows of a supplied `C`), then the model rows (the zeros of `zero_diagonal` are appended automatically). Checked by `canonize()` itself, so also if it is called directly (it returned `A` with two rows and `b` with one). |
#' | C, S, M, Q and b must be finite (no NaN or inf). | Non-finite entries in the blocks or in `b`, checked by `canonize()` (also if called directly, which accepted `NaN`); `clsp()` checks `Z` with the message below. |
#' | solver must be NULL or the name of a CVXR solver (a string). | A `solver` that is not one string, e.g. `c("OSQP", "CLARABEL")` (it signaled "the condition has length > 1"), `NA` or a number; the case does not matter (`"clarabel"`), and a name that is not installed leads to the fallback to zhat with a warning. |
#' | Number of refinement iterations r must be >= 1. | Invalid `r`. |
#' | iteration_limit must be a positive whole number. | An `iteration_limit` that is not a single, finite whole number >= 1 (e.g. `0`, `1.5`, `NA`, `"a"`); values above `.Machine$integer.max` are stored as `.Machine$integer.max`. |
#' | Matrix Z must be symmetric, idempotent and match the number of columns in A: .... | `Z` acts on all columns of `A` (x and the slacks of `S`), so it is (n + s) x (n + s). |
#' | bounds must be NULL, a (lo, hi) pair, or a sequence of ... (or 1) (lo, hi) pairs with lo <= hi. | Malformed `bounds`, `NaN`, or lo > hi. |
#' | bounds require a diagonal (0/1) Z. / scale requires a diagonal (0/1) Z. | `bounds`, `slack_sign = TRUE` or `scale = TRUE` combined with a non-diagonal `Z`. |
#' | bounds conflict with Z: a coordinate excluded by Z (Z_jj = 0) is 0, but its bounds exclude 0. | A coordinate excluded by `Z` must admit 0. |
#' | alpha must be a single value in \[0, 1\]; selection by NRMSE was removed in 5.0.0  -  use cv_alpha(). / alpha must be a single value in \[0, 1\], got .... | A vector or list of alpha, or a non-numeric, non-finite or out-of-range alpha (the message refers to the pyclsp version in which the selection was removed, i.e. rclsp 3.0.0). |
#' | C, S, M, b and Z must be finite (no NaN or inf). | Non-finite (`NA`, `NaN` or `Inf`) entries in the inputs; they are rejected before the SVD. |
#' | rcond must be NULL, TRUE, FALSE or a finite number in \[0, 1). / tolerance must be a finite positive number. | An invalid cutoff (e.g. `NaN`, which signaled "missing value where TRUE/FALSE needed" before) or tolerance. |
#' | Pseudoinverse estimate zhat failed: SVD did not converge. | The SVD of `A`*`Z` failed (rare for finite inputs). |
#' | Pseudoinverse estimate zhat failed. | The Step 1 estimate is not finite (e.g. by overflow for extremely large entries). |
#' | sample_size must be an integer >= 2, got .... / Unsupported distribution: .... | Invalid arguments of `ttest()`. |
#' | cv_alpha() requires a fitted model. / alphas must be a sequence of values in \[0, 1\], got .... / folds must be an integer >= 2, got .... | Invalid use or arguments of `cv_alpha()`. |
#' | threshold must be a finite number. | A `threshold` of `corr()` that is not a single finite number (`NaN`, strings and lists selected no row, a complex number failed in `>=`). |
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
