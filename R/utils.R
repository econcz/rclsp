#' Construct the canonical design matrix \eqn{A = [C | S; M | Q]} for CLSP.
#'
#' This method assembles the constraint matrix A from user-supplied or
#' internally generated components — C, S, M and Q — and assigns the
#' corresponding right-hand side vector b. It is a required pre-step before
#' solving a Convex Least Squares Programming (CLSP) problem and is called by
#' \code{\link{clsp}}.
#'
#' Depending on the specified problem type, it can generate allocation,
#' tabular matrix or modular constraints and add optional soft model rows
#' for a zero diagonal. All missing blocks are padded to ensure
#' conformability.
#'
#' @param object An object of class \code{"clsp"}.
#'
#' @param problem Character, optional. Structural template for matrix
#'   construction. One of:
#'   - `'ap'`   or `'tm'`: allocation or tabular matrix problem.
#'   - `'cmls'` or `'rp'`: constrained-model least squares or
#'     RP-type.
#'   - `''`     or other: general CLSP problems (user-defined C and/or M).
#'
#' @param C,S,M Numeric matrix or \code{NULL}. Blocks of the constraint
#'   matrix \eqn{A = [C | S; M | Q]}. If \code{C} and/or \code{M} are
#'   provided, the matrix A is constructed accordingly. If both are
#'   \code{NULL}, an error is raised.
#'
#' @param Q Numeric matrix or \code{NULL}. Externally supplied residual slack
#'   matrix of the model rows. Encodes the sign pattern of the residuals of a
#'   previous iteration and is used to construct the \eqn{[C | S; M | Q]}
#'   canonical form. Defaults to an empty (zero-column) block; for
#'   \eqn{r > 1}, \code{\link{clsp}} builds it internally. Must have as
#'   many rows as \code{M} (else a \code{clspError}).
#'
#' @param b Numeric vector or \code{NULL}. Right-hand side vector. Must have
#'   as many rows as \eqn{A}. Required. \code{b} and the blocks \code{C},
#'   \code{S}, \code{M} and \code{Q} must be finite; this and the number of
#'   rows are checked here, also if \code{canonize} is called directly (else
#'   a \code{clspError}).
#'
#' @param m,p Integer or \code{NULL}. Dimensions of
#'   \eqn{X \in \mathbb{R}^{m \times p}}, relevant for allocation problems
#'   ('ap'). In other problems, they only set the shape of \code{x}: their
#'   product (or \code{m} or \code{p} alone, a divisor) must match the
#'   number of columns of \code{C} and \code{M} (else a \code{clspError}).
#'
#' @param i,j Integer, default = \code{1}. Grouping sizes for row and column
#'   sum constraints in AP problems.
#'
#' @param zero_diagonal Logical, default = \code{FALSE}. If \code{TRUE}, adds
#'   soft model rows \eqn{x_{kk} = 0} for the diagonal of X in AP problems
#'   (exact zeros via equal bounds, lo = hi = 0). The rows are appended to M
#'   without merging: a known diagonal cell in M and its row
#'   \eqn{x_{kk} = 0} are both fitted in least squares.
#'
#' @section Attributes Set:
#' \describe{
#'   \item{\code{A}}{Numeric matrix. Canonical design matrix constructed from
#'     (C, S, M, Q).}
#'   \item{\code{A_base}}{Numeric matrix. The matrix A as constructed, reused
#'     by later solves (A without Q unless Q is supplied).}
#'   \item{\code{spec}}{List. Inputs of the fit specification (problem, C, S,
#'     M, m, p, i, j, zero_diagonal).}
#'   \item{\code{C_idx}}{Integer vector of length 2 indicating the size
#'     (rows, columns) of the C block.}
#'   \item{\code{S_idx}}{Integer vector of length 2 indicating the column
#'     range (first, last; 1-based, empty if last < first) of the S block.}
#'   \item{\code{b}}{Numeric matrix with one column. Conformable right-hand
#'     side vector.}
#' }
#'
#' @return An updated object of class \code{"clsp"}.
#'
#' @examples
#' ## the canonical form of an AP (TM) problem: 3 x 3 table, x >= 0
#' b     <- c(4, 5, 6,                                  # row sums
#'            3, 6, 6)                                  # column sums
#' model <- clsp(problem = "ap", b = b, m = 3, p = 3, bounds = c(0, NA))
#' cf    <- canonize(model, problem = "ap", b = b, m = 3, p = 3)
#' cf$A                                                 # row sums, then
#' cf$C_idx                                             # column sums
#' @export
canonize      <- function(object, problem="", C=NULL, S=NULL, M=NULL, Q=NULL,
                          b=NULL, m=NULL, p=NULL, i=1L, j=1L,
                          zero_diagonal=FALSE) UseMethod("canonize")
#' @export
canonize.clsp <- function(object, problem="", C=NULL, S=NULL, M=NULL, Q=NULL,
                          b=NULL, m=NULL, p=NULL, i=1L, j=1L,
                          zero_diagonal=FALSE) {
  # (spec) Inputs of the fit specification
  if (!(is.character(problem) && length(problem) == 1L && !is.na(problem)))
    stop(.error("problem must be a string."))          # also if called directly
  spec <- list(problem=problem, C=C, S=S, M=M, m=m, p=p, i=i, j=j,
               zero_diagonal=zero_diagonal)

  # (b) Ensure the right-hand side is defined and set `object$b`
  if (is.null(b)) stop(.error("Right-hand side vector b must be provided."))
  object$b <- .as.real(b, "b")

  if (!is.null(C)) C <- .as.double(C, "C")
  if (!is.null(S)) S <- .as.double(S, "S")
  if (!is.null(M)) M <- .as.double(M, "M")
  if (!is.null(Q)) Q <- .as.double(Q, "Q")
  # (A) Option 1. AP (TM) problems with an optional zero diagonal
  if (grepl("ap|tm", tolower(problem))) {
    if (is.null(m) || is.null(p))
      stop(.error("Both m and p must be specified."))
    m <- .whole(m, "m")
    p <- .whole(p, "p")
    i <- .whole(i, "i")
    j <- .whole(j, "j")
    if ((m %% i) != 0)
      stop(.error(sprintf("m = %d must be divisible by i = %d.", m, i)))
    if ((p %% j) != 0)
      stop(.error(sprintf("p = %d must be divisible by j = %d.", p, j)))
    # construct the C block using Kronecker product
    row_groups <- kronecker(kronecker(diag(1, nrow=m %/% i), matrix(1, 1, i)),
                            matrix(1, 1, p))
    col_groups <- kronecker(matrix(1, 1, m), kronecker(diag(1, nrow=p %/% j),
                                                       matrix(1, 1, j)))
    if (!is.null(C) && ncol(C) != ncol(row_groups))
      stop(.error(sprintf("C must have %d columns.", ncol(row_groups))))
    C <- if (!is.null(C)) rbind(row_groups, col_groups, C)                else
      rbind(row_groups, col_groups)
    # append an optional identity matrix to M, keep all rows (each one
    # is a least-squares row: a known cell and x_kk = 0 are both kept)
    if (isTRUE(zero_diagonal)) {
      M_flag <- is.null(M) || length(M) == 0
      # b holds the C and M rows only; the zeros are appended here
      n_rhs  <- nrow(C) + (if (M_flag) 0L else NROW(M))
      if (NROW(object$b) != n_rhs)
        stop(.error(sprintf(paste0("b must have %d rows (C and M; the %d ",
                                   "zero-diagonal rows are appended), got ",
                                   "%d."), n_rhs, min(m, p),
                            NROW(object$b))))
      M_diag <- matrix(0, nrow=min(m, p), ncol=m * p)
      for (k in seq_len(min(m, p))) M_diag[k, (k - 1) * p + k] <- 1
      M      <- if (M_flag) M_diag else rbind(M, M_diag)
      object$b <- rbind(
        object$b[seq_len(min(nrow(C), nrow(object$b))), , drop=FALSE],
        if (M_flag)
          matrix(0, min(m, p), 1)
        else
          rbind(object$b[setdiff(seq_len(nrow(object$b)), seq_len(nrow(C))),
                         , drop=FALSE],
                matrix(0, min(m, p), 1))
      )
    }
  }

  # (A) Option 2. CMLS and RP problems
  if (grepl("cmls|rp", tolower(problem)) && (is.null(C) || is.null(M)))
    stop(.error("Both C and M must be provided."))

  # (A) Option 3. General problems
  if (is.null(C) && is.null(M))
    stop(.error("At least one of C or M must be provided."))

  # (A) Convert missing blocks to conformable zero matrices
  n_col <- if (!is.null(C)) ncol(C) else ncol(M)
  C     <- if (!is.null(C)) C else matrix(0, nrow=0,       ncol=n_col)
  M     <- if (!is.null(M)) M else matrix(0, nrow=0,       ncol=n_col)
  S     <- if (!is.null(S)) S else matrix(0, nrow=nrow(C), ncol=0)
  Q     <- if (!is.null(Q)) Q else matrix(0, nrow=nrow(M), ncol=0)

  if (nrow(C) != nrow(S))
    stop(.error(sprintf("C and S must have the same number of rows: %d vs %d.",
                        nrow(C), nrow(S))))
  if (ncol(C) != ncol(M))
    stop(.error(sprintf(paste0("C and M must have the same number of ",
                               "columns: %d vs %d."), ncol(C), ncol(M))))
  if (nrow(M) != nrow(Q))                              # also Q without M
    stop(.error(sprintf("M and Q must have the same number of rows: %d vs %d.",
                        nrow(M), nrow(Q))))
  # (spec) m, p of other problems only shape x: m·p = number of columns
  if (!grepl("ap|tm", tolower(problem))) {
    # whole numbers >= 1, not TRUE, "2" or 2.5
    if (!is.null(m)) m <- .whole(m, "m")
    if (!is.null(p)) p <- .whole(p, "p")
    n_mp <- (if (is.null(m)) 1 else m) * (if (is.null(p)) 1 else p)
    if (n_col %% n_mp != 0 || (!is.null(m) && !is.null(p) && n_mp != n_col))
      stop(.error(sprintf(paste0("m = %s and p = %s do not match the %d ",
                                 "columns of C and M (x is m \u00d7 p)."),
                          if (is.null(m)) "NULL" else m,
                          if (is.null(p)) "NULL" else p, n_col)))
    # as integer (NULL kept)
    spec[c("m", "p")] <- list(m, p)
  }

  # (A) Pad C and Q with zeros and set `A`, `C_idx`, `S_idx`
  A            <- rbind(cbind(C, S, matrix(0, nrow=nrow(C), ncol=ncol(Q))),
                        cbind(M,    matrix(0, nrow=nrow(M), ncol=ncol(S)), Q))
  if (nrow(A) != length(object$b))                     # checked here, also
    stop(.error(sprintf(paste0("The matrix A and vector b must have the ",
                               "same number of rows: A has %d, but b has %d."),
                        nrow(A), length(object$b))))   # if called directly
  if (!(all(is.finite(A)) && all(is.finite(object$b))))
    stop(.error("C, S, M, Q and b must be finite (no NaN or inf)."))
  object$A     <- A
  object$C_idx <- c(nrow(C), ncol(C))
  object$S_idx <- c(ncol(C) + 1L, ncol(C) + ncol(S))

  # (A_base), (spec) Store the specification for later solves
  object$A_base <- object$A
  object$spec   <- spec

  object
}
#' Compute the structural correlogram of the CLSP constraint system.
#'
#' This method performs a row-deletion sensitivity analysis on the canonical
#' constraint matrix \eqn{[C | S]}, denoted as \eqn{C_{\text{canon}}}, and
#' evaluates the marginal effect of each constraint row on numerical
#' stability, angular alignment and estimator sensitivity.
#'
#' For each row \eqn{i} in \eqn{C_{\text{canon}}}, it computes:
#' \itemize{
#'   \item The Root Mean Square Alignment (\eqn{\mathrm{RMSA}_i}) with all
#'         other rows \eqn{j \ne i}.
#'   \item The change in condition numbers \eqn{\kappa(C)}, \eqn{\kappa(B)} and
#'         \eqn{\kappa(A)} when row \eqn{i} is deleted.
#'   \item The effect on estimation quality: changes in NRMSE and in the norms
#'         of \eqn{\hat{z}}, \eqn{z} and \eqn{x}.
#' }
#'
#' Additionally, it computes the total RMSA statistic across all rows,
#' summarizing the overall angular alignment of the constraint block.
#'
#' Each deletion is followed by a refit with the fitted settings (\code{final},
#' \code{alpha}, \code{r}, \code{rcond}, \code{Z}, \code{tolerance},
#' \code{iteration_limit}, \code{cond_tolerance}, \code{bounds},
#' \code{slack_sign}, \code{scale}) and the CVXR solver and its options of the
#' fit (\code{solver_args}, see \code{\link{clsp}}), i.e. \eqn{k} refits for
#' \eqn{k} constraint rows. Options that the solver of a refit rejects by
#' their name (R's "unused argument", e.g. an OSQP setting given at a fit that
#' called no solver and passed to CLARABEL) are dropped for the refits, and
#' \code{solver} is kept; other errors (e.g. for a value out of range) still
#' make the refits fail. Warnings raised by the individual refits are
#' suppressed; instead, refits whose Step 1 did not converge (neither
#' \code{"converged"} nor \code{"bvls fallback"}) or whose Step 2 fell back to
#' \code{zhat} are counted and reported by one summary warning with their
#' count and reasons. The row norms and the norms of \eqn{\hat{z}}, \eqn{z}
#' and \eqn{x} are computed without overflow or underflow (each vector scaled
#' by the power of 2 of its largest entry, exactly).
#'
#' @param object An object of class \code{"clsp"}.
#'
#' @param reset Logical, default = \code{FALSE}.
#'   If \code{TRUE}, forces recomputation of all diagnostic values (the
#'   values are recomputed for every fitted object, since R objects are not
#'   modified in place).
#'
#' @param threshold Numeric, default = \code{0}.
#'   If positive, limits the output to constraints with
#'   \eqn{\mathrm{RMSA}_i \ge \text{threshold}}. A single finite number
#'   (else a \code{clspError}).
#'
#' @return
#' A named list containing per-row diagnostic values:
#' \describe{
#'   \item{constraint}{Integer vector of constraint indices (1-based).}
#'   \item{rmsa_i}{Numeric vector of \eqn{\mathrm{RMSA}_i} values.}
#'   \item{rmsa_dkappaC}{Numeric vector of \eqn{\Delta\kappa(C)} after
#'   deleting row i.}
#'   \item{rmsa_dkappaB}{Numeric vector of \eqn{\Delta\kappa(B)} after
#'   deleting row i.}
#'   \item{rmsa_dkappaA}{Numeric vector of \eqn{\Delta\kappa(A)} after
#'   deleting row i.}
#'   \item{rmsa_dnrmse}{Numeric vector of \eqn{\Delta\mathrm{NRMSE}} after
#'   deleting row i.}
#'   \item{rmsa_dzhat}{Numeric vector of \eqn{\Delta\|\hat{z}\|_2} after
#'   deleting row i.}
#'   \item{rmsa_dz}{Numeric vector of \eqn{\Delta\|z\|_2} after
#'   deleting row i.}
#'   \item{rmsa_dx}{Numeric vector of \eqn{\Delta \|x\|_2} or
#'   \eqn{\Delta \|x\|_F} after deleting row i.}
#'   \item{rmsa}{Total RMSA (R-specific; stored in the object in Python).}
#'   \item{failures}{Number of failed refits (\code{rmsa_failures} in
#'   Python).}
#' }
#'
#' @examples
#' ## AP (TM) 3 x 3 with known totals and five noisy known cells, x >= 0
#' X     <- matrix(c(2, 1, 1,
#'                   0, 3, 2,
#'                   1, 2, 3), 3, byrow = TRUE)        # true table
#' cells <- c(1, 3, 5, 7, 9)                           # known cells (row-major)
#' b     <- c(rowSums(X), colSums(X),
#'            as.vector(t(X))[cells] + c(0.2, -0.1, 0.1, 0, -0.2))
#' model <- clsp(problem = "ap", m = 3, p = 3, M = diag(9)[cells, ], b = b,
#'               bounds = c(0, NA))
#' cr    <- corr(model)                                # one refit per C row
#' round(cr$rmsa_i, 4)
#' cr$rmsa
#'
#' # CMLS (RP) with three linear restrictions on beta, followed by diagnostics
#'
#' set.seed(42)
#'
#' # sample (dataset)
#' k        <- 40L                                      # number of observations
#' # constant, regressors ~ N(0, 1)
#' D        <- cbind(1, matrix(rnorm(2 * k), k))
#' b_true   <- c(1.0, 0.7, 0.3)
#' y        <- as.numeric(D %*% b_true) + 0.5 * rnorm(k)
#'
#' # model
#' C        <- rbind(c(0, 1, 1),                  # beta_2 + beta_3 = 1
#'                   c(1, 1, 0),                  # beta_1 + beta_2 = 1.7
#'                   c(1, 1, 1))                  # beta_1 + beta_2 + beta_3 = 2
#' b        <- c(1.0, 1.7, 2.0, y)
#' model    <- clsp(problem = "cmls", C = C, M = D, b = b, alpha = 1)
#'
#' # results
#' cat("beta hat:    ", round(as.numeric(model$x), 4), "\n")
#' cat("C %*% beta hat:", round(as.numeric(C %*% model$x), 4), "\n")
#' cat("x_lower:     ", round(as.numeric(model$x_lower), 4), "\n")
#' cat("x_upper:     ", round(as.numeric(model$x_upper), 4), "\n")
#'
#' cat("Correlogram:\n")
#' cr       <- corr(model)                                 # one refit per C row
#' for (kw in names(cr)) cat(sprintf("  %-13s", kw), round(cr[[kw]], 4), "\n")
#'
#' print(summary(model))
#'
#' for (cs in list(list("bootstrap, NRMSE         ", list()),
#'                 list("bootstrap, NRMSE_partial ", list(partial = TRUE)),
#'                 list("simulation, NRMSE_partial", list(partial = TRUE,
#'                                                        simulate = TRUE)))) {
#'   res    <- do.call(ttest, c(list(model, sample_size = 50, seed = 42),
#'                              cs[[2]]))
#'   cat(sprintf("%s: nrmse = %.4f, mean_null = %.4f, p_two_sided = %.4g\n",
#'               cs[[1]], res$nrmse, res$mean_null, res$p_two_sided))
#' }
#'
#' cat("rows with RMSA_i >= 0.7:", corr(model, threshold = 0.7)$constraint,
#'     "\n")
#' res      <- ttest(model, sample_size = 50, seed = 42, partial = TRUE,
#'                   simulate = TRUE, distribution = "laplace")
#' cat(sprintf(
#'   paste0("simulation (Laplace), NRMSE_partial: mean_null = %.4f, ",
#'          "p_two_sided = %.4g\n"),
#'   res$mean_null, res$p_two_sided))
#'
#' @export
corr      <- function(object, reset=FALSE, threshold=0) UseMethod("corr")
#' @export
corr.clsp <- function(object, reset=FALSE, threshold=0) {
  reset   <- .flag(reset, "reset")
  # NaN, "a" and lists selected no row silently
  if (!(is.numeric(threshold) && length(threshold) == 1L &&
        is.finite(threshold)))
    stop(.error("threshold must be a finite number."))
  # array(0.5, 1): no dim in >= rmsa_i
  threshold <- as.numeric(threshold)
  k       <- object$C_idx[1]
  p       <- object$C_idx[2]
  C_canon <- object$A[seq_len(k), , drop=FALSE]
  norms   <- .row.norms(C_canon)                       # range-safe
  cos2    <- function(i, j) (sum(C_canon[i, ] / norms[i] *
                                 C_canon[j, ] / norms[j]))^2
  # (RMSA) Total RMSA
  if (is.null(object$rmsa) || isTRUE(reset)) {
    object$rmsa <- if (k < 2L) NaN                                        else
                   sqrt(sum(unlist(lapply(seq_len(k - 1L), function(i)
                     vapply((i + 1L):k, function(j) cos2(i, j), numeric(1L))
                   ))) * 2 / k / (k - 1))
  }

  # (RMSA) Constraint-wise RMSA, changes in condition numbers and GoF
  if (length(object$rmsa_i) != k || isTRUE(reset)) {
    tmp                 <- object
    kw                  <- .solver.kw(object, object$alpha)
    object$rmsa_i       <- rep(NA_real_, k)
    object$rmsa_dkappaC <- rep(NA_real_, k)
    object$rmsa_dkappaB <- rep(NA_real_, k)
    object$rmsa_dkappaA <- rep(NA_real_, k)
    object$rmsa_dnrmse  <- rep(NA_real_, k)
    object$rmsa_dzhat   <- rep(NA_real_, k)
    object$rmsa_dz      <- rep(NA_real_, k)
    object$rmsa_dx      <- rep(NA_real_, k)
    failures            <- character(0)
    for (i in seq_len(k)) {
      tmp$A_base             <- object$A_base[-i, , drop=FALSE]
      tmp$b                  <- object$b[-i, ,      drop=FALSE]
      tmp$C_idx              <- c(k - 1L, p)
      fit                    <- suppressWarnings(.refit(tmp, kw,
                                                        .settings(object)))
      tmp                    <- fit$object
      kw                     <- fit$kw
      failures               <- c(failures, .refit.failure(tmp$status))
      object$rmsa_i[i]       <- if (k < 2L) NaN                           else
                                sqrt(sum(vapply(setdiff(seq_len(k), i),
                                                function(j) cos2(i, j),
                                                numeric(1L))) / (k - 1))
      object$rmsa_dkappaC[i] <- tmp$kappaC       - object$kappaC
      object$rmsa_dkappaB[i] <- tmp$kappaB       - object$kappaB
      object$rmsa_dkappaA[i] <- tmp$kappaA       - object$kappaA
      object$rmsa_dnrmse[i]  <- tmp$nrmse        - object$nrmse
      # (range-safe norms; of x, the Frobenius norm)
      object$rmsa_dzhat[i]   <- .norm2(tmp$zhat) - .norm2(object$zhat)
      object$rmsa_dz[i]      <- .norm2(tmp$z)    - .norm2(object$z)
      object$rmsa_dx[i]      <- .norm2(tmp$x)    - .norm2(object$x)
    }
    object$rmsa_failures <- length(failures)
    if (length(failures) > 0L)
      warning(sprintf("corr(): %d of %d refits failed (%s)", length(failures),
                      k, paste(sort(unique(failures), method="radix"),
                               collapse="; ")), call.=FALSE)
  }

  # Return the correlogram
  indices <- which(object$rmsa_i >= threshold)
  list(
    constraint   = indices,                            # 1-based indexing
    rmsa_i       = object$rmsa_i[indices],
    rmsa_dkappaC = object$rmsa_dkappaC[indices],
    rmsa_dkappaB = object$rmsa_dkappaB[indices],
    rmsa_dkappaA = object$rmsa_dkappaA[indices],
    rmsa_dnrmse  = object$rmsa_dnrmse[indices],
    rmsa_dzhat   = object$rmsa_dzhat[indices],
    rmsa_dz      = object$rmsa_dz[indices],
    rmsa_dx      = object$rmsa_dx[indices],
    rmsa         = object$rmsa,
    failures     = object$rmsa_failures
  )
}
#' Perform bootstrap or Monte Carlo t-tests on the NRMSE statistic from
#' the CLSP estimator
#'
#' This function either (a) resamples residuals via a nonparametric bootstrap
#' to generate an empirical NRMSE sample, or (b) produces synthetic right-hand
#' side vectors \code{b} from a user-defined or default distribution and
#' re-estimates the model. It then runs a one-sample t-test of whether the
#' mean of the resampled or simulated NRMSE values equals the observed NRMSE.
#'
#' The bootstrap resamples the fitted residuals with replacement; their
#' expected sum of squares equals the observed one, so the null mean is close
#' to the observed NRMSE by construction, and the test is a check of the
#' resampling variability rather than a goodness-of-fit test. The simulation
#' (\code{simulate = TRUE}) replaces \code{b} (or only \eqn{b_M}, with
#' \code{partial = TRUE}) by draws from the given distribution and
#' re-estimates the model with the fitted settings; it tests whether the
#' observed NRMSE equals the mean NRMSE obtained when the right-hand side is
#' pure noise. The test compares the observed value with the mean of the
#' simulated values, not with their spread; its p-values are descriptive (the
#' denominator is the Monte Carlo standard error).
#'
#' @param object An object of class \code{"clsp"}.
#'
#' @param reset Logical, default = \code{FALSE}.
#'   If \code{TRUE}, forces recomputation of the NRMSE null distribution (it
#'   is recomputed for every call, since R objects are not modified in
#'   place).
#'
#' @param sample_size Integer, default = \code{50}.
#'   Size of the Monte Carlo simulated sample under H0 (a whole number
#'   \eqn{\ge 2}).
#'
#' @param seed Integer or \code{NULL}, default = \code{NULL}.
#'   Optional random seed to override the stored one (\code{123456789});
#'   the seed is set with \code{set.seed()} before sampling, and the state
#'   of the random number generator of the session is restored afterwards.
#'
#' @param distribution Function, character or \code{NULL},
#'   default = \code{NULL}.
#'   Distribution for generating synthetic \code{b} vectors: a function
#'   accepting one integer argument \code{n} (e.g. \code{rnorm}), or one of
#'   \code{"normal"}, \code{"uniform"} (on \eqn{(-1, 1)}) and
#'   \code{"laplace"} (scale 1). Defaults to standard normal. Used only if
#'   \code{simulate} is \code{TRUE}.
#'
#' @param partial Logical, default = \code{FALSE}.
#'   If \code{TRUE}, runs the t-test on the partial NRMSE: during simulation,
#'   the C-block entries are preserved and the M-block entries are simulated;
#'   the bootstrap resamples the model-row residual
#'   \eqn{e_M = b_M - M x}. Without M rows, a warning is issued and the full
#'   NRMSE is used.
#'
#' @param simulate Logical, default = \code{FALSE}.
#'   If \code{TRUE}, performs a parametric Monte Carlo simulation by generating
#'   synthetic right-hand side vectors \code{b} (\code{sample_size} refits,
#'   with the fitted settings, \code{cond_tolerance} included, and the CVXR
#'   solver and its options of the fit, as in \code{\link{corr}}).
#'   Failed refits (Step 1 not converged, Step 2 fallback) are counted and
#'   reported by one summary warning. If \code{FALSE} (default), executes a
#'   nonparametric bootstrap procedure on residuals without re-estimation.
#'
#' @return
#' A named list containing test results and null distribution statistics:
#' \describe{
#'   \item{p_one_left}{Left-tail t-test p-value \eqn{P(T \le t)},
#'     \eqn{T \sim t(n - 1)}{T ~ t(n - 1)}, \eqn{n} = \code{sample_size},
#'     small if nrmse \eqn{<} null mean.}
#'   \item{p_one_right}{Right-tail t-test p-value \eqn{P(T \ge t)}, small
#'     if nrmse \eqn{>} null mean (computed from the upper tail, not as
#'     1 - \code{p_one_left}, which is 0 for a large t).}
#'   \item{p_two_sided}{Two-sided t-test p-value \eqn{2 P(T \ge |t|)}.}
#'   \item{nrmse}{Observed value}
#'   \item{mean_null}{Mean of null distribution}
#'   \item{std_null}{Standard deviation of null distribution}
#'   \item{failures}{Number of failed refits (\code{simulate = TRUE})}
#' }
#' The p-values are \code{NaN}, with a warning, if an NRMSE is not finite
#' (sd(b) = 0) or the null sample has zero variance. A \code{clspError} is
#' signaled for an invalid \code{sample_size} or \code{distribution}.
#'
#' @examples
#' ## AP (TM) 3 x 3 with known totals and five noisy known cells, x >= 0
#' X     <- matrix(c(2, 1, 1,
#'                   0, 3, 2,
#'                   1, 2, 3), 3, byrow = TRUE)        # true table
#' cells <- c(1, 3, 5, 7, 9)                           # known cells (row-major)
#' b     <- c(rowSums(X), colSums(X),
#'            as.vector(t(X))[cells] + c(0.2, -0.1, 0.1, 0, -0.2))
#' model <- clsp(problem = "ap", m = 3, p = 3, M = diag(9)[cells, ], b = b,
#'               bounds = c(0, NA))
#' tt    <- ttest(model, sample_size = 20, seed = 1)   # bootstrap
#' round(unlist(tt[c("nrmse", "mean_null", "p_two_sided")]), 4)
#' @export
ttest      <- function(object, reset=FALSE, sample_size=50L,
                       seed=NULL, distribution=NULL,
                       partial=FALSE, simulate=FALSE) UseMethod("ttest")
#' @export
ttest.clsp <- function(object, reset=FALSE, sample_size=50L,
                       seed=NULL, distribution=NULL,
                       partial=FALSE, simulate=FALSE) {
  # Set the seed, RNG configuration and distribution
  if (!(is.numeric(sample_size) && length(sample_size) == 1L &&
        is.finite(sample_size)  && sample_size == round(sample_size) &&
        sample_size >= 2 && sample_size <= .Machine$integer.max))
    stop(.error(sprintf("sample_size must be an integer \u2265 2, got %s.",
                        paste(deparse(sample_size), collapse=""))))
  sample_size <- as.integer(sample_size)
  reset       <- .flag(reset, "reset")
  partial     <- .flag(partial, "partial")
  simulate    <- .flag(simulate, "simulate")
  if (!is.null(seed)) object$seed <- .check.seed(seed)
  if (is.null(distribution)) distribution <- "normal"
  dist_fn <- if (is.function(distribution)) distribution                  else
             if (is.character(distribution) && length(distribution) == 1L)
               switch(tolower(distribution),
                      normal =function(n) stats::rnorm(n),
                      uniform=function(n) stats::runif(n, -1, 1),
                      laplace=function(n) stats::rexp(n) - stats::rexp(n),
                      NULL)                                               else
             NULL
  if (is.null(dist_fn))
    stop(.error(sprintf("Unsupported distribution: %s.",
                        if (is.character(distribution))
                          paste(distribution, collapse=", ")              else
                          class(distribution)[1L])))
  k <- object$C_idx[1]
  n <- object$C_idx[2]
  if (isTRUE(partial) && nrow(object$A) == k) {
    warning("No M-block present in A; falling back to full NRMSE t-test.",
            call.=FALSE)
    partial <- FALSE
  }
  .local.seed(object$seed)

  # (t-test) Bootstrap-resampled or simulated NRMSE distribution under H0
  rows               <- setdiff(seq_len(nrow(object$b)), seq_len(k))
  object$nrmse_ttest <- rep(NA_real_, sample_size)
  failures           <- character(0)
  # (re)generate a nonparametric bootstrap sample
  if (!isTRUE(simulate)) {
    residuals <- if (!isTRUE(partial))
                   as.numeric(object$A %*% object$z - object$b)           else
                   # e_M = b_M - Mx
                   as.numeric(object$b[rows, , drop=FALSE] -
                              object$A[rows, seq_len(n), drop=FALSE] %*%
                              object$z[seq_len(n), , drop=FALSE])
    b         <- if (!isTRUE(partial)) object$b                           else
                   object$b[rows, , drop=FALSE]
    for (i in seq_len(sample_size)) {
      bootstrap             <- residuals[sample.int(length(residuals),
                                                    length(residuals),
                                                    replace=TRUE)]
      object$nrmse_ttest[i] <- .nrmse(bootstrap, b)
    }
  # (re)generate a parametric Monte Carlo sample
  } else {
    tmp <- object
    kw  <- .solver.kw(object, object$alpha)
    for (i in seq_len(sample_size)) {
      tmp$b                 <- if (!isTRUE(partial))
                                 matrix(dist_fn(nrow(object$b)), ncol=1L) else
                                 # simulate b_M
                                 rbind(object$b[seq_len(k), , drop=FALSE],
                                       matrix(dist_fn(length(rows)),
                                              ncol=1L))
      fit                   <- suppressWarnings(.refit(tmp, kw,
                                                       .settings(object)))
      tmp                   <- fit$object
      kw                    <- fit$kw
      object$nrmse_ttest[i] <- if (!isTRUE(partial)) tmp$nrmse            else
                                 tmp$nrmse_partial
      failures              <- c(failures, .refit.failure(tmp$status))
    }
  }
  object$nrmse_ttest_failures <- length(failures)
  if (length(failures) > 0L)
    warning(sprintf("ttest(): %d of %d refits failed (%s)", length(failures),
                    sample_size, paste(sort(unique(failures), method="radix"),
                                       collapse="; ")), call.=FALSE)

  # Return the t-test (NaN p-values if undefined)
  nrmse      <- if (!isTRUE(partial)) object$nrmse else object$nrmse_partial
  nrmse_null <- as.numeric(object$nrmse_ttest)
  finite     <- all(is.finite(nrmse_null))
  mean_null  <- if (finite) mean(nrmse_null)       else NaN
  std_null   <- if (finite) stats::sd(nrmse_null)  else NaN
  if (!(finite && is.finite(nrmse))) {
    warning(paste0("The NRMSE is not finite (sd(b) = 0); p-values are ",
                   "undefined (nan)."), call.=FALSE)
    p_left   <- p_right <- p_two <- NaN
  } else if (std_null > 0) {
    t_stat   <- (nrmse - mean_null) / (std_null / sqrt(sample_size))
    p_left   <- stats::pt(t_stat, df=sample_size - 1)
    # P(T >= t), not 1 - p_left (0 for a large t)
    p_right  <- stats::pt(t_stat, df=sample_size - 1, lower.tail=FALSE)
    p_two    <- 2 * stats::pt(-abs(t_stat), df=sample_size - 1)
  } else {
    warning(paste0("The null NRMSE sample has zero variance; p-values are ",
                   "undefined (nan)."), call.=FALSE)
    p_left   <- p_right <- p_two <- NaN
  }
  list(
    p_one_left  = p_left,
    p_one_right = p_right,
    p_two_sided = p_two,
    nrmse       = nrmse,
    mean_null   = mean_null,
    std_null    = std_null,
    failures    = object$nrmse_ttest_failures
  )
}
#' Select alpha for Step 2 by K-fold cross-validation over the M rows
#'
#' The M rows are split at random into \code{folds} folds; the C rows are never
#' held out. For each fold and each candidate \eqn{\alpha}, the model is
#' refitted without the held-out rows with the fitted settings (\code{final},
#' \code{r}, \code{rcond}, \code{Z}, \code{tolerance}, \code{iteration_limit},
#' \code{cond_tolerance}, \code{bounds}, \code{slack_sign}, \code{scale}) and
#' the CVXR solver and its options of the fit (\code{solver_args}; options
#' given without \code{solver} only at an \eqn{\alpha} with the default solver
#' of the fit, OSQP for \eqn{\alpha = 1} and CLARABEL for \eqn{\alpha < 1},
#' since the settings of one solver are rejected by another; options that the
#' solver rejects by their name are dropped, as in \code{\link{corr}}),
#' \eqn{b_M} of the held-out rows is predicted by \eqn{M x} and the root mean
#' squared prediction error (RMSE) is recorded. Every fold fit is checked: it is
#' valid only if its Step 1 is \code{"converged"} or \code{"bvls fallback"} and
#' its Step 2 is not a fallback to \code{zhat}. A failed fold fit is retried
#' once with CLARABEL (the reason of the failure in \code{fits}); an
#' \eqn{\alpha} with a failed fold is invalid (\code{NaN} scores, excluded from
#' the selection, a warning).
#'
#' The result is not informative (\code{best = 1}, a warning, no refit) if
#' there are no M rows, fewer M rows than folds, \code{final} is
#' \code{FALSE}, no bounds or slack signs are active and \code{Z} is
#' diagonal (Step 2 then returns \code{zhat} for every \eqn{\alpha}), all
#' \eqn{\alpha} give the same mean RMSE (relative difference
#' \eqn{\le} \code{tolerance}) or fewer than two \eqn{\alpha} are valid
#' (\code{best = NaN} if no \eqn{\alpha} or \eqn{\alpha = 1} is invalid).
#' The largest valid candidate (\eqn{\alpha = 1} if it is valid) is selected
#' if its mean RMSE lies within that relative difference of the smallest one;
#' otherwise the \eqn{\alpha} with the smallest mean RMSE is, so that between
#' other candidates equal up to rounding the choice can depend on rounding.
#'
#' The scores assume that holding out random M rows is appropriate:
#' time-dependent data need a suitable split design (not provided), and
#' constraint rows derived from the observed \eqn{b_M} leak the held-out
#' outcomes into the fit.
#'
#' @param object An object of class \code{"clsp"}.
#'
#' @param alphas Numeric vector, default = \code{c(0, 0.25, 0.5, 0.75, 1)}.
#'   Candidate values of \eqn{\alpha} in \eqn{[0, 1]}, a flat sequence (a
#'   numeric vector or a list of single numbers); matrices, lists of
#'   vectors and logical values signal a \code{clspError} (as in pyclsp).
#'   The candidates between 0 and 1 are comparable only for the units of
#'   the fitted data (their effect depends on the units of
#'   \eqn{\mathbf{x}}).
#'
#' @param folds Integer, default = \code{5}. Number of folds (a whole number
#'   \eqn{\ge 2}).
#'
#' @param seed Integer or \code{NULL}, default = \code{NULL}. Optional random
#'   seed to override the stored one (as in \code{\link{ttest}}).
#'
#' @param refit Logical, default = \code{FALSE}. If \code{TRUE} and the
#'   result is informative, the model is refitted with the best
#'   \eqn{\alpha} and the fitted settings (\code{cond_tolerance} and the CVXR
#'   solver and its options included; at an \eqn{\alpha} with another
#'   default solver, the options only if \code{solver} was given) and
#'   returned as \code{model}.
#'
#' @param ... Not used.
#'
#' @return
#' A named list with the cross-validation results:
#' \describe{
#'   \item{alpha}{Candidate values of \eqn{\alpha}.}
#'   \item{cv_rmse_mean}{Mean RMSE over the folds for each \eqn{\alpha}
#'     (\code{NaN} if no refit was made or \eqn{\alpha} is invalid).}
#'   \item{cv_rmse_sd}{Standard deviation of the RMSE for each \eqn{\alpha}.}
#'   \item{best}{\eqn{\alpha} with the smallest mean RMSE (1 if the result
#'     is not informative; \code{NaN} if no \eqn{\alpha} or \eqn{\alpha = 1}
#'     is invalid).}
#'   \item{informative}{Whether \eqn{\alpha} changes the predictions.}
#'   \item{reason}{Reason of the result.}
#'   \item{valid}{Whether all folds of each \eqn{\alpha} are valid.}
#'   \item{failures}{Failed fold fits, a list of
#'     \code{list(alpha, fold, reason)} (folds are 1-based).}
#'   \item{fits}{Fold fits, a list of
#'     \code{list(alpha, fold, solver, retry, valid)} (\code{retry}: the
#'     reasons of the Step 2 retries, or the reason of the fold fit's retry
#'     with CLARABEL, or \code{NULL}).}
#'   \item{model}{The model refitted with the best \eqn{\alpha} if
#'     \code{refit} is \code{TRUE} and the result is informative, otherwise
#'     the unchanged model; its element \code{cv_alpha_result} holds the
#'     other elements of this list (R-specific: R objects are not modified
#'     in place).}
#' }
#' A \code{clspError} is signaled for a model that is not fitted, invalid
#' \code{alphas} or invalid \code{folds}.
#'
#' @examples
#' ## AP (TM) 3 x 3 with known totals and five noisy known cells, x >= 0
#' X     <- matrix(c(2, 1, 1,
#'                   0, 3, 2,
#'                   1, 2, 3), 3, byrow = TRUE)        # true table
#' cells <- c(1, 3, 5, 7, 9)                           # known cells (row-major)
#' b     <- c(rowSums(X), colSums(X),
#'            as.vector(t(X))[cells] + c(0.2, -0.1, 0.1, 0, -0.2))
#' model <- clsp(problem = "ap", m = 3, p = 3, M = diag(9)[cells, ], b = b,
#'               bounds = c(0, NA))
#' res   <- cv_alpha(model, folds = 5, seed = 1)       # 5 folds of 1 row
#' round(res$cv_rmse_mean, 4)
#' res$informative                                     # here, all alpha give
#' res$reason                                          # the same predictions
#'
#' \donttest{
#'   # AP (TM) 4 x 4 with known totals and 8 noisy known cells, alpha chosen by
#'   # cross-validation
#'
#'   set.seed(7)
#'
#'   # data: true X with empty cells, its row and column sums and 8 known cells
#'   m        <- 4; p <- 4                                     # dimensions of X
#'   X_true   <- matrix(runif(m * p, 0, 3), m, byrow = TRUE)
#'   X_true[matrix(runif(m * p), m) < 0.3] <- 0                 # empty cells
#'   cells    <- sample.int(m * p, 8L)                          # known cells
#'   M        <- diag(m * p)[cells, ]                           # selection rows
#'   draw_b   <- function() c(rowSums(X_true),                  # row sums
#'                            colSums(X_true),                  # column sums
#'                            as.numeric(t(X_true))[cells] +    # noisy cells
#'                              0.3 * rnorm(8))
#'
#'   # not informative: without bounds, Step 2 returns zhat for every alpha (no
#'   # refits)
#'   model    <- clsp(problem = "ap", m = m, p = p, M = M, b = draw_b())
#'   # "not informative"
#'   res      <- suppressWarnings(cv_alpha(model, folds = 4, seed = 7))
#'   cat("unbounded:", res$informative, "-", res$reason, "\n")
#'
#'   # x >= 0: a small Monte Carlo study, alpha chosen by 4-fold CV in each
#'   # replication
#'   selected <- numeric(0); informative <- 0; err_cv <- err_1 <- numeric(0)
#'   for (rep in 1:20) {
#'     model  <- clsp(problem = "ap", m = m, p = p, M = M, b = draw_b(),
#'                    bounds = c(0, NA))                   # alpha = 1 (default)
#'     x_1    <- model$x
#'     # refit with best alpha
#'     res    <- suppressWarnings(cv_alpha(model, folds = 4, seed = rep,
#'                                         refit = TRUE))
#'     if (res$informative && informative == 0) {          # first informative
#'       cat(sprintf("x >= 0, replication %d: %s\n", rep, res$reason))
#'       cat("  alpha:       ", res$alpha, "\n")
#'       cat("  cv_rmse_mean:", round(res$cv_rmse_mean, 4), "\n")
#'       cat("  best:        ", res$best, "\n")
#'     }
#'     informative <- informative + res$informative
#'     selected    <- c(selected, res$model$alpha)
#'     err_cv      <- c(err_cv, sqrt(mean((res$model$x - X_true)^2)))
#'     err_1       <- c(err_1,  sqrt(mean((x_1         - X_true)^2)))
#'   }
#'   cat("informative replications:", informative, "of 20\n")
#'   cat("selected alpha:\n"); print(table(selected))
#'   cat(sprintf("RMSE of X hat: alpha by CV = %.4f, alpha = 1 = %.4f\n",
#'               mean(err_cv), mean(err_1)))
#' }
#'
#' @export
cv_alpha      <- function(object, alphas=c(0, 0.25, 0.5, 0.75, 1), folds=5L,
                          seed=NULL, refit=FALSE, ...) UseMethod("cv_alpha")
#' @export
cv_alpha.clsp <- function(object, alphas=c(0, 0.25, 0.5, 0.75, 1), folds=5L,
                          seed=NULL, refit=FALSE, ...) {
  # Set the seed, RNG configuration and candidates
  if (is.null(object$A_base) || is.null(object$z))
    stop(.error("cv_alpha() requires a fitted model."))
  a_all   <- if (is.list(alphas)) unlist(alphas) else alphas
  # flat: no matrix, no list of vectors or of logicals
  a_flat  <- length(dim(alphas)) <= 1L &&
             (!is.list(alphas) || all(vapply(alphas,
               function(a) is.numeric(a) && length(a) == 1L,
               logical(1L))))
  if (!(is.numeric(a_all) && length(a_all) > 0L && a_flat &&
        all(is.finite(a_all)) && all(a_all >= 0 & a_all <= 1)))
    stop(.error(sprintf(paste0("alphas must be a sequence of values in ",
                               "[0, 1], got %s."),
                        paste(deparse(alphas), collapse=""))))
  if (!(is.numeric(folds) && length(folds) == 1L && is.finite(folds) &&
        folds == round(folds) && folds >= 2 &&
        folds <= .Machine$integer.max))                # as.integer() gives NA
    stop(.error(sprintf("folds must be an integer \u2265 2, got %s.",
                        paste(deparse(folds), collapse=""))))
  folds   <- as.integer(folds)
  refit   <- .flag(refit, "refit")
  if (!is.null(seed)) object$seed <- .check.seed(seed)
  .local.seed(object$seed)
  alphas  <- as.numeric(a_all)
  k       <- object$C_idx[1]
  n       <- object$C_idx[2]
  l       <- nrow(object$A_base) - k                   # number of M rows
  bounded <- (any(is.finite(object$x_lb)) || any(is.finite(object$x_ub)) ||
              (isTRUE(object$slack_sign) && object$S_idx[2] >= object$S_idx[1]))
  Z_diag  <- .allclose(object$Z, diag(diag(object$Z), nrow=nrow(object$Z)),
                       atol=object$tolerance)
  reason  <- if (l == 0L)                                   "no M rows"   else
             if (l < folds) sprintf("fewer M rows (%d) than folds (%d)",
                                    l, folds)                             else
             if (!isTRUE(object$final))
               "final is False, \u03b1 is not used"                       else
             if (!bounded && Z_diag)
               paste0("no bounds or slack signs and a diagonal Z, Step 2 ",
                      "returns zhat for every \u03b1")                    else
             NULL

  # (cv_alpha_result) RMSE of the held-out M rows for each fold and alpha
  # folds <= l if refitted
  rmse    <- matrix(NaN, nrow=length(alphas),
                    ncol=min(folds, max(l, 1L)))
  valid   <- rep(TRUE, length(alphas))
  fails   <- list()
  fits    <- list()                                    # solver log
  if (is.null(reason)) {
    tmp   <- object
    # options per alpha (dropped once, not in every fold, if rejected)
    kws   <- lapply(alphas, function(alpha) .solver.kw(object, alpha))
    perm  <- sample.int(l)                             # random folds
    sizes <- l %/% folds + (seq_len(folds) <= l %% folds)
    ends  <- cumsum(sizes)
    for (f in seq_len(folds)) {
      h          <- k + perm[(ends[f] - sizes[f] + 1L):ends[f]]
      tmp$A_base <- object$A_base[-h, , drop=FALSE]
      tmp$b      <- object$b[-h, ,      drop=FALSE]
      for (a in seq_along(alphas)) {
        retry <- NULL                                  # CLARABEL retry
        for (n_kw in 1:2) {
          kw    <- if (n_kw == 1L) kws[[a]] else list(solver="CLARABEL")
          fit   <- suppressWarnings(.refit(tmp, kw,
                                           .settings(object, alphas[a])))
          tmp   <- fit$object
          if (n_kw == 1L) kws[a] <- list(fit$kw)
          error <- .refit.failure(tmp$status)
          if (is.null(error)) break
          if (is.null(retry)) retry <- paste0(tmp$status$solver, ": ", error)
        }
        fits[[length(fits) + 1L]] <- list(alpha=alphas[a], fold=f,
                                          solver=tmp$status$solver,
                                          retry=if (!is.null(retry)) retry else
                                                tmp$status$retry,
                                          valid=is.null(error))
        if (!is.null(error)) {                         # invalid alpha
          valid[a] <- FALSE
          fails[[length(fails) + 1L]] <- list(alpha=alphas[a], fold=f,
                                              reason=error)
          next
        }
        e          <- (object$b[h, 1L] -               # e = b_M - M·x
                       object$A_base[h, seq_len(n), drop=FALSE] %*%
                       tmp$z[seq_len(n), 1L])
        rmse[a, f] <- .rms(e)                          # range-safe
      }
    }
  }
  rmse[!valid, ] <- NaN                                # no partial scores
  mean_r  <- rowMeans(rmse)
  i_one   <- which.max(ifelse(valid, alphas, -Inf))
  if (length(fails) > 0L)
    warning(sprintf(paste0("cv_alpha(): \u03b1 = [%s] invalid, %d failed ",
                           "fold fits (%s)"),
                    paste(.pyfloat(alphas[!valid]), collapse=", "),
                    length(fails),
                    paste(sort(unique(vapply(fails, function(v) v$reason,
                                             character(1L))), method="radix"),
                          collapse="; ")), call.=FALSE)
  if (is.null(reason) && sum(valid) < 2L)
    reason <- if (!any(valid)) "no valid \u03b1" else "one valid \u03b1"
  # scale of b_M: ties also if RMSE = 0
  s_b     <- .rms(object$b[k + seq_len(l)])
  tie     <- function(v) object$tolerance * max(abs(v), s_b)
  if (is.null(reason) &&
      (max(abs(mean_r - mean_r[i_one]), na.rm=TRUE) <= tie(mean_r[i_one])))
    reason <- "all \u03b1 give the same predictions"
  best    <- if (!is.null(reason) &&
                 (!any(valid) || 1 %in% vapply(fails, function(v) v$alpha,
                                               numeric(1L))))  NaN        else
             if (!is.null(reason))                             1          else
             if (mean_r[i_one] <= min(mean_r, na.rm=TRUE) +
                                  tie(min(mean_r, na.rm=TRUE)))
               alphas[i_one]                                              else
             alphas[which.min(mean_r)]
  if (!is.null(reason))
    warning(sprintf("cv_alpha() is not informative (%s); best = %s", reason,
                    .pyfloat(best)), call.=FALSE)

  # Refit with the best alpha and return the result
  if (isTRUE(refit) && is.null(reason))                # fitted settings
    object <- .refit(object, kws[[match(best, alphas)]],
                     list(final=object$final, alpha=best, r=object$r_max,
                          cond_tolerance=object$cond_tolerance))$object
  result  <- list(
    alpha        = alphas,
    cv_rmse_mean = as.numeric(mean_r),
    cv_rmse_sd   = (function(v) ifelse(is.na(v), NaN, v))(
                     apply(rmse, 1L, stats::sd)),
    best         = as.numeric(best),
    informative  = is.null(reason),
    reason       = if (is.null(reason)) "smallest mean RMSE" else reason,
    valid        = valid,
    failures     = fails,
    fits         = fits
  )
  object$cv_alpha_result <- result
  c(result, list(model=object))
}
#' @export
print.clsp <- function(x, ...) {
  if (is.null(x$z)) {
    cat("<CLSP: z=NULL, x=NULL, y=NULL>\n")
    return(invisible(x))
  }
  cat("<CLSP>\nx:\n")
  print(x$x, ...)
  cat("y:\n")
  print(as.numeric(x$y), ...)
  if (!is.null(x$status))
    cat(sprintf("status: step1 = %s, final = %s, solver = %s\n",
                x$status$step1, x$status$final,
                if (is.null(x$status$solver)) "NULL" else x$status$solver))
  invisible(x)
}
#' @export
summary.clsp <- function(object, ...) {
  # Declare "out" (the stored settings and statistics, without matrices)
  keys <- c("rcond", "tolerance", "iteration_limit", "slack_sign", "scale",
            "r", "r_max", "rank", "final", "alpha", "rho", "residual",
            "status", "kappaC", "kappaB", "kappaA", "rmsa", "rmsa_i",
            "rmsa_dkappaC", "rmsa_dkappaB", "rmsa_dkappaA", "rmsa_dnrmse",
            "rmsa_dzhat", "rmsa_dz", "rmsa_dx", "rmsa_failures",
            "r2_partial", "nrmse", "nrmse_partial", "z_lower", "z_upper",
            "x_lower", "x_upper", "y_lower", "y_upper", "seed")
  out  <- object[keys]
  names(out) <- keys
  if (!is.null(object$zhat)) {
    Z    <- object$Z
    out  <- c(list(inverse=if (!is.null(Z) &&
                               !.allclose(Z, diag(1, nrow=nrow(Z)),
                                          atol=object$tolerance,
                                          rtol=object$tolerance))
                             "Bott-Duffin" else "Moore-Penrose"), out)
    out$x_bounds <- if (is.null(object$bounds)) "none"                    else
                    if (all(object$x_lb == object$x_lb[1]) &&
                        all(object$x_ub == object$x_ub[1]))
                      sprintf("[%s, %s]", .g(object$x_lb[1]),
                              .g(object$x_ub[1]))                         else
                      sprintf("lb\u2208[%s, %s], ub\u2208[%s, %s]",
                              .g(min(object$x_lb)), .g(max(object$x_lb)),
                              .g(min(object$x_ub)), .g(max(object$x_ub)))
    out$n_fixed  <- if (!is.null(object$fixed)) sum(object$fixed) else 0L
  }
  if (!is.null(object$rmsa))
    for (key in c("rmsa_i", "rmsa_dkappaC", "rmsa_dkappaB", "rmsa_dkappaA",
                  "rmsa_dnrmse", "rmsa_dzhat", "rmsa_dz", "rmsa_dx"))
      out[[key]] <- .summary(out[[key]])
  if (!is.null(object$z))
    for (key in c("z_lower", "z_upper", "x_lower", "x_upper", "y_lower",
                  "y_upper"))
      out[[key]] <- .summary(out[[key]])

  # Return "out"
  class(out) <- "summary.clsp"
  out
}
#' @export
print.summary.clsp <- function(x, ...) {
  if (!is.null(x$call)) {
    cat("Call:\n")
    print(x$call)
    cat("\n")
  }
  cat("Estimator Configuration:\n")
  .print(x, "inverse",    label="Generalized inverse")
  .print(x, "r",          label="Iterations (r)")
  .print(x, "tolerance",  label="Tolerance")
  .print(x, "final",      label="Final correction")
  .print(x, "alpha",      label="Regularization (\u03b1)")
  if (!is.null(x$status$retry))
    .print(x$status, "retry", label="Step 2 retry")
  .print(x, "x_bounds",   label="Bounds (x)")
  .print(x, "slack_sign", label="Slack sign (S \u2265 0)")
  .print(x, "scale",      label="Column scaling")
  .print(x, "n_fixed",    label="Fixed variables")
  cat("\nNumerical Stability:\n")
  .print(x, c("kappaC", "kappaB", "kappaA", "rank"))
  if (!is.null(x$rmsa)) {
    .print(x, "rmsa")
    .print(x, c("i", "dkappaC", "dkappaB", "dkappaA",
                "dnrmse", "dzhat", "dz", "dx"), "rmsa_")
  }
  cat("\nGoodness of Fit:\n")
  .print(x, c("r2_partial", "nrmse", "nrmse_partial"))
  .print(x, c("z_lower", "z_upper", "x_lower", "x_upper", "y_lower", "y_upper"))
  invisible(x)
}
################################################################################
# Ancillary functions
################################################################################
.local.seed <- function(seed, envir=parent.frame()) {
  # set.seed(seed) until `envir` exits, then restore the session's RNG state
  old <- if (exists(".Random.seed", envir=globalenv(), inherits=FALSE))
           get(".Random.seed", envir=globalenv(), inherits=FALSE)    else NULL
  do.call(on.exit, list(substitute(
    if (is.null(old)) {
      if (exists(".Random.seed", envir=globalenv(), inherits=FALSE))
        rm(".Random.seed", envir=globalenv())
    } else assign(".Random.seed", old, envir=globalenv()), list(old=old)),
    add=TRUE), envir=envir)
  set.seed(seed)
}
.keep.rng <- function(expr) {
  # evaluate `expr` (a CVXR solve, which advances .Random.seed), then
  # restore the session's RNG state
  old <- if (exists(".Random.seed", envir=globalenv(), inherits=FALSE))
           get(".Random.seed", envir=globalenv(), inherits=FALSE)    else NULL
  on.exit(if (is.null(old)) {
            if (exists(".Random.seed", envir=globalenv(), inherits=FALSE))
              rm(".Random.seed", envir=globalenv())
          } else assign(".Random.seed", old, envir=globalenv()))
  expr
}
.whole <- function(x, name) {
  # a scalar, finite, positive whole number as an integer, else a clspError
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x < 1 ||
      x != round(x) || x > .Machine$integer.max)       # 1e300: no NA
    stop(.error(sprintf("%s must be a positive whole number.", name)))
  as.integer(x)
}
.settings <- function(object, alpha=object$alpha) {
  # the fitted settings of `object` for a diagnostic refit at `alpha`
  list(final=object$final, alpha=alpha, r=object$r_max, rcond=object$rcond,
       tolerance=object$tolerance, bounds=object$bounds,
       slack_sign=object$slack_sign, iteration_limit=object$iteration_limit,
       cond_tolerance=object$cond_tolerance)
}
.solver.kw <- function(object, alpha) {
  # the solver and its CVXR options of the fit (`solver_args`) for a
  # diagnostic refit at `alpha` (list() if none apply): all are reused if
  # `solver` was given; without it, only at an alpha with the default
  # solver of the fit (OSQP for alpha = 1, CLARABEL for alpha < 1): the
  # options of one solver (e.g. eps_abs of OSQP) fail in another
  kw <- object[["solver_args"]]
  kw <- if (is.null(kw)) list() else as.list(kw)
  if ("solver" %in% names(kw) && is.null(kw[["solver"]]))
    kw <- kw[names(kw) != "solver"]                    # NULL: the default
  if (!is.null(kw[["solver"]]) ||
      isTRUE(alpha == 1) == isTRUE(object$alpha == 1)) kw else list()
}
.rejected <- function(msg) {
  # whether `msg` reports an option that the solver rejects by its name:
  # R's "unused argument" (e.g. eps_abs passed to CLARABEL), in the
  # language of the session, the counterpart of pyclsp's TypeError and
  # OSQP's "Unrecognized settings" (OSQP and SCS of CVXR ignore an unknown
  # name)
  pat <- unique(c("unused argument",
                  trimws(sub("%s", "", ngettext(1L, "unused argument %s",
                                                "unused arguments %s",
                                                domain="R"), fixed=TRUE)),
                  trimws(sub("%s", "", ngettext(2L, "unused argument %s",
                                                "unused arguments %s",
                                                domain="R"), fixed=TRUE))))
  msg <- as.character(unlist(msg))
  any(vapply(pat, function(s) any(grepl(s, msg, fixed=TRUE)), NA))
}
.refit <- function(tmp, kw, settings) {
  # refit `tmp` (stored A_base and b) with `settings` (a list, see
  # .settings) and the solver options `kw` (the solver and its CVXR
  # options); options that the solver rejects by their name (an error or a
  # Step 2 status with R's "unused argument", e.g. eps_abs given at a fit
  # that called no solver and passed to CLARABEL) are dropped and `solver`
  # is kept; without it, the refit uses the default solvers (as in 3.0.1);
  # other errors (e.g. of a value out of range) are not handled; returns
  # list(object, kw): the refitted model and the options used, for the next
  # refit
  kw    <- if (is.null(kw)) list() else kw
  # kw, then `solver` alone, then no options
  tries <- c(list(kw), if (length(setdiff(names(kw), "solver")))
                         list(kw[names(kw) == "solver"]))
  if (length(tries[[length(tries)]]) > 0L) tries <- c(tries, list(list()))
  for (n in seq_along(tries)) {
    k_w  <- tries[[n]]
    last <- n == length(tries)
    fit  <- tryCatch(do.call(.solve, c(list(tmp), settings, k_w)),
                     error=function(e) if (!last &&
                                           .rejected(conditionMessage(e)))
                                         NULL else stop(e))
    if (is.null(fit)) next
    if (last || length(setdiff(names(k_w), "solver")) == 0L ||
        !.rejected(fit$status[c("final", "retry")]))
      return(list(object=fit, kw=k_w))
  }
}
.refit.failure <- function(status) {
  # reason of a failed diagnostic refit (NULL if it succeeded)
  if (!(status$step1 %in% c("converged", "bvls fallback")))
    return(paste0("step1: ", status$step1))
  if (startsWith(as.character(status$final), "fallback"))
    return(paste0("final: ", status$final))
  NULL
}
.bounds <- function(bounds, n_x) {
  # normalize bounds to (lb, ub) vectors of length n_x
  msg  <- sprintf(paste0("bounds must be NULL, a (lo, hi) pair, or a ",
                         "sequence of %d (or 1) (lo, hi) pairs with lo ",
                         "\u2264 hi."), n_x)
  cplx <- function(v) is.complex(v) ||                 # at any depth
                      (is.list(v) && any(vapply(v, cplx, NA)))
  side <- function(v, s) {
    if (is.null(v)) return(s)
    if (!(is.numeric(v) || is.logical(v)) || length(v) != 1L)
      stop(.error(msg))
    if (is.nan(v)) stop(.error(msg))
    if (is.na(v)) s else as.numeric(v)
  }
  pair <- function(v) {
    if (is.list(v) && length(v) == 2L)
      return(c(side(v[[1L]], -Inf), side(v[[2L]], Inf)))
    if ((is.numeric(v) || is.logical(v)) && is.null(dim(v)) &&
        length(v) == 2L)
      return(c(side(v[1L], -Inf), side(v[2L], Inf)))
    stop(.error(msg))
  }
  # a complex endpoint, also with a zero imaginary part (as.numeric() would
  # drop the imaginary part), and in a list of pairs (list(list(0, 2i))
  # was reported as malformed)
  if (!is.null(bounds) && cplx(bounds))
    stop(.error("bounds must be real, not complex."))
  if (!is.null(bounds) && (length(bounds) == 0L ||     # [] is not "NULL"
                           (is.array(bounds) && length(dim(bounds)) > 2L)))
    stop(.error(paste0("bounds must be NULL, a (lo, hi) pair, or a ",
                       "non-empty sequence of (lo, hi) pairs.")))
  pairs <- if (is.null(bounds))                                  list()   else
           if (is.matrix(bounds)) {
             if (ncol(bounds) != 2L) stop(.error(msg))
             lapply(seq_len(nrow(bounds)), function(i) bounds[i, ])
           } else if (is.list(bounds) && length(bounds) == 2L &&
                      all(vapply(bounds, function(v) is.null(v) ||
                                 ((is.numeric(v) || is.logical(v)) &&
                                  length(v) == 1L), logical(1L))))
             list(bounds)                                                 else
           if (is.list(bounds))                                  bounds   else
           if ((is.numeric(bounds) || is.logical(bounds)) &&
               length(bounds) == 2L)                       list(bounds)   else
           stop(.error(msg))
  if (length(pairs) > 0L && !(length(pairs) %in% c(1L, n_x)))
    stop(.error(msg))
  lohi <- if (length(pairs) == 0L) matrix(c(-Inf, Inf), 1L)               else
          do.call(rbind, lapply(pairs, pair))
  # lo = +Inf or hi = -Inf admits no finite value (zhat failed later)
  if (any(lohi[, 1L] > lohi[, 2L]) || any(lohi[, 1L] == Inf) ||
      any(lohi[, 2L] == -Inf))
    stop(.error(msg))
  list(lb=rep_len(lohi[, 1L], n_x), ub=rep_len(lohi[, 2L], n_x))
}
.as.double <- function(x, name="input") {
  # a real double matrix; complex input (whose imaginary part as.double()
  # would drop) and ragged or non-numeric lists signal a clspError
  if (is.complex(x) || (is.list(x) && any(vapply(x, is.complex, NA))))
    stop(.error(sprintf("%s must be real, not complex.", name)))
  .no.factor(x, name)
  tryCatch({
    x <- as.matrix(x)
    storage.mode(x) <- "double"
    x
  }, error=function(e)
    stop(.error(sprintf("%s must be a numeric matrix (not ragged).", name))))
}
.no.factor <- function(x, name="input") {
  # a factor would become its level codes (factor(c("red", "blue")) as 2,
  # 1), a date or time (Date, POSIXct, POSIXlt, difftime) the days or
  # seconds since 1970 (or a count in the units of a difftime) and a
  # complex number its real part; they signal a clspError at any depth of a
  # list or a data frame (list(list(1 + 2i)) lost its imaginary part in
  # unlist(), list(list(factor("a"))) became 1)
  walk <- function(v) {
    if (is.factor(v))
      stop(.error(sprintf("%s must be numeric, not a factor.", name)))
    if (inherits(v, c("Date", "POSIXt", "difftime")))  # (POSIXlt: a list)
      stop(.error(sprintf(paste0("%s must be numeric, not a date or time ",
                                 "(convert it to numbers explicitly)."),
                          name)))
    if (is.complex(v))
      stop(.error(sprintf("%s must be real, not complex.", name)))
    if (is.list(v)) for (e in v) walk(e)
  }
  walk(x)
  invisible(NULL)
}
.no.language <- function(args) {
  # an unevaluated expression (e.g. quote(x)) passed as an argument would be
  # evaluated by do.call() (quote(diag(2)) as C was run as code); it signals
  # a clspError
  lang <- names(args)[vapply(args, is.language, NA)]
  if (length(lang))
    stop(.error(sprintf("%s must be data, not an unevaluated expression.",
                        if (nzchar(lang[1L])) lang[1L] else "An argument")))
  invisible(NULL)
}
.flag <- function(x, name) {
  # TRUE or FALSE (also 0 and 1); a string such as "no" signals a clspError
  if (!((is.logical(x) && length(x) == 1L && !is.na(x)) ||
        (is.numeric(x) && length(x) == 1L && x %in% c(0, 1))))
    stop(.error(sprintf("%s must be TRUE or FALSE.", name)))
  as.logical(x)
}
.check.seed <- function(x) {
  # NULL or a non-negative whole number (an argument of set.seed())
  if (!is.null(x) && !(is.numeric(x) && length(x) == 1L && is.finite(x) &&
                       x == round(x) && x >= 0 &&
                       x <= .Machine$integer.max))
    stop(.error(sprintf("seed must be NULL or a non-negative integer, got %s.",
                        paste(deparse(x), collapse=""))))
  x
}
.as.real <- function(x, name="b") {
  # a real double column vector (see .as.double)
  if (is.complex(x) || (is.list(x) && any(vapply(x, is.complex, NA))))
    stop(.error(sprintf("%s must be real, not complex.", name)))
  .no.factor(x, name)
  tryCatch(matrix(as.numeric(unlist(x)), ncol=1L), error=function(e)
    stop(.error(sprintf("%s must be a numeric vector.", name))))
}
.allclose <- function(a, b, atol, rtol=1e-5) {
  # numpy.allclose: |a - b| <= atol + rtol·|b|
  isTRUE(all(dim(as.matrix(a)) == dim(as.matrix(b)))) &&
    all(abs(a - b) <= atol + rtol * abs(b))
}
.svd <- function(x) {
  # svd() of a possibly empty matrix
  if (nrow(x) == 0L || ncol(x) == 0L)
    return(list(d=numeric(0), u=matrix(0, nrow(x), 0L),
                v=matrix(0, ncol(x), 0L)))
  svd(x)
}
.pinv <- function(x) {
  # Moore-Penrose pseudoinverse with the cutoff of scipy.linalg.pinv
  s <- .svd(x)
  k <- s$d > max(dim(x)) * .Machine$double.eps * max(c(s$d, 0))
  t(t(s$v[, k, drop=FALSE]) / s$d[k]) %*% t(s$u[, k, drop=FALSE])
}
.lstsq <- function(A, b) {
  # minimum-norm least-squares solution (SVD)
  s <- .svd(A)
  k <- s$d > max(dim(A)) * .Machine$double.eps * max(c(s$d, 0))
  as.numeric(s$v[, k, drop=FALSE] %*%
             (crossprod(s$u[, k, drop=FALSE], b) / s$d[k]))
}
.null.space <- function(x) {
  # orthonormal basis of the null space of x (scipy.linalg.null_space)
  n <- ncol(x)
  if (nrow(x) == 0L || n == 0L) return(diag(1, nrow=n))
  s   <- svd(x, nu=0L, nv=n)
  num <- sum(s$d > max(s$d) * max(dim(x)) * .Machine$double.eps)
  s$v[, setdiff(seq_len(n), seq_len(num)), drop=FALSE]
}
.reshape <- function(v, m, p) {
  # row-major reshape of v to (m or -1) x (p or 1)
  v  <- as.numeric(v)
  nc <- if (is.null(p)) 1L else as.integer(p)
  nr <- if (is.null(m)) length(v) %/% max(nc, 1L) else as.integer(m)
  matrix(v, nrow=nr, ncol=nc, byrow=TRUE)
}
.ldexp <- function(x, k) {
  # x·2^k, exactly (numpy.ldexp): in two factors, since 2^k alone overflows
  # or underflows for |k| > 1023
  k1 <- k %/% 2
  (x * 2^k1) * 2^(k - k1)
}
.exp2 <- function(m) {
  # exponent e of m = f·2^e, 0.5 <= |f| < 1 (numpy.frexp; 0 for 0 or a
  # non-finite m): x / 2^e of the largest |x| lies in [0.5, 1)
  m <- abs(as.numeric(m))
  e <- ifelse(is.finite(m) & m > 0, floor(log2(m)) + 1, 0)
  f <- .ldexp(m, -e)                                   # log2 may round
  e <- ifelse(is.finite(m) & m > 0 & f >= 1, e + 1, e)
  e <- ifelse(is.finite(m) & m > 0 & f < 0.5, e - 1, e)
  e
}
.norm2 <- function(x) {
  # ||x||_2 (Frobenius for a matrix) without overflow or underflow: x is
  # scaled by the power of 2 of its largest entry (exact, so that a norm
  # within the usual range equals sqrt(sum(x^2)) bit for bit)
  x <- abs(as.numeric(x))
  if (length(x) == 0L) return(0)
  k <- .exp2(max(x))
  .ldexp(sqrt(sum(.ldexp(x, -k)^2)), k)
}
.col.norms <- function(A) {
  # the Euclidean norms of the columns of A, each scaled as in .norm2
  A <- abs(as.matrix(A))
  if (ncol(A) == 0L) return(numeric(0))
  if (nrow(A) == 0L) return(rep(0, ncol(A)))
  k <- .exp2(apply(A, 2L, max))
  .ldexp(sqrt(colSums(.ldexp(A, -rep(k, each=nrow(A)))^2)), k)
}
.row.norms <- function(A) {
  # the Euclidean norms of the rows of A, each scaled as in .norm2
  .col.norms(t(as.matrix(A)))
}
.std <- function(x) {
  # population SD without overflow or underflow (scaled as in .norm2); 0 if
  # x is empty or its entries are exactly equal (finite): the mean of e.g.
  # three entries of 0.1 can round, and its SD is 0, not 1.4e-17
  x <- as.numeric(x)
  if (length(x) == 0L || (all(is.finite(x)) && all(x == x[1L])))
    return(0)
  k <- .exp2(max(abs(x)))
  s <- .ldexp(x, -k)
  .ldexp(sqrt(mean((s - mean(s))^2)), k)
}
.rms <- function(x) {
  # sqrt(mean(x^2)) without overflow or underflow (scaled as in .norm2)
  x <- as.numeric(x)
  if (length(x) == 0L) return(NaN)
  k <- .exp2(max(abs(x)))
  .ldexp(sqrt(mean(.ldexp(x, -k)^2)), k)
}
.pop.sd <- function(x) {                               # population SD
  x <- as.numeric(x)
  if (length(x) == 0L) return(NaN)
  .std(x)
}
.nrmse <- function(res, b) {
  # NRMSE = ||res||_2 / sqrt(n) / sd(b) (Inf if sd(b) = 0), range-safe
  sdb <- .std(b)
  if (isTRUE(sdb > 0)) .norm2(res) / sqrt(length(b)) / sdb else Inf
}
.r2 <- function(res, b) {
  # R^2 = 1 - ||res||^2 / ||b - mean(b)||^2 (NaN if sd(b) = 0): b and res
  # are divided by one power of 2 (of their largest entry), so that neither
  # the mean of b nor the squares overflow (exact: unchanged in range)
  b   <- as.numeric(b)
  res <- as.numeric(res)
  if (!isTRUE(.std(b) > 0)) return(NaN)
  k   <- .exp2(max(c(abs(b), abs(res), 0)))
  b_s <- .ldexp(b, -k)
  r_s <- .ldexp(res, -k)
  1 - sum(r_s^2) / sum((b_s - mean(b_s))^2)
}
.norm <- function(x) {
  # Frobenius norm of a matrix, Euclidean norm of a vector (range-safe)
  .norm2(x)
}
.g <- function(x) {
  # Python's format(x, "g")
  sprintf("%g", x)
}
.pyfloat <- function(x) {
  # Python's repr() of a float
  vapply(x, function(v) if (is.nan(v)) "NaN"                              else
                        if (v == round(v) && abs(v) < 1e16)
                          sprintf("%.1f", v)                              else
                        format(v, digits=15L), character(1L))
}
.summary <- function(v) {
  v <- as.numeric(v)
  if (length(v) == 0L || all(is.na(v)))
    return(setNames(rep(NaN, 4), c("min", "max", "mean", "sd")))
  c(min = min(v, na.rm=TRUE), max=max(v, na.rm=TRUE),
    mean=mean(v, na.rm=TRUE), sd = if (sum(!is.na(v)) > 1L)
                                     stats::sd(v, na.rm=TRUE) else NaN)
}
.pad <- function(s, width, left=TRUE) {
  # pad s to `width` display characters
  n <- max(0L, width - nchar(s, type="width"))
  if (left) paste0(s, strrep(" ", n)) else paste0(strrep(" ", n), s)
}
.print <- function(x, attributes, base="", label=NULL) {
  attributes <- as.vector(attributes)
  if (!is.null(label)) label <- as.vector(label)
  for (idx in seq_along(attributes)) {
    attr <- attributes[idx]
    key  <- paste0(base, attr)
    v    <- x[[key]]
    lab  <- paste0(if (!is.null(label)) label[idx] else attr, ":")
    if (!identical(names(v), c("min", "max", "mean", "sd"))) {
      cat(sprintf("  %s %s\n", .pad(lab, 20L),         # print value
                  .pad(.format(v), 15L, left=FALSE)))
    } else {                                           # print list
      cat(sprintf("  %s  min=%s  max=%s  mean=%s  sd=%s\n", .pad(lab, 14L),
                  .pad(.format(v[["min"]]),  10L, left=FALSE),
                  .pad(.format(v[["max"]]),  10L, left=FALSE),
                  .pad(.format(v[["mean"]]), 10L, left=FALSE),
                  .pad(.format(v[["sd"]]),   10L, left=FALSE)))
    }
  }
}
.format <- function(x, width=10L) {
  if (is.null(x)) return(.pad("NULL", width, FALSE))
  if (is.character(x) || is.logical(x) || is.integer(x))
    return(.pad(as.character(x), width, FALSE))
  if (is.na(x))
    return(.pad(if (is.nan(x)) "NaN" else "NA", width, FALSE))
  dp    <- max(3L, width %/% 2L - 1L)
  ep    <- max(2L, dp - 1L)
  fixed <- sprintf(paste0("%.", dp, "f"), x)
  if (!(abs(x) >= 10^(-(dp + 1)) && abs(x) < 10^(width - dp) &&
        nchar(fixed) <= width))
    return(.pad(sprintf(paste0("%.", ep, "e"), x), width, FALSE))
  .pad(fixed, width, FALSE)
}
# an extra line to even the total number
