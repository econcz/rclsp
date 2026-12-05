################################################################################
# Ancillary functions
################################################################################
# connected blocks of A·Z whose scales differ by more than .SPLIT are solved
# apart (each at its own scales); a block whose rows differ in scale by more
# than .RANGE is outside the supported range (a warning)
.SPLIT <- 1e6
.RANGE <- 1e12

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
    solver_args          = list(),                     # CVXR solver options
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
                            scale=NULL, ..., .sub=FALSE, .cut=NULL) {
  # Solve the CLSP problem (documented in clsp()). If r = 1 (or there are no
  # M rows) and Z is diagonal, the connected blocks of A·Z (its rows and
  # columns joined by its exact nonzeros) are solved apart, Step 1 and Step 2
  # each at its own scales, when the scales of two blocks (the largest term
  # |b_i| + (|A|·|c|)_i of their rows, c = the bounds' point nearest 0)
  # differ by more than .SPLIT; otherwise the model is solved whole. The
  # cutoff rcond·sigma_max is that of the whole A·Z (rank adds up), so that
  # the split changes the computation, not the estimator. Supported range:
  # in a connected block, the rows are met to their own terms only while
  # their scales (|A|·|zhat| + |b|)_i differ by at most .RANGE; beyond it, a
  # warning says that the small rows may be inaccurate. The private .sub
  # (the solve of one block of a split model, .solve.blocks: no split, no
  # diagnostics of the whole model) and .cut (the absolute singular-value
  # cutoff of the whole model, for the solve of one of its blocks) are set
  # by .solve.blocks only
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
  sub   <- isTRUE(.sub)                                # (a block)
  cut_w <- .cut                                        # (its cutoff)
  dots  <- list(...)                                   # CVXR options
  dots[c("rcond", "cond_tolerance")] <- NULL
  if ("solver" %in% names(dots) && is.null(dots$solver))
    dots$solver <- NULL                                # NULL: the default
  solver <- dots$solver
  # one name, e.g. not c("OSQP", ...); a name that is not installed: fallback
  if (!is.null(solver) &&
      !(is.character(solver) && length(solver) == 1L &&
        !is.na(solver)))
    stop(.error(paste0("solver must be NULL or the name of a CVXR solver ",
                       "(a string).")))
  if (!is.null(solver)) dots$solver <- toupper(solver)
  # the CVXR options (solver and its settings, list() if none), reused by
  # the refits of corr(), ttest() and cv_alpha()
  object$solver_args <- dots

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

  # (r), (Z), (rcond), (tolerance), (iteration_limit), (bounds) Options of
  # Step 1, validated before the bounds are built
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
  # (as.logical: 0 and 1 are accepted, as by bool() in pyclsp)
  if (!is.null(bounds))     object$bounds     <- bounds
  if (!is.null(slack_sign)) object$slack_sign <- as.logical(slack_sign)
  if (!is.null(scale))      object$scale      <- as.logical(scale)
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
  if (!is.null(final)) object$final <- as.logical(final)
  object$alpha <- if (is.null(alpha)) 1 else as.numeric(alpha)
  # (blocks) the connected blocks of A·Z (its exact nonzeros), if their
  # scales differ by more than .SPLIT, are solved apart, Step 1 and Step 2
  # each at the scales of its own rows and unknowns (r = 1, a diagonal Z;
  # see .blocks): in one solve, the rounding of a block of 1e15 reached the
  # rows of a block of 1 (x = 0 for x = 1 in x = 1, y = 1e15, 0 <= x <= 2,
  # 'optimal')
  blocks <- if (!sub && r_max == 1L) .blocks(object$A, object$Z, object$b,
                                             lb_z, ub_z) else NULL
  # (optional) column scaling D = diag(d) of A·Z, u = D^-1·z, with range-safe
  # column lengths (sqrt(colSums(AZ^2)): C = [[s, 2s]] gave d = 1 at s =
  # 1e-170 and d = 0, rank 0, at s = 1e155)
  d_col  <- function(AZ) if (isTRUE(object$scale))
                           (function(n) 1 / ifelse(n > 0, n, 1))(
                             .col.norms(AZ)) else
                           rep(1, ncol(AZ))
  if (!is.null(blocks)) {
    # one cutoff for every block, rcond·sigma_max of the whole A·Z·D (of its
    # rows that are not exactly zero): the split changes the computation,
    # not the estimator (with the cutoff of each block, A = diag(1, 1e-9),
    # b = (1e6, 1) gave x_2 = 1e9 when split and 0 whole, and one ulp of
    # b_1 switched between them)
    AZ     <- object$A %*% object$Z
    A_w    <- t(t(AZ) * d_col(AZ))
    A_w    <- A_w[rowSums(A_w != 0) > 0, , drop=FALSE]
    cut    <- tryCatch(rtol(A_w) * max(c(svd(A_w, nu=0L, nv=0L)$d, 0)),
                       error=function(e)
                         stop(.error(paste0("Pseudoinverse estimate zhat ",
                                            "failed: SVD did not ",
                                            "converge."))))
    object <- .solve.blocks(object, blocks, lb_z, ub_z, dots, cut)
    return(.finish(object, m, p, cond_tolerance))
  }
  for (n_iter in seq_len(r_max)) {
    # save NRMSE from the previous step, construct Q and Z
    if (n_iter > 1L) {
      nrmse_prev <- .nrmse(object$b - object$A %*% object$zhat, object$b)
      rows       <- (k + 1L):nrow(object$A)
      M_x        <- object$A[rows, seq_len(n_x), drop=FALSE]
      x_hat      <- object$zhat[seq_len(n_x), , drop=FALSE]
      b_M        <- object$b[rows, , drop=FALSE]
      e          <- b_M - M_x %*% x_hat                # e_M = b_M - M·x
      # rounding noise, relative to the terms of each row of b_M - M·x
      # (3.0.1: of the norms of b and M·x, which zeroed the misfit of a
      # small row next to large ones)
      e[abs(e) <= object$tolerance * (abs(b_M) +
                                      abs(M_x) %*% abs(x_hat))] <- 0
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
    d                   <- d_col(AZ)
    lb_u                <- lb_z / d                    # bounds on u
    ub_u                <- ub_z / d
    # the exact zero rows of A·Z·D are left out of A_k (r_in: the rows
    # kept): one with b_i = 0 changes nothing, one with b_i != 0 only adds
    # b_i^2 to rho^2 (and residual^2), and either made the rows of A_k
    # dependent (a zero row next to a block of 8.2e15 switched on a floor
    # of 55 in every row: the rows 23 were missed by 5.8)
    A_d                 <- t(t(AZ) * d)
    r_in                <- rowSums(A_d != 0) > 0
    A_r                 <- A_d[r_in, , drop=FALSE]
    b_r                 <- object$b[r_in, , drop=FALSE]
    # A_k: A·Z·D with the singular values below the cutoff set to zero (an
    # empty A·Z gives empty factors)
    sv                  <- tryCatch(.svd(A_r), error=function(e)
                             stop(.error(paste0("Pseudoinverse estimate zhat ",
                                                "failed: SVD did not ",
                                                "converge."))))
    # the cutoff rcond·sigma_max, the default rcond counting the rows kept,
    # or that of the whole model (a block, see .solve.blocks)
    keep                <- sv$d > (if (is.null(cut_w))
                                     rtol(A_r) * max(c(sv$d, 0)) else cut_w)
    U_k                 <- sv$u[, keep, drop=FALSE]
    V_k                 <- sv$v[, keep, drop=FALSE]
    s_k                 <- sv$d[keep]
    A_k                 <- if (all(keep)) A_r else
                           (U_k * rep(s_k, each=nrow(U_k))) %*% t(V_k)
    object$rank         <- as.integer(sum(keep))
    # (with the zero singular values of the zero rows, min(dim(A)) in all)
    object$sv_discarded <- c(sv$d[!keep], rep(0, min(dim(A_d)) -
                                                 length(sv$d)))
    # the minimum-norm least-squares estimate, refined once in the rows of
    # A_k (.refine): an SVD mixes them, so that rows of 23 next to one of
    # 8.2e15 were met only to eps·8.2e15 with OpenBLAS; the correction lies
    # in the row space, so that u0 stays minimum-norm
    p_k                 <- function(r) V_k %*% (crossprod(U_k, r) / s_k)
    u0                  <- matrix(.in.Z(object$Z, .refine(A_k, b_r, p_k)),
                                  ncol=1L)
    object$zhat0        <- d * u0
    # solve the bounded least-squares problem on A_k (BVLS), with the bound
    # tolerance of each component in the scale of its own rows (see .bvls;
    # 3.0.1: tolerance·max|b| / max|A·Z| for every one); s_z = max|b| /
    # max|A·Z| (1 if b = 0), converted to u (divided by d), is only the
    # scale of the columns of the CVXR program of .bvls.fallback (R-specific;
    # with the size of each component in its largest row instead, CLARABEL
    # failed on loose bounds of 2e8 next to unknowns of 1)
    a_max      <- max(c(abs(AZ), 0))
    s_z        <- max(c(abs(object$b), 0)) / (if (a_max > 0) a_max else 1)
    if (!is.finite(s_z) || s_z <= 0) s_z <- 1
    if (bounded) {
      step1    <- .bvls(A_k, b_r, lb_u, ub_u, diag(object$Z) > 0.5,
                        object$tolerance, object$iteration_limit, U_k,
                        noise=if (all(keep)) NULL else
                              (abs(U_k) * rep(s_k, each=nrow(U_k))) %*%
                              abs(t(V_k)), s_x=s_z / d)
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
      e_step1  <- max(c(abs(crossprod(A_k, A_k %*% u_hat - b_r)), 0))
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
  # (range) a connected block whose rows differ in scale by more than
  # .RANGE: its small rows are met only to the rounding of its large ones
  .warn.range(A_r, u_hat, b_r)

  # (z) Final solution (if available), or set object$z = object$zhat
  w            <- NULL
  if (isTRUE(object$final)) {
    alpha    <- object$alpha
    # no equality rows or no unknowns: no CVXR objects (CVXR rejects empty
    # shapes)
    no_eq    <- nrow(A_k) == 0L || ncol(A_k) == 0L
    # scale s_u of the unknowns u for the Step 2 tolerances: ||u_hat||_inf
    # of the bounded Step 1 fit (else ||u0||_inf, else 1), so that they
    # follow a common rescaling of A and b (also with `scale`); not the
    # bounds (a loose bound, e.g. 1e12, says nothing about the solution)
    # and not u0 first (huge along a small singular value)
    s_u      <- Find(function(v) is.finite(v) && v > 0,
                     c(max(c(abs(as.numeric(u_hat)), 0)),
                       max(c(abs(as.numeric(u0)),    0))), nomatch=1)
    f_val    <- function(u) {                          # Step 2 objective
      d_u    <- as.numeric(u) - as.numeric(u0)
      (1 - alpha) * sum(abs(d_u)) + alpha * sum(d_u^2)
    }
    # zhat is feasible for the program, so z must not be worse
    f_hat    <- f_val(pmin(pmax(as.numeric(u_hat), lb_u), ub_u))
    f_tol    <- sqrt(tol) * max(f_hat, tol * (s_u + s_u^2))
    # the correction y = (u - u_hat) / s_d from the bounded Step 1 fit
    # u_hat, which meets every row (A_k·u_hat = w*): the rows become
    # A_k·y = 0, so the solver's error scales with the size s_d =
    # ||u_hat - u0||_inf (<= s_u) of the correction, not with the largest
    # unknown or row (u = D^-1·z)
    s_d      <- Find(function(v) is.finite(v) && v > 0,
                     c(min(max(c(abs(as.numeric(u_hat - u0)), 0)), s_u),
                       s_u), nomatch=1)
    s_cvx    <- if      (alpha == 0) "CLARABEL"        # Lasso (as in pyclsp)
                else if (alpha == 1) "OSQP"            # Ridge
                else                 "CLARABEL"        # Elastic Net
    kw       <- dots
    kw$solver <- NULL
    user     <- !is.null(dots$solver)
    if (user) s_cvx <- dots$solver                     # user override
    if (s_cvx == "OSQP")                               # tight OSQP
      kw     <- utils::modifyList(list(eps_abs=1e-10, eps_rel=1e-10,
                                       max_iter=100000L), kw)
    # the solvers and their options: the default OSQP is retried with
    # CLARABEL, a given SCS with its bounds scaled (see v_b), and CLARABEL
    # (default or given) with a static regularization of 1e-12 (default
    # 1e-8, unless given to CLARABEL), which perturbs the rows less: on
    # random tables, it turned some 'optimal_inaccurate' results of
    # CLARABEL into 'optimal'
    s_reg    <- list(static_regularization_constant=1e-12)
    s_all    <- c(list(list(s_cvx, kw)),
                  if (s_cvx == "OSQP" && !user) list(list("CLARABEL", list())),
                  if (s_cvx == "SCS")           list(list("SCS", kw)))
    if ("CLARABEL" %in% vapply(s_all, function(s) s[[1L]], "") &&
        (s_cvx != "CLARABEL" || !any(names(s_reg) %in% names(kw))))
      s_all  <- c(s_all, list(list("CLARABEL",
                                   c(s_reg, if (s_cvx == "CLARABEL") kw))))
    # bounds that no minimizer can reach are not passed to the solver:
    # f(u) <= f(zhat) gives |u_j - u0_j| <= r_u, and a loose bound far
    # outside u0 +/- r_u (e.g. 1e12) degrades the solver's accuracy; the
    # verification below checks all bounds
    r_u      <- min(if (alpha < 1) f_hat / (1 - alpha)  else Inf,
                    if (alpha > 0) sqrt(f_hat / alpha)  else Inf)
    r_b      <- 2 * r_u + sqrt(tol) * s_u              # with a margin
    i_lb     <- which(is.finite(lb_u) & (lb_u >= as.numeric(u0) - r_b))
    i_ub     <- which(is.finite(ub_u) & (ub_u <= as.numeric(u0) + r_b))
    # in units of y, each bound multiplied by s_d / v_j, v_j = the size
    # |u_hat_j| of its variable (at least tolerance·s_u, at most s_d), as
    # the rows: the bound of a cell of 1 next to 1e9 is held to the cell's
    # own scale (in units of s_d, CLARABEL crossed it by up to 1e-6·s_d,
    # and the clipped point missed small rows by over 100 %); not for the
    # first-order OSQP and SCS (v_j = s_d), whose stopping criteria apply
    # to the unscaled constraints: OSQP (whose polished points lie on their
    # bounds) reached 100,000 iterations, and SCS stopped far from the
    # minimum (an objective 62 % too large); SCS is retried with them (on
    # tables with cells of 1e6 to 1e11 next to cells of 0 to 10, it fell
    # back on 69 of 300 without the retry)
    v_b      <- pmin(pmax(abs(as.numeric(u_hat)), tol * s_u), s_d)
    # (bounded) least-squares fitted vector (w) and its residual (rho),
    # also of the zero rows left out of A_k (b_i, with w*_i = 0)
    w          <- A_k %*% u_hat                        # A_k·u0 if unbounded
    s_rho      <- if (bounded) "bvls" else "pinv"
    s_ok       <- c("optimal", "optimal_inaccurate")   # accepted statuses
    object$rho <- .norm2(c(as.numeric(b_r - w), object$b[!r_in]))
    # every tolerance of a row or an unknown below is componentwise: in the
    # row's own terms or the unknown's own size, with a floor equal to the
    # rounding error of the quantity computed (3.0.1 and former fixes: in
    # the scale f of the largest rows or s_u of the largest unknowns, which
    # hid a small row or unknown next to large ones); t_row, the terms of
    # each row at u_hat, and sigma_j, the size of each unknown in its
    # largest row, (|A_k|·|u_hat| + |w*|)_i / |a_ij| over the coefficients
    # above sqrt(eps) of the largest of their column (0 in no row; above
    # the noise of A_k, n·eps·max|A_k|, an entry of noise next to 1 gave
    # sigma_j ~ 1e16): u_hat, a least-squares solution, is rounded at about
    # eps·sigma_j (a cell at 0 is 0 only to the rounding of its rows:
    # 2.5e-32 in a zero total whose cells were also in a row of 1, with
    # OpenBLAS)
    eps      <- .Machine$double.eps
    eps_r    <- 30 * eps
    n_r      <- nrow(A_k)
    A_abs    <- abs(A_k)
    a_nz     <- A_abs > (max(dim(A_k)) * eps * max(c(A_abs, 0)))
    a_sg     <- A_abs > sqrt(eps) * rep(.cmax0(A_abs), each=n_r)
    t_row    <- as.numeric(A_abs %*% abs(u_hat) + abs(w))
    sig      <- .cmax0(ifelse(a_sg, t_row / ifelse(a_sg, A_abs, 1), 0))
    # absolute floor of each row (fl_row): the rounding of its unknowns,
    # 10·eps·(|A_k|·sigma)_i, and the noise of a truncated A_k (singular
    # values discarded), whose entries carry about eps·(|U_k|·S_k·
    # |V_k|')_ij, 30·eps·(|U_k|·S_k·|V_k|'·|u|)_i: its rows are consistent
    # only to that level (a former fix: 30·eps·f in every row if the rows
    # were dependent, which a zero row made them: the rows 23 of a block
    # next to one of 8.2e15 were missed by 5.8, 'optimal')
    U_a      <- abs(U_k)
    V_a      <- abs(V_k)
    rnd      <- 10 * eps * as.numeric(A_abs %*% sig)
    nz       <- if (all(keep)) function(u) 0 else
                function(u) eps_r * as.numeric(U_a %*% (s_k *
                              crossprod(V_a, abs(as.numeric(u)))))
    fl_row   <- function(u) rnd + nz(u)
    # A_k·u = w* (residual = rho) as A_k·y = 0, each row divided by its own
    # terms at u_hat, at least tolerance·(|A_k|·sigma)_i (a row of rounding
    # noise, e.g. a zero total of cells at 0, in the scale of its unknowns;
    # 3.0.1: tolerance·f, of the largest rows): a row of 1 is held as
    # tightly as one of 1e8 (with one scale f, a row of 1 next to 1e8 was
    # missed by 0.23, 'optimal')
    r_d      <- pmax(t_row, tol * as.numeric(A_abs %*% sig))
    # but by at most s_d·(its largest coefficient above the rounding
    # noise): a row whose terms far exceed the correction keeps
    # coefficients of order 1 (of 1e-6, OSQP reported 'infeasible'); a row
    # whose terms and unknowns are all 0 at u_hat, by that bound
    a_row    <- .rmax0(ifelse(a_nz, A_abs, 0))
    r_d      <- ifelse(a_row > 0, pmin(r_d, s_d * a_row), r_d)
    r_d      <- ifelse(r_d > 0, r_d, ifelse(a_row > 0, s_d * a_row, 1))
    A_y      <- A_k * (s_d / r_d)                      # rows of A_k·y = 0
    # the normwise checks, which can only reject a point: tol_v of the
    # error in the units of u, ||A_k^+·(A_k·u - w*)||_2 (along a small
    # singular value, a large error in u changes A_k·u only slightly; an
    # unknown there has no size of its own, so the scale is s_u, of the
    # unknowns of the block), reported in status$tol_v; tol_a, the same for
    # the anchor (the tolerance of each unknown's bounds is set for each
    # try, t_v)
    tol_v    <- sqrt(tol) * s_u
    tol_a    <- tol       * s_u
    e_sol    <- function(u) if (length(s_k) == 0L) 0 else
      .norm2(crossprod(U_k, A_k %*% u - w) / s_k)
    # largest ratio of a row's error to its tolerance (<= 1: every row met),
    # |A_k·u - w*|_i <= c·(|A_k|·|u| + |w*|)_i + fl_row_i: ||A_k·u - w*||_2,
    # in the scale of the largest rows, does not see a small row that is
    # unmet by 100 % (x + y = 0, y + z = 1 next to t = 1e8); it is no longer
    # checked (3.0.1: <= sqrt(tolerance)·f)
    r_row    <- function(u, c) {
      u      <- as.numeric(u)
      max(c(abs(as.numeric(A_k %*% u - w)) /
            pmax(c * as.numeric(A_abs %*% abs(u) + abs(w)) + fl_row(u),
                 .Machine$double.xmin), 0))
    }
    # variables held at a bound by their row: if w*_i is, within f_lh, the
    # smallest (largest) value of row i over the bounds (e.g. a zero total
    # of cells >= 0), each variable of the row lies at the bound that
    # attains it in every feasible point; a solver leaves it at its own
    # resolution off the bound, and the clipped point missed the row by
    # 100 % (a zero row next to a fixed zero cell), so a solver value within
    # its tolerance (t_v) of that bound is set there (i_fix, v_fix);
    # coefficients below sqrt(eps) of the row's largest count as 0 (the
    # rounding noise of A_k = U_k·S_k·V_k', e.g. -1e-15 next to 1 on a cell
    # >= 0, made the smallest -Inf)
    a_big    <- A_abs > sqrt(eps) * .rmax0(A_abs)
    L_u      <- A_k
    L_u[]    <- rep(lb_u, each=n_r)                    # bounds by column
    U_u      <- A_k
    U_u[]    <- rep(ub_u, each=n_r)
    v_lo     <- ifelse(A_k > 0, L_u, U_u)              # attains the minimum
    v_hi     <- ifelse(A_k > 0, U_u, L_u)              # the maximum
    r_lo     <- rowSums(ifelse(a_big, A_k * v_lo, 0))  # 0·Inf left out
    r_hi     <- rowSums(ifelse(a_big, A_k * v_hi, 0))
    # f_lh: the rounding of the row's own terms, plus its part of w* on the
    # coefficients that count as 0, plus its floor fl_row (a zero total
    # whose cells u_hat left at 2.5e-32 is held at 0; a former fix added
    # 30·eps·f to every row if the rows were dependent, and f for every row
    # flagged a row of 23 next to one of 8.2e15 as held at 0)
    f_lh     <- (eps_r * t_row +
                 rowSums(ifelse(a_big, 0, A_abs * rep(abs(as.numeric(u_hat)),
                                                      each=n_r))) +
                 fl_row(u_hat))
    w_v      <- as.numeric(w)
    f_lo     <- is.finite(r_lo) & (w_v - r_lo <= f_lh)
    f_hi     <- is.finite(r_hi) & (r_hi - w_v <= f_lh) & !f_lo
    v_all    <- ifelse(a_big & f_lo, v_lo, ifelse(a_big & f_hi, v_hi, NaN))
    v_min    <- .cfmin(v_all)
    i_fix    <- which(is.finite(v_min) & (v_min == -.cfmin(-v_all)))
    v_fix    <- v_min[i_fix]                           # (one bound each)
    # the clipped anchor and its distance to the bounds, within the
    # tolerance of its own size plus the rounding of u0 = A_k^+·b,
    # 30·eps·(|V_k|·S_k^-1·|U_k|'·|b|)_j (3.0.1: tolerance·s_u, of the
    # largest unknowns)
    u_c      <- matrix(pmin(pmax(as.numeric(u0), lb_u), ub_u), ncol=1L)
    d_a      <- pmax(pmax(lb_u - as.numeric(u0), as.numeric(u0) - ub_u), 0)
    a_in     <- all(d_a <= tol * abs(as.numeric(u0)) +
                    eps_r * as.numeric(V_a %*% (crossprod(U_a,
                                                abs(as.numeric(b_r))) / s_k)))
    retry    <- NULL
    kept     <- NULL                                   # verified solution
    reason   <- NULL
    p_stat   <- NULL
    # the exact polish (a diagonal Z): every row in its own terms, with the
    # floor fl_row
    z_diag   <- !any(object$Z - diag(diag(object$Z), nrow=nrow(object$Z)) !=
                     0)
    # the anchor, without a solver: every row within tolerance + 30·eps of
    # its own terms (plus fl_row), also with dependent rows (if not, the
    # solver is run): with a floor of 30·eps·f, the clipped anchor missed
    # the rows 23 of a block next to one of 8.2e15 by 5.8, 'none (anchor
    # feasible)'; ||A_k·u0 - w*||_2 <= tolerance·f is no longer checked
    if (a_in && e_sol(u_c) <= tol_a &&                 # no solver is called
        r_row(u_c, tol + eps_r) <= 1) {
      kept  <- list(u_c, "optimal", "none (anchor feasible)", FALSE)
      s_all <- list()
    } else if (no_eq) {
      # no rows or no columns: the objective is separable, and the clipped
      # anchor is the exact minimizer
      kept  <- list(u_c, "optimal", "none (no equality rows)", FALSE)
      s_all <- list()
    }
    d_0      <- (as.numeric(u_hat) - as.numeric(u0)) / s_d
    # solve, verify and polish, else retry or fall back to zhat
    for (n_try in seq_along(s_all)) {
      s_cvx  <- s_all[[n_try]][[1L]]
      s_kw   <- s_all[[n_try]][[2L]]
      polish <- FALSE
      # bounds scaled (v_b), except for OSQP and the first SCS try (the
      # second SCS try has them scaled): the solver resolves u_j to its
      # accuracy times v_try_j, so the tolerance of each unknown's bounds
      # (and of its snap to a held bound and of the active set of the
      # alpha = 1 polish) is sqrt(tolerance) times its own size, at least
      # v_try_j (3.0.1: sqrt(tolerance)·s_u, of the largest unknowns, for
      # every one)
      v_try  <- if (s_cvx == "OSQP" || (s_cvx == "SCS" && n_try == 1L))
                  rep(s_d, length(v_b)) else v_b
      s_try  <- pmax(abs(as.numeric(u_hat)), v_try)
      t_v    <- sqrt(tol) * s_try
      res    <- tryCatch(.step2.solve(A=A_y, d_0=d_0, u_hat=u_hat, s_d=s_d,
                                      lb=lb_u, ub=ub_u, i_lb=i_lb, i_ub=i_ub,
                                      v=v_try, alpha=alpha, solver=s_cvx,
                                      args=s_kw),
                         error=function(e) list(error=paste0("SolverError: ",
                           gsub("\\s+", " ", conditionMessage(e)))))
      p_stat <- res$status
      reason <- NULL
      if (!is.null(res$error)) {
        reason <- res$error
      } else if (is.null(p_stat) || !(p_stat %in% s_ok) ||
                 is.null(res$value) || !all(is.finite(res$value))) {
        reason <- paste("status", if (is.null(p_stat)) "unknown" else p_stat)
      } else {
        # u = u_hat + s_d·y
        z_fin  <- as.numeric(u_hat) + s_d * as.numeric(res$value)
        z_fin[i_fix] <- ifelse(abs(z_fin[i_fix] - v_fix) <= t_v[i_fix],
                               v_fix, z_fin[i_fix])
        # largest ratio of a bound's crossing to its tolerance
        e_b    <- max(c(pmax(pmax(lb_u - z_fin, z_fin - ub_u), 0) / t_v, 0))
        # in the subspace of Z: an excluded u_j is free in A_k·u = w*, and
        # s_d·(solver noise) is not 0
        z_fin  <- matrix(.in.Z(object$Z, pmin(pmax(z_fin, lb_u),
                                              ub_u)), ncol=1L)
        reason <- if (e_b <= 1) NULL else
                  sprintf(paste0("verification failed: a bound is crossed ",
                                 "by %.3e times its tolerance"), e_b)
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
      if (is.null(reason) && alpha == 1) {
        # not worse than z_fin; every row within its own terms (with the
        # floor fl_row); the tolerances of each unknown in its own size
        # (s_try), ||A_k·u - w*||_2 not checked (tol_eq = Inf)
        pol    <- .polish(A_k, U_k, w, u0, z_fin, lb_u, ub_u, tol * s_try,
                          t_v, Inf, f_tol, tol, fl_row)
        z_fin  <- pol$u
        polish <- pol$polished
      }
      if (is.null(reason) && z_diag) {
        # the solver meets the KKT conditions only relative to its largest
        # terms (a block of 3 next to one of 2e8 was off by 0.67 at alpha
        # = 0.35, 'optimal'; at alpha = 1, after the polish above, by 0.25
        # next to 1e10); the exact polish is kept if every row is met in
        # its own terms, it passes the checks above and it is not worse
        # than z_fin, else z_fin is kept
        z_p    <- .polish.en(A_k, w, z_fin, u0, lb_u, ub_u, alpha, fl_row)$u
        if (!is.null(z_p)) {
          z_p  <- matrix(.in.Z(object$Z, pmin(pmax(as.numeric(z_p), lb_u),
                                              ub_u)), ncol=1L)
          if (.row.ratio(A_k, w, z_p, fl_row) <= 1 &&
              e_sol(z_p) <= tol_v && f_val(z_p) <= f_val(z_fin) + f_tol) {
            z_fin  <- z_p
            polish <- TRUE
          }
        }
      }
      # every row (of the polished point for alpha <= 1), else the retry
      r_f    <- if (is.null(reason)) r_row(z_fin, sqrt(tol)) else 0
      if (r_f > 1)
        reason <- sprintf(paste0("verification failed: a row of A_k\u00b7z ",
                                 "= w* is unmet by %.3e times its ",
                                 "tolerance"), r_f)
      if (is.null(reason)) {
        kept   <- list(z_fin, p_stat, s_cvx, polish)
        if (p_stat == "optimal") break
      }
      if (n_try < length(s_all))                       # inaccurate or failed
        retry  <- paste(c(retry, paste0(s_cvx, ": ",
                                        if (!is.null(reason)) reason else
                                        paste("status", p_stat))),
                        collapse="; ")
    }
    polish <- FALSE                                    # (no verified try)
    if (!is.null(kept)) {                              # last verified
      z_fin  <- kept[[1L]]
      s_fin  <- kept[[2L]]
      s_cvx  <- kept[[3L]]
      polish <- kept[[4L]]
      reason <- NULL
    }
    if (is.null(reason)) {                             # common final check
      # (z_fin lies within its bounds: it was clipped)
      e_s    <- e_sol(z_fin)
      r_f    <- r_row(z_fin, sqrt(tol))
      reason <- if (e_s <= tol_v) NULL else
                sprintf(paste0("final verification failed: \u2016A_k",
                               "\u207a\u00b7(A_k\u00b7z - w*)\u2016\u2082 ",
                               "= %.3e > tol_v = %.3e"), e_s, tol_v)
      # every row, also a small one next to large ones, within
      # sqrt(tolerance) of its terms (the accuracy of a solver), plus its
      # floor fl_row, the rounding of its unknowns and the noise of A_k
      # (zhat meets them all: w* = A_k·zhat)
      if (is.null(reason) && r_f > 1)
        reason <- sprintf(paste0("final verification failed: a row of ",
                                 "A_k\u00b7z = w* is unmet by %.3e times ",
                                 "its tolerance"), r_f)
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

  if (sub)                                             # (a block)
    return(object)
  .finish(object, m, p, cond_tolerance)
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
.components <- function(A) {
  # Connected components of the bipartite graph of the exact nonzeros of A
  # (row i and column j joined if A_ij != 0); a zero row or a zero column
  # is a component of its own. They are numbered as by scipy's
  # connected_components: in the order of their first row, then of their
  # first column (k: the number of components; lab_r, lab_c: the component
  # of each row and of each column)
  m     <- nrow(A)
  n     <- ncol(A)
  nz    <- which(A != 0, arr.ind=TRUE)
  c_of  <- split(nz[, 2L], factor(nz[, 1L], levels=seq_len(m)))
  r_of  <- split(nz[, 1L], factor(nz[, 2L], levels=seq_len(n)))
  lab_r <- rep(NA_integer_, m)
  lab_c <- rep(NA_integer_, n)
  k     <- 0L
  for (i in seq_len(m)) {                              # breadth first
    if (!is.na(lab_r[i])) next
    k        <- k + 1L
    lab_r[i] <- k
    f_r      <- i
    while (length(f_r)) {
      f_c        <- unique(unlist(c_of[f_r], use.names=FALSE))
      f_c        <- f_c[is.na(lab_c[f_c])]
      lab_c[f_c] <- k
      f_r        <- unique(unlist(r_of[f_c], use.names=FALSE))
      f_r        <- f_r[is.na(lab_r[f_r])]
      lab_r[f_r] <- k
    }
  }
  i_c        <- which(is.na(lab_c))                    # zero columns
  lab_c[i_c] <- k + seq_along(i_c)
  list(k=k + length(i_c), lab_r=lab_r, lab_c=lab_c)
}
.blocks <- function(A, Z, b, lb, ub) {
  # The connected blocks of A·Z to be solved apart, or NULL. The blocks are
  # the connected components of the exact nonzeros of A·Z (no threshold)
  # that have rows and columns; its zero rows and zero columns belong to no
  # block. The scale of a block is the largest term of its rows, |b_i| +
  # (|A|·|c|)_i, c = clip(0, lb, ub) (the smallest feasible size of each
  # unknown). The model is split if the scales of two blocks differ by more
  # than .SPLIT (a block of scale 0 next to any other); otherwise, as for
  # one block or a non-diagonal Z, it is solved whole (NULL), so that a
  # model of similar blocks gives the results of one solve and is not
  # slowed by many small ones. Returns list(list(rows, columns), ...), the
  # indices of each block
  if (length(A) == 0L || any(Z - diag(diag(Z), nrow=nrow(Z)) != 0))
    return(NULL)
  A_z    <- A * rep(diag(Z) > 0.5, each=nrow(A))       # (a 0/1 mask)
  cc     <- .components(A_z)
  r_nz   <- rowSums(A_z != 0) > 0
  c_nz   <- colSums(A_z != 0) > 0
  ids    <- sort(unique(cc$lab_r[r_nz]))
  if (length(ids) < 2L)
    return(NULL)
  t      <- abs(as.numeric(b)) +
            as.numeric(abs(A_z) %*% abs(pmin(pmax(0, lb), ub)))
  scales <- vapply(ids, function(c) max(c(0, t[r_nz & cc$lab_r == c])), 0)
  if (max(scales) <= .SPLIT * max(min(scales), .Machine$double.xmin))
    return(NULL)
  lapply(ids, function(c) list(which(r_nz & cc$lab_r == c),
                               which(c_nz & cc$lab_c == c)))
}
.solve.blocks <- function(object, blocks, lb_z, ub_z, dots, cut) {
  # Solve the blocks of a split model apart and assemble it. Each block is
  # solved as a model of its own (.solve.instance with its rows, columns,
  # bounds and the diagonal of Z, r = 1, the settings and CVXR options of
  # the model): Step 1 and Step 2, with all their tolerances, at the scales
  # of its own rows and unknowns, and with the absolute singular-value
  # cutoff `cut` of the whole model. An unknown in no row takes its anchor
  # 0 clipped to its bounds (the exact minimizer, also of the whole model);
  # a zero row adds b_i^2 to rho^2 and residual^2. zhat0, zhat, z, fixed
  # and fixed_at are assembled; rank adds up; the discarded singular values
  # are joined (padded with zeros to min(m, n) - rank values); rho =
  # sqrt(sum rho_k^2 + sum b_i^2) over the zero rows; the statuses are
  # combined: the first step1 status that is not 'converged', the first
  # fallback (else 'optimal_inaccurate' if one is, else 'optimal'), the
  # solvers that ran (else the first label 'none (...)'), the retries
  # joined, polish if every block that ran a solver was polished, and the
  # largest tol_v and kkt_error; residual, bound_error and eq_error are of
  # the whole model
  A        <- object$A
  b        <- object$b
  m        <- nrow(A)
  n        <- ncol(A)
  free     <- diag(object$Z) > 0.5
  bounded  <- any(is.finite(lb_z)) || any(is.finite(ub_z))
  # unknowns in no row: the anchor 0 clipped to the bounds; fixed as by
  # Step 1 of the whole model (at a bound that excludes 0 or lb = ub, or
  # both bounds finite on one side of 0)
  z_0      <- ifelse(free, pmin(pmax(0, lb_z), ub_z), 0)
  in_F     <- (free & (lb_z < ub_z) &
               (is.infinite(lb_z) | is.infinite(ub_z) |
                ((lb_z < 0) & (ub_z > 0))))
  fixed    <- bounded & free & (!in_F | (z_0 != 0))
  fixed_at <- as.integer(fixed)
  zhat0    <- matrix(0, nrow=n, ncol=1L)
  zhat     <- matrix(z_0, ncol=1L)
  z        <- zhat
  r_out    <- rep(TRUE, m)                             # zero rows
  rank     <- 0L
  svs      <- list()
  sts      <- list()
  rhos     <- numeric(0)
  spec     <- object$spec
  spec["m"] <- list(NULL)
  spec["p"] <- list(NULL)
  for (blk in blocks) {
    R          <- blk[[1L]]
    J          <- blk[[2L]]
    s_b        <- object                               # settings, options
    s_b$A_base <- A[R, J, drop=FALSE]
    s_b$C_idx  <- c(length(R), length(J))              # all columns in x
    s_b$S_idx  <- c(length(J) + 1L, length(J))
    s_b$spec   <- spec
    s_b$bounds <- cbind(ifelse(is.infinite(lb_z[J]), NA, lb_z[J]),
                        ifelse(is.infinite(ub_z[J]), NA, ub_z[J]))
    s_b        <- do.call(.solve.instance,
                          c(list(s_b, b=b[R, , drop=FALSE], r=1L,
                                 Z=diag(diag(object$Z)[J], nrow=length(J)),
                                 final=object$final, alpha=object$alpha,
                                 slack_sign=FALSE),
                            dots, list(.sub=TRUE, .cut=cut)))
    zhat0[J, ] <- s_b$zhat0
    zhat[J, ]  <- s_b$zhat
    z[J, ]     <- s_b$z
    fixed[J]   <- s_b$fixed
    fixed_at[J] <- s_b$fixed_at
    rank       <- rank + s_b$rank
    r_out[R]   <- FALSE
    svs        <- c(svs,  list(s_b$sv_discarded))
    sts        <- c(sts,  list(s_b$status))
    rhos       <- c(rhos, if (is.null(s_b$rho)) 0 else s_b$rho)
  }
  sv                  <- sort(c(numeric(0), unlist(svs)), decreasing=TRUE)
  object$zhat0        <- zhat0
  object$zhat         <- zhat
  object$z            <- z
  object$rank         <- as.integer(rank)
  object$sv_discarded <- c(sv, rep(0, max(0L, min(m, n) - rank -
                                               length(sv))))
  object$fixed        <- fixed
  object$fixed_at     <- as.integer(fixed_at)
  object$r            <- 1L
  object$nrmse        <- .nrmse(b - A %*% z, b)
  field  <- function(key) lapply(sts, function(s) s[[key]])
  step1  <- Find(function(s) s != "converged",
                 unlist(field("step1")), nomatch="converged")
  if (isTRUE(object$final)) {
    run    <- Filter(function(s) !startsWith(as.character(s$solver), "none"),
                     sts)
    labels <- unique(vapply(run, function(s) as.character(s$solver), ""))
    fins   <- vapply(sts, function(s) as.character(s$final), "")
    fin    <- Find(function(f) startsWith(f, "fallback"), fins,
                   nomatch=if (any(fins == "optimal_inaccurate"))
                             "optimal_inaccurate" else "optimal")
    retry  <- unlist(field("retry"))
    retry  <- retry[nzchar(retry)]
    object$rho <- .norm2(c(rhos, b[r_out]))
    status <- list(step1  = step1,
                   rho    = if (bounded) "bvls" else "pinv",
                   final  = fin,
                   solver = if (length(labels))
                              paste(labels, collapse=", ") else
                              as.character(sts[[1L]]$solver),
                   retry  = if (length(retry))
                              paste(retry, collapse="; ") else NULL,
                   polish = length(run) > 0L &&
                            all(vapply(run, function(s) isTRUE(s$polish),
                                       NA)),
                   tol_v  = max(unlist(field("tol_v"))))
  } else {
    object["rho"] <- list(NULL)
    status <- list(step1  = step1,     rho    = "skipped",
                   final  = "skipped", solver = NULL,
                   retry  = NULL,      polish = NULL,
                   tol_v  = NULL)
  }
  object$residual       <- .norm2(b - A %*% z)
  status$kkt_error      <- max(unlist(field("kkt_error")))
  status$scale          <- isTRUE(object$scale)
  status$bound_error    <- max(c(lb_z - as.numeric(z), as.numeric(z) - ub_z,
                                 0))
  status["eq_error"]    <- list(if (isTRUE(object$final))
                                .norm2(unlist(field("eq_error"))) else
                                NULL)
  object$status         <- status
  object
}
.warn.range <- function(A, u, b) {
  # Warn if, in a connected block of A (its exact nonzeros), the scales of
  # the rows (|A|·|u| + |b|)_i differ by more than .RANGE: its small rows
  # are then met only to the rounding of its large ones (about eps times
  # their scale, which exceeds 1e-4 of the small rows' own terms), and
  # their fit may be inaccurate. A row counts if b_i != 0 or its terms
  # exceed the rounding level 30·eps of the block's largest row (a zero
  # total of cells at 0 is no small row)
  if (length(A) == 0L)
    return(invisible(NULL))
  cc   <- .components(A)
  lab  <- cc$lab_r
  a_u  <- as.numeric(abs(A) %*% abs(as.numeric(u)))
  b_a  <- abs(as.numeric(b))
  t    <- a_u + b_a
  top  <- numeric(cc$k)                                # largest row
  g    <- split(t, lab)
  top[as.integer(names(g))] <- vapply(g, function(v) max(c(0, v)), 0)
  use  <- (t > 0) & ((b_a > 0) |
                     (a_u > 30 * .Machine$double.eps * top[lab]))
  if (!any(use))
    return(invisible(NULL))
  low  <- rep(Inf, cc$k)                               # smallest row used
  g    <- split(t[use], lab[use])
  low[as.integer(names(g))] <- vapply(g, min, 0)
  ok   <- is.finite(low) & (low > 0)
  rate <- max(c(top[ok] / low[ok], 1))
  if (rate > .RANGE)
    warning(sprintf(paste0("the rows of a connected block of A differ in ",
                           "scale by a factor of %.1e (> %.0e): its small ",
                           "rows are met only to the rounding of its large ",
                           "ones, and their fit may be inaccurate"),
                    rate, .RANGE), call.=FALSE)
  invisible(NULL)
}
.finish <- function(object, m, p, cond_tolerance) {
  # Last part of the solve, after Step 1 and Step 2 (of every block of a
  # split model): the variable and slack parts of z, the condition numbers
  # of A, the statistics of the M rows and the sensitivity band (m, p: the
  # dimensions of X; cond_tolerance: the relative singular-value cutoff of
  # the condition numbers)
  k   <- object$C_idx[1]                               # rows    of C
  n_x <- object$C_idx[2]                               # columns of C

  # (x), (y) Variable and slack components of z
  object$x <- .reshape(object$z[seq_len(n_x), , drop=FALSE], m, p)
  object$y <- object$z[setdiff(seq_len(nrow(object$z)), seq_len(n_x)), ,
                       drop=FALSE]

  # (kappaC), (kappaB), (kappaA) Condition numbers of A itself (the cutoff
  # cond_tolerance, not rcond)
  C_canon       <- object$A[seq_len(k), , drop=FALSE]
  object$kappaC <- .cond(C_canon,                       "e", cond_tolerance)
  object$kappaB <- .cond(object$A %*% .pinv(C_canon),   "e", cond_tolerance)
  object$kappaA <- .cond(object$A,                      "e", cond_tolerance)

  # (r2_partial), (nrmse_partial) M-block-based statistics: R^2 of the M
  # rows in one scaled unit (.r2: b_M and its residuals divided by the same
  # power of 2, so that neither the mean of b_M, whose sum overflowed at
  # b_M = 1e308·(0.75, 0.6, 0.5), nor the squares overflow)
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

  # (z_lower), (z_upper) Condition-weighted sensitivity band (range-safe
  # norms: before, 0 / 0 at b = (1e-170, 1e-170) and Inf / Inf at 1e155)
  b_norm         <- .norm2(object$b)
  dz             <- if (b_norm > 0) object$kappaA *
                                    .norm2(object$b - object$A %*% object$z) /
                                    b_norm else
                    Inf
  # b = 0: unbounded, not NaN = 0·Inf
  dz_abs         <- if (is.finite(dz)) abs(object$z) * dz else
                    array(Inf, dim(object$z))
  object$z_lower <- object$z - dz_abs
  object$z_upper <- object$z + dz_abs

  # (x_lower), (x_upper), (y_lower), (y_upper)
  idx_y          <- setdiff(seq_len(nrow(object$z)), seq_len(n_x))
  object$x_lower <- .reshape(object$z_lower[seq_len(n_x), , drop=FALSE], m, p)
  object$x_upper <- .reshape(object$z_upper[seq_len(n_x), , drop=FALSE], m, p)
  object$y_lower <- object$z_lower[idx_y, , drop=FALSE]
  object$y_upper <- object$z_upper[idx_y, , drop=FALSE]

  object
}
.step2.solve <- function(A, d_0, u_hat, s_d, lb, ub, i_lb, i_ub, v, alpha,
                         solver, args=list()) {
  # min f(u - u0) s.t. A_k·u = w*, lb <= u <= ub, solved with `solver` (and
  # its CVXR options `args`) in the correction y = (u - u_hat) / s_d (u =
  # u_hat + s_d·y): A is A_k with each row divided by its terms (A_k·y =
  # 0), d_0 = (u_hat - u0) / s_d, the bounds lb[i_lb], ub[i_ub] (those
  # that a minimizer can reach, in units of u) are multiplied by s_d / v_j,
  # and for 0 < alpha < 1 the objective is divided by the sum of its
  # weights, 1 - alpha + alpha·s_d (of order 1, also for s_d = 1e9 or
  # 1e-9); returns list(status, value = y), called with named arguments
  z_cvx <- CVXR::Variable(ncol(A))
  d_cvx <- z_cvx + d_0                                 # (u - u0) / s_d
  f_obj <- if      (alpha == 0) CVXR::norm1(d_cvx)     # Lasso
           else if (alpha == 1) CVXR::sum_squares(d_cvx)
           else    ((1 - alpha) * CVXR::norm1(d_cvx) +
                    alpha * s_d * CVXR::sum_squares(d_cvx)) /
                   (1 - alpha + alpha * s_d)           # Elastic Net
  u_h   <- as.numeric(u_hat)
  c_cvx <- c(list(A %*% z_cvx == rep(0, nrow(A))),
             if (length(i_lb)) list((s_d / v[i_lb]) * z_cvx[i_lb] >=
                                    (lb[i_lb] - u_h[i_lb]) / v[i_lb]),
             if (length(i_ub)) list((s_d / v[i_ub]) * z_cvx[i_ub] <=
                                    (ub[i_ub] - u_h[i_ub]) / v[i_ub]))
  p_cvx <- CVXR::Problem(CVXR::Minimize(f_obj), c_cvx)
  .keep.rng(withCallingHandlers(                       # status is verified
    do.call(CVXR::psolve, c(list(p_cvx, solver=solver),
                            utils::modifyList(list(verbose=FALSE), args))),
    warning=function(w) if (grepl("Solution may be inaccurate",
                                  conditionMessage(w)))
                          invokeRestart("muffleWarning")))
  list(status=CVXR::status(p_cvx), value=CVXR::value(z_cvx))
}
.bvls <- function(A, b, lb, ub, free, tolerance, iteration_limit=50L,
                  U=NULL, tol_b=NULL, noise=NULL, s_x=NULL) {
  # Solve min ||b - A·z||_2 s.t. lb <= z <= ub (bounded-variable least
  # squares, Lawson-Hanson / Stark-Parker). Each pass solves the
  # least-squares problem on the free columns (in the basis U of the range
  # of A, refined once in the rows of A), steps toward it up to the first
  # blocking bound and releases the fixed component with the largest KKT
  # violation above the rounding level of its gradient. The result is
  # verified by the KKT conditions, each component against the scale of
  # the terms of its own gradient (also at a cycle). A cycle at a point
  # that fails the verification, `iteration_limit` passes or a failed
  # verification switch to the CVXR BVLS (.bvls.fallback) with a warning.
  # tol_b: the bound tolerance, a scalar or one value per component; if
  # NULL (the solve), componentwise: tolerance times the size of z_j in its
  # smallest row, min_i (|A|·|z| + |b|)_i / |a_ij| at the least-squares
  # step (0 in no row; 3.0.1: tolerance·max|b| / max|A·Z| for every
  # component, which let a cell of 1 next to 1e15 cross its bound by
  # 1.5e7), at least the rounding level of its rows, min_i e_i(z) / |a_ij|;
  # a least-squares step beyond a bound by more than tol_b is interpolated
  # to the first blocking bound; within tol_b, the step is clipped, and a
  # component whose clip changes a row of A·z by more than its rounding
  # level is fixed there and the free set solved again. noise: |U_k|·S_k·
  # |V_k|' of a truncated A (singular values discarded), whose entries
  # carry rounding noise of about eps times it (the rounding level of each
  # row then includes 30·eps·(noise·|z|)_i; NULL: A is not truncated).
  # s_x: the scale of the columns of the CVXR fallback, a scalar or one
  # value per component (NULL: 1; see .bvls.fallback)
  b        <- as.numeric(b)
  n        <- ncol(A)
  n_row    <- nrow(A)
  U        <- if (is.null(U)) diag(1, nrow=n_row) else U
  var      <- free & (lb < ub)                         # movable components
  # free set
  fs       <- var & (is.infinite(lb) | is.infinite(ub) |
                     ((lb < 0) & (ub > 0)))
  z        <- ifelse(free, pmin(pmax(0, lb), ub), 0)
  z        <- ifelse(var & !fs, ifelse(abs(lb) <= abs(ub), lb, ub),
                     z)                                # feasible start
  fixed_at <- ifelse(free & !fs, 1L, 0L)
  eps      <- .Machine$double.eps
  # column lengths (range-safe) and their ratio to the longest column
  c_n      <- .col.norms(A)
  c_w      <- ifelse(c_n > 0, c_n / max(max(c(c_n, 0)), .Machine$double.xmin),
                     1)
  # gradient per unit length of column j, w_j = ||a_j||_2 / max_k ||a_k||_2
  # (a short column with a small raw gradient can still fit b)
  g_w      <- function(z)
    as.numeric(crossprod(A, A %*% z - b)) / c_w
  v_kkt    <- function(z, g) ifelse(!var, 0,           # KKT violations
                                    ifelse(z <= lb, -g,
                                    ifelse(z >= ub,  g, abs(g))))
  e_kkt    <- function(z, g) max(c(v_kkt(z, g), 0))    # largest violation
  # every tolerance per component or row, in its own terms: t_r(z), the
  # terms of each row of A·z - b, |A|·|z| + |b|, and e_r(z), their rounding
  # level, 10·eps·(n_i + 1)·t_r(z)_i (n_i: the entries of row i above the
  # noise of A); a fixed component is released above the rounding level of
  # its gradient, f_j = (|A|'·e_r(z))_j / w_j (units of g_w), and z is
  # accepted if every violation is <= tol_j = max(tolerance·(|A|'·
  # t_r(z))_j / w_j, f_j), i.e. relative to the terms of g_j; one normwise
  # tolerance (3.0.1: tolerance·||A'b||_inf) hid the violation of a small
  # component next to large ones (3 < 4.47 for a cell of 1 in a table with
  # a cell of 1e8), and so did a normwise release threshold (10·eps·
  # ||a_j||_2·(|| |A|·|z| ||_2 + ||b||_2) / w_j = 4.4 > 1 for x = 1 in
  # x = 1, y = 1e15, 0 <= x <= 2: x stayed at 0)
  A_abs    <- abs(A)
  a_pos    <- A_abs > 0
  A_one    <- ifelse(a_pos, A_abs, 1)
  a_big    <- A_abs > max(dim(A)) * eps * max(c(A_abs, 0))
  n_r      <- rowSums(a_big) + 1
  t_r      <- function(z) as.numeric(A_abs %*% abs(z)) + abs(b)
  # the rounding level of each row also covers the rounding of its
  # unknowns, 10·eps·(|A|·sigma(z))_i (sigma_j: the size of z_j in its
  # largest row, max_i t_r(z)_i / |a_ij| over the entries above sqrt(eps)
  # of the largest of column j, 0 in no row; above n·eps·max|A|, an entry
  # of the noise of a truncated A next to 1 gave sigma_j ~ 1e16 and a level
  # above the rows' own terms, which accepted tables that missed their
  # totals), and the noise of a truncated A, 30·eps·(noise·|z|)_i, as the
  # floor fl_i of Step 2: a cell of a zero total next to 5.5 (its rows'
  # terms 0) had a gradient of 1.1e-15 from that noise, above a tolerance
  # of 0, and Step 1 'not converged' made the wrappers replace every cell
  # of the table
  a_sig    <- A_abs > sqrt(eps) * rep(.cmax0(A_abs), each=n_row)
  A_sig    <- ifelse(a_sig, A_abs, 1)
  sig      <- function(z) .cmax0(ifelse(a_sig, t_r(z) / A_sig, 0))
  nz_r     <- if (is.null(noise)) function(z) 0 else
              function(z) 30 * eps * as.numeric(noise %*% abs(z))
  e_r      <- function(z) 10 * eps * (n_r * t_r(z) +
                                      as.numeric(A_abs %*% sig(z))) + nz_r(z)
  f_j      <- function(z) as.numeric(crossprod(A_abs, e_r(z))) / c_w
  tol_j    <- function(z)
    pmax(pmax(tolerance * as.numeric(crossprod(A_abs, t_r(z))) / c_w,
              f_j(z)), .Machine$double.xmin)
  # the bound tolerance of each component: tolerance times its size in its
  # smallest row, min_i t_r(z)_i / |a_ij| (an entry of noise gives a large
  # ratio and is passed over; 0 in no row), at least the rounding level of
  # its rows, min_i e_r(z)_i / |a_ij|: a cell of a zero total (its own
  # row's terms 0) crossed 0 by rounding noise of 1e-14, which was taken as
  # a step to a bound (a re-solve per zero cell)
  min_r    <- function(v) (function(c) ifelse(is.finite(c), c, 0))(
                .cmin.inf(ifelse(a_pos, v / A_one, Inf)))
  t_b      <- if (is.null(tol_b))
                function(z) pmax(tolerance * min_r(t_r(z)), min_r(e_r(z))) else
                function(z) rep_len(tol_b, n)
  r_kkt    <- function(z, g) max(c(v_kkt(z, g) / tol_j(z), 0)) # <= 1: ok
  visited  <- character(0)
  reason   <- "iteration_limit"
  broke    <- FALSE
  k_rel    <- NA_integer_
  for (n_pass in seq_len(max(1L, iteration_limit))) {
    # least-squares step on fs, up to the first blocking bound
    while (any(fs)) {
      # refined once in the rows of A (.refine): the basis U mixes them
      # (with OpenBLAS, x_1 = 7.44 instead of 7.5 in a block of rows of 23
      # next to one of 8.2e14)
      zs     <- z
      A_F    <- A[, fs, drop=FALSE]
      P_F    <- .pinv(crossprod(U, A_F))
      zs[fs] <- as.numeric(.refine(A_F, b - A[, !fs, drop=FALSE] %*% z[!fs],
                                   function(r) P_F %*% crossprod(U, r)))
      tb     <- t_b(zs)
      lo     <- fs & (zs < lb - tb)
      hi     <- fs & (zs > ub + tb)
      if (!any(lo | hi)) {
        # within tol_b of a bound: clipped; if the clip changes a row of
        # A·z by more than its rounding level, |a_ij|·|zs_j - bound| >
        # e_r(zs)_i, also fixed there, and the free set is solved again
        # (3.0.1 left it free, the others off their optimum: rows x_1 = -1,
        # x_2 = 1, x_1 + x_2 = 0, x_3 = 1e8 and x >= 0 gave x_2 = 1
        # instead of 0.5)
        d_z   <- pmax(pmax(lb - zs, zs - ub), 0)
        out   <- fs & (colSums(A_abs * rep(d_z, each=n_row) > e_r(zs)) > 0)
        z[fs] <- pmin(pmax(zs[fs], lb[fs]), ub[fs])
        if (!any(out)) break
        fs[out]       <- FALSE
        fixed_at[out] <- n_pass
        next
      }
      t      <- rep(Inf, n)
      t[lo]  <- (lb[lo] - z[lo]) / (zs[lo] - z[lo])
      t[hi]  <- (ub[hi] - z[hi]) / (zs[hi] - z[hi])
      t_min  <- max(0, min(t))
      hit    <- t <= t_min + tolerance                 # blocking bounds
      z[fs]  <- pmin(pmax(z[fs] + t_min * (zs[fs] - z[fs]), lb[fs]), ub[fs])
      z[hit & lo]   <- lb[hit & lo]
      z[hit & hi]   <- ub[hit & hi]
      fs[hit]       <- FALSE
      fixed_at[hit] <- n_pass
    }
    # KKT conditions with the column-weighted gradient, else release the
    # largest violation above the rounding level
    g      <- g_w(z)
    kkt    <- ifelse(var & !fs & (z == lb), -g,
              ifelse(var & !fs & (z == ub),  g, -Inf))
    f_z    <- f_j(z)
    if (!any(kkt > f_z)) {
      e_z    <- e_kkt(z, g)                            # full KKT check
      r_z    <- r_kkt(z, g)
      if (r_z <= 1)
        return(list(z=matrix(z, ncol=1L), fixed=free & !fs,
                    fixed_at=as.integer(fixed_at), status="converged",
                    kkt_error=e_z))
      reason <- sprintf(paste0("KKT error %.3e, %.3g times its ",
                               "componentwise tolerance"), e_z, r_z)
      broke  <- TRUE
      break
    }
    k_rel           <- which.max(ifelse(kkt > f_z, kkt, -Inf))
    fs[k_rel]       <- TRUE
    fixed_at[k_rel] <- 0L
    key             <- paste(c(as.integer(fs), sprintf("%a", ifelse(fs, 0, z))),
                             collapse=",")
    if (key %in% visited) {
      reason          <- "cycle"
      fs[k_rel]       <- FALSE                         # last feasible point
      fixed_at[k_rel] <- n_pass
      if (r_kkt(z, g) <= 1)                            # accepted as above
        return(list(z=matrix(z, ncol=1L), fixed=free & !fs,
                    fixed_at=as.integer(fixed_at), status="converged",
                    kkt_error=e_kkt(z, g)))
      broke           <- TRUE
      break
    }
    visited         <- c(visited, key)
  }
  if (!broke) {
    fs[k_rel]       <- FALSE                           # last feasible point
    fixed_at[k_rel] <- n_pass
  }
  e_z      <- e_kkt(z, g_w(z))

  # CVXR bounded least squares on the movable components (scipy's BVLS in
  # the Python package), in the column scale s_x, else the last feasible
  # point
  out      <- tryCatch({
    fb                 <- .bvls.fallback(A[, var, drop=FALSE],
                                         b - A[, !var, drop=FALSE] %*% z[!var],
                                         lb[var], ub[var], tolerance, U,
                                         s_x=if (!is.null(s_x))
                                               rep_len(s_x, n)[var])
    z_s                <- z
    z_s[var]           <- pmin(pmax(as.numeric(fb$x), lb[var]), ub[var])
    g_s                <- g_w(z_s)
    e_s                <- e_kkt(z_s, g_s)
    r_s                <- r_kkt(z_s, g_s)
    if (r_s > 1)
      stop(sprintf("KKT error %.3e, %.3g times its componentwise tolerance",
                   e_s, r_s))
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
  list(z=matrix(z, ncol=1L), fixed=free & !fs, fixed_at=as.integer(fixed_at),
       status=paste0("not converged: ", reason), kkt_error=e_z)
}
.bvls.fallback <- function(A, b, lb, ub, tolerance, U=NULL, s_x=NULL) {
  # bounded least squares by CVXR (CLARABEL), snapped to the bounds and
  # re-solved on the free set; returns the estimate and its active mask.
  # The program is solved in v = x / s_x (s_x: the scale of each column,
  # from .solve.instance max|b| / max|A·Z| divided by d; a uniform s_x >= 1
  # is replaced by 1) with the rows divided by f_r, so that CLARABEL's
  # absolute tolerances (1e-12) apply to an order-1 problem (a per-component
  # size, sigma_j of .bvls, made CLARABEL stop with InsufficientProgress on
  # loose bounds next to small unknowns); a component within
  # tolerance·max(s_x_j, |x_j|) of a bound, in its own size (3.0.1:
  # tolerance·max(s_x_j, max|x|), of the largest components), is snapped
  # to it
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
  c_cvx <- c(if (length(i_lb)) list(x_cvx[i_lb] >= lb[i_lb] / s_x[i_lb]),
             if (length(i_ub)) list(x_cvx[i_ub] <= ub[i_ub] / s_x[i_ub]))
  p_cvx <- CVXR::Problem(CVXR::Minimize(CVXR::sum_squares(
                           (As / f_r) %*% x_cvx - b / f_r)), c_cvx)
  .keep.rng(suppressWarnings(CVXR::psolve(p_cvx, solver="CLARABEL",
                                          verbose=FALSE, tol_gap_abs=1e-12,
                                          tol_gap_rel=1e-12, tol_feas=1e-12,
                                          max_iter=500L)))
  if (!(CVXR::status(p_cvx) %in% c("optimal", "optimal_inaccurate")))
    stop(sprintf("status %s", CVXR::status(p_cvx)))
  x     <- pmin(pmax(s_x * as.numeric(CVXR::value(x_cvx)), lb), ub)
  tol_x <- tolerance * pmax(s_x, abs(x))
  at_lb <- is.finite(lb) & (x - lb <= tol_x)
  at_ub <- is.finite(ub) & (ub - x <= tol_x) & !at_lb
  x[at_lb] <- lb[at_lb]
  x[at_ub] <- ub[at_ub]
  fs    <- !(at_lb | at_ub)                            # free set
  if (any(fs)) {                                       # exact free part
    x_r     <- x
    x_r[fs] <- .lstsq(crossprod(U, A[, fs, drop=FALSE]),
                      crossprod(U, b - A[, !fs, drop=FALSE] %*% x[!fs]))
    if (all(is.finite(x_r)) && all(x_r[fs] >= lb[fs] - tol_x[fs]) &&
        all(x_r[fs] <= ub[fs] + tol_x[fs]))
      x     <- pmin(pmax(x_r, lb), ub)
  }
  list(x=x, active=ifelse(is.finite(lb) & x == lb, -1L,
                          ifelse(is.finite(ub) & x == ub, 1L, 0L)))
}
.polish <- function(A, U, w, u0, u, lb, ub, tolerance, tol_set,
                    tol_eq=NULL, tol_f=0, tol_row=0, floor_row=0) {
  # Polish a Step 2 solution u (alpha = 1) on its active set. The
  # components within `tol_set` (then sqrt(`tol_set`·`tolerance`), then
  # `tolerance`) of a finite bound are fixed at it, and u0 is projected onto
  # A·u = w on the free set. The result is kept if its bound violation and
  # the KKT sign violation are <= `tolerance`, ||A·u - w||_2 <= `tol_eq`
  # (`tolerance` if NULL; the solve passes Inf), every row satisfies
  # |A·u - w|_i <= `tol_row`·(|A|·|u| + |w|)_i + `floor_row` (a scalar, one
  # value per row or a function of u; with tol_row = 0 and floor_row = 0
  # the rows are not checked) and its objective ||u - u0||_2^2 exceeds that
  # of u by at most `tol_f`. A candidate that fails the check of the rows
  # has the components it fixed in its unmet rows (not those with lb = ub,
  # nor those whose entries there are rounding noise, <= n·eps·max|A|, n =
  # max(dim(A))) released and is projected again; then the components that
  # cross a bound by more than `tolerance` are fixed again and those whose
  # multipliers have the wrong sign are released, until an active set
  # repeats (at most 21 sets of each detection). A candidate reached by a
  # release is kept only if it meets the rows and the sign conditions at
  # the rounding level (each row within 10·n·eps of its terms plus
  # `floor_row`; each multiplier within 100·n·eps of its own terms plus the
  # largest ones, its coefficients at the rounding noise ignored), since a
  # release can also free a component that the solution keeps at its bound.
  # If none is kept, of the first candidates (of the three thresholds) that
  # failed only the rows, the one with the smallest largest ratio of a
  # row's error to its tolerance is returned, not as polished, if that
  # ratio is smaller than for u (neither meets the rows; the one closer to
  # them is kept). `tolerance` and `tol_set` are scalars or one value per
  # component (the solve: tolerance and sqrt(tolerance) times the size of
  # each unknown, at least its size in the program)
  tol_eq  <- if (is.null(tol_eq)) tolerance else tol_eq # of ||A·u - w||_2
  u_s     <- as.numeric(u)
  u0      <- as.numeric(u0)
  w       <- as.numeric(w)
  n       <- length(u_s)
  eps     <- .Machine$double.eps
  f_max   <- sum((u_s - u0)^2) + tol_f                 # not worse than u
  # relative rounding level of a candidate after a release: of its
  # multipliers (e_m) and of its rows (e_c)
  e_m     <- 100 * max(dim(A)) * eps
  e_c     <- 10  * max(dim(A)) * eps
  # ratio of each row's error to its tolerance c·(|A|·|v| + |w|) +
  # floor_row (<= 1: row met)
  A_abs   <- abs(A)
  # entries of A_k at the rounding noise (e.g. of a rank-deficient A),
  # which do not tie a component to a row
  a_tiny  <- max(dim(A)) * eps * max(c(A_abs, 0))
  fl_row  <- if (is.function(floor_row)) floor_row else
             function(v) floor_row
  chk_row <- tol_row > 0 || is.function(floor_row) ||
             any(as.numeric(floor_row) > 0)
  r_rows  <- function(v, c)
    if (chk_row) abs(as.numeric(A %*% v) - w) /
                 pmax(c * (as.numeric(A_abs %*% abs(v)) + abs(w)) +
                      fl_row(v), .Machine$double.xmin) else
                 rep(0, length(w))
  u_min   <- NULL                                      # rows unmet
  r_min   <- Inf
  B       <- crossprod(U, A)                           # A in the U_k basis
  # the middle threshold separates, e.g., a cell of 0 that SCS left at
  # 2·tolerance from a cell of 51 within tol_set (= 108) of the bound 0
  for (tol_s in list(tol_set, sqrt(tol_set * tolerance), tolerance)) {
    at_lb <- is.finite(lb) & (u_s - lb <= tol_s)
    at_ub <- is.finite(ub) & (ub - u_s <= tol_s) & !at_lb
    seen  <- character(0)                              # active sets tried
    while (length(seen) <= min(2 * n, 20)) {           # <= 21 sets
      key   <- paste(c(as.integer(at_lb), as.integer(at_ub)), collapse="")
      if (key %in% seen) break
      seen  <- c(seen, key)
      rel_c <- length(seen) > 1L                       # after a release
      # projection on fs; a near-null direction of B[, fs] (e.g. two almost
      # equal columns) can move u_F far along it, so the objective is
      # checked as well
      fs     <- !(at_lb | at_ub)                       # free set
      I      <- !fs & (lb < ub)                        # sign conditions
      u_p    <- ifelse(at_lb, lb, ifelse(at_ub, ub, u_s))
      B_F    <- B[, fs, drop=FALSE]
      sv     <- .svd(B_F)                              # fs may be empty
      k_F    <- sv$d > (max(dim(B_F)) * eps *
                        max(c(sv$d, 0)))               # cutoff of .pinv
      U_F    <- sv$u[, k_F, drop=FALSE]
      V_F    <- sv$v[, k_F, drop=FALSE]
      P_inv  <- t(t(V_F) / sv$d[k_F]) %*% t(U_F)
      u_p[fs] <- u0[fs] + P_inv %*% (crossprod(U, w - A[, !fs, drop=FALSE] %*%
                                                  u_p[!fs]) - B_F %*% u0[fs])
      lo     <- fs & (u_p < lb - tolerance)            # bound violated
      hi     <- fs & (u_p > ub + tolerance) & !lo
      if (rel_c && any(lo | hi)) {                     # fixed again
        at_lb <- at_lb | lo
        at_ub <- at_ub | hi
        next
      }
      u_c    <- pmin(pmax(u_p, lb), ub)                # verify the clipped
      if (any(lo | hi) || sum((u_c - u0)^2) > f_max)
        break
      e_ok   <- .norm2(A %*% u_c - w) <= tol_eq
      # bound multipliers mu = h - G·t >= 0 (t: free equality multipliers)
      # within `tolerance`, after a release within the rounding level of
      # their terms |u - u0| + |B|'·|y|
      y      <- crossprod(P_inv, u_p[fs] - u0[fs])     # u_F - u0_F = P'·y
      N      <- .null.space(t(U_F))                    # B_F'·N = 0
      s      <- ifelse(at_lb, 1, -1)[I]
      h      <- s * (u_p - u0 - as.numeric(crossprod(B, y)))[I]
      G      <- s * crossprod(B[, I, drop=FALSE], N)
      if (rel_c)                                       # rounding noise of G
        G    <- ifelse(abs(G) <= e_m * (abs(t(B[, I, drop=FALSE])) %*%
                                        abs(N)), 0, G)
      t_lp   <- rep(0, ncol(N))
      d      <- (abs(u_p - u0) + as.numeric(abs(t(B)) %*% abs(y)))[I]
      d      <- if (rel_c) e_m * (d + max(c(d, 0))) else
                rep_len(as.numeric(tolerance), n)[I]
      # min max(-mu / d); a first candidate first unscaled (the tolerances
      # of HiGHS are absolute: either can find a t)
      for (c_d in (if (rel_c) list(d) else list(rep(1, sum(I)), d))) {
        if (!(any(I) && ncol(N) > 0L &&
              any(h - as.numeric(G %*% t_lp) < -d)))
          break
        t_lp <- .polish.lp(G / c_d, h / c_d, t_lp)
      }
      mu     <- h - as.numeric(G %*% t_lp)
      if (!rel_c && any(mu < -d))                      # wrong signs
        break
      # rows within tol_row (first candidate) or the rounding level
      r_i    <- r_rows(u_c, if (rel_c) e_c else tol_row)
      if (e_ok && max(c(r_i, 0)) <= 1 && all(mu >= -d))
        return(list(u=matrix(u_c, ncol=1L), polished=TRUE))
      if (!rel_c && e_ok && max(c(r_i, 0)) < r_min) {
        u_min <- u_c
        r_min <- max(c(r_i, 0))
      }
      # a component fixed here, not by lb = ub, that an unmet row needs
      # (e.g. a small cell at 0 next to large ones) is released, after a
      # release also one with a wrong sign
      rel    <- colSums(A_abs[r_i > 1, , drop=FALSE] > a_tiny) > 0
      rel[I] <- rel[I] | (mu < -d)
      rel    <- rel & I
      if (!any(rel)) break
      at_lb  <- at_lb & !rel
      at_ub  <- at_ub & !rel
    }
  }
  # no first candidate meets every row: the one closest to them, if it is
  # closer than u (a rejected polish can still beat a noisy u), not as
  # polished
  if (!is.null(u_min) && r_min < max(c(r_rows(u_s, tol_row), 0)))
    return(list(u=matrix(u_min, ncol=1L), polished=FALSE))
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
.refine <- function(A, b, solve) {
  # Least-squares solution x = solve(b) of A·x ~ b, refined once: the
  # residual b - A·x of every row is solved again (iterative refinement),
  # and the correction is kept if no row's residual grows by more than its
  # rounding, 10·eps·(n_i + 1)·(|A|·|x| + |b|)_i (n_i: the nonzero
  # coefficients of row i), and x stays finite. A solve through an
  # orthonormal basis or an SVD of A mixes its rows at the rounding level
  # of the largest ones: with OpenBLAS, a block of rows of 23 next to a row
  # of 8.2e14 was met only to about eps·8.2e14 (x_1 = 7.44 instead of 7.5,
  # while the block alone was exact); the correction solves the residual
  # of each row in its own scale. It lies in the range of `solve`, e.g. a
  # minimum-norm solution stays one (solve: the linear map of a right-hand
  # side to its least-squares solution)
  eps <- .Machine$double.eps
  b   <- matrix(as.numeric(b), ncol=1L)
  x   <- solve(b)
  r_0 <- b - A %*% x
  x_1 <- x + solve(r_0)
  r_1 <- b - A %*% x_1
  t   <- as.numeric(abs(A) %*% abs(x_1)) + abs(as.numeric(b))
  n   <- rowSums(A != 0) + 1
  ok  <- all(is.finite(x_1)) &&
         all(abs(as.numeric(r_1)) <= abs(as.numeric(r_0)) + 10 * eps * n * t)
  if (ok) x_1 else x
}
.cmax0 <- function(X) {
  # largest entry of each column of X, at least 0 (numpy's max(axis=0,
  # initial=0)): 0 for a column of no rows
  if (nrow(X) == 0L) return(rep(0, ncol(X)))
  pmax(as.numeric(apply(X, 2L, max)), 0)
}
.rmax0 <- function(X) {
  # largest entry of each row of X, at least 0 (0 for a row of no columns)
  if (ncol(X) == 0L) return(rep(0, nrow(X)))
  pmax(as.numeric(apply(X, 1L, max)), 0)
}
.cmin.inf <- function(X) {
  # smallest entry of each column of X, Inf for a column of no rows
  if (nrow(X) == 0L) return(rep(Inf, ncol(X)))
  as.numeric(apply(X, 2L, min))
}
.cfmin <- function(X) {
  # smallest entry of each column of X other than NaN (numpy's fmin.reduce,
  # initial=Inf): Inf for a column of NaN only or of no rows
  if (nrow(X) == 0L) return(rep(Inf, ncol(X)))
  as.numeric(apply(X, 2L, function(v) min(c(v[!is.na(v)], Inf))))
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
