# Regression and acceptance tests for rclsp 3.1.0 (the methodology of
# pyclsp 5.1.0), ported from tests/test_clsp.py; the references are
# computed with base R (enumeration of active sets, SVD) or fixed values
source(test_path("fixtures", "bvls_cases.R"))
source(test_path("fixtures", "cases_510.R"))

# 0. Package under test
test_that("the package version is 3.1.0", {
  expect_identical(as.character(utils::packageVersion("rclsp")), "3.1.0")
})

# 1. Canonical form
test_that("the canonical form of a general problem is [C S; M 0]", {
  set.seed(1)
  C <- matrix(rnorm(8), 2L)
  M <- matrix(rnorm(12), 3L)
  S <- matrix(c(1, -1), 2L)
  b <- rnorm(5)
  c <- clsp(C=C, S=S, M=M, b=b, final=FALSE)
  expect_equal(c$A, rbind(cbind(C, S), cbind(M, 0)), ignore_attr=TRUE)
  expect_identical(as.integer(c$C_idx), c(2L, 4L))
  expect_identical(as.integer(c$S_idx), c(5L, 5L))
  expect_true(.close(c$b, b, 0) && .close(c$x, c$z[1:4], 0) &&
              .close(c$y, c$z[5], 0))
})

test_that("the canonical form of an AP problem has row and column sums", {
  X <- matrix(1:6, 2L, byrow=TRUE)
  b <- c(rowSums(X), colSums(X))
  c <- clsp(problem="ap", m=2, p=3, b=b, final=FALSE)
  expect_true(.close(c$A, .ap_matrix(2, 3), 0))
  # row-major
  expect_true(.close(c$A %*% as.numeric(t(X)), b, 1e-12))
  expect_identical(dim(c$x), c(2L, 3L))
  expect_true(.close(c$x, matrix(c$z, 2L, byrow=TRUE), 0))
})

# 2. Step 1 without bounds: zhat = (A·Z)^+ b
test_that("Step 1 is the minimum-norm solution", {
  set.seed(2)
  C <- matrix(rnorm(12), 2L)
  M <- matrix(rnorm(12), 2L)
  b <- rnorm(4)
  c <- clsp(C=C, M=M, b=b, final=FALSE)
  expect_true(.close(c$zhat, .min_norm(rbind(C, M), b)))
  expect_true(.close(c$A %*% c$zhat, b))
  c <- .ap()                                           # rank 5 of 6 rows
  expect_identical(qr(.ap_matrix(3, 3))$rank, 5L)
  expect_true(.close(c$zhat, .min_norm(.ap_matrix(3, 3), B_AP)))
  expect_true(abs(c$x[1, 1] + 5 / 3) < TOL)
})

test_that("Step 1 with Z equals the Bott-Duffin formula", {
  set.seed(3)
  A   <- matrix(rnorm(18), 3L)
  b   <- rnorm(3)
  Z   <- diag(c(1, 1, 0, 1, 1, 0))
  G   <- Z %*% crossprod(A) %*% Z
  old <- .lstsq(G, Z %*% crossprod(A, b))
  c   <- clsp(C=A, b=b, Z=Z, final=FALSE)
  expect_true(.close(c$zhat, old) && .close(c$zhat[c(3, 6)], 0))
  U   <- qr.Q(qr(matrix(rnorm(24), 6L)))
  Z   <- U %*% t(U)                                    # non-diagonal projector
  c   <- clsp(C=A, b=b, Z=Z, final=FALSE)
  expect_true(.close(c$zhat, .min_norm(A %*% Z, b)))
  expect_true(.close(Z %*% c$zhat, c$zhat))
})

# 3. rcond
test_that("rcond is a relative cutoff on the singular values of A·Z", {
  set.seed(5)
  A      <- .svd_matrix(4, 6, c(1, 1e-3, 1e-9))
  b      <- rnorm(4)
  cutoff <- sqrt(6 * .Machine$double.eps)
  c      <- clsp(C=A, b=b, final=FALSE)
  expect_true(.close(c$zhat, .tsvd(A, b, cutoff)))
  expect_lt(sqrt(sum(c$zhat^2)), 1e4)
  A      <- .svd_matrix(4, 6, c(1, 0.6, 0.3, 0.1))
  c      <- clsp(C=A, b=b, rcond=0.5, final=FALSE)
  expect_true(.close(c$zhat, .tsvd(A, b, 0.5)))
  expect_false(.close(.tsvd(A, b, 0.5), .min_norm(A, b), 1e-3))
})

# 4. Residual-sign iteration (r > 1)
test_that("r > 1 leaves consistent systems unchanged", {
  g  <- .consistent_general(7)
  x1 <- clsp(C=g$C, M=g$M, b=g$b, r=1, final=FALSE)$x
  for (r in c(2, 3, 5)) {
    c <- clsp(C=g$C, M=g$M, b=g$b, r=r, final=FALSE)
    expect_true(.close(c$x, x1))
    expect_true(.close(c$A[, 1:7] %*% c$x, g$b))
  }
  M  <- diag(9)[1, , drop=FALSE]
  xb <- clsp(problem="ap", m=3, p=3, M=M, b=c(B_AP, 0.5), r=4, final=FALSE)$x
  expect_true(.close(xb, clsp(problem="ap", m=3, p=3, M=M, b=c(B_AP, 0.5),
                              final=FALSE)$x))
})

test_that("the signs of Q do not change x, r > 1 iterates to them", {
  set.seed(8)
  C   <- matrix(rnorm(10), 2L)
  M   <- matrix(rnorm(20), 4L)
  b   <- rnorm(6)                                      # inconsistent M rows
  ref <- .sign_free_reference(C, M, b)
  for (s in list(c(1, 1, 1, 1), c(-1, -1, -1, -1), c(1, -1, 1, -1))) {
    c <- canonize(rclsp:::.clsp.object(), "", C, NULL, M, diag(s), b)
    c <- rclsp:::.solve(c, final=FALSE)
    expect_true(.close(c$x, ref))
  }
  c   <- clsp(C=C, M=M, b=b, r=3, final=FALSE)
  expect_true(.close(c$x, ref))
})

# 5. Bounds
test_that("invalid bounds signal a clspError", {
  bad <- list(c(1, 0), list(c(0, 1), c(0, 1)), c(NaN, 1), c(0, NaN), "ab",
              c("a", "b"), list(c(0, 1, 2)), list("a", 1), c(0, 1, 2),
              matrix(0, 2L, 3L))
  for (bounds in bad)
    expect_error(.ap(bounds=bounds), class="clspError")
  U <- qr.Q(qr(matrix(rnorm(54), 9L)))
  expect_error(.ap(Z=U %*% t(U), bounds=c(0, NA)),
               "bounds require a diagonal", class="clspError")
})

test_that("bounds on an AP problem give the minimum-norm solution", {
  c <- .ap()
  expect_true(abs(c$x[1, 1] + 5 / 3) < TOL)
  expect_false(any(c$fixed) || any(c$fixed_at != 0L))
  c <- .ap(bounds=c(0, NA))
  expect_true(.close(c$x, X_AP_NN) && .close(c$A %*% c$z, B_AP))
  expect_true(is.logical(c$fixed) && length(c$fixed) == ncol(c$A))
  expect_true(is.integer(c$fixed_at))
  expect_true(c$fixed[1] && c$fixed_at[1] >= 1L)
  expect_true(all(c$fixed_at[!c$fixed] == 0L) && all(c$fixed_at[c$fixed] > 0L))
  expect_true(.close(c$x_lb, 0, 0) && all(is.infinite(c$x_ub)))
  for (bounds in list(list(c(0, NA)), rep(list(c(0, NA)), 9),
                      rep(list(c(0, Inf)), 9), list(0, NULL),
                      cbind(rep(0, 9), rep(Inf, 9))))
    expect_true(.close(.ap(bounds=bounds)$x, X_AP_NN))
  # only x[1,1] >= 0
  bounds <- c(list(c(0, NA)), rep(list(c(NA, NA)), 8))
  c      <- .ap(bounds=bounds)
  ref    <- .exact_projection(.ap_matrix(3, 3), B_AP, rep(0, 9),
                              c(0, rep(-Inf, 8)), rep(Inf, 9))
  expect_true(c$x[1, 1] >= -TOL && c$fixed[1] && sum(c$fixed) == 1L)
  expect_true(.close(t(c$x), ref, 1e-6))
})

test_that("upper bounds are enforced", {
  x_free <- .ap()$x
  c      <- .ap(bounds=c(NA, 4.5))                     # inactive (max 13/3)
  expect_true(max(c$x) <= 4.5 + TOL && .close(c$x, x_free))
  c      <- .ap(bounds=c(NA, 4))                       # active on x[2:3, 2:3]
  expect_true(max(c$x) <= 4 + TOL && .close(c$A %*% c$z, B_AP))
  expect_true(.close(c$x, matrix(c(-3, 2, 2, 2, 4, 4, 2, 4, 4), 3L)))
  expect_identical(sum(c$fixed[1:9]), 4L)
})

# 6. Signed S-block slacks
test_that("slack_sign restricts the S slacks in Steps 1 and 2", {
  cases <- list(list(C=matrix(c(1, 1), 1L), S=matrix(1), M=diag(2),
                     b=c(3, 2, 2)))                    # x1 + x2 <= 3
  for (seed in c(11, 12)) {
    set.seed(seed)
    cases[[length(cases) + 1L]] <- list(C=matrix(rnorm(15), 3L),
                                        S=diag(c(1, -1, 1)),
                                        M=matrix(rnorm(20), 4L), b=rnorm(7))
  }
  for (cs in cases) {
    n   <- ncol(cs$C)
    k   <- ncol(cs$S)
    A   <- rbind(cbind(cs$C, cs$S), cbind(cs$M, matrix(0, nrow(cs$M), k)))
    opt <- .bounded_ls(A, cs$b, c(rep(-Inf, n), rep(0, k)),
                       rep(Inf, n + k))$res
    fr  <- clsp(C=cs$C, S=cs$S, M=cs$M, b=cs$b, final=FALSE)
    c   <- clsp(C=cs$C, S=cs$S, M=cs$M, b=cs$b, final=FALSE, slack_sign=TRUE)
    expect_true(all(c$z[n + seq_len(k)] >= -TOL))
    if (any(fr$z[n + seq_len(k)] < -1e-6)) expect_true(any(c$fixed[n + 1:k]))
    for (alpha in c(0, 0.5, 1)) {
      c <- clsp(C=cs$C, S=cs$S, M=cs$M, b=cs$b, alpha=alpha, slack_sign=TRUE)
      expect_true(all(c$z[c$S_idx[1]:c$S_idx[2]] >= -TOL))
      expect_lte(sqrt(sum((cs$b - c$A %*% c$z)^2)), opt + 1e-7)
    }
  }
})

# 7. Step 2
.bounded_cases <- function() {
  b_ap   <- c(1, 10, 10, 1, 10, 11)                    # totals differ
  set.seed(15)
  C      <- matrix(rnorm(18), 3L)
  M      <- matrix(rnorm(30), 5L)
  b      <- 3 * rnorm(8)
  bounds <- list(c(-0.2, 0.3), c(NA, 0.1), c(0, NA), c(-1, 1), c(NA, NA),
                 c(0.05, 0.05))
  list(list(kw=list(problem="ap", m=3, p=3, b=b_ap, bounds=c(0, NA)),
            A=.ap_matrix(3, 3), b=b_ap, lb=rep(0, 9), ub=rep(Inf, 9)),
       list(kw=list(C=C, M=M, b=b, bounds=bounds), A=rbind(C, M), b=b,
            lb=c(-0.2, -Inf, 0, -1, -Inf, 0.05),
            ub=c(0.3, 0.1, Inf, 1, Inf, 0.05)))
}

test_that("Step 2 without bounds returns zhat", {
  g <- .consistent_general(13)
  for (alpha in c(0, 0.5, 1)) {
    c <- clsp(C=g$C, M=g$M, b=g$b, alpha=alpha)
    expect_true(.close(c$z, c$zhat, 1e-6) && .close(c$A %*% c$z, g$b, 1e-6))
    expect_lt(c$rho, 1e-8)
  }
  set.seed(14)
  C    <- matrix(rnorm(8), 2L)
  M    <- matrix(rnorm(16), 4L)
  b    <- rnorm(6)
  A    <- rbind(C, M)
  rmin <- sqrt(sum((b - A %*% .min_norm(A, b))^2))
  expect_gt(rmin, 1e-3)                                # truly inconsistent
  for (alpha in c(0, 0.5, 1)) {
    c <- clsp(C=C, M=M, b=b, alpha=alpha)
    expect_true(abs(sqrt(sum((b - c$A %*% c$z)^2)) - rmin) < TOL)
    expect_true(.close(c$z, c$zhat, 1e-6) && abs(c$rho - rmin) < TOL)
  }
  expect_null(clsp(C=C, M=M, b=b, final=FALSE)$rho)
})

test_that("Step 2 attains the bounded least-squares residual", {
  for (cs in .bounded_cases()) {
    bls <- .bounded_ls(cs$A, cs$b, cs$lb, cs$ub)
    for (alpha in c(0, 0.5, 1)) {
      c <- suppressWarnings(do.call(clsp, c(cs$kw, list(alpha=alpha))))
      x <- c$z[seq_len(ncol(cs$A))]
      expect_true(all(x >= cs$lb - TOL) && all(x <= cs$ub + TOL))
      expect_lte(sqrt(sum((cs$b - c$A %*% c$z)^2)), bls$res + 1e-7)
      expect_lt(abs(c$rho - bls$res), 1e-7)
    }
    c   <- suppressWarnings(do.call(clsp, c(cs$kw, list(alpha=1))))
    ref <- .exact_projection(cs$A, as.numeric(cs$A %*% bls$z),
                             as.numeric(c$zhat0), cs$lb, cs$ub)
    expect_lte(max(abs(c$z - ref)), 1e-7)              # minimum-norm projection
  }
})

# 8. Regression without bounds: x = minimum-norm solution
test_that("x is the minimum-norm solution without bounds", {
  for (seed in c(101, 202, 303)) {
    g <- .consistent_general(seed, k=3L, l=2L, n=8L)
    A <- rbind(g$C, g$M)
    expect_true(.close(clsp(C=g$C, M=g$M, b=g$b, final=FALSE)$x,
                       .min_norm(A, g$b)))
    expect_true(.close(clsp(C=g$C, M=g$M, b=g$b, alpha=1)$x,
                       .min_norm(A, g$b), 1e-6))
  }
})

# 9. Diagnostics on a bounded AP problem
test_that("summary(), corr() and ttest() run on a bounded AP problem", {
  c   <- clsp(problem="ap", m=3, p=3, b=B_AP, bounds=c(0, NA), alpha=1)
  out <- utils::capture.output(print(summary(c)))
  expect_true(any(grepl("Bounds (x)", out, fixed=TRUE)))
  expect_s3_class(summary(c), "summary.clsp")
  expect_identical(summary(c)$x_bounds, "[0, Inf]")
  expect_identical(summary(c)$n_fixed, 1L)
  expect_length(corr(c)$rmsa_i, c$C_idx[1])
  t   <- ttest(c, sample_size=10)
  expect_true(all(c("p_one_left", "p_one_right", "p_two_sided",
                    "failures") %in% names(t)))
})

# 10. Audit regressions (one test per counterexample)
test_that("a Step 2 fallback warns and reports the residual of zhat", {
  out <- .warns(clsp(C=A_KKT, b=B_KKT, bounds=c(0, NA), alpha=1,
                     solver="NOT_INSTALLED"))
  c   <- out$value
  expect_true(any(grepl("falling back", out$msg)))
  expect_true(startsWith(c$status$final, "fallback:"))
  expect_identical(c$status$solver, "NOT_INSTALLED")
  expect_null(c$status$retry)                          # user solver: no retry
  expect_true(.close(c$z, c$zhat, 0))
  expect_true(abs(c$residual - 1) < TOL && abs(c$rho - 1) < 1e-7)
  out <- .warns(clsp(C=A_KKT, b=B_KKT, bounds=c(0, NA), alpha=1))
  c   <- out$value
  expect_length(out$msg, 0L)
  expect_true(c$status$final %in% c("optimal", "optimal_inaccurate"))
  expect_true(c$status$rho == "bvls" && c$status$step1 == "converged")
  expect_lte(c$status$eq_error, c$status$tol_v)
  expect_lt(abs(c$residual - c$rho), 1e-7)
  c   <- clsp(C=A_KKT, b=B_KKT, final=FALSE)
  expect_true(is.null(c$rho) && c$status$final == "skipped")
})

test_that("a refit replaces b and keeps the stored settings", {
  c <- clsp(C=diag(2), b=c(1, 2), final=FALSE, rcond=0.5)
  c <- rclsp:::.solve(c, b=c(3, 4))                    # final, rcond kept
  expect_true(.close(c$b, c(3, 4), 0) && .close(c$x, c(3, 4)))
  expect_true(isFALSE(c$final) && c$rcond == 0.5 && is.null(c$rho))
  expect_error(rclsp:::.solve(c, b=c(1, 2, 3)), "same number of rows",
               class="clspError")
})

test_that("ttest() is reproducible for a given seed", {
  c  <- clsp(C=matrix(1:3, 3L), b=c(1, 4, 2), final=FALSE)
  t1 <- ttest(c, sample_size=20, seed=123)
  expect_identical(ttest(c, sample_size=20, seed=123), t1)
  t2 <- ttest(c, sample_size=20, seed=999, simulate=TRUE,
              distribution="uniform")
  expect_false(identical(t1$mean_null, t2$mean_null))
  expect_error(ttest(c, distribution="cauchy"), "Unsupported",
               class="clspError")
})

test_that("ttest() and cv_alpha() restore the session's RNG state", {
  c <- clsp(C=matrix(1:3, 3L), b=c(1, 4, 2), final=FALSE)
  set.seed(42)
  u <- runif(3)
  set.seed(42)
  t <- ttest(c, sample_size=5, seed=1)
  r <- suppressWarnings(cv_alpha(c, seed=1))
  expect_identical(runif(3), u)
})

test_that("corr() refers to the fitted constraint rows", {
  c <- clsp(C=diag(2), b=c(1, 2), alpha=1)
  expect_lt(abs(corr(c)$rmsa), TOL)
  c <- clsp(C=matrix(c(1, 0, 1, 1), 2L, byrow=TRUE), b=c(1, 2), alpha=1)
  expect_lt(abs(corr(c)$rmsa - sqrt(0.5)), TOL)
})

test_that("the partial bootstrap resamples b_M - M·x", {
  c   <- suppressWarnings(clsp(C=matrix(1), M=matrix(1, 2L), b=c(0, 1, 2),
                               r=3, final=FALSE))
  e_M <- c(1, 2) - as.numeric(c$x)
  expect_lt(abs(c$nrmse_partial - sqrt(sum(e_M^2)) / sqrt(2) / 0.5), TOL)
  out <- .warns(ttest(c, sample_size=30, seed=123, partial=TRUE))
  expect_length(out$msg, 0L)
  expect_true(out$value$std_null > 0 && out$value$mean_null > 1)
  expect_true(is.finite(out$value$p_two_sided))
  c   <- clsp(C=diag(2), b=c(1, 2), final=FALSE)       # zero residual
  out <- .warns(ttest(c, sample_size=10, seed=1))
  expect_true(any(grepl("zero variance", out$msg)))
  expect_true(is.nan(out$value$p_two_sided) && is.nan(out$value$p_one_left))
  for (n in list(1, 0, 2.5, "a"))
    expect_error(ttest(c, sample_size=n), class="clspError")
})

test_that("the sensitivity bands are ordered", {
  c <- clsp(C=matrix(1, 2L), b=c(-1, -3), final=FALSE)
  expect_lt(abs(c$x[1, 1] + 2), TOL)
  expect_true(all(c$z_lower <= c$z) && all(c$z <= c$z_upper))
  expect_true(.close(c$z_upper - c$z, c$z - c$z_lower))
})

test_that("bounds must admit 0 on a coordinate excluded by Z", {
  kw <- list(C=diag(2), b=c(1, 2), Z=diag(c(1, 0)), final=FALSE)
  for (bounds in list(list(c(NA, NA), c(1, NA)), list(c(NA, NA), c(NA, -1))))
    expect_error(do.call(clsp, c(kw, list(bounds=bounds))),
                 "bounds conflict with Z", class="clspError")
  c  <- do.call(clsp, c(kw, list(bounds=list(c(NA, NA), c(-1, 1)))))
  expect_true(.close(c$x, c(1, 0)))
})

test_that("the KKT check releases a variable (2 x 2)", {
  out <- .warns(clsp(C=A_KKT, b=B_KKT, bounds=c(0, NA), final=FALSE))
  c   <- out$value
  expect_length(out$msg, 0L)
  expect_true(.close(c$x, c(1, 0)) && abs(c$residual - 1) < TOL)
  expect_identical(c$fixed, c(FALSE, TRUE))            # x[1] released
  expect_true(c$fixed_at[1] == 0L && c$fixed_at[2] > 0L)
})

test_that("BVLS attains the exact residual on 100 random problems", {
  for (seed in 0:99) {
    set.seed(seed)
    D   <- matrix(rnorm(12), 4L)
    y   <- rnorm(4)
    opt <- .bounded_ls(D, y, rep(0, 3), rep(Inf, 3))$res
    out <- .warns(clsp(C=D, b=y, bounds=c(0, NA), final=FALSE))
    gap <- sqrt(sum((y - D %*% out$value$x)^2)) - opt
    expect_length(out$msg, 0L)
    expect_true(all(out$value$x >= 0))
    expect_lte(gap, 1e-8)
  }
})

test_that("the Step 2 anchor is the unbounded minimum-norm solution", {
  set.seed(1)
  A   <- matrix(rnorm(8), 2L)
  b   <- rnorm(2)
  c   <- clsp(C=A, b=b, bounds=c(0, NA), alpha=1)
  bls <- .bounded_ls(A, b, rep(0, 4), rep(Inf, 4))
  expect_lt(abs(c$residual - bls$res), 1e-7)
  ref <- .exact_projection(A, as.numeric(A %*% c$z), rep(0, 4), rep(0, 4),
                           rep(Inf, 4))                # min ||z||^2, Az = w*
  expect_true(.close(c$z, ref, 1e-6) && .close(c$zhat0, .min_norm(A, b)))
})

test_that("alpha is a single value in [0, 1]", {
  kw <- list(C=A_KKT, b=B_KKT, bounds=c(0, NA))        # zhat0 infeasible
  c  <- do.call(clsp, kw)                              # NULL: alpha = 1
  expect_true(c$alpha == 1 && c$status$solver == "OSQP")
  for (alpha in list(c(0, 1), c(0, 0.5, 1), list(0.5), list(0, 1)))
    expect_error(do.call(clsp, c(kw, list(alpha=alpha))), "use cv_alpha()",
                 fixed=TRUE, class="clspError")
  for (alpha in list(NaN, Inf, NA, NA_real_, "0.5", -0.1, 1.5, TRUE))
    expect_error(do.call(clsp, c(kw, list(alpha=alpha))),
                 "alpha must be a single value", class="clspError")
  c  <- do.call(clsp, c(kw, list(alpha=1e-9)))         # exact endpoints
  expect_identical(c$status$solver, "CLARABEL")        # Elastic Net
})

# 11. One numerical-rank policy: A_k in Step 1, w*, Step 2 and the KKT check
test_that("unbounded and (NA, NA) bounds give identical results", {
  set.seed(16)
  cases <- list(list(A=diag(c(1, 0.1)), b=c(1, 1), kw=list(rcond=0.5)),
                list(A=diag(c(1, 1e-9)), b=c(1, 2), kw=list()),
                list(A=.svd_matrix(4, 6, c(1, 0.6, 1e-10)), b=rnorm(4),
                     kw=list()))
  for (cs in cases) for (final in c(FALSE, TRUE)) {
    c <- do.call(clsp, c(list(C=cs$A, b=cs$b, alpha=1, final=final), cs$kw))
    for (bounds in list(c(NA, NA), rep(list(c(NA, NA)), ncol(cs$A)))) {
      d <- do.call(clsp, c(list(C=cs$A, b=cs$b, alpha=1, final=final,
                                bounds=bounds), cs$kw))
      expect_identical(c$z, d$z)
      expect_identical(c$rho, d$rho)
      expect_identical(c$residual, d$residual)
      expect_identical(c$status, d$status)
    }
  }
  for (bounds in list(NULL, c(NA, NA))) {
    c <- clsp(C=diag(c(1, 0.1)), b=c(1, 1), rcond=0.5, alpha=1, bounds=bounds)
    expect_true(.close(c$x, c(1, 0)) && abs(c$rho - 1) < TOL)
    expect_true(c$rank == 1L && .close(c$sv_discarded, 0.1, 0))
    c <- clsp(C=diag(c(1, 1e-9)), b=c(1, 2), alpha=1, bounds=bounds)
    expect_true(.close(c$x, c(1, 0)) && abs(c$rho - 2) < TOL)
    expect_true(abs(c$residual - 2) < TOL)             # with the original A
    expect_true(c$rank == 1L && .close(c$sv_discarded, 1e-9, 0))
  }
  c <- .ap()
  expect_true(c$rank == 5L && length(c$sv_discarded) == 1L)
  expect_length(clsp(C=diag(2), b=c(1, 1))$sv_discarded, 0L)
})

test_that("the bounded KKT check uses A_k", {
  out <- .warns(clsp(C=diag(c(1, 0.1)), b=c(1, 1), rcond=0.5,
                     bounds=c(0, NA), alpha=1))
  c   <- out$value
  A_k <- diag(c(1, 0))                                 # s = 0.1 discarded
  g   <- crossprod(A_k, A_k %*% c$z - c$b)
  expect_length(out$msg, 0L)
  expect_true(.close(c$x, c(1, 0)) && .close(g, 0))
  expect_true(c$status$step1 == "converged" && abs(c$rho - 1) < TOL)
})

# 12. Step 1: bounded-variable least squares
test_that("the audited cycle cases converge", {
  for (cs in bvls_cases[1:3]) {
    out <- .bvls_gap(cs)
    expect_length(out$msg, 0L)
    expect_identical(out$fit$status$step1, "converged")
    expect_true(out$gap <= 1e-8 && out$viol <= 1e-9)
    expect_identical(out$fit$status$bound_error, 0)
  }
})

test_that("BVLS benchmark: 4 regimes x 50 problems", {
  for (kind in c("over_box", "under_nonnegative", "under_box",
                 "rank_deficient_box"))
    for (seed in 1000:1049) {
      out <- .bvls_gap(.bvls_case(kind, seed))
      expect_length(out$msg, 0L)
      expect_true(out$gap <= 1e-8 && out$viol <= 1e-9,
                  label=sprintf("%s, seed %d", kind, seed))
    }
})

test_that("iteration_limit switches to the CVXR BVLS fallback", {
  kw  <- list(C=A_KKT, b=B_KKT, bounds=c(0, NA), iteration_limit=1,
              final=FALSE)
  out <- .warns(do.call(clsp, kw))                     # release needs pass 2
  expect_identical(out$value$status$step1, "bvls fallback")
  expect_true(any(grepl("CVXR BVLS", out$msg)) && .close(out$value$x, c(1, 0)))
  local_mocked_bindings(.bvls.fallback=function(...) stop("disabled"))
  out <- .warns(do.call(clsp, kw))                     # fallback unavailable
  expect_true(startsWith(out$value$status$step1, "not converged"))
  expect_true(any(grepl("last feasible", out$msg)))
  expect_true(all(out$value$x >= 0) && out$value$status$bound_error == 0)
  c   <- clsp(C=diag(2), b=c(-1, 2), bounds=c(0, NA), iteration_limit=1,
              final=FALSE)
  expect_true(c$status$step1 == "converged" && .close(c$x, c(0, 2)))
})

# 13. Repeated fits (internal refits, used by corr(), ttest(), cv_alpha())
test_that("a refit with r = 1 after r = 3 equals a fresh fit", {
  C <- matrix(1)
  M <- matrix(1, 2L)
  b <- c(0, 1, 2)
  c <- clsp(C=C, M=M, b=b, r=3, final=FALSE)
  expect_identical(dim(c$A), c(3L, 3L))                # with Q
  c <- rclsp:::.solve(c, b=b, r=1)
  d <- clsp(C=C, M=M, b=b, r=1, final=FALSE)
  expect_identical(dim(c$A), dim(d$A))
  expect_true(.close(c$x, d$x, 0) && .close(c$x, 1))
  c <- rclsp:::.solve(c, r=3)
  expect_true(.close(c$x, clsp(C=C, M=M, b=b, r=3, final=FALSE)$x, 0))
})

test_that("refits keep the AP shape and drop stale M statistics", {
  c <- clsp(problem="ap", m=2, p=3, b=c(3, 6, 3, 3, 3), final=FALSE)
  b <- c(6, 12, 6, 6, 6)
  c <- rclsp:::.solve(c, b=b)
  d <- clsp(problem="ap", m=2, p=3, b=b, final=FALSE)
  expect_true(identical(dim(c$x), c(2L, 3L)) &&
              identical(dim(c$x_lower), c(2L, 3L)) && .close(c$x, d$x, 0))
  c <- clsp(C=matrix(1), M=matrix(1, 2L), b=c(0, 1, 2), final=FALSE)
  expect_true(is.finite(c$nrmse_partial) && is.finite(c$r2_partial))
  c <- rclsp:::.solve(c, C=diag(2), b=c(1, 2), Z=diag(2))
  expect_true(is.nan(c$nrmse_partial) && is.nan(c$r2_partial))
  expect_true(identical(dim(c$A), c(2L, 2L)) && is.null(c$spec$M))
})

test_that("the diagnostic refits start from A_base", {
  g <- .consistent_general(17)
  b <- g$b + c(0, 0, 0.3, -0.2, 0.1)                   # inconsistent M rows
  c <- clsp(C=g$C, M=g$M, b=b, r=3, final=FALSE)
  d <- clsp(C=g$C[-1, , drop=FALSE], M=g$M, b=b[-1], r=3, final=FALSE)
  expect_lt(abs(corr(c)$rmsa_dnrmse[1] - (d$nrmse - c$nrmse)), TOL)
  expect_identical(ttest(c, sample_size=5, seed=1, simulate=TRUE)$failures,
                   0L)
  expect_identical(dim(c$A), c(5L, 10L))
})

# 14. cv_alpha()
test_that("cv_alpha() is not informative when alpha cannot matter", {
  g     <- .consistent_general(18, k=2L, l=6L, n=7L)
  cases <- list(list(clsp(C=g$C, M=g$M, b=g$b), "no bounds"),
                list(clsp(C=g$C, b=g$b[1:2], bounds=c(0, NA)), "no M rows"),
                list(clsp(C=g$C, M=g$M[1:3, ], b=g$b[1:5], bounds=c(0, NA)),
                     "fewer M rows"),
                list(clsp(C=g$C, M=g$M, b=g$b, bounds=c(-9, 9), final=FALSE),
                     "final is False"))
  for (cs in cases) {
    out <- .warns(cv_alpha(cs[[1]], seed=1, refit=TRUE))
    r   <- out$value
    expect_true(!r$informative && r$best == 1 && length(out$msg) > 0L)
    expect_true(startsWith(r$reason, cs[[2]]))
    expect_true(all(is.nan(r$cv_rmse_mean)))           # no refits
    expect_identical(r$model$z, cs[[1]]$z)
    expect_identical(r$model$cv_alpha_result, r[setdiff(names(r), "model")])
  }
  # inactive bounds
  c   <- rclsp:::.solve(.cv_ap(0), bounds=c(-100, 100))
  r   <- suppressWarnings(cv_alpha(c, alphas=c(0, 1), folds=4, seed=1))
  expect_true(!r$informative && r$best == 1)
  expect_identical(r$reason, "all α give the same predictions")
  # nested
  # flattened
  for (kw in list(list(alphas=c(0.5, 2)), list(alphas=numeric(0)),
                  list(alphas=c(0, NA)), list(folds=1), list(folds=2.5),
                  list(alphas=list(c(0, 0.25), c(0.5, 1))),
                  list(alphas=matrix(c(0, 0.5, 0.25, 1), 2)),
                  list(alphas=list(TRUE, 0.5)),        # logical, as pyclsp
                  list(alphas=c(TRUE, FALSE))))
    expect_error(do.call(cv_alpha, c(list(c), kw)), class="clspError")
  # flat sequences
  for (a in list(c(0, 1), list(0L, 1), array(c(0, 1))))
    expect_identical(suppressWarnings(cv_alpha(c, alphas=a, folds=4,
                                               seed=1))$alpha, c(0, 1))
  expect_error(cv_alpha(rclsp:::.clsp.object()), "requires a fitted model",
               class="clspError")
})

test_that("cv_alpha() selects alpha and refits the model", {
  out <- .warns(.cv_ap(0))
  c   <- out$value
  r   <- cv_alpha(c, folds=4, seed=1)
  expect_length(out$msg, 0L)
  expect_true(r$informative && identical(r$alpha, c(0, .25, .5, .75, 1)))
  expect_gt(diff(range(r$cv_rmse_mean)), 1e-3)         # alpha matters
  expect_identical(r$best, r$alpha[which.min(r$cv_rmse_mean)])
  expect_identical(cv_alpha(c, folds=4, seed=1), r)    # deterministic (seed)
  s   <- cv_alpha(c, folds=4, seed=1, refit=TRUE)
  expect_true(s$model$alpha == r$best && s$model$cv_alpha_result$best ==
              r$best)
  expect_true(all(r$valid) && length(r$failures) == 0L)
  fits <- r$fits
  expect_length(fits, length(r$alpha) * 4L)
  expect_identical(lapply(fits, function(v) c(v$alpha, v$fold)),
                   lapply(seq_along(fits), function(i)
                     c(r$alpha[(i - 1L) %% 5L + 1L], (i - 1L) %/% 5L + 1L)))
  expect_true(all(vapply(fits, function(v) v$valid &&
                           v$solver %in% c("OSQP", "CLARABEL",
                                           ANCHOR), logical(1L))))
  r   <- suppressWarnings(cv_alpha(rclsp:::.solve(c, final=FALSE), folds=4,
                                   seed=1))
  expect_length(r$fits, 0L)
})

# 15. Fault injection (internal solver calls replaced by mocks)
test_that("a failed alpha is excluded from cv_alpha()", {
  ref   <- cv_alpha(.cv_ap(0), folds=4, seed=1)
  solve <- rclsp:::.step2.solve
  local_mocked_bindings(.step2.solve=function(..., alpha, solver) {
    if (alpha == 0) stop("injected failure")           # L1 always fails
    solve(..., alpha=alpha, solver=solver)
  })
  out   <- .warns(cv_alpha(.cv_ap(0), folds=4, seed=1))
  r     <- out$value
  expect_identical(r$valid, c(FALSE, TRUE, TRUE, TRUE, TRUE))
  expect_identical(lapply(r$failures, function(v) c(v$alpha, v$fold)),
                   lapply(1:4, function(f) c(0, f)))
  expect_true(all(vapply(r$failures, function(v)
                    startsWith(v$reason, "final: fallback"), logical(1L))))
  expect_true(any(grepl("α = [0.0] invalid", out$msg, fixed=TRUE)))
  expect_true(is.nan(r$cv_rmse_mean[1]) && is.na(r$cv_rmse_sd[1]))
  expect_identical(r$cv_rmse_mean[-1], ref$cv_rmse_mean[-1])
  expect_true(r$informative)
  expect_identical(r$best, r$alpha[which.min(r$cv_rmse_mean)])
  out   <- .warns(cv_alpha(.cv_ap(0), alphas=c(0, 1), folds=4, seed=1))
  expect_true(!out$value$informative && out$value$reason == "one valid α")
  expect_true(out$value$best == 1 && length(out$msg) == 2L)
})

test_that("a failed fold fit is retried with CLARABEL", {
  solve <- rclsp:::.step2.solve
  state <- new.env()
  state$n <- 0L
  # the first fold fit fails: both CLARABEL tries of Step 2 (the second
  # with static_regularization_constant = 1e-12, 5.1.0), then the refit
  # with solver = "CLARABEL" succeeds
  local_mocked_bindings(.step2.solve=function(..., alpha, solver) {
    if (alpha == 0) {
      state$n <- state$n + 1L
      if (state$n %% 3L != 0L) stop("injected failure")
    }
    solve(..., alpha=alpha, solver=solver)
  })
  ref <- suppressWarnings(cv_alpha(.cv_ap(0), folds=4, seed=1))
  out <- .warns(cv_alpha(.cv_ap(0), folds=4, seed=1))
  expect_length(out$msg, 0L)
  expect_true(all(out$value$valid) && length(out$value$failures) == 0L)
  for (v in out$value$fits) if (v$alpha == 0)
    expect_true(startsWith(v$retry, "CLARABEL: final: fallback"))
  local_mocked_bindings(.step2.solve=function(...) stop("injected failure"))
  out <- .warns(cv_alpha(.cv_ap(0), folds=4, seed=1, refit=TRUE))
  r   <- out$value
  expect_true(!any(r$valid) && length(r$failures) == 20L)
  expect_true(!r$informative && r$reason == "no valid α")
  expect_true(is.nan(r$best) && all(is.nan(r$cv_rmse_mean)))
  expect_true(any(grepl("not informative", out$msg)) && r$model$alpha == 1)
})

test_that("the reduced free-column problems keep the columns of A_k", {
  out <- .warns(clsp(C=A_RED, b=B_RED, bounds=list(c(0, 0), c(0, NA)),
                     tolerance=1e-12, final=FALSE))
  c   <- out$value
  expect_length(out$msg, 0L)
  expect_identical(c$status$step1, "converged")
  expect_true(.close(c$x / c(1, 1e8), c(0, 1)))
  expect_true(c$residual < TOL && c$status$kkt_error <= 1e-12)
  for (eps in c(1e-6, 1e-8, 1e-9)) {                   # default tolerance
    c <- clsp(C=matrix(c(1, eps), 1L), b=1, bounds=list(c(0, 0), c(0, NA)),
              final=FALSE)
    expect_true(c$status$step1 == "converged" && c$residual < TOL)
    expect_lt(abs(c$x[2, 1] * eps - 1), TOL)
  }
  out <- .warns(clsp(C=A_RED, b=B_RED, bounds=list(c(0, 0), c(0, NA)),
                     tolerance=1e-12))
  c   <- out$value
  expect_true(c$rho < TOL && c$residual < TOL)         # target: exact fit
  if (startsWith(c$status$final, "fallback")) {
    expect_true(length(out$msg) > 0L && .close(c$z, c$zhat, 0))
  } else {
    expect_true(c$status$final %in% c("optimal", "optimal_inaccurate"))
  }
})

test_that("a failed KKT verification uses the fallback", {
  kw  <- list(C=A_KKT, b=B_KKT, bounds=c(0, NA), final=FALSE)
  local_mocked_bindings(.pinv=function(x) matrix(0, ncol(x), nrow(x)))
  out <- .warns(do.call(clsp, kw))                     # wrong reduced solves
  c   <- out$value
  expect_true(c$status$step1 == "bvls fallback" && .close(c$x, c(1, 0)))
  expect_true(any(grepl("KKT error", out$msg) & grepl("CVXR BVLS", out$msg)))
  expect_lte(c$status$kkt_error, c$tolerance)
  local_mocked_bindings(.bvls.fallback=function(...) stop("disabled"))
  out <- .warns(do.call(clsp, kw))
  c   <- out$value
  expect_true(startsWith(c$status$step1, "not converged: KKT error"))
  expect_true(any(grepl("last feasible", out$msg)))
  expect_true(c$status$kkt_error > c$tolerance && all(c$x >= 0))
})

test_that("c(0, NA)-bounded unconstrained KKT error is recorded", {
  expect_lt(clsp(C=A_KKT, b=B_KKT, final=FALSE)$status$kkt_error, TOL)
})

test_that("Ridge solutions are accurate and retried with CLARABEL", {
  for (cs in bvls_cases[4:8]) {                        # former gaps, fallbacks
    n   <- ncol(cs$A)
    opt <- .bounded_ls(cs$A, cs$b, rep(cs$lo, n), rep(cs$hi, n))$res
    out <- .warns(clsp(C=cs$A, b=cs$b, bounds=c(cs$lo, cs$hi), alpha=1))
    c   <- out$value
    expect_length(out$msg, 0L)
    expect_identical(c$status$final, "optimal")
    expect_lte(sqrt(sum((cs$b - cs$A %*% c$z)^2)) - opt, 1e-8)
    expect_true(c$status$solver %in% c("OSQP", "CLARABEL", ANCHOR))
  }
  kw    <- list(C=A_KKT, b=B_KKT, bounds=c(0, NA), alpha=1)
  c     <- do.call(clsp, kw)
  expect_true(c$status$solver == "OSQP" && is.null(c$status$retry))
  solve <- rclsp:::.step2.solve
  local_mocked_bindings(.step2.solve=function(..., solver) {
    if (solver == "OSQP") stop("injected failure")
    solve(..., solver=solver)
  })
  out   <- .warns(do.call(clsp, kw))
  c     <- out$value
  expect_true(length(out$msg) == 0L && c$status$final == "optimal")
  expect_identical(c$status$solver, "CLARABEL")
  expect_true(startsWith(c$status$retry, "OSQP: SolverError"))
  expect_true(abs(c$residual - 1) < TOL && .close(c$x, c(1, 0), 1e-7))
  prt   <- utils::capture.output(print(summary(c)))
  expect_true(any(grepl("Step 2 retry", prt)) &&
              any(grepl("OSQP: SolverError", prt)))
  expect_false(any(grepl("Step 2 retry",
                         utils::capture.output(print(summary(
                           clsp(C=diag(2), b=c(1, 2))))))))
  local_mocked_bindings(.step2.solve=function(...) stop("injected failure"))
  out   <- .warns(do.call(clsp, kw))
  expect_true(length(out$msg) > 0L &&
              startsWith(out$value$status$final, "fallback"))
  expect_true(out$value$status$solver == "CLARABEL" &&
              !is.null(out$value$status$retry))
})

test_that("an inaccurate OSQP solution is retried or kept if verified", {
  kw    <- list(C=A_KKT, b=B_KKT, bounds=c(0, NA), alpha=1)
  solve <- rclsp:::.step2.solve
  local_mocked_bindings(.step2.solve=function(..., solver) {
    out <- solve(..., solver=solver)
    if (solver == "OSQP") out$status <- "optimal_inaccurate"
    out
  })
  out   <- .warns(do.call(clsp, kw))                   # retried: CLARABEL
  c     <- out$value
  expect_length(out$msg, 0L)
  expect_true(c$status$final == "optimal" && c$status$solver == "CLARABEL")
  expect_identical(c$status$retry, "OSQP: status optimal_inaccurate")
  expect_true(.close(c$x, c(1, 0), 1e-7))
  local_mocked_bindings(.step2.solve=function(..., solver) {
    if (solver == "CLARABEL") stop("injected failure")
    out <- solve(..., solver=solver)
    out$status <- "optimal_inaccurate"
    out
  })
  out   <- .warns(do.call(clsp, kw))                   # kept: verified OSQP
  c     <- out$value
  expect_length(out$msg, 0L)
  expect_true(c$status$final == "optimal_inaccurate" &&
              c$status$solver == "OSQP" && .close(c$x, c(1, 0), 1e-7))
  # both CLARABEL tries (the second with static_regularization_constant =
  # 1e-12) failed (5.1.0)
  expect_identical(c$status$retry, paste0("OSQP: status optimal_inaccurate; ",
                                          "CLARABEL: SolverError: injected ",
                                          "failure"))
})

test_that("corr() and ttest() count the failed refits", {
  g   <- .consistent_general(19, k=3L, l=4L, n=5L)
  # Step 2 solved
  c   <- clsp(C=g$C, M=g$M, b=g$b, bounds=c(-0.25, 0.25))
  expect_true(startsWith(c$status$solver, "OSQP") ||
              c$status$solver == "CLARABEL")
  out <- .warns(list(corr(c), ttest(c, sample_size=5, seed=1, simulate=TRUE)))
  expect_length(out$msg, 0L)
  expect_true(out$value[[1]]$failures == 0L && out$value[[2]]$failures == 0L)
  local_mocked_bindings(.step2.solve=function(...) stop("injected failure"))
  out <- .warns(corr(c, reset=TRUE))
  expect_true(length(out$msg) == 1L &&
              startsWith(out$msg, "corr(): 3 of 3 refits failed"))
  expect_true(out$value$failures == 3L && length(out$value$rmsa_i) == 3L)
  out <- .warns(ttest(c, sample_size=5, seed=1, simulate=TRUE, reset=TRUE))
  expect_true(length(out$msg) == 1L &&
              startsWith(out$msg, "ttest(): 5 of 5 refits failed"))
  expect_identical(out$value$failures, 5L)
  expect_identical(ttest(c, sample_size=5, seed=1)$failures, 0L)
})

# 16. Column scaling
test_that("scale = TRUE solves the badly scaled reduced problem", {
  kw  <- list(C=A_RED, b=B_RED, bounds=list(c(0, 0), c(0, NA)))
  # s = 1e-8: Step 2 in v = u / s_u (3.0.0)
  out <- .warns(do.call(clsp, kw))
  expect_true(isFALSE(out$value$status$scale) &&
              isFALSE(out$value$scale))
  if (!startsWith(out$value$status$final, "fallback"))
    expect_true(.close(out$value$x / c(1, 1e8), c(0, 1)))
  out <- .warns(do.call(clsp, c(kw, list(scale=TRUE))))
  c   <- out$value
  expect_length(out$msg, 0L)
  expect_true(c$status$final %in% c("optimal", "optimal_inaccurate"))
  expect_true(isTRUE(c$status$scale) && c$rank == 1L)
  expect_true(.close(c$x / c(1, 1e8), c(0, 1)))
  expect_true(c$residual < TOL && c$rho < TOL)
  c   <- rclsp:::.solve(c, b=B_RED)                    # stored setting
  expect_true(isTRUE(c$scale) && isTRUE(c$status$scale))
  out <- .warns(rclsp:::.solve(c, scale=FALSE))
  expect_true(isFALSE(out$value$status$scale))
  U   <- qr.Q(qr(matrix(rnorm(54), 9L)))
  expect_error(.ap(Z=U %*% t(U), scale=TRUE), "scale requires a diagonal",
               class="clspError")
})

test_that("scale = TRUE keeps the bounded fit", {
  for (cs in .bounded_cases()) {
    c0 <- suppressWarnings(do.call(clsp, cs$kw))
    o1 <- .warns(do.call(clsp, c(cs$kw, list(scale=TRUE))))
    c1 <- o1$value
    x  <- c1$z[seq_len(ncol(cs$A))]
    expect_length(o1$msg, 0L)
    expect_lte(abs(c1$residual - c0$residual), 1e-8)
    expect_true(all(x >= cs$lb) && all(x <= cs$ub))
    expect_identical(c1$kappaA, c0$kappaA)             # original A
  }
  c0 <- clsp(problem="ap", m=3, p=3, b=B_AP, bounds=c(0, NA))
  c1 <- clsp(problem="ap", m=3, p=3, b=B_AP, bounds=c(0, NA), scale=TRUE)
  expect_true(.close(c1$x, c0$x, 1e-7) && all(c1$x >= 0))
  expect_true(.close(c1$zhat0, c0$zhat0) && c1$rank == c0$rank)
})

# 17. Constant b, non-finite inputs
test_that("r > 1 with a constant b stops without warnings", {
  # sd(b) = 0
  kw  <- list(C=matrix(1, 1L, 2L), M=diag(2), b=rep(1, 3))
  out <- .warns(do.call(clsp, c(kw, list(r=5))))
  c   <- out$value
  expect_length(out$msg, 0L)
  expect_true(c$r == 2L && c$r_max == 5L && is.infinite(c$nrmse))
  expect_true(is.nan(c$r2_partial) && all(is.finite(c$x)))
  expect_true(c$status$final %in% c("optimal", "optimal_inaccurate"))
  out <- .warns(do.call(clsp, c(kw, list(r=1))))
  expect_true(length(out$msg) == 0L && out$value$r == 1L &&
              is.infinite(out$value$nrmse))
  out <- .warns(clsp(r=5, C=matrix(1, 1L, 2L), M=diag(2), b=c(1, 1, 2)))
  expect_true(length(out$msg) == 0L && out$value$r == 3L &&
              is.finite(out$value$nrmse))
})

test_that("non-finite inputs signal a clspError", {
  C    <- diag(2)
  S    <- matrix(c(1, -1), 2L)
  M    <- diag(2)
  base <- list(C=C, S=S, M=M, b=rep(1, 4), final=FALSE)
  bad  <- function(a, i, v) { a[i] <- v; a }
  for (kw in list(list(C=bad(C, 1, NaN)), list(S=bad(S, 2, Inf)),
                  list(M=bad(M, 4, -Inf)), list(b=bad(rep(1, 4), 3, NA)),
                  list(Z=bad(diag(3), 9, NaN))))
    expect_error(do.call(clsp, utils::modifyList(base, kw)), "must be finite",
                 class="clspError")
  c    <- do.call(clsp, base)
  expect_error(rclsp:::.solve(c, b=c(1, Inf, 1, 1)), "must be finite",
               class="clspError")
})

# 18. Step 2 anchor shortcut and polish
test_that("a feasible anchor is returned without a solver", {
  kw <- list(C=matrix(c(1, 2), 1L), b=5, bounds=list(c(0, 1), c(0, NA)))
  local_mocked_bindings(.step2.solve=function(...) stop("injected failure"))
  for (alpha in c(0, 0.5, 1)) {                        # zhat0 = (1, 2)
    out <- .warns(do.call(clsp, c(kw, list(alpha=alpha))))
    c   <- out$value
    expect_true(length(out$msg) == 0L && .close(c$x, c(1, 2), 1e-9))
    expect_true(c$status$final == "optimal" && is.null(c$status$retry))
    expect_true(c$status$solver == ANCHOR && c$status$eq_error < TOL)
    expect_false(c$status$polish)
  }
  g  <- .consistent_general(13)                        # unbounded: exact no-op
  for (alpha in c(0, 0.5, 1)) {
    c <- clsp(C=g$C, M=g$M, b=g$b, alpha=alpha)
    expect_true(identical(c$z, c$zhat) && c$status$solver == ANCHOR)
  }
  c  <- clsp(C=matrix(c(1, 2), 1L), b=3, bounds=c(0, NA), scale=TRUE)
  expect_true(identical(c$z, c$zhat0) && c$status$solver == ANCHOR)
})

test_that("an infeasible anchor is projected exactly (polish)", {
  kw <- list(C=matrix(c(1, 2), 1L), b=5, bounds=list(c(0, 0.5), c(0, NA)),
             alpha=1)                                  # z* = (0.5, 2.25)
  for (s in list(list(), list(solver="CLARABEL"))) {
    out <- .warns(do.call(clsp, c(kw, s)))
    c   <- out$value
    expect_true(length(out$msg) == 0L && isTRUE(c$status$polish))
    expect_true(.close(c$x, c(0.5, 2.25), 1e-13) && c$status$eq_error < 1e-13)
    expect_true(c$status$solver != ANCHOR)
  }
  c  <- clsp(C=matrix(1, 1L, 3L), b=3, bounds=list(c(NA, 0.5),
                                                  c(NA, 1.25 + 1e-6),
                                                  c(NA, NA)))
  expect_true(isTRUE(c$status$polish) &&
              .close(c$x, c(0.5, 1.25, 1.25), 1e-13))
  for (kind in c("over_box", "under_nonnegative", "under_box",
                 "rank_deficient_box"))
    for (seed in 1000:1009) {
      cs  <- .bvls_case(kind, seed)
      n   <- ncol(cs$A)
      c   <- clsp(C=cs$A, b=cs$b, bounds=c(cs$lo, cs$hi), alpha=1)
      ref <- .exact_projection(cs$A, as.numeric(cs$A %*% c$zhat),
                               as.numeric(c$zhat0), rep(cs$lo, n),
                               rep(cs$hi, n))
      expect_identical(c$status$polish, c$status$solver != ANCHOR)
      expect_lte(max(abs(c$z - ref)), 1e-12)
    }
  c  <- do.call(clsp, utils::modifyList(kw, list(alpha=0.5)))
  # exact for alpha < 1 too (5.1.0; 3.0.1: not applied, polish FALSE)
  expect_true(isTRUE(c$status$polish) && .close(c$x, c(0.5, 2.25), 1e-13))
  expect_null(do.call(clsp, utils::modifyList(kw,
                                              list(final=FALSE)))$status$polish)
})

test_that("the exact polish meets small blocks next to large ones", {
  # two independent blocks, 3 next to 2e8: the solver meets the KKT
  # conditions relative to the large terms, and the small block was off
  # by 0.67 at alpha = 0.35 ('optimal', no warning); the exact polish
  # (alpha < 1) and the alpha = 1 polish return the block's own optimum,
  # (1.5, 1.5)
  A  <- rbind(c(1, 1, 0, 0), c(0, 0, 1, 1))
  kw <- list(C=A, b=c(3, 2e8),
             bounds=list(c(0, 2), c(0, NA), c(0, 0), c(0, 3e8)))
  for (s in list(list(), list(solver="CLARABEL"), list(solver="SCS")))
    for (alpha in c(0, 0.1, 0.35, 0.5, 0.9, 1)) {
      out <- .warns(do.call(clsp, c(kw, list(alpha=alpha), s)))
      c   <- out$value
      tag <- paste(c(unlist(s), alpha, c$status$final, out$msg),
                   collapse=" ")
      expect_true(length(out$msg) == 0L && c$status$final == "optimal",
                  info=tag)
      expect_true(.close(c$x[1:2], c(1.5, 1.5), 1e-12), info=tag)
      expect_true(isTRUE(c$status$polish), info=tag)
    }
  # 2e14 with x <= 1 (z* = (1, 2)): tolerances in the scale of the large
  # terms (10·n·eps·s_u = 1.8 for a cell, 30·eps·||b|| = 1.3 for a row)
  # put y on its anchor 1.5 and missed x + y = 3 by 0.5; every row, cell
  # and condition is now held to its own terms, also next to 1000
  # columns fixed at 0 (n = 1004) at 2e12
  kw <- list(C=A, b=c(3, 2e14),
             bounds=list(c(0, 1), c(0, NA), c(0, 0), c(0, 3e14)))
  for (alpha in c(0, 0.35, 0.5, 0.9)) {
    out <- .warns(do.call(clsp, c(kw, list(alpha=alpha))))
    c   <- out$value
    expect_true(length(out$msg) == 0L && isTRUE(c$status$polish),
                info=alpha)
    expect_true(.close(c$x[1:2], c(1, 2), 1e-12), info=alpha)
  }
  kw <- list(C=cbind(A, matrix(0, 2L, 1000L)), b=c(3, 2e12),
             bounds=c(list(c(0, 1), c(0, NA), c(0, 0), c(0, 3e12)),
                      rep(list(c(0, 0)), 1000L)))
  for (alpha in c(0, 0.5)) {
    out <- .warns(do.call(clsp, c(kw, list(alpha=alpha))))
    c   <- out$value
    expect_true(length(out$msg) == 0L && isTRUE(c$status$polish),
                info=alpha)
    expect_true(.close(c$x[1:2], c(1, 2), 1e-12), info=alpha)
  }
  # a zero column sum of a 2 x 3 table at alpha = 0 (A_k a truncated SVD
  # of rank 4): the simplex-like step was refused for noise of 1.7e-16 in
  # the row of the two cells fixed at 0, and the solver's 9.3e-13 off a
  # bound was kept; z* = (0, 2, 6, 0, 0, 2), unique
  out <- .warns(clsp(problem="ap", m=2, p=3, b=c(8, 2, 0, 2, 8),
                     bounds=c(0, NA), alpha=0))
  c   <- out$value
  expect_true(length(out$msg) == 0L && isTRUE(c$status$polish))
  expect_true(.close(t(c$x), c(0, 2, 6, 0, 0, 2), 1e-12))
  # a tiny alpha: the step's part (1 - alpha)/(2·alpha)·s, of 5e11 at
  # alpha = 1e-12, cancelled against the anchor (x3, x4 split by 1.8e-4);
  # the tie of the equal columns x3, x4 is now exact (z* = (7.5, 4, 3.75,
  # 3.75))
  kw <- list(C=rbind(c(1, 2, 1, 1, 0, 0, 0), c(0, 2, 2, 2, 0, 0, 0),
                     c(0, 0, 0, 0, 1, 2, 2)),
             b=c(23, 23, 8246328410),
             bounds=c(list(c(NA, NA), c(0, 4)), rep(list(c(0, NA)), 5L)))
  for (s in list(list(), list(solver="SCS")))
    for (alpha in c(1e-12, 1e-8, 1e-6)) {
      out <- .warns(do.call(clsp, c(kw, list(alpha=alpha), s)))
      c   <- out$value
      tag <- paste(c(unlist(s), alpha), collapse=" ")
      expect_true(length(out$msg) == 0L && isTRUE(c$status$polish),
                  info=tag)
      expect_true(.close(c$x[1:4], c(7.5, 4, 3.75, 3.75), 1e-12), info=tag)
    }
  # 8.2e15: the clipped anchor missed both rows of 23 by 5.8 and was
  # returned as 'none (anchor feasible)', since every row was held only
  # to the floor 30·eps·||b||_2 = 55 (which also counted the row
  # 2·(x_2 + x_3 + x_4) = 23 as held at 0); every row is now held to its
  # own terms, and the least-squares solves of Step 1 are refined in the
  # rows (with OpenBLAS, zhat met the rows of 23 only to eps·L); z* is
  # (7.5, 4, 3.75, 3.75) for every alpha > 0 and every L
  kw$b <- c(23, 23, 8246328410e6)
  for (alpha in c(0.35, 1)) {
    out <- .warns(do.call(clsp, c(kw, list(alpha=alpha))))
    c   <- out$value
    expect_true(length(out$msg) == 0L && c$status$final == "optimal",
                info=alpha)
    expect_true(c$status$solver != ANCHOR, info=alpha)
    expect_true(.close(c$x[1:4], c(7.5, 4, 3.75, 3.75), 1e-12), info=alpha)
    expect_true(.close(kw$C[1:2, ] %*% c$zhat, c(23, 23), 1e-12),
                info=alpha)
  }
  # from a verified point that is not optimal (as in the next test, at
  # alpha = 0.5), the polish reaches z* = (0.5, 2.25)
  kw    <- list(C=matrix(c(1, 2), 1L), b=5,
                bounds=list(c(0, 0.5), c(0, NA)), alpha=0.5)
  y     <- .in_y(kw, c(0, 2.5))
  solve <- rclsp:::.step2.solve
  out   <- with_mocked_bindings(.warns(do.call(clsp, kw)),
                                .step2.solve=function(...) {
                                  out       <- solve(...)
                                  out$value <- matrix(y, ncol=1L)
                                  out
                                })
  c     <- out$value
  expect_true(length(out$msg) == 0L && isTRUE(c$status$polish))
  expect_true(.close(c$x, c(0.5, 2.25), 1e-13))
})

test_that("a polish that fails the KKT signs is repaired exactly", {
  kw  <- list(C=matrix(c(1, 2), 1L), b=5, bounds=list(c(0, 0.5), c(0, NA)),
              alpha=1)
  y   <- .in_y(kw, c(0, 2.5))
  local_mocked_bindings(.step2.solve=function(...)     # verified, not optimal
    list(status="optimal", value=matrix(y, ncol=1L)))
  out <- .warns(do.call(clsp, kw))
  c   <- out$value
  expect_true(length(out$msg) == 0L && c$status$final == "optimal")
  # the active-set polish: the KKT signs fail; the exact polish then
  # repairs it (5.0.1: the solver result (0, 2.5) kept, polish FALSE)
  expect_true(isTRUE(c$status$polish) && .close(c$x, c(0.5, 2.25), 1e-13))
})

test_that("ttest() with a constant b returns NaN p-values", {
  c <- clsp(C=matrix(1, 1L, 2L), M=diag(2), b=rep(1, 3))
  for (kw in list(list(), list(partial=TRUE), list(simulate=TRUE),
                  list(simulate=TRUE, partial=TRUE))) {
    out <- .warns(do.call(ttest, c(list(c, sample_size=5, seed=1), kw)))
    expect_length(out$msg, 1L)
    expect_true(grepl("not finite", out$msg))
    expect_true(all(is.nan(unlist(out$value[c("p_one_left", "p_one_right",
                                              "p_two_sided")]))))
    expect_true(is.infinite(out$value$nrmse))
  }
})

test_that("ttest() computes the right tail directly", {
  # p_one_right was 1 - p_one_left, which is 0 for a large t (in pyclsp,
  # t = 12.9 and P(T >= t) = 5.6e-37; found in an external review)
  c <- clsp(C=rbind(c(1, 1, 1), c(.2, -.1, -.1)), b=c(3, .6),
            bounds=c(0, 4), rcond=.2)
  t <- ttest(c, sample_size=2000, seed=8)
  expect_true(t$p_one_right > 0 && t$p_one_right < 1e-30)
  expect_true(.all_close(t$p_two_sided, 2 * t$p_one_right, rtol=1e-9,
                         atol=0))
  expect_true(.all_close(t$p_one_left, 1))
})

# 19. Verification of the clipped anchor and soft zero-diagonal rows
test_that("the clipped anchor is verified", {
  # zhat0 ~ (1/c0, .) is within tol of the bound x1 = 0, but clipping it to
  # 0 costs c0 · 1/c0 = 1 in the fit: the shortcut must not apply
  for (c0 in c(1e8, 1e9, 1e12)) for (alpha in c(0, 0.5, 1)) {
    out <- .warns(clsp(C=matrix(c(c0, 1), 1L), b=1,
                       bounds=list(c(0, 0), c(NA, NA)), alpha=alpha))
    s   <- out$value$status
    expect_true(s$solver != ANCHOR)
    expect_true(s$eq_error <= s$tol_v && out$value$residual <= s$tol_v)
    # CLARABEL (alpha = 0) may be optimal_inaccurate in R
    expect_true((s$final %in% c("optimal", "optimal_inaccurate")) !=
                (length(out$msg) > 0L))
    expect_true(.close(out$value$x, c(0, 1), 2e-4))    # zhat = (0, 1)
  }
})

test_that("zero-diagonal rows are appended without merging", {
  # x11 = 3 (M) and x11 = 0 (zero diagonal) are both least-squares rows
  b <- c(2, 2, 2, 2, 3)
  c <- clsp(problem="ap", b=b, M=diag(4)[1, , drop=FALSE], m=2, p=2,
            zero_diagonal=TRUE)
  expect_identical(nrow(c$A), 4L + 1L + 2L)
  expect_true(.close(c$x, matrix(c(1.2, 1.1, 1.1, 0.6), 2L), 1e-9))
  c <- clsp(problem="ap", b=c(b, 1), M=diag(4)[c(1, 1), ], m=2, p=2)
  d <- clsp(problem="ap", b=c(b[1:4], 2 * sqrt(2)),
            M=sqrt(2) * diag(4)[1, , drop=FALSE], m=2, p=2)
  expect_true(nrow(c$A) == 6L && .close(c$x, d$x, 1e-9))
})

test_that("a clspError carries its class and message", {
  e <- tryCatch(clsp(b=1), clspError=function(e) e)
  expect_s3_class(e, c("clspError", "error", "condition"))
  expect_identical(conditionMessage(e),
                   "At least one of C, M, m, or p must be provided.")
  expect_error(clsp(problem="ap", b=1:6, m=3), "At least one of C, M",
               class="clspError")
  expect_error(clsp(problem="ap", b=1:7, M=matrix(1, 1L, 9L), m=3),
               "Both m and p", class="clspError")
  expect_error(clsp(problem="ap", b=1:6, m=3, p=3, i=2), "divisible",
               class="clspError")
  expect_error(clsp(problem="cmls", C=diag(2), b=1:2), "Both C and M",
               class="clspError")
  expect_error(clsp(C=diag(2), b=1:2, r=0), "r must be", class="clspError")
  expect_error(clsp(C=diag(2), b=1:3), "same number of rows",
               class="clspError")
  expect_error(clsp(C=diag(2), b=1:2, Z=diag(3)), "Matrix Z must be",
               class="clspError")
})

test_that("corr() of a single constraint row (empty refit)", {
  # deleting the only row leaves an empty system: rmsa_i is undefined and
  # the correlogram is empty (as in pyclsp), not an SVD error
  m <- clsp(C=matrix(c(1, 1), nrow=1L), b=1)
  r <- expect_no_warning(corr(m))
  expect_length(r$constraint, 0L)
  expect_true(is.nan(r$rmsa))
  expect_equal(r$failures, 0)
  m <- clsp(C=matrix(c(1, 1), nrow=1L), M=diag(2), b=c(1, 0.3, 0.6))
  expect_length(corr(m)$constraint, 0L)                # with model rows
})

test_that("m, p, i and j must be positive whole numbers", {
  for (kw in list(list(m=2.9), list(p=2.5), list(i=1.9), list(j=0),
                  list(m=-2), list(m=NA_real_), list(p=Inf),
                  list(m=c(2, 2)), list(m="2")))
    expect_error(do.call(clsp, utils::modifyList(list(problem="ap",
                                                      b=rep(2, 4), m=2,
                                                      p=2), kw)),
                 "positive whole number", class="clspError")
  expect_identical(dim(clsp(problem="ap", b=rep(2, 4), m=2, p=2)$x),
                   c(2L, 2L))
  expect_identical(dim(clsp(problem="ap", b=rep(2, 4), m=2L, p=2L)$x),
                   c(2L, 2L))
})

test_that("a CVXR solve leaves the session's RNG state unchanged", {
  set.seed(1)
  a <- stats::runif(3)
  set.seed(1)
  # Step 2 solver
  m <- clsp(C=matrix(c(1, 2), 1L), b=5, bounds=c(0, 1))
  expect_false(identical(m$status$solver, "none (anchor feasible)"))
  expect_identical(stats::runif(3), a)
})

test_that("rescaling C and b by a common factor leaves x unchanged", {
  # min_{0 <= x <= 2} (1e-4 x - 1e-4)^2 has x = 1; the bounded first step
  # must not stop at x = 0 because the gradient is small in absolute terms
  for (s in c(1e-2, 1e-4, 1e-6, 1e-8)) {
    m <- clsp(C=matrix(s), b=s, bounds=c(0, 2))
    expect_true(.close(m$x, 1, 1e-9), info=paste("s =", s))
    expect_identical(m$status$step1, "converged")
  }
  set.seed(7)
  for (k in 1:3) {                                     # unique: exact BVLS
    C   <- matrix(stats::rnorm(32), 8L, 4L)
    b   <- C %*% stats::rnorm(4) + 0.1 * stats::rnorm(8)
    ref <- .bounded_ls(C, b, rep(0, 4), rep(1, 4))$z
    for (s in c(1e-4, 1e-6)) for (a in c(0, 0.5, 1)) {
      expect_no_warning(m <- clsp(C=s * C, b=s * b, bounds=c(0, 1),
                                  alpha=a))
      expect_true(.close(m$zhat, ref, 1e-6), info=paste(k, s, a))
      expect_true(.close(m$x,    ref, 1e-6), info=paste(k, s, a))
    }
  }
  set.seed(11)
  for (k in 1:3) {                                     # non-unique: Step 2
    C   <- matrix(stats::rnorm(28), 4L, 7L)
    b   <- C %*% stats::rnorm(7) + 0.2 * stats::rnorm(4)
    for (a in c(0, 0.5, 1)) {
      ref <- clsp(C=C, b=b, bounds=c(-0.5, 0.5), alpha=a)$x
      for (s in c(1e-4, 1e-6))
        expect_true(.close(clsp(C=s * C, b=s * b, bounds=c(-0.5, 0.5),
                                alpha=a)$x, ref, 1e-5), info=paste(k, a, s))
    }
  }
})

test_that("rescaling a homogeneous system (b = 0) leaves x unchanged", {
  # min (s (x1 - x2))^2, 1 <= x1 <= 2, 0 <= x2 <= 2 has the Step 2 solution
  # (1, 1) for every alpha and s != 0 (Step 2 returned (1, 0) for small s)
  for (s in c(1, 1e-4, 1e-8, 1e-10, 1e-12, 1e-14)) for (a in c(0, 0.5, 1)) {
    expect_no_warning(m <- clsp(C=matrix(c(s, -s), 1L), b=0,
                                bounds=list(c(1, 2), c(0, 2)), alpha=a))
    expect_true(.close(m$zhat, c(1, 1), 1e-6), info=paste(s, a))
    expect_true(.close(m$x,    c(1, 1), 1e-6), info=paste(s, a))
  }
})

test_that("rcond and tolerance are validated", {
  # a NaN cutoff signaled "missing value where TRUE/FALSE needed"
  for (v in list(NaN, NA, Inf, -1e-3, 1, 2, "1e-4", c(1e-4, 1e-4)))
    expect_error(clsp(C=diag(2), b=c(1, 2), rcond=v), "rcond must be",
                 class="clspError")
  for (v in list(NaN, NA_real_, Inf, 0, -1e-8, TRUE, "1e-8", c(1, 1)))
    expect_error(clsp(C=diag(2), b=c(1, 2), tolerance=v),
                 "tolerance must be", class="clspError")
  for (v in list(TRUE, FALSE, 0, 1e-4))
    expect_true(.close(clsp(C=diag(2), b=c(1, 2), rcond=v)$x, c(1, 2), 1e-9))
  for (v in list(0, -1, 1.5, NA, "a", c(5, 5)))
    expect_error(clsp(C=diag(2), b=c(1, 2), iteration_limit=v),
                 "iteration_limit must be", class="clspError")
})

test_that("signed-slack fits are invariant to a common rescaling", {
  # a common factor s on C, S, M and b leaves x unchanged: the bound
  # tolerances of Step 1 and Step 2, the Step 2 variables, the CVXR BVLS
  # fallback and the residual-sign cutoff of r > 1 follow the scale of the
  # problem (with absolute floors, x changed by up to 1.8 at s = 1e-9 and
  # Step 1 did not converge with scale = TRUE); r > 1 is unit-invariant
  # with scale = TRUE only, since Q = diag(-sign(e)) has unit entries
  cases <- list(
  list(C=matrix(c(2.040919, -2.555665, 0.418099, -0.567770), 2L, byrow=TRUE),
       M=matrix(c(-0.452649, -0.215597, -2.019986, -0.231932, -0.865213,
                  3.323000, 0.225787, -0.352631), 4L, byrow=TRUE),
       b=c(-0.562575, -1.336093, -2.110301, -0.781602, 0.963891, -0.477107)),
  list(C=matrix(c(0.957759, -0.199802, 0.024260, 1.545821, 0.545106,
                  -0.505229), 2L, byrow=TRUE),
       M=matrix(c(-0.182839, 0.540525, 1.935088, -0.269620, -0.243559,
                  1.002314, -0.886460, -0.291720, 0.882539, 0.580350,
                  0.091517, 0.670104), 4L, byrow=TRUE),
       b=c(-5.656325, 2.042614, -1.919290, -3.337240, 0.552892, 1.401090)),
  list(C=matrix(c(-0.444767, -1.076406, 0.026125, -0.052747, 1.405598,
                  0.747408, 0.193816, 1.111633), 2L, byrow=TRUE),
       M=matrix(c(-0.205523, -0.925900, 0.584058, 0.582538, -0.214829,
                  -0.782809, 0.229154, -2.493894, 0.690125, 0.491368,
                  -1.638857, 0.061354, -0.964100, 0.757221, -2.034167,
                  -0.914495), 4L, byrow=TRUE),
       b=c(1.419160, 2.312802, -4.316011, -0.996080, 0.656040, -1.218432)),
  list(C=matrix(c(1.590640, -1.191227, 0.354532, -1.048406), 2L, byrow=TRUE),
       M=matrix(c(1.405963, -0.021651, -0.372251, -1.718185, 1.681826,
                  0.752779, 0.753564, 1.137881), 4L, byrow=TRUE),
       b=c(0.698453, -1.278493, -1.600482, -1.600400, 2.740145, -2.920762)))
  S   <- matrix(c(1, 0), 2L)
  fit <- function(cs, s, ...)
    clsp(problem="cmls", C=s * cs$C, S=s * S, M=s * cs$M, b=s * cs$b,
         slack_sign=TRUE, bounds=c(0, Inf), ...)
  for (k in seq_along(cases)) for (cfg in list(c(1, 0), c(1, 1), c(2, 1)))
    for (alpha in c(0, 1)) {
      kw  <- list(r=cfg[1], scale=cfg[2] == 1, alpha=alpha)
      ref <- suppressWarnings(do.call(fit, c(list(cases[[k]], 1), kw)))
      for (s in c(1e-12, 1e-6, 1e4)) {
        out <- .warns(do.call(fit, c(list(cases[[k]], s), kw)))
        tag <- sprintf("case %d, r=%g, scale=%g, alpha=%g, s=%g", k, cfg[1],
                       cfg[2], alpha, s)
        expect_length(out$msg, 0L)
        expect_identical(out$value$status$step1, "converged", label=tag)
        expect_true(.close(out$value$x, ref$x,
                           1e-6 * max(1, abs(ref$x))), label=tag)
      }
    }
})

test_that("Step 2 reaches the optimum with a loose bound", {
  # a loose bound (1e12) entered the scale s_u of the Step 2 variables:
  # the solution (of order 0.4) became 1e-13 in v = u / s_u, and an
  # objective of 1403.8 instead of 0.1762 was returned as "optimal"
  A   <- rbind(c(3, 2, 2, -2), c(-3, 3, -3, 2))
  b   <- c(2, -1)
  ref <- function(u0, alpha) {                         # direct CVXR solve;
    z <- CVXR::Variable(4L)                            # x < 0.4: an upper
    # bound of 2 is not active
    d <- z - u0
    p <- CVXR::Problem(CVXR::Minimize((1 - alpha) * CVXR::norm1(d) +
                                      alpha * CVXR::sum_squares(d)),
                       list(A %*% z == b, z >= 0, z <= 2))
    suppressWarnings(CVXR::psolve(p, solver="CLARABEL"))
    CVXR::value(p)
  }
  for (hi in c(1e12, 2)) for (alpha in c(0, 0.5, 1)) {
    out <- .warns(clsp(C=A, b=b, bounds=c(0, hi), alpha=alpha))
    c   <- out$value
    d   <- as.numeric(c$x) - as.numeric(c$zhat0)
    obj <- (1 - alpha) * sum(abs(d)) + alpha * sum(d^2)
    tag <- sprintf("hi = %g, alpha = %g: %.6f", hi, alpha, obj)
    expect_length(out$msg, 0L)
    expect_false(startsWith(c$status$final, "fallback"), label=tag)
    expect_lt(abs(obj - ref(as.numeric(c$zhat0), alpha)), 1e-5)
    # the rows passed to the solver are divided by f = ||b||_2 = 2.24
    expect_true(min(c$x) >= 0 &&
                max(abs(A %*% c$x - b)) <= if (hi > 2) 1e-5 else 5e-9)
  }
})

test_that("a Step 2 result worse than zhat is rejected", {
  # zhat is feasible for the Step 2 program, so a solver result with a
  # larger objective falls back to zhat with a warning
  kw  <- list(C=matrix(1, 1L, 3L), b=1,
              bounds=list(c(0, NA), c(0, NA), c(0.5, NA)), alpha=1)
  # feasible, not minimal (in the units of the Step 2 variable y)
  y   <- .in_y(kw, c(0.5, 0, 0.5))
  local_mocked_bindings(.step2.solve=function(...)
    list(status="optimal", value=y))
  out <- .warns(do.call(clsp, kw))
  expect_true(startsWith(out$value$status$final, "fallback: objective"))
  expect_true(any(grepl("exceeds that of zhat", out$msg)))
  expect_true(.close(out$value$x, c(0.25, 0.25, 0.5), 1e-8))
})

test_that("cv_alpha() treats rounding-level differences as ties", {
  # M = W C: every alpha predicts the held-out rows exactly, and the mean
  # RMSEs differ only by rounding; with a tie threshold relative to an
  # RMSE of ~0, this was reported as informative
  C   <- rbind(c(0.8, -1.2, 0.3, 0.5), c(-0.4, 0.9, 1.1, -0.7))
  W   <- rbind(c(1, 0.5), c(-0.3, 2), c(0.7, -1), c(1.5, 0.2), c(-1, -1),
               c(0.4, 0.9))
  b_C <- as.numeric(C %*% c(1, 0.5, 0, 2))
  c   <- clsp(C=C, M=W %*% C, b=c(b_C, W %*% b_C), bounds=c(0, Inf))
  out <- .warns(cv_alpha(c, folds=2, seed=71))
  r   <- out$value
  expect_lt(max(r$cv_rmse_mean, na.rm=TRUE), 1e-6)
  expect_false(r$informative)
  expect_identical(r$best, 1)
  expect_true(any(grepl("same predictions", out$msg)))
})

test_that("Step 1 does not overlook a short column", {
  # C = [1, -1e-9], b = -1, 0 <= x <= 1e12: the raw gradient of x2 at
  # (0, 0) is only 1e-9 (below tol_g), yet x2 = 1e9 fits b exactly; the
  # column-weighted KKT check releases x2 (found in an external review)
  C <- matrix(c(1, -1e-9), 1L)
  for (s in c(1, 1e-6, 1e4)) for (sc in c(FALSE, TRUE)) {
    out <- .warns(clsp(C=s * C, b=-s, bounds=c(0, 1e12), scale=sc,
                       final=FALSE))
    c   <- out$value
    tag <- sprintf("s = %g, scale = %s", s, sc)
    expect_length(out$msg, 0L)
    expect_identical(c$status$step1, "converged", label=tag)
    expect_true(.close(as.numeric(c$zhat) / c(1, 1e9), c(0, 1), 1e-9),
                label=tag)
    expect_lte(c$residual, 1e-12 * s)
  }
  c <- clsp(C=C, b=-1, bounds=c(0, 1e12), alpha=1)
  expect_true(c$status$final == "optimal" && c$residual < 1e-12)
})

test_that("malformed options signal a clspError", {
  # malformed options were accepted after coercion (cond_tolerance = NaN
  # gave kappaA = NA) or signaled an internal R error
  C1  <- matrix(c(1, 1), 1L)
  bad <- list(list(list(cond_tolerance="bad"),   "cond_tolerance must be"),
              list(list(cond_tolerance=NaN),     "cond_tolerance must be"),
              list(list(cond_tolerance=numeric(0)), "cond_tolerance must be"),
              list(list(scale=matrix(0, 2, 2)),  "scale must be NULL, TRUE"),
              list(list(final=NA),               "final must be NULL, TRUE"),
              list(list(slack_sign="yes"),       "slack_sign must be NULL"),
              list(list(problem=numeric(0)),     "problem must be a string"),
              list(list(problem=c("ap", "tm")),  "problem must be a string"),
              list(list(r=1i),                   "refinement iterations"),
              list(list(r=1.5),                  "refinement iterations"))
  for (v in bad)
    expect_error(do.call(clsp, c(list(C=C1, b=1), v[[1]])), v[[2]],
                 class="clspError")
  expect_true(is.finite(clsp(C=C1, b=1, cond_tolerance=1e-10,
                             scale=TRUE, final=1)$kappaA))
})

test_that("complex, empty and malformed inputs signal a clspError", {
  # complex data were made real (with a coercion warning), an empty bounds
  # list meant "no bounds", and other inputs signaled internal R errors
  # (found in an external review)
  fit <- function() clsp(C=diag(2), b=c(1, 2))
  cvm <- function() clsp(C=diag(2), M=do.call(rbind, rep(list(diag(2)), 3)),
                         b=rep(c(1, 2), 4))
  bad <- list(
    list(quote(clsp(C=diag(2), b=c(1+2i, 3+4i))), "b must be real"),
    list(quote(clsp(C=diag(2) + 0i, b=c(1, 2))),  "C must be real"),
    list(quote(clsp(C=diag(2), b=c(-1, 2), bounds=list())), "non-empty"),
    list(quote(clsp(C=diag(2), b=c(1, 2), bounds=array(0, c(2, 2, 2)))),
         "non-empty"),
    list(quote(clsp(C=list(1, c(2, 3)), b=c(1, 2))), "not ragged"),
    # a complex endpoint, also nested, and lo = Inf (3.0.1: "Pseudoinverse
    # estimate zhat failed."); pyclsp's endpoint beyond the float range
    # (10^400) is Inf in R, i.e. unbounded
    list(quote(clsp(C=diag(2), b=c(1, 2), bounds=list(c(0, 2 + 7i)))),
         "bounds must be real"),
    list(quote(clsp(C=diag(2), b=c(1, 2), bounds=list(list(0, 2i)))),
         "bounds must be real"),
    list(quote(clsp(C=diag(2), b=c(1, 2), bounds=c(Inf, NA))),
         "lo \u2264 hi"),
    list(quote(clsp(C=diag(2), b=c(1, 2), bounds=c(NA, -Inf))),
         "lo \u2264 hi"),
    list(quote(rclsp:::.solve(fit(), b=c(1i, 1))),   "b must be real"),
    list(quote(ttest(fit(), seed="bad")),            "seed must be NULL"),
    list(quote(ttest(fit(), simulate="no")),         "simulate must be TRUE"),
    list(quote(corr(fit(), reset="no")),             "reset must be TRUE"),
    list(quote(cv_alpha(cvm(), folds=2, seed="bad")), "seed must be NULL"),
    list(quote(cv_alpha(cvm(), folds=2, refit="no")), "refit must be TRUE"))
  for (v in bad)
    expect_error(suppressWarnings(eval(v[[1]])), v[[2]], class="clspError")
})

test_that("Step 2 checks the equality error in the units of z", {
  # the unique solution is (0, 0.66266, 0); Step 2 moved x3 to 1.98
  # (alpha = 0) along the singular value 8.8e-8, which changes A_k z by
  # only 1.7e-7, and returned "optimal"; the equality error is now also
  # checked as ||A_k^+ (A_k z - w*)||_2 <= tol_v (found in an external
  # review)
  A <- rbind(c( 0.61935309407138261, -1.2167924083453727,
               -1.5246362518247628e-07),
             c(-0.82568769889839921,  0.91973652525788208,
               -1.149183801246941e-07),
             c(-0.87276404813213915,  0.6583360870885584,
               -9.6840414280791149e-08))
  b <- c(-0.7626075298656968, 0.49589843989378335, 0.67571592094344679)
  for (alpha in c(0, 0.5, 1)) {
    out <- .warns(clsp(C=A, b=b, bounds=c(0, 2), alpha=alpha))
    expect_true(.close(out$value$x, c(0, 0.66265959, 0), 1e-6),
                label=sprintf("alpha = %g", alpha))
    expect_identical(startsWith(out$value$status$final, "fallback"),
                     length(out$msg) > 0L)
  }
  expect_identical(clsp(C=A, b=b, bounds=c(0, 2), alpha=1)$status$final,
                   "optimal")
})

test_that("Step 2 is accurate with a far bound and with a weak column", {
  # an upper bound of 1e12, inactive at every minimizer, degraded CLARABEL:
  # objective 0.0344093 instead of 0.0343947 (alpha = 0.2), reported as
  # "optimal"; the Lasso with a column of order 1e-6 must keep x6 = 2 (ECOS,
  # the Lasso solver of pyclsp before 5.0.0, returned 1.99833; found in an
  # external stress test)
  A_twin <- rbind(c(-1.319748979271921,  -1.0201641566085806,
                    -0.2866763834297786, -0.8988931919207235,
                    -1.2593320600379818, -1.319748979271921),
                  c( 1.9816536866094352,  0.3499935699115354,
                    -1.3834283906635385,  0.5995160208189638,
                    -0.4197290389705015,  1.9816536866094352),
                  c(-1.2494959662117544,  1.1949151241897005,
                     0.0837769092022445, -0.33798540282345535,
                     1.1426740595568101, -1.2494959662117544),
                  c( 1.6895758580800802,  1.5622088249539394,
                    -0.6978104151834387, -0.9850255183975165,
                     0.6202994301282763,  1.6895758580800802))
  b_twin <- c(-0.8172310412556023, 0.7223854800001627, -0.8807337799501674,
              -0.03245072305144848)
  A_weak <- rbind(c(-0.41811439069407585, 1.7445990244100706,
                    -1.497580312956893,   1.2399499671335357,
                    -0.21777532141133146, 7.411881327721536e-07),
                  c( 1.92272520175798,   -0.23071664171379133,
                    -2.0135264796754604, -0.19168459898029142,
                    -1.0581011421657343,  1.1918381848341519e-06),
                  c( 1.1934827444383267, -0.8990241536514977,
                     0.9000114591501888,  0.7136959510878421,
                    -1.3521806353176822, -1.0959295289641297e-06),
                  c( 0.9680897109976186,  0.6499385373146537,
                    -0.13851095400147087, 0.7754552756968945,
                     0.7863263777577351, -1.6773274780700297e-06))
  b_weak <- c(-0.15742872678687195, 1.1226438151998286, 0.6266721454332336,
              -1.1153888047900817)
  bounds <- c(list(c(0.25, 0.25)), rep(list(c(-0.5, 2)), 4L))
  c      <- clsp(C=A_twin, b=b_twin, alpha=0.2,
                 bounds=c(bounds, list(c(-0.5, 1e12))))
  a      <- as.numeric(c$zhat0)                        # the anchor
  ref    <- a
  ref[c(1L, 6L)] <- c(0.25, a[6] - (0.25 - a[1]))      # feasible: equal cols
  f      <- function(z) 0.8 * sum(abs(z - a)) + 0.2 * sum((z - a)^2)
  expect_identical(c$status$final, "optimal")
  expect_true(f(as.numeric(c$x)) <= f(ref) + 1e-9)
  expect_true(.close(c$x, ref, 1e-6))
  c      <- clsp(C=A_weak, b=b_weak, alpha=0,
                 bounds=c(bounds, list(c(-0.5, 2))))
  expect_true(c$status$final == "optimal" && c$status$solver == "CLARABEL")
  expect_true(abs(c$x[6] - 2) < 1e-6 && .close(c$x, c$zhat, 1e-6))
})

test_that("the Elastic Net depends on the units of x (documented)", {
  # the README (Limitations) states that 0 < alpha < 1 depends on the units
  # of x, while alpha = 0 and alpha = 1 do not: x1 / s for b and the bounds
  # times s
  A  <- rbind(c(3, 2, 2, -2), c(-3, 3, -3, 2))
  x1 <- function(alpha, s) clsp(C=A, b=s * c(2, -1), bounds=c(0, 2 * s),
                                alpha=alpha)$x[1] / s
  for (v in list(c(0, 0.3956), c(1, 0.3492)))
    for (s in c(0.01, 1, 100))
      expect_true(abs(x1(v[1], s) - v[2]) < 1e-4)
  expect_true(abs(x1(0.5, 1) - 0.3956) < 1e-4)         # the Lasso estimate
  expect_true(abs(x1(0.5, 100) - 0.3502) < 1e-4)       # close to Ridge
})

test_that("oversized counts and a non-string problem signal a clspError", {
  # canonize() with problem = numeric(0), folds = 1e300 (as.integer() gave
  # NA) and sample_size = 1e300 signaled internal R errors
  base <- function() clsp(C=diag(2), M=do.call(rbind, rep(list(diag(2)), 3)),
                          b=rep(c(1, 2), 4), bounds=c(0, 3))
  expect_error(canonize(base(), C=diag(2), b=c(1, 2), problem=numeric()),
               "problem must be a string", class="clspError")
  expect_error(cv_alpha(base(), folds=1e300), "folds must be",
               class="clspError")
  expect_error(ttest(base(), sample_size=1e300), "sample_size must be",
               class="clspError")
  r <- suppressWarnings(cv_alpha(base(), folds=1e6))   # folds > M rows
  expect_true(!r$informative && grepl("fewer M rows", r$reason))
})

test_that("unevaluated expressions are not run as code", {
  # do.call() evaluated a quoted argument: quote(unknown_symbol) signaled
  # "object not found", and quote(diag(2)) as C was run and accepted
  # (found in an external stress test)
  q <- quote(unknown_symbol)
  for (kw in list(list(C=q, b=c(1, 2)), list(C=quote(diag(2)), b=c(1, 2)),
                  list(C=diag(2), b=q), list(C=diag(2), b=c(1, 2), rcond=q),
                  list(C=diag(2), b=c(1, 2), bounds=q),
                  list(C=diag(2), b=c(1, 2), solver=q)))
    expect_error(do.call(clsp, kw, quote=TRUE),
                 "must be data, not an unevaluated expression",
                 class="clspError")
})

test_that("Step 1 is exact in large units", {
  # C and b in units of 1e9: the bound tolerance tolerance·max|b| was 44.7
  # for a box of width 1.2, the violations were not detected, and Step 1
  # returned (-0.3, -0.3, 0.9) with a squared residual of 9.25 instead of
  # (-0.3, -0.3, -0.3), 4.21 (found in an external review)
  A <- rbind(c(2, 2, 1), c(-1, -1, 0))
  b <- c(-3, 2)
  for (s in c(1, 1e6, 1e9, 1e12)) {
    out <- .warns(clsp(C=s * A, b=s * b, bounds=c(-0.3, 0.9), rcond=1e-8,
                       alpha=1))
    expect_length(out$msg, 0L)
    expect_identical(out$value$status$step1, "converged")
    expect_lt(max(abs(out$value$zhat + 0.3)), 1e-12)
  }
})

test_that("Step 2 reaches the optimum in large units", {
  # C and b in units of 1e6: the equality rows of Step 2 were rescaled only
  # if small, and the solver returned "optimal_inaccurate" with the Ridge
  # objective 0.5574 instead of 0.0936 (Lasso: 1.2212 instead of 0.5739),
  # which passed the verification (found in an external review)
  A <- rbind(c(-0.741969662134379,   -2.869942022614988,
                0.37524254100552845, -0.7750566908269465,
                1.4153575632783801,  -0.7419696621488822),
             c( 1.174423909942914,    1.2880655000223125,
               -0.5835881146409665,   0.66906665378994,
               -1.8059453661398224,   1.1744239099314642),
             c(-1.1129796973984531,  -0.2218444242755765,
               -1.74251333984986,     1.0456019131155418,
                1.465581463816146,   -1.112979697400477),
             c(-0.6029957115375566,   0.6966606286022076,
                1.035658814097594,    0.8544780184133662,
                0.9157246626129039,  -0.6029957115441571),
             c(-0.14354514753494238, -0.4146175619282584,
               -1.1293449670256432,  -2.22130300070139,
                0.847034249411099,   -0.14354514754175707))
  b <- c(0.04003122216483584, -0.2634391995388381, 0.5092753047914088,
         0.8258035897713099, -0.20300842542200964)
  for (alpha in c(0, 0.5, 1)) {
    obj <- numeric(0)
    for (s in c(1, 1e3, 1e6, 1e9)) {
      out <- .warns(clsp(C=s * A, b=s * b, bounds=c(-0.3, 0.9), rcond=1e-8,
                         alpha=alpha))
      d   <- as.numeric(out$value$z) - as.numeric(out$value$zhat0)
      obj <- c(obj, (1 - alpha) * sum(abs(d)) + alpha * sum(d^2))
      expect_length(out$msg, 0L)
      expect_identical(out$value$status$final, "optimal")
    }
    expect_lt(diff(range(obj)), 1e-6)                  # as for s = 1
  }
  expect_lt(abs(obj[1] - 0.0935942435), 1e-8)          # CVXR, the same fiber
})

test_that("m, p of general problems, Q, corr() threshold, factors", {
  # m, p of a general problem shaped x unchecked (m = 3 for 2 variables
  # gave a 3 x 1 x, m = TRUE a 1 x 1 x, "bad" an invalid 'nrow' error); a
  # Q without matching M rows failed in cbind(); NaN, "a" and lists as
  # threshold selected no row, a complex one failed in >=; factors became
  # their level codes; iteration_limit = 1e300 became NA in as.integer()
  for (kw in list(list(m="bad"), list(p="bad"), list(m=2.5), list(m=TRUE),
                  list(m="2")))
    expect_error(do.call(clsp, c(list(C=diag(2), b=c(1, 2)), kw)),
                 "must be a positive whole number", class="clspError")
  for (kw in list(list(m=3), list(m=2, p=2)))
    expect_error(do.call(clsp, c(list(C=diag(2), b=c(1, 2)), kw)),
                 "do not match the 2 columns", class="clspError")
  expect_identical(dim(clsp(C=diag(2), b=c(1, 2), m=1, p=2)$x), c(1L, 2L))
  expect_identical(dim(clsp(C=diag(2), b=c(1, 2), p=2)$x),      c(1L, 2L))
  base <- function() clsp(C=diag(2), M=do.call(rbind, rep(list(diag(2)), 3)),
                          b=rep(c(1, 2), 4), bounds=c(0, 3))
  expect_error(canonize(base(), C=diag(2), b=c(1, 2), Q=matrix(1, 2, 1)),
               "M and Q must have the same number of rows: 0 vs 2",
               class="clspError")
  for (bad in list(NaN, Inf, 1 + 2i, "a", list(0.1), TRUE, NULL, c(0, 1)))
    expect_error(corr(base(), threshold=bad),
                 "threshold must be a finite number", class="clspError")
  expect_length(corr(base(), threshold=0)$constraint, 2L)
  # as 0
  expect_length(corr(base(), threshold=array(0, 1L))$constraint, 2L)
  for (kw in list(list(C=diag(2), b=factor(c("red", "blue"))),
                  list(C=factor(c(1, 2)), b=c(1, 2)),
                  list(C=diag(2), b=list(factor("a"), 1))))
    expect_error(do.call(clsp, kw), "must be numeric, not a factor",
                 class="clspError")
  fit <- clsp(C=diag(2), b=c(1, 2), bounds=c(0, 3), iteration_limit=1e300)
  # as pyclsp
  expect_identical(fit$iteration_limit, .Machine$integer.max)
  # b = 0: unbounded, not NaN
  fit <- expect_silent(clsp(C=diag(2), b=c(0, 0)))
  expect_true(all(fit$z_lower == -Inf) && all(fit$z_upper == Inf))
})

test_that("Step 2 stays in the subspace of Z", {
  # Z = diag(1, 0) with C, b in units of 1e12 and `scale`: the excluded
  # coordinate (a zero column of A·Z, d = 1) was free in Step 2, and the
  # solver noise in v = u / s_u, s_u = 5e11, gave x = (0.5, 0.3026) and a
  # residual of 1.97e11 instead of 5e11, reported as "optimal" (found in
  # an external review); at unit 1, x_2 was 9.8e-10
  for (s in c(1, 1e6, 1e12)) for (alpha in c(0, 0.5, 1))
    for (scale in c(FALSE, TRUE)) {
      out <- .warns(clsp(C=s * matrix(c(1, 1), 1L), b=s, Z=diag(c(1, 0)),
                         bounds=rbind(c(0, 0.5), c(0, 1)), scale=scale,
                         alpha=alpha))
      fit <- out$value
      expect_length(out$msg, 0L)
      expect_identical(fit$status$final, "optimal")
      expect_identical(fit$x[2L], 0)
      expect_lt(abs(fit$x[1L] - 0.5), 1e-12)
      expect_lt(abs(fit$residual - fit$rho), 1e-12 * s)
      expect_true(fit$zhat[2L] == 0 && fit$zhat0[2L] == 0)
    }
  Z   <- rbind(c(0.5, 0.5, 0), c(0.5, 0.5, 0), c(0, 0, 1))
  fit <- clsp(C=rbind(c(1, 2, 0), c(0, 1, 1)), b=c(1, 2), Z=Z, alpha=0)
  expect_lt(max(abs(Z %*% fit$z - fit$z)), 1e-14)      # not diagonal: Z·z = z
})

test_that("solver, dates and direct canonize()", {
  # a vector of solvers signaled "the condition has length > 1" (NA:
  # "missing value where TRUE/FALSE needed"); dates were used as days or
  # seconds since 1970; canonize() accepted NaN and a b with fewer rows
  # than A (found in an external review)
  for (bad in list(c("OSQP", "CLARABEL"), 5, NA, NA_character_))
    expect_error(clsp(C=diag(2), b=c(1, 2), solver=bad),
                 "solver must be NULL or the name of a CVXR solver",
                 class="clspError")
  fit <- clsp(C=matrix(c(1, 1), 1L), b=1, bounds=rbind(c(0, 0.2), c(0, Inf)),
              alpha=1, solver="clarabel")              # as "CLARABEL"
  expect_true(fit$status$solver == "CLARABEL" &&
              fit$status$final  == "optimal")
  d <- as.Date(c("2026-01-01", "2026-01-02"))
  for (b in list(d, as.POSIXct(d, tz="UTC"), as.POSIXlt(d, tz="UTC"),
                 d - d[1L], list(d[1L], 2)))
    expect_error(clsp(C=diag(2), b=b), "b must be numeric, not a date",
                 class="clspError")
  expect_error(clsp(C=data.frame(a=d, b=c(1, 1)), b=c(1, 2)),
               "C must be numeric, not a date", class="clspError")
  fit <- clsp(C=diag(2), b=c(1, 2))
  expect_error(canonize(fit, C=diag(2), b=c(NaN, 1)),
               "C, S, M, Q and b must be finite", class="clspError")
  expect_error(canonize(fit, C=diag(2), b=1), "A has 2, but b has 1",
               class="clspError")
})

test_that("nested dates, factors and complex values", {
  # dates, factors and complex numbers inside nested lists bypassed the
  # checks of the outer object: list(list(Date)) gave the days since 1970,
  # list(list(factor)) the level codes (2, 1), and list(list(1 + 2i)) lost
  # its imaginary part with only a coercion warning (found in an external
  # review)
  d  <- as.Date(c("2026-01-01", "2026-01-02"))
  fl <- function(l) factor(l, levels=c("blue", "red"))
  for (kw in list(list(b=list(list(d[1L]), list(d[2L])), C=diag(2)),
                  list(b=c(1, 2), C=list(list(d[1L], 0), list(0, d[2L])))))
    expect_error(do.call(clsp, kw), "must be numeric, not a date or time",
                 class="clspError")
  expect_error(clsp(C=diag(2), b=list(list(fl("red")), list(fl("blue")))),
               "b must be numeric, not a factor", class="clspError")
  expect_error(clsp(C=diag(2), b=list(list(1 + 2i), list(2 + 3i))),
               "b must be real, not complex", class="clspError")
  expect_error(clsp(C=diag(2), b=data.frame(a=I(list(1 + 2i, 2)))),
               "b must be real, not complex", class="clspError")
  expect_true(max(abs(clsp(C=diag(2), b=list(list(1), list(2)))$x -
                      c(1, 2))) < 1e-12)               # plain nested numbers
})

test_that("the polish does not worsen the objective", {
  # the polish fixed u_3 and solved the free pair exactly, although its
  # columns differ by 1e-6: an error of 1.5e-7 in w (within tol_eq) moved
  # u_F by 0.3 along the near-null direction, and the worse point
  # (objective 0.36 instead of 0.27) passed the checks (in pyclsp with
  # Accelerate, a Ridge objective of 0.0936 became 0.557; found in an
  # external review)
  A  <- matrix(c(1, 1, 1, 1 + 1e-6, 0.5, 0.2), 2)
  u  <- matrix(c(0.1, 0.1, 0.5), ncol=1L)
  sv <- svd(A[, 1:2])
  w  <- A %*% u + 1.5e-7 * sv$u[, 2L]                  # near-null direction
  lb <- c(-1, -1, 0.5)
  ub <- c( 1,  1, 0.5)
  p  <- rclsp:::.polish(A, diag(2), w, rep(0, 3), u, lb, ub, 1e-6, 1e-6,
                        1e-6, 1e-9)
  expect_false(p$polished)
  expect_identical(p$u, u)
  p  <- rclsp:::.polish(A, diag(2), A %*% u, rep(0, 3), u, lb, ub, 1e-6,
                        1e-6, 1e-6, 1e-9)              # an exact w: accepted
  expect_true(p$polished && .close(p$u, u, 1e-9))
  # the reported case: near-equal columns 1 and 6, x_5 at its bound
  C  <- matrix(c(-0.741969662134379, -2.869942022614988,
                 0.37524254100552845, -0.7750566908269465,
                 1.4153575632783801, -0.7419696621488822,
                 1.174423909942914, 1.2880655000223125,
                 -0.5835881146409665, 0.66906665378994,
                 -1.8059453661398224, 1.1744239099314642,
                 -1.1129796973984531, -0.2218444242755765,
                 -1.74251333984986, 1.0456019131155418,
                 1.465581463816146, -1.112979697400477,
                 -0.6029957115375566, 0.6966606286022076,
                 1.035658814097594, 0.8544780184133662,
                 0.9157246626129039, -0.6029957115441571,
                 -0.14354514753494238, -0.4146175619282584,
                 -1.1293449670256432, -2.22130300070139,
                 0.847034249411099, -0.14354514754175707), 5L,
               byrow=TRUE)
  b  <- c(0.04003122216483584, -0.2634391995388381, 0.5092753047914088,
          0.8258035897713099, -0.20300842542200964)
  for (k in c(1, 1e3, 1e6)) {
    m <- clsp(C=k * C, b=k * b, bounds=c(-0.3, 0.9), alpha=1, rcond=1e-8)
    f <- sum((m$z - m$zhat0)^2)
    expect_true(f <= 0.0935942435168 * (1 + 1e-6))     # CLARABEL value
    expect_identical(m$status$final, "optimal")
  }
  m  <- clsp(C=diag(2), b=c(1, 2), bounds=c(0, 0))     # every bound active
  expect_identical(as.numeric(m$x), c(0, 0))
})

test_that("bounded Ridge works with the supported CVXR stack", {
  # CVXR 1.8.2 with S7 1.0.0 failed in CVXR::Variable() and every Step 2 fell
  # back to zhat, x = (0, 2.5); the projection on the active set is analytic
  m <- clsp(C=matrix(c(1, 2), 1L), b=5, bounds=list(c(0, .5), c(0, Inf)),
            alpha=1)
  expect_identical(m$status$final, "optimal")
  expect_equal(as.numeric(m$x), c(.5, 2.25), tolerance=1e-8)
})

test_that("an empty system returns the clipped anchor without a solver", {
  E <- matrix(numeric(0), 0L, 2L)                      # no equality rows
  for (a in c(0, .5, 1)) {
    m <- expect_no_warning(clsp(C=E, b=numeric(0), alpha=a,
                                bounds=list(c(1, 2), c(-1, .5))))
    expect_identical(m$status$final, "optimal")
    expect_identical(m$status$solver, "none (no equality rows)")
    expect_identical(as.numeric(m$x), c(1, 0))         # u0 = 0, clipped
  }
  for (C in list(E, matrix(numeric(0), 0L, 0L))) {     # no rows, no columns
    m <- expect_no_warning(clsp(C=C, b=numeric(0)))
    expect_true(all(m$x == 0) && m$rank == 0L && m$status$final == "optimal")
  }
  m <- expect_no_warning(clsp(C=matrix(numeric(0), 2L, 0L), b=c(1, 2)))
  expect_length(m$z, 0L)                               # no unknowns
})

# 5.0.1 (3.0.1): the cutoff of corr(), a surplus RHS entry, units
test_that("corr() refits with the fitted cond_tolerance", {
  C   <- diag(c(1, 1e-8, 1e-10))
  m   <- clsp(C=C, b=rep(1, 3), cond_tolerance=1e-6)
  expect_identical(m$cond_tolerance, 1e-6)
  ref <- vapply(1:3, function(i)
    clsp(C=C[-i, , drop=FALSE], b=rep(1, 2), cond_tolerance=1e-6)$kappaA -
      m$kappaA, 0)
  expect_equal(corr(m)$rmsa_dkappaA, ref)
  expect_null(clsp(C=C, b=rep(1, 3))$cond_tolerance)
})

test_that("zero_diagonal rejects a surplus right-hand side entry", {
  expect_error(clsp(problem="ap", m=2, p=2, b=c(1, 1, 1, 1, 999),
                    zero_diagonal=TRUE), "b must have 4 rows",
               class="clspError")
  m <- clsp(problem="ap", m=2, p=2, b=c(1, 1, 1, 1), zero_diagonal=TRUE)
  expect_identical(dim(m$b), c(6L, 1L))
  expect_true(all(m$b[5:6] == 0))
})

test_that("a bounded fit does not depend on the units", {
  set.seed(5)
  C   <- matrix(runif(24), 4L)
  b   <- C %*% runif(6)
  ref <- clsp(C=C, b=b, bounds=c(0, NA))
  for (s in c(1e-9, 1e9)) {
    m <- clsp(C=C, b=b * s, bounds=c(0, NA))
    expect_equal(as.numeric(m$x) / s, as.numeric(ref$x), tolerance=1e-8)
  }
})

test_that("the projector check is absolute", {
  # |Z Z - Z| ~ 5e-6 > tolerance: rejected (rtol = 1e-5 accepted it)
  expect_error(clsp(C=matrix(1), b=1, Z=matrix(0.999995), tolerance=1e-12),
               "not symmetric and idempotent")
  P <- matrix(c(1, 1, 0, 1, -1, 2), 3L)
  Z <- P %*% solve(crossprod(P), t(P))
  m <- clsp(C=diag(3), b=c(1, 2, 3), Z=Z)
  expect_equal(as.numeric(m$z), as.numeric(Z %*% c(1, 2, 3)), tolerance=1e-8)
})

# 5.1.0 (3.1.0): small components next to large ones (componentwise
# KKT tolerances of the bounded Step 1, row check of the polish, Step 2
# in the correction from zhat) and the settings of the diagnostic
# refits
test_that("a redundant upper bound keeps the unique table", {
  # row totals = column totals = known diagonal = (S, 1, 1, 1): x >= 0
  # forces the off-diagonal cells to 0, so diag(d) is the only solution
  # (an exact fit, the bounded least-squares minimizer); an upper bound
  # of 2S excludes no feasible table (3.0.1: with (0, 2S) the unit cells
  # were 0, rho 3, 'converged'/'optimal')
  for (S in c(1e4, 1e8, 1e9)) {
    d <- c(S, 1, 1, 1)
    A <- rbind(.ap_matrix(4, 4), diag(16)[c(1, 6, 11, 16), ])
    b <- c(d, d, d)
    expect_identical(as.numeric(A %*% as.numeric(t(diag(d)))), b)
    t <- max(1e-6, 1e-14 * S)                          # rounding of S
    for (bounds in list(c(0, NA), c(0, 2 * S), c(0, 1e3 * S))) {
      m   <- clsp(problem="ap", m=4, p=4, M=diag(16)[c(1, 6, 11, 16), ],
                  b=b, bounds=bounds)
      tag <- paste(S, bounds[2])
      expect_identical(m$status$step1, "converged", info=tag)
      expect_lt(.rel_err(m$zhat, t(diag(d))), t)
      expect_lt(.rel_err(m$x, diag(d)), t)
      expect_lt(m$rho, 1e-6 * max(1, S * 1e-8))
    }
  }
})

test_that("Step 1 releases a small component next to a large one", {
  # C = I_2, b = (1e8, 1), 0 <= x <= 2e8: x_2 = 1 starts fixed at 0 with a
  # KKT violation of 1, below 3.0.1's tol_g = 1.49 (zhat (1e8, 0), rho 1)
  m <- clsp(C=diag(2), b=c(1e8, 1), bounds=c(0, 2e8), final=FALSE)
  expect_lt(.rel_err(m$zhat, c(1e8, 1)), 1e-12)
  expect_lt(.rel_err(m$x, c(1e8, 1)), 1e-12)
  # a common rescaling of C and b leaves the estimate unchanged (3.0.1:
  # (6e7, 1) at c = 1, (6e7, 0) at c = 1e-6)
  for (cf in c(1, 1e-6, 1e6)) {
    m <- clsp(C=cf * diag(2), b=cf * c(6e7, 1), bounds=c(0, 1.2e8),
              final=FALSE)
    expect_lt(.rel_err(m$zhat, c(6e7, 1)), 1e-9)
  }
})

test_that("Step 1 fixes a clipped component and solves again", {
  # rows x_1 = -1, x_2 = 1, x_1 + x_2 = 0, x_3 = S, x >= 0: the
  # least-squares step gives x_1 = -1, within 3.0.1's tol_b at S >= 1e8;
  # x_1 was clipped but kept free, so x_2 stayed at 1 instead of 0.5 (rho
  # 1.414 instead of sqrt(1.5))
  C <- rbind(c(1, 0, 0), c(0, 1, 0), c(1, 1, 0), c(0, 0, 1))
  for (S in c(1e6, 1e8, 1e9)) {
    b   <- c(-1, 1, 0, S)
    ref <- .bounded_ls(C, b, rep(0, 3), rep(Inf, 3))
    expect_lt(.rel_err(ref$z, c(0, 0.5, S)), 1e-9)
    m   <- clsp(C=C, b=b, bounds=c(0, NA), final=FALSE)
    expect_identical(m$status$step1, "converged", info=S)
    expect_lt(.rel_err(m$zhat, c(0, 0.5, S)), 1e-9)
    r   <- sqrt(sum((b - C %*% m$zhat)^2))             # rho of Step 1
    expect_true(abs(r - sqrt(1.5)) < 1e-9 && abs(ref$res - r) < 1e-9,
                info=S)
  }
})

test_that("Step 1 has the rounding level of the terms", {
  # the rounding level of the gradient follows the terms of A·z - b,
  # || |A|·|z| ||_2 + ||b||_2: a large z_2 on a short column (x_1 - e·x_2
  # = -1 needs x_2 = 1/e) must not hide x_3 = beta (||A||_F·||z||_2 would
  # give 0)
  for (eb in list(c(1e-9, 1e-6), c(1e-12, 1e-3))) {
    m <- clsp(C=rbind(c(1, -eb[1], 0), c(0, 0, 1)), b=c(-1, eb[2]),
              final=FALSE, bounds=list(c(0, 1e15), c(0, 1e15), c(0, 1)))
    expect_identical(m$status$step1, "converged", info=eb[1])
    expect_lt(abs(m$zhat[3, 1] - eb[2]), 1e-6 * eb[2])
  }
  # ... nor the fix of a clipped component: rows x_1 = -d, x_2 = d,
  # x_1 + x_2 = 0, x_3 = 1e8 and x_4 - 1e-12·x_5 = -1, x_4 <= 1 (x_2 =
  # d / 2), its three blocks split (by default) and solved whole (.SPLIT
  # = Inf)
  C <- matrix(0, 5L, 5L)
  C[cbind(c(1, 2, 3, 3, 4, 5, 5), c(1, 2, 1, 2, 3, 4, 5))] <-
    c(1, 1, 1, 1, 1, 1, -1e-12)
  for (split in c(rclsp:::.SPLIT, Inf)) {
    m <- with_mocked_bindings(
      clsp(C=C, b=c(-1e-3, 1e-3, 0, 1e8, -1), final=FALSE,
           bounds=c(rep(list(c(0, NA)), 3L), list(c(0, 1), c(0, NA)))),
      .SPLIT=split)
    expect_identical(m$status$step1, "converged", info=split)
    expect_lt(abs(m$zhat[2, 1] - 5e-4), 1e-9)
  }
  # no overflow of ||b||_2 above ~1e154 (f_j = tol_j = Inf would accept
  # the start point as 'converged')
  m <- suppressWarnings(clsp(C=diag(2), b=c(1e155, 2e155),
                             bounds=c(0, 3e155), final=FALSE))
  expect_lt(.rel_err(m$zhat / 1e155, c(1, 2)), 1e-12)
  # rounding noise at the exact zeros of a table is clipped, not fixed
  # and solved again (one extra solve per zero cell would be 7-14 times
  # slower); the solves counted: those of .bvls and kappaB's
  X    <- matrix(cases_510$table20, 20L, byrow=TRUE)
  n_ls <- 0L
  f    <- rclsp:::.pinv
  m    <- with_mocked_bindings(
    clsp(problem="ap", m=20, p=20, M=diag(400), final=FALSE,
         b=c(rowSums(X), colSums(X), as.numeric(t(X))), bounds=c(0, NA)),
    .pinv=function(x) {
      n_ls <<- n_ls + 1L
      f(x)
    })
  expect_true(m$status$step1 == "converged" && n_ls <= 3L, info=n_ls)
  expect_lt(.rel_err(m$x, X), 1e-9)
})

test_that("the polish checks every row in its own terms", {
  # 2 x 2 table, row totals (1e8 + 1, 1e7), column totals (1, 1.1e8),
  # x >= 0: the solver solution is accurate, but 3.0.1's polish fixed
  # x_11 ~ 1 at 0 (within tol_v = 1.2e4 of the bound) and accepted the
  # result normwise, so that the column total 1 was fitted as 0; the
  # small cells come from the polish (the unknowns of the unmet rows are
  # released), not from the accuracy of the solver
  for (kw in list(list(), list(polishing=FALSE), list(solver="CLARABEL"))) {
    b <- c(1e8 + 1, 1e7, 1, 1.1e8)
    m <- do.call(clsp, c(list(problem="ap", m=2, p=2, b=b, bounds=c(0, NA)),
                         kw))
    X <- m$x
    expect_true(m$status$final == "optimal" && isTRUE(m$status$polish),
                info=names(kw))
    expect_lt(.rel_err(c(rowSums(X), colSums(X)), b), 1e-6)
  }
  # totals (S, 1, 1, 1), x >= 0: every small total was fitted as 0
  for (S in c(1e9, 1e10)) {
    d <- c(S, 1, 1, 1)
    m <- clsp(problem="ap", m=4, p=4, b=c(d, d), bounds=c(0, NA))
    X <- m$x
    expect_true(m$status$final == "optimal" && isTRUE(m$status$polish),
                info=S)
    expect_lt(.rel_err(c(rowSums(X), colSums(X)), c(d, d)), 1e-4)
  }
  # S = 5e13: a small total of 1 is fitted, each row held to its own
  # terms (a floor of 100·eps·f, f ~ ||b||: 0); its rows differ in scale
  # by 5e13 > 1e12, and a warning says so
  d   <- c(5e13, 1, 1, 1)
  out <- .warns(clsp(problem="ap", m=4, p=4, b=c(d, d), bounds=c(0, NA)))
  m   <- out$value
  expect_true(any(grepl("differ in scale", out$msg)))
  X   <- m$x
  fit <- c(rowSums(X)[-1], colSums(X)[-1])
  expect_true(isTRUE(m$status$polish) && all(abs(fit - 1) < 0.1))
  # known x_11 = 1e8 and x_22 = 1 with totals (62499999.875, 1): the
  # unique minimizer has x_22 = 1 (3.0.1: 0, 'optimal', polish TRUE)
  b <- c(62499999.875, 1, 62499999.875, 1, 1e8, 1)
  m <- clsp(problem="ap", m=2, p=2, M=diag(4)[c(1, 4), ], b=b,
            bounds=c(0, NA))
  expect_lt(abs(m$x[2, 2] - 1), 1e-6)
  # a spanning tree, the other cells fixed by bounds (0, 0), with a
  # unique solution: only the unknowns that the polish fixed are
  # released, not those fixed by their bounds (3.0.1 and before: the
  # cells 13.13 and 8.79 at 0, 'optimal', polish TRUE)
  X <- rbind(c(1900021.43, 0, 0, 0), c(13.13, 0, 6255483502.37, 3698.63),
             c(0, 0, 0, 197.25), c(0, 8.79, 4135641885.97, 0))
  m <- clsp(problem="ap", m=4, p=4, b=c(rowSums(X), colSums(X)),
            bounds=lapply(as.numeric(t(X)), function(v)
                            if (v == 0) c(0, 0) else c(0, NA)))
  expect_true(isTRUE(m$status$polish) && .rel_err(m$x, X) < 1e-5)
  # a zero row total, whose w* from Step 1 is rounding noise (covered by
  # the floor of its row, the rounding of its unknowns): the polished
  # zeros are kept
  m <- clsp(problem="ap", m=2, p=2, b=c(45, 0, 0, 45), bounds=c(0, NA))
  expect_true(isTRUE(m$status$polish) && all(m$x[2, ] == 0))
  # the check of each row in .polish itself: fixing the small unknown
  # leaves row 2 unmet by 100 %, which the normwise check accepts; the
  # unknown is then released
  A  <- diag(2)
  w  <- c(1e8, 1)
  u  <- matrix(w, ncol=1L)
  lb <- c(0, 0)
  ub <- c(Inf, Inf)
  for (cs in list(list(kw=list(), x2=0),
                  list(kw=list(tol_row=1.49e-8, floor_row=1e-7), x2=1))) {
    out <- do.call(rclsp:::.polish, c(list(A, diag(2), w, u, u, lb, ub,
                                           1.49, 1.2e4, 1.49, 1e3), cs$kw))
    expect_true(out$polished && out$u[2, 1] == cs$x2)
  }
  # row 2 has only an unknown fixed by lb = ub, which is never released,
  # so that no candidate meets it: the first candidate is closer to the
  # rows than u and is returned, not as polished (u has a larger error in
  # row 1)
  lb  <- c(-Inf, 0.9)
  ub  <- c(Inf, 0.9)
  u   <- matrix(c(1.5, 0.9), ncol=1L)
  out <- rclsp:::.polish(A, diag(2), c(1, 1), c(0, 0), u, lb, ub, 1.49,
                         1.2e4, 1, 0, 1.49e-8, 1e-7)
  expect_true(!out$polished && .all_close(out$u, c(1, 0.9)))
})

test_that("a point reached by a release of the polish is certified", {
  # the small row x_5 = 3 is unmet by the first polished point; after x_5
  # is released, x_2 in [-20, 70] (optimum 27, only in rows with large
  # terms) crosses its bound and is fixed at -20 with a wrong-sign
  # multiplier (-141) that the tolerance of the large terms (149) would
  # accept: a point reached by a release is checked at the rounding level
  S      <- 1e10
  C      <- rbind(c(1, 1, 0, 1, 0), c(0, 1, 1, 0, 0), c(0, 0, 0, 0, 1))
  b      <- as.numeric(C %*% c(S, 27, 27 - S, 0, 3))
  bounds <- list(c(NA, NA), c(-20, 70), c(NA, NA), c(NA, 0), c(0, NA))
  for (kw in list(list(), list(solver="CLARABEL"))) {
    z <- as.numeric(do.call(clsp, c(list(C=C, b=b, bounds=bounds), kw))$z)
    expect_true(abs(z[2] - 27) < 1e-4 && abs(z[5] - 3) < 1e-4,
                info=names(kw))
  }
})

test_that("the rows of a point reached by a release are certified", {
  # the slack z_6 = 12.39 of row 1 (terms of 1.1e10): a point reached by
  # a release that fixes it at 0 misses row 1 by 12.39, within tolerance
  # of its terms but not at the rounding level, and is not kept (a check
  # of those rows at tolerance: z_6 = 0, polish TRUE)
  C      <- rbind(c(0, 0, 0, -3, 3), c(-1, -3, 0, 0, -4), c(0, 0, 0, 0, 4),
                  c(0, 4, 1, 0, 0))
  b      <- c(-5.5995032398274508e+09, -1.8540681154570638e+02,
              -3.7451429365102172e+01, 2.6045755513467827e+09)
  bounds <- list(c(10.161720725113561, NA), c(19.071975030033748, NA),
                 c(NA, NA), c(1866501084.0716588, 1866501084.0716588),
                 c(0, NA))
  for (kw in list(list(), list(solver="CLARABEL"))) {
    m <- do.call(clsp, c(list(C=C, S=diag(c(1, 1, -1, -1)), b=b,
                              bounds=bounds, slack_sign=TRUE,
                              Z=diag(c(1, 1, 1, 1, 0, 1, 1, 1, 1))), kw))
    z <- as.numeric(m$z)
    expect_true(isTRUE(m$status$polish), info=names(kw))
    expect_lt(abs(z[6] - 12.387525796890259), 1e-4)
  }
})

test_that("the polish detects the active set at a middle threshold", {
  # SCS (alpha = 1, x >= 0) left the cell of 0 of this 2 x 2 table at
  # 0.025, twice tolerance·s_u = 0.013, and the cell of 51 is within tol_v
  # = 108 of 0: the active set within tol_v fixes both and raises the
  # objective, the one within 0.013 fixes neither and crosses the bound;
  # the one within their geometric mean (1.2) is the exact table (before,
  # the solver point was returned with polish FALSE); the anchor differs
  # from X along (1, -1, -1, 1), which x_3 >= 0 stops at X
  X   <- c(51, 888345, 0, 233)
  A   <- rbind(c(1, 1, 0, 0), c(0, 0, 1, 1), c(1, 0, 1, 0), c(0, 1, 0, 1))
  U   <- svd(A)$u[, 1:3]                               # range of A
  w   <- as.numeric(A %*% X)
  u0  <- X + 222015.25 * c(1, -1, -1, 1)               # anchor (pinv)
  u   <- c(50.9749484, 888345.025, 0.0250333223, 232.974952)
  tol <- sqrt(.Machine$double.eps)                     # default
  f_b <- sqrt(sum(w^2))
  p   <- rclsp:::.polish(A, U, w, u0, u, rep(0, 4), rep(Inf, 4),
                         tol * max(X), sqrt(tol) * max(X), tol * f_b,
                         sqrt(tol) * sum((X - u0)^2), tol,
                         30 * .Machine$double.eps * f_b)
  expect_true(p$polished)
  expect_lte(max(abs(p$u - X)), 1e-14 * max(X))        # rounding
})

test_that("Step 2 checks every row of its result", {
  # x + y = 0, y + z = 1 next to t = 1e8, x >= 0 (zhat = (0, 0, 1, 1e8)):
  # the clipped anchor (0, 1/3, 2/3, 1e8) misses row 1 by 100 %, but by
  # only 1/3 <= tol_ae = 1.5 normwise, and was returned as 'optimal' by
  # the shortcut that calls no solver; it is now refused
  C <- rbind(c(1, 1, 0, 0), c(0, 1, 1, 0), c(0, 0, 0, 1))
  b <- c(0, 1, 1e8)
  m <- clsp(C=C, b=b, bounds=c(0, NA))
  expect_true(m$status$solver != ANCHOR)
  expect_true(m$status$final == "optimal" && isTRUE(m$status$polish))
  expect_true(.all_close(m$x, c(0, 0, 1, 1e8), rtol=1e-5, atol=1e-6))
  # the solvers: the program is solved in the correction from zhat, every
  # row scaled to its own terms (in v = u/s_u with one row scale,
  # CLARABEL missed row 1 by 0.23 at alpha = 0 and 0.245 at alpha = 0.35,
  # and by about 0.2 at alpha = 0, 0.35 and 1 with tolerance = 1e-12,
  # 'optimal')
  for (tol in list(NULL, 1e-12))
    for (alpha in c(0, 0.35, 1)) {
      out <- .warns(do.call(clsp, c(list(C=C, b=b, bounds=c(0, NA),
                                         alpha=alpha),
                                    if (!is.null(tol)) list(tolerance=tol))))
      m   <- out$value
      tag <- paste(c(tol, alpha, out$msg), collapse=" ")
      expect_true(.all_close(m$x, c(0, 0, 1, 1e8), rtol=1e-5, atol=1e-6),
                  info=tag)
      expect_true(m$status$final == "optimal" && length(out$msg) == 0L,
                  info=tag)
    }
  # the check of every row of a solver point (sqrt(tolerance) of its terms
  # plus its floor, the rounding of its unknowns): a point that misses row
  # 1 by 1/3 passes every normwise check (tol_v = 1.2e4 at the default
  # tolerance, 1e2 at 1e-12), and with a floor of tolerance·f (1.5 at the
  # default tolerance) also the row check; it is refused (for alpha = 1
  # after the polish; both polishes, which repair it, are left out here)
  # and the solvers are retried, then zhat (which meets every row) is
  # returned with a warning (3.0.1: 'optimal'); the model is solved whole
  # (.SPLIT = Inf; split, the block of 1e8 calls no solver, and the one
  # of 1 has 3 variables)
  solve <- rclsp:::.step2.solve
  for (cs in list(list(0.5, "CLARABEL: verification failed: a row"),
                  list(1,   "OSQP: verification failed: a row")))
    for (tol in list(NULL, 1e-12)) {
      kw  <- c(list(C=C, b=b, bounds=c(0, NA), alpha=cs[[1L]]),
               if (!is.null(tol)) list(tolerance=tol))
      y   <- with_mocked_bindings(.in_y(kw, c(0, 1 / 3, 2 / 3, 1e8)),
                                  .SPLIT=Inf)
      out <- with_mocked_bindings(
        .warns(do.call(clsp, kw)),
        .SPLIT=Inf,
        .polish=function(...) list(u=list(...)[[5L]], polished=FALSE),
        .polish.en=function(...) list(u=NULL, reason=NULL),
        .step2.solve=function(...) {                   # misses row 1
          out       <- solve(...)
          out$value <- matrix(y, ncol=1L)
          out
        })
      m   <- out$value
      tag <- paste(c(cs[[1L]], tol, m$status$final, m$status$retry),
                   collapse=" ")
      expect_true(startsWith(m$status$final,
                             "fallback: verification failed: a row"),
                  info=tag)
      expect_true(startsWith(m$status$retry, cs[[2L]]), info=tag)
      expect_identical(lengths(regmatches(m$status$retry,
                                          gregexpr("CLARABEL: verification",
                                                   m$status$retry))), 1L)
      expect_true(any(grepl("falling back", out$msg)), info=tag)
      expect_true(.all_close(m$x, c(0, 0, 1, 1e8), rtol=1e-5, atol=1e-6),
                  info=tag)
    }
})

test_that("Step 2 meets a small correction", {
  # x + y = a, y + z = 1, t = t_val, x >= 0, a = 0.5 - 1.5e-6: the anchor
  # misses row 1 by 1e-6 and is refused; the correction from zhat = (0, a,
  # 1 - a, t_val) (the minimizer for every alpha) is ~1e-6, and with the rows
  # divided by their terms (~1), OSQP saw coefficients of 1e-6 and
  # reported 'infeasible'; a row is now divided by at most s_d times its
  # largest coefficient
  C <- rbind(c(1, 1, 0, 0), c(0, 1, 1, 0), c(0, 0, 0, 1))
  a <- 0.5 - 1.5e-6
  for (t_val in c(1, 1e4, 1e8))
    for (alpha in c(0, 0.5, 1)) {
      out <- .warns(clsp(C=C, b=c(a, 1, t_val), bounds=c(0, NA), alpha=alpha))
      m   <- out$value
      tag <- paste(t_val, alpha)
      expect_true(m$status$final == "optimal" && length(out$msg) == 0L,
                  info=tag)
      expect_true(alpha < 1 || (m$status$solver == "OSQP" &&
                                is.null(m$status$retry)), info=tag)
      expect_true(.all_close(m$x, c(0, a, 1 - a, t_val), rtol=1e-12,
                             atol=1e-12), info=tag)
    }
})

test_that("Step 2 retries CLARABEL with a smaller regularization", {
  # a table whose row and column of 10 lie next to 1e9: the first CLARABEL
  # try meets them (with v = u/s_u and one row scale, x = (698, 999985767,
  # 8487, 698) was 'optimal_inaccurate')
  X   <- rbind(c(3, 1e9), c(7, 3))
  out <- .warns(clsp(problem="ap", m=2, p=2, b=c(rowSums(X), colSums(X)),
                     bounds=c(0, NA), alpha=0.5))
  m   <- out$value
  expect_true(m$status$final == "optimal" && length(out$msg) == 0L)
  expect_null(m$status$retry)
  expect_true(.all_close(m$x, rbind(c(10, 1e9 - 7), c(0, 10)), rtol=1e-5,
                         atol=1e-3))
  # the order of the solvers (a failure is injected), for alpha < 1 and 1:
  # CLARABEL is retried with static_regularization_constant = 1e-12
  # (default 1e-8), also if `solver` names it, unless CLARABEL is given
  # that option (at alpha = 1 without `solver`, it goes to OSQP); the
  # retry keeps the other CLARABEL options (here max_iter); a given SCS is
  # retried once (with its bounds scaled, see the test below)
  C     <- rbind(c(1, 1, 0, 0), c(0, 1, 1, 0), c(0, 0, 0, 1))
  b     <- c(0, 1, 1e8)
  solve <- rclsp:::.step2.solve
  for (cs in list(
         list(0.35, 1, list(), c("CLARABEL", "CLARABEL 1e-12")),
         list(1, 2, list(), c("OSQP 100000", "CLARABEL", "CLARABEL 1e-12")),
         list(0.35, 1, list(solver="CLARABEL", max_iter=400),
              c("CLARABEL 400", "CLARABEL 1e-12 400")),
         list(0.35, 1, list(solver="SCS"), c("SCS", "SCS")),
         list(0.35, 9, list(static_regularization_constant=1e-10),
              "CLARABEL 1e-10"),
         list(1, 2, list(static_regularization_constant=1e-10),
              c("OSQP 1e-10 100000", "CLARABEL", "CLARABEL 1e-12")))) {
    calls <- character(0)
    n_bad <- cs[[2L]]
    out   <- with_mocked_bindings(
      .warns(do.call(clsp, c(list(C=C, b=b, bounds=c(0, NA), alpha=cs[[1L]]),
                             cs[[3L]]))),
      .step2.solve=function(..., solver, args=list()) {  # the first n_bad
        calls <<- c(calls, paste(c(solver, vapply(
                    intersect(c("static_regularization_constant",
                                "max_iter"), names(args)),
                    function(k) as.character(args[[k]]), "")),
                    collapse=" "))
        if (length(calls) <= n_bad) stop("injected")
        solve(..., solver=solver, args=args)
      })
    m     <- out$value
    tag   <- paste(c(cs[[1L]], unlist(cs[[3L]]), calls), collapse=" ")
    expect_identical(calls, cs[[4L]], info=tag)
    expect_identical(m$status$final == "optimal", n_bad < 9, info=tag)
    if (n_bad < 9)
      expect_identical(m$status$retry,
                       paste(paste0(sub(" .*", "", head(cs[[4L]], -1L)),
                                    ": SolverError: injected"),
                             collapse="; "), info=tag)
  }
})

test_that("Step 2 scales its bounds and objective", {
  # a 2 x 2 table with a row and a column of 0 (x >= 0): with the bounds
  # in units of s_d, not of each cell's own size, CLARABEL ended a zero
  # cell 6e-13·s_d below 0 and its row partner as far above, and the
  # clipped point missed that row by 17 times its floor (30·eps·f); zhat
  # was returned with a warning
  for (alpha in c(0, 0.5)) {
    out <- .warns(clsp(problem="ap", m=2, p=2, b=c(0, 5.5, 0, 5.5),
                       bounds=c(0, NA), alpha=alpha))
    m   <- out$value
    expect_true(m$status$final == "optimal" && length(out$msg) == 0L,
                info=alpha)
    expect_true(.all_close(m$x, rbind(c(0, 0), c(0, 5.5)), rtol=1e-12,
                           atol=1e-12), info=alpha)
  }
  # a 3 x 4 table with one cell 1e8 times the others, in units of 1 and
  # 1e9 (alpha = 0.5): the objective (1 - alpha)·||d||_1 + alpha·s_d·
  # ||d||^2 is divided by the sum of its weights; in units of 1e9 (s_d =
  # 5e16), CLARABEL missed the rows by 1e3 times their tolerance (zhat
  # with a warning); before, in units of 1, totals were off by up to 46
  # times their size, 'optimal_inaccurate'
  X <- rbind(c(0.4010147407541093, 0, 0.41347028623409166,
               1.2084651202294487),
             c(0.6480351211435011, 0, 0.4245704472779477,
               0.011482869598983063),
             c(1.9515246582506236, 0.6280881052146166, 0.3929545738085161,
               1e8))
  for (unit in c(1, 1e9)) {
    b   <- c(rowSums(X), colSums(X)) * unit
    out <- .warns(clsp(problem="ap", m=3, p=4, b=b, bounds=c(0, NA),
                       alpha=0.5))
    m   <- out$value
    x   <- m$x
    expect_true(m$status$final == "optimal" && length(out$msg) == 0L,
                info=unit)
    expect_true(min(x) >= 0 && .all_close(c(rowSums(x), colSums(x)), b,
                                          rtol=1e-6, atol=0), info=unit)
    expect_lte(max(abs(m$z - m$zhat)), 1e-6 * unit)
  }
})

test_that("Step 2 sets the variables that a row holds to their bounds", {
  # a trade table with its diagonal fixed at 0 (lo = hi = 0) and a zero
  # row: every cell of that row must be 0, but CLARABEL leaves them at its
  # own resolution, +/-1e-12·s_d (here -8e-10 on the diagonal cell), and
  # the clipped point missed the zero row by 16 times its floor; such
  # variables (a row whose fitted value is its smallest over the bounds)
  # are now set to their bounds (before, zhat with a warning)
  X      <- rbind(c(0, 0, 0, 0, 0), c(5460, 0, 0, 0, 0), c(7, 4, 0, 796, 3),
                  c(86, 742, 0, 0, 4), c(0, 0, 2, 3, 0))
  bounds <- unlist(lapply(1:5, function(i) lapply(1:5, function(j)
                     if (i == j) c(0, 0) else c(0, NA))), recursive=FALSE)
  for (alpha in c(0.3, 0.5, 0.9)) {
    out <- .warns(clsp(problem="ap", m=5, p=5, b=c(rowSums(X), colSums(X)),
                       bounds=bounds, alpha=alpha))
    m   <- out$value
    expect_true(m$status$final == "optimal" && length(out$msg) == 0L,
                info=alpha)
    expect_true(all(m$x[1, ] == 0) && all(diag(m$x) == 0), info=alpha)
    expect_lt(m$status$eq_error, 1e-6)
  }
  # with M rows, A_k = U_k·S_k·V_k' carries rounding noise off the cells
  # of a row: -1e-15 on a cell >= 0 makes the smallest value of its zero
  # row -Inf, and 1e-15 on a cell held by no row must not fix it, so
  # coefficients below sqrt(eps) of a row's largest count as 0 (this 4 x 4
  # table with negative totals, a refit of ttest(simulate=TRUE), fell back
  # at alpha = 0; in the 3 x 3 table, fixing 3 cells did)
  b   <- c(-0.41055318279754366, 0.04390609017505714, 1.1141909591155932,
           0.20996179223238148, 0.7588971098965069, 1.6408925947945887,
           -0.17049344487430462, 1.4647843304979893, -0.7697527377693207,
           -1.2222069888717841, -0.28039156766294643, -0.3624018850543156,
           0.9945020960115352, 0.11473708183843634)
  out <- .warns(clsp(problem="ap", m=4, p=4, b=b,
                     M=diag(16)[c(1, 6, 11, 3, 5, 9), ], bounds=c(0, NA),
                     alpha=0))
  expect_true(out$value$status$final == "optimal" && length(out$msg) == 0L)
  cs  <- cases_510$held                                # numpy's rng 1179
  for (alpha in c(0, 0.5, 1)) {
    out <- .warns(clsp(problem="ap", m=3, p=3, b=cs$b,
                       M=diag(9)[cs$cells, , drop=FALSE], bounds=c(0, NA),
                       alpha=alpha))
    expect_true(out$value$status$final == "optimal" &&
                length(out$msg) == 0L, info=alpha)
  }
  # SCS is tried first with its bounds unscaled, as OSQP: with each bound
  # scaled to its variable's size (coefficients up to 1/tolerance), it
  # stopped at an objective 62 % above the minimum, x_4 = 2e-4 instead of
  # 1.875, reported as 'optimal' (the default solver finds the minimum)
  kw  <- list(problem="cmls", r=2, bounds=c(0, 118.15312543420214),
              alpha=1e-6,
              C=matrix(c(0, 1218.2419520820908, 18478.57151854489,
                         3900.38608842684, -6036.736984474197), 1L),
              M=rbind(c(0.2628671172577439, 0, 0, 0, 0), rep(0, 5)),
              b=c(189662.86664787677, 0.5083386965072214, 0))
  ref <- do.call(clsp, kw)
  out <- .warns(do.call(clsp, c(kw, list(solver="SCS"))))
  m   <- out$value
  expect_true(m$status$final == "optimal" && length(out$msg) == 0L)
  expect_true(.all_close(m$x, ref$x, rtol=1e-3, atol=1e-3))
  # and is retried with them scaled: on this table, unscaled, it missed a
  # row by 3e3 times its tolerance (on 300 such tables with cells of 1e6
  # to 1e11 next to cells of 0 to 10, 69 fell back to zhat); for alpha <
  # 1, its point is now polished on the first try
  X   <- rbind(c(0, 1), c(0, 0), c(9, 8459006115))
  kw  <- list(problem="ap", m=3, p=2, b=c(rowSums(X), colSums(X)),
              bounds=c(0, NA), alpha=0.5)
  ref <- do.call(clsp, kw)
  out <- .warns(do.call(clsp, c(kw, list(solver="SCS"))))
  m   <- out$value
  expect_true(m$status$final == "optimal" && length(out$msg) == 0L)
  expect_true(is.null(m$status$retry) && isTRUE(m$status$polish))
  expect_true(.all_close(m$x, ref$x, rtol=1e-6, atol=1e-4))
  # without the polish, the retry with scaled bounds meets the rows
  out <- with_mocked_bindings(.warns(do.call(clsp, c(kw,
                                                     list(solver="SCS")))),
                              .polish.en=function(...) list(u=NULL,
                                                            reason="off"))
  m   <- out$value
  expect_true(m$status$final == "optimal" && length(out$msg) == 0L)
  expect_true(startsWith(m$status$retry, "SCS: verification failed: a row"))
  expect_false(m$status$polish)
  expect_true(.all_close(m$x, ref$x, rtol=1e-6, atol=1e-4))
})

.cv_data <- function() {
  # README Example 5 data (replication 3 of numpy's rng 7)
  list(problem="ap", m=4, p=4, M=diag(16)[cases_510$cv_data$cells, ],
       b=cases_510$cv_data$b, bounds=c(0, NA))
}

test_that("cv_alpha(refit = TRUE) keeps the settings of the fit", {
  # cv_alpha(refit=TRUE) refits with the cond_tolerance of the fit (3.0.1:
  # reset to NULL, kappa(A) 4.417 -> 8.342, as in pyclsp) and with its
  # CVXR solver; seed = 2, not pyclsp's 3: R draws other folds than numpy,
  # and with seed = 3 every alpha gives the same predictions (seed 2
  # selects alpha = 0, as pyclsp's seed 3)
  kw  <- .cv_data()
  m   <- suppressWarnings(do.call(clsp, c(kw, list(cond_tolerance=0.2))))
  res <- suppressWarnings(cv_alpha(m, folds=4, seed=2, refit=TRUE))
  ref <- suppressWarnings(do.call(clsp, c(kw, list(cond_tolerance=0.2,
                                                   alpha=res$best))))
  m   <- res$model
  expect_true(res$informative && m$cond_tolerance == 0.2)
  expect_true(isTRUE(all.equal(m$kappaA, ref$kappaA)) &&
              .close(m$x, ref$x, 1e-9))
  expect_lt(abs(m$kappaA - 4.416995748985988), 1e-9)   # pyclsp 5.1.0
  # (SCS for pyclsp's ECOS, which CVXR does not install)
  m   <- suppressWarnings(do.call(clsp, c(kw, list(alpha=0, solver="SCS"))))
  res <- suppressWarnings(cv_alpha(m, folds=4, seed=2, refit=TRUE))
  m   <- res$model
  suppressWarnings(corr(m))
  expect_identical(m$solver_args, list(solver="SCS"))
  expect_identical(unique(vapply(res$fits, function(f) f$solver, "")),
                   "SCS")
  expect_true(res$informative && m$status$solver == "SCS")
})

test_that("solver options are not reused across solvers", {
  # OSQP options without a solver name (alpha = 1) are not passed to the
  # alpha < 1 fits, whose default solver (CLARABEL) rejects them
  m   <- suppressWarnings(do.call(clsp, c(.cv_data(),
                                          list(eps_abs=1e-9,
                                               max_iter=200000))))
  res <- suppressWarnings(cv_alpha(m, folds=4, seed=2))     # (see above)
  expect_identical(m$solver_args, list(eps_abs=1e-9, max_iter=200000))
  expect_true(res$informative && all(res$valid))
  expect_identical(sort(unique(vapply(res$fits, function(f)
                     paste(f$alpha == 1, f$solver), ""))),
                   c("FALSE CLARABEL", "TRUE OSQP"))
  expect_identical(rclsp:::.solver.kw(m, 0.5), list())
  expect_identical(rclsp:::.solver.kw(m, 1), m$solver_args)
})

test_that("the refits tolerate solver options", {
  # options that no solver checked at the fit (anchor feasible) do not
  # abort the refits of the diagnostics: the refits drop those that their
  # solver rejects and keep `solver` (pyclsp's options that cannot be
  # copied or pickled have no counterpart in R)
  cs <- cases_510$opts3                                # numpy's rng 1
  m  <- suppressWarnings(clsp(problem="ap", m=3, p=3,
                              M=diag(9)[cs$cells, ], b=cs$b,
                              bounds=c(0, NA), alpha=0.5, eps_abs=1e-9))
  expect_identical(m$status$solver, ANCHOR)
  t  <- suppressWarnings(ttest(m, sample_size=10, seed=1,
                               simulate=TRUE))         # CLARABEL: no eps_abs
  expect_identical(t$failures, 0L)
  r  <- suppressWarnings(cv_alpha(m, folds=2, seed=1))
  expect_true(all(r$valid))
  # an option that CLARABEL rejects by name (an R "unused argument")
  m  <- suppressWarnings(clsp(problem="ap", m=3, p=3, M=diag(9)[c(1, 5), ],
                              b=c(1, 10, 10, 1, 10, 10, 0.5, 4.75),
                              bounds=c(0, NA), solver="CLARABEL",
                              handle=1))
  expect_identical(m$solver_args, list(solver="CLARABEL", handle=1))
  r  <- suppressWarnings(corr(m))
  expect_identical(r$failures, 0L)
  t  <- suppressWarnings(ttest(m, sample_size=3, seed=1, simulate=TRUE))
  expect_identical(t$failures, 0L)
  res <- suppressWarnings(cv_alpha(m, folds=2, seed=1))
  sol <- unique(vapply(res$fits, function(f) f$solver, ""))
  expect_true("CLARABEL" %in% sol && all(sol %in% c("CLARABEL", ANCHOR)))
  # OSQP of CVXR ignores an unknown setting (here a misspelt max_iter),
  # which pyclsp's OSQP rejects: the refits run with it
  m  <- suppressWarnings(clsp(problem="ap", m=3, p=3, M=diag(9)[c(1, 5), ],
                              b=c(1, 10, 10, 1, 10, 10, 0.5, 4.75),
                              bounds=c(0, NA), solver="OSQP",
                              max_iters=1e6))
  t  <- suppressWarnings(ttest(m, sample_size=6, seed=1, simulate=TRUE))
  expect_identical(t$failures, 0L)
  # cv_alpha(refit=TRUE): its final refit keeps `solver` as well
  cs  <- cases_510$opts4                               # numpy's rng 0
  m   <- suppressWarnings(clsp(problem="ap", m=4, p=4,
                               M=diag(16)[cs$cells, ], b=cs$b,
                               bounds=c(0, NA), solver="OSQP",
                               max_iters=1e6))
  res <- suppressWarnings(cv_alpha(m, folds=2, seed=1,
                                   alphas=c(0, 0.5, 1), refit=TRUE))
  m   <- res$model
  expect_true(res$informative && m$solver_args$solver == "OSQP")
  expect_true(m$status$final == "optimal" && isTRUE(m$status$polish))
  m   <- rclsp:::.solve(m, alpha=0.5)
  expect_true(identical(m$solver_args, list()) &&
              m$status$final == "optimal")
})

# Connected blocks, exact zero rows and the supported range of row scales
test_that("the connected blocks are found", {
  # the blocks of A·Z by its exact nonzeros: split if their scales (|b_i|
  # + (|A|·|c|)_i, c = clip(0, lb, ub)) differ by more than 1e6; a zero
  # row or column is in no block; a non-diagonal Z: not split (each
  # block: the indices of its rows and of its columns)
  f   <- rclsp:::.blocks
  I   <- diag(2)
  inf <- rep(Inf, 2)
  ids <- function(blk) lapply(blk, function(v) lapply(v, as.integer))
  expect_null(f(I, I, matrix(c(1, 1e5)), -inf, inf))
  expect_identical(ids(f(I, I, matrix(c(1, 1e7)), -inf, inf)),
                   list(list(1L, 1L), list(2L, 2L)))
  expect_false(is.null(f(I, I, matrix(c(1, 1)), c(0, 1e7), inf)))
  expect_null(f(I, matrix(0.5, 2L, 2L), matrix(c(1, 1e7)), -inf, inf))
  A   <- rbind(c(1, 1, 0, 0), c(0, 0, 0, 0), c(0, 0, 1, 0))
  expect_identical(ids(f(A, diag(4), matrix(c(3, 2, 1e9)), -rep(1, 4),
                         rep(1, 4))),
                   list(list(1L, 1:2), list(3L, 3L)))
})

test_that("a small block next to a large one is met", {
  # x = 1, y = 1e15, 0 <= x <= 2: the release threshold of Step 1 in the
  # scale of ||b|| (10·eps·(|| |A|·|z| ||_2 + ||b||_2) = 4.4 > 1) left x
  # at 0, and (0, 1e15) was returned as 'optimal'; split, and solved
  # whole (.SPLIT = Inf), every component of .bvls is released in its own
  # terms
  kw <- list(C=diag(2), b=c(1, 1e15), bounds=list(c(0, 2), c(NA, NA)))
  for (split in c(rclsp:::.SPLIT, Inf))
    for (alpha in c(0, 0.35, 1)) {
      out <- with_mocked_bindings(.warns(do.call(clsp, c(kw,
                                                         list(alpha=alpha)))),
                                  .SPLIT=split)
      m   <- out$value
      tag <- paste(split, alpha, m$status$final, m$status$step1)
      expect_true(length(out$msg) == 0L && m$status$final == "optimal",
                  info=tag)
      expect_identical(m$status$step1, "converged", info=tag)
      expect_lt(abs(m$zhat[1, 1] - 1), 1e-12)
      expect_true(.all_close(m$x, c(1, 1e15), rtol=1e-12, atol=1e-12),
                  info=tag)
    }
})

test_that("exact zero rows are left out of A_k", {
  # the 7-unknown model at 8.2e15 with a zero row (b_i = 0) appended: the
  # zero row made the rows of A_k dependent, which switched on a floor of
  # 30·eps·||b|| ~ 55 in every row, and the rows of 23 were met as (4.6,
  # 0, 0, 0) at alpha = 0.35 and 1 ('optimal'); exact zero rows are now
  # left out of A_k, split or solved whole
  C  <- rbind(c(1, 2, 1, 1, 0, 0, 0), c(0, 2, 2, 2, 0, 0, 0),
              c(0, 0, 0, 0, 1, 2, 2), c(0, 0, 0, 0, 0, 0, 0))
  kw <- list(C=C, b=c(23, 23, 8246328410e6, 0),
             bounds=c(list(c(NA, NA), c(0, 4)), rep(list(c(0, NA)), 5L)))
  for (split in c(rclsp:::.SPLIT, Inf))
    for (alpha in c(0.35, 1)) {
      out <- with_mocked_bindings(.warns(do.call(clsp, c(kw,
                                                         list(alpha=alpha)))),
                                  .SPLIT=split)
      m   <- out$value
      tag <- paste(split, alpha, m$status$final)
      expect_true(length(out$msg) == 0L && m$status$final == "optimal",
                  info=tag)
      expect_true(.close(m$x[1:4], c(7.5, 4, 3.75, 3.75), 1e-12), info=tag)
      expect_true(.close(C[1:2, ] %*% m$zhat, c(23, 23), 1e-12), info=tag)
      expect_identical(as.numeric(m$sv_discarded), 0, info=tag)
    }
  # a zero row with b_i = 2 and a zero column (x_4): the zero row adds 2
  # to rho and the residual, the zero column keeps its anchor 0, and the
  # zero singular value is reported; the blocks (3, 1e9) are split
  kw <- list(C=rbind(c(1, 1, 0, 0), c(0, 0, 0, 0), c(0, 0, 1, 0)),
             b=c(3, 2, 1e9), bounds=c(0, NA))
  for (split in c(rclsp:::.SPLIT, Inf)) {
    out <- with_mocked_bindings(.warns(do.call(clsp, kw)), .SPLIT=split)
    m   <- out$value
    expect_true(length(out$msg) == 0L && m$status$final == "optimal",
                info=split)
    expect_lt(.rel_err(m$x, c(1.5, 1.5, 1e9, 0)), 1e-12)
    expect_true(abs(m$rho - 2) < 1e-12 && abs(m$residual - 2) < 1e-12,
                info=split)
    expect_identical(m$rank, 2L, info=split)
    expect_identical(as.numeric(m$sv_discarded), 0, info=split)
    expect_identical(m$status$bound_error, 0, info=split)
  }
})

test_that("a block whose rows differ in scale by over 1e12 warns", {
  # x + 1e13·y = 1e13 + 1, x + y = 2: its row of 2 is met only to the
  # rounding of the row of 2e13 (about 2e-3); a warning says so, not at
  # 1e11, nor for a zero total of cells at 0 next to 1e15 (no small row)
  for (cs in list(list(1e13, TRUE), list(1e11, FALSE))) {
    C   <- rbind(c(1, cs[[1L]]), c(1, 1))
    out <- .warns(clsp(C=C, b=as.numeric(C %*% c(1, 1))))
    expect_identical(any(grepl("differ in scale", out$msg)), cs[[2L]],
                     info=cs[[1L]])
  }
  out <- .warns(clsp(problem="ap", m=2, p=2, b=c(1e15, 0, 0, 1e15),
                     bounds=c(0, NA)))
  expect_false(any(grepl("differ in scale", out$msg)))
  expect_lt(.rel_err(out$value$x, rbind(c(0, 1e15), c(0, 0))), 1e-9)
})

test_that("Step 1 converges at a zero total", {
  # a 2 x 2 table with the totals (0, 5.5) by row and by column, x >= 0:
  # the cells of the zero total lie in rows whose terms are 0, and the
  # noise of the truncated A_k (rank 3 of 4) gave a gradient of 1.1e-15,
  # above their tolerance of 0 (Step 1 'not converged', and the wrappers
  # replaced every cell); the rounding level of each row now covers the
  # rounding of its unknowns and the noise of A_k, as in Step 2
  for (alpha in c(0, 0.35, 1)) {
    out <- .warns(clsp(problem="ap", m=2, p=2, b=c(0, 5.5, 0, 5.5),
                       bounds=c(0, NA), alpha=alpha))
    m   <- out$value
    expect_true(length(out$msg) == 0L && m$status$step1 == "converged",
                info=alpha)
    expect_identical(m$status$final, "optimal", info=alpha)
    expect_true(.close(t(m$x), c(0, 0, 0, 5.5), 1e-12), info=alpha)
  }
})

test_that("every block has the singular-value cutoff of the model", {
  # A = diag(1, 1e-9), b = (1e6, 1): the cutoff sqrt(2·eps)·sigma_max =
  # 2.1e-8 discards 1e-9 (x_2 = 0); with the cutoff of each block, the
  # split kept it (x_2 = 1e9), and one ulp of b_1 switched between the
  # split and the whole solve (.SPLIT = 1e6); every block now has the
  # cutoff of the whole model
  C <- diag(c(1, 1e-9))
  for (b1 in c(1e6, 1e6 + 2^-33))                      # (the next double)
    for (split in c(rclsp:::.SPLIT, 1, Inf)) {
      m   <- with_mocked_bindings(clsp(C=C, b=c(b1, 1)), .SPLIT=split)
      tag <- paste(b1 - 1e6, split, paste(m$x, collapse=" "))
      expect_true(m$rank == 1L && abs(m$x[2, 1]) < 1, info=tag)
      expect_lte(abs(m$x[1, 1] - b1), 1e-9 * b1)
      expect_lt(abs(m$rho - 1), 1e-9)
      expect_true(.close(m$sv_discarded, 1e-9, 1e-18), info=tag)
    }
})

test_that("a zero row keeps the default cutoff", {
  # A = diag(1, 2.3e-8), b = (1, 1): 2.3e-8 is above the default cutoff
  # sqrt(2·eps) = 2.1e-8 and kept (x_2 = 1/2.3e-8); a zero row 0 = 0
  # appended raised it to sqrt(3·eps) = 2.6e-8 (x_2 = 0); the default
  # cutoff counts only the rows that are not exactly zero
  A <- diag(c(1, 2.3e-8))
  for (cs in list(list(A, c(1, 1)), list(rbind(A, 0), c(1, 1, 0)))) {
    m <- clsp(C=cs[[1L]], b=cs[[2L]])
    expect_identical(m$rank, 2L, info=nrow(cs[[1L]]))
    expect_lt(.rel_err(m$x, c(1, 1 / 2.3e-8)), 1e-9)
  }
})

test_that("the norms are range-safe", {
  # rho, residual, eq_error, the NRMSE, R^2 and the sensitivity band
  # without overflow or underflow (squared entries): C = [[1], [0]], b =
  # (s, s) gave x = s, but rho = residual = 0 at s = 1e-170 and Inf at s =
  # 1e155 (exact: |s|) and an unbounded band (external review); with a
  # split model (blocks of s and 1e-7·s and a zero row) and a 2 x 2 table
  # with two noisy known cells, every value is that at s = 1 times s (R^2
  # and the NRMSE unchanged)
  fits <- function(s) suppressWarnings(list(
    clsp(C=matrix(c(1, 0), 2L), b=c(s, s)),
    clsp(C=rbind(diag(2), 0), b=c(s, 1e-7 * s, s)),
    clsp(problem="ap", m=2, p=2, M=diag(4)[c(1, 4), ],
         b=s * c(3, 7, 4, 6, 1.5, 4))))
  ref  <- fits(1)
  expect_true(abs(ref[[1L]]$rho - 1) < 1e-12 && ref[[3L]]$r2_partial < 1)
  for (s in c(1e-170, 1e155)) {
    ms <- fits(s)
    for (k in seq_along(ms)) {
      m   <- ms[[k]]
      r   <- ref[[k]]
      tag <- paste(s, k)
      expect_lt(.rel_err(m$x / s, r$x), 1e-12)
      for (a in c("rho", "residual"))
        expect_lt(abs(m[[a]] / s / r[[a]] - 1), 1e-12)
      expect_lte(m$status$eq_error, 1e-12 * s)
      expect_true(.close(m$z_lower / s, r$z_lower, 1e-12), info=tag)
      expect_true(.close(m$z_upper / s, r$z_upper, 1e-12), info=tag)
      expect_true(m$nrmse == r$nrmse || abs(m$nrmse / r$nrmse - 1) < 1e-12,
                  info=tag)
    }
    m <- ms[[3L]]
    r <- ref[[3L]]
    expect_lt(abs(m$r2_partial - r$r2_partial), 1e-12)
    expect_lt(abs(m$nrmse_partial / r$nrmse_partial - 1), 1e-12)
  }
})

test_that("an exactly constant b has sd = 0", {
  # sd(b) = 0 for exactly equal entries: b = (0.1, 0.1, 0.1), whose
  # numpy std is 1.4e-17 (the mean rounds), gave NRMSE 5.9e15, r2_partial
  # -3.5e31 and finite t-test p-values without a warning in pyclsp
  # (external review); three entries of 1.0 were already right
  for (v in c(0.1, 1)) {
    m   <- clsp(problem="", M=matrix(c(1, 0, 0), 3L), b=rep(v, 3))
    expect_true(m$nrmse == Inf && m$nrmse_partial == Inf, info=v)
    expect_true(is.nan(m$r2_partial), info=v)
    out <- .warns(ttest(m, sample_size=10, seed=1))
    expect_true(all(is.nan(unlist(out$value[c("p_one_left", "p_one_right",
                                              "p_two_sided")]))), info=v)
    expect_true(any(grepl("not finite", out$msg)), info=v)
  }
})

test_that("scale = TRUE has range-safe column lengths", {
  # C = [[s, 2s]], b = s has the scaled minimum-norm solution u = (s/2,
  # s/2), x = (0.5, 0.25), at every s > 0; at s = 1e-170 it gave (0.2,
  # 0.4) ('optimal'), at 1e155 (0, 0) with rank 0, or a clspError with x
  # >= 0 (external review); unscaled, x = (0.2, 0.4), and the bounded first
  # step converges (its column weights overflowed: 'bvls fallback')
  for (s in c(1, 1e-170, 1e155))
    for (bounds in list(NULL, c(0, NA))) {
      kw  <- list(C=matrix(c(s, 2 * s), 1L), b=s, bounds=bounds)
      out <- .warns(do.call(clsp, c(kw, list(scale=TRUE))))
      m   <- out$value
      tag <- paste(s, length(bounds), paste(out$msg, collapse=" "))
      expect_true(.rel_err(m$x, c(0.5, 0.25)) < 1e-12 && m$rank == 1L,
                  info=tag)
      # (no overflow warnings in R, unlike numpy at 1e155)
      expect_length(out$msg, 0L)
      m   <- do.call(clsp, c(kw, list(scale=FALSE)))
      expect_lt(.rel_err(m$x, c(0.2, 0.4)), 1e-12)
      expect_identical(m$status$step1, "converged", info=tag)
    }
})

test_that("r2_partial is range-safe", {
  # R^2 of the M rows without overflow through the mean of b_M: M = [[1],
  # [0], [0]], b = s·(0.75, 0.6, 0.5) gave r2_partial = -18.26 at s = 1
  # and 1e307 but NaN at 1e308, whose sum 1.85e308 overflowed (external
  # review); the rows of M and b in two orders (the same model, with the
  # same R^2 and partial NRMSE)
  M <- matrix(c(1, 0, 0), 3L)
  b <- c(0.75, 0.6, 0.5)
  for (o in list(1:3, c(3L, 1L, 2L)))
    for (s in c(1, 1e307, 1e308)) {
      m   <- suppressWarnings(clsp(problem="", M=M[o, , drop=FALSE],
                                   b=s * b[o]))
      tag <- paste(paste(o, collapse=""), s)
      expect_lt(abs(m$r2_partial + 18.263157894736842), 1e-9)
      expect_lt(abs(m$nrmse_partial / 4.388981418818818 - 1), 1e-9)
    }
})
