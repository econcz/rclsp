# Ancillary functions of the test suite (independent references computed
# with base R only, ported from tests/test_clsp.py of pyclsp 5.1.0)
TOL     <- 1e-8                                        # numerical tolerance
X_AP    <- matrix(c(.50, .25,  .25,                    # known AP case
                    .25, 4.75, 5.0,
                    .25, 5.0,  4.75), 3L, byrow=TRUE)
B_AP    <- c(rowSums(X_AP), colSums(X_AP))             # [1,10,10,1,10,10]
X_AP_NN <- matrix(c(0.0, .50,  .50,                    # min-norm, x >= 0
                    .50, 4.75, 4.75,
                    .50, 4.75, 4.75), 3L, byrow=TRUE)
A_KKT   <- matrix(c(1, -2, 0, 1), 2L, byrow=TRUE)      # x >= 0: x = [1, 0]
B_KKT   <- c(1, -1)
A_RED   <- matrix(c(1, 1e-8, 0, 0), 2L, byrow=TRUE)    # s = 1e-8 after fixing
B_RED   <- c(1, 0)
ANCHOR  <- "none (anchor feasible)"                    # status$solver

.close <- function(a, b, tol=TOL)
  isTRUE(all(abs(as.numeric(a) - as.numeric(b)) <= tol))

.rel_err <- function(x, ref) {
  # largest error relative to each component (absolute for zeros)
  x   <- as.numeric(x)
  ref <- as.numeric(ref)
  max(abs(x - ref) / pmax(abs(ref), 1))
}

.all_close <- function(a, b, rtol=1e-5, atol=1e-8)     # numpy's allclose
  isTRUE(all(abs(as.numeric(a) - as.numeric(b)) <=
             atol + rtol * abs(as.numeric(b))))

.ap_matrix <- function(m, p)                           # row, then column sums
  rbind(kronecker(diag(m), matrix(1, 1, p)),
        kronecker(matrix(1, 1, m), diag(p)))

.min_norm <- function(A, b) {                          # Moore-Penrose solution
  s <- svd(A)
  k <- s$d > max(dim(A)) * .Machine$double.eps * s$d[1]
  as.numeric(s$v[, k, drop=FALSE] %*% (crossprod(s$u[, k, drop=FALSE], b) /
                                       s$d[k]))
}

.tsvd <- function(A, b, cutoff) {                      # truncated SVD solution
  s <- svd(A)
  k <- s$d > cutoff * s$d[1]
  as.numeric(s$v[, k, drop=FALSE] %*% (crossprod(s$u[, k, drop=FALSE], b) /
                                       s$d[k]))
}

.svd_matrix <- function(n_row, n_col, s) {             # prescribed sing. values
  U <- qr.Q(qr(matrix(rnorm(n_row * n_row), n_row)))
  V <- qr.Q(qr(matrix(rnorm(n_col * n_col), n_col)))
  U[, seq_along(s), drop=FALSE] %*% diag(s, nrow=length(s)) %*%
    t(V[, seq_along(s), drop=FALSE])
}

.lstsq <- function(A, b) {                             # minimum-norm LS
  if (ncol(A) == 0L) return(numeric(0))
  s <- svd(A)
  k <- s$d > 1e-12 * max(c(s$d, 0))
  as.numeric(s$v[, k, drop=FALSE] %*% (crossprod(s$u[, k, drop=FALSE], b) /
                                       s$d[k]))
}

.states <- function(lb, ub)                            # free, at lb, at ub
  as.matrix(expand.grid(lapply(seq_along(lb), function(j)
    c(0L, if (is.finite(lb[j])) 1L, if (is.finite(ub[j]) && ub[j] > lb[j])
      2L))))

.bounded_ls <- function(A, b, lb, ub) {
  # bounded least squares by enumeration of the active sets (exact)
  best <- list(res=Inf, z=NULL)
  st   <- .states(lb, ub)
  for (i in seq_len(nrow(st))) {
    s     <- st[i, ]
    fs    <- s == 0L & lb < ub
    z     <- ifelse(s == 1L | lb == ub, lb, ifelse(s == 2L, ub, 0))
    z[fs] <- .lstsq(A[, fs, drop=FALSE], b - A[, !fs, drop=FALSE] %*% z[!fs])
    if (all(z >= lb - 1e-12) && all(z <= ub + 1e-12)) {
      res <- sqrt(sum((b - A %*% z)^2))
      if (res < best$res) best <- list(res=res, z=z)
    }
  }
  best
}

.exact_projection <- function(A, w, z0, lb, ub) {
  # argmin ||z - z0||_2 s.t. A·z = w, lb <= z <= ub (active sets)
  s    <- svd(A)
  U    <- s$u[, s$d > 1e-12 * s$d[1], drop=FALSE]
  best <- list(f=Inf, z=NULL)
  st   <- .states(lb, ub)
  for (i in seq_len(nrow(st))) {
    fs   <- st[i, ] == 0L
    z    <- ifelse(st[i, ] == 1L, lb, ifelse(st[i, ] == 2L, ub, 0))
    if (any(fs)) {
      P     <- crossprod(U, A[, fs, drop=FALSE])
      z[fs] <- z0[fs] + .lstsq(P, crossprod(U, w - A[, !fs, drop=FALSE] %*%
                                               z[!fs]) - P %*% z0[fs])
    }
    if (sqrt(sum((A %*% z - w)^2)) <= 1e-10 * max(1, sqrt(sum(w^2))) &&
        all(z >= lb - 1e-12) && all(z <= ub + 1e-12) &&
        sum((z - z0)^2) < best$f)
      best <- list(f=sum((z - z0)^2), z=z)
  }
  best$z
}

.in_y <- function(kw, u) {
  # u in the units of the Step 2 variable y = (u - u_hat) / s_d (u_hat: the
  # bounded Step 1 fit, s_d = min(||u_hat - zhat0||_inf, ||u_hat||_inf)),
  # for a fit with Z = I and without scale
  m   <- do.call(clsp, utils::modifyList(kw, list(final=FALSE)))
  u_h <- as.numeric(m$zhat)
  s_d <- min(max(abs(u_h - as.numeric(m$zhat0))), max(abs(u_h)))
  (as.numeric(u) - u_h) / s_d
}

.warns <- function(expr) {
  # value of expr and the messages of the warnings issued
  msg <- character(0)
  val <- withCallingHandlers(expr, warning=function(w) {
    msg <<- c(msg, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  list(value=val, msg=msg)
}

# known AP case, m = p = 3
.ap <- function(...) {
  args <- utils::modifyList(list(problem="ap", m=3, p=3, b=B_AP, final=FALSE),
                            list(...))
  do.call(clsp, args)
}

.consistent_general <- function(seed, k=2L, l=3L, n=7L) {
  set.seed(seed)
  C  <- matrix(rnorm(k * n), k)
  M  <- matrix(rnorm(l * n), l)
  x0 <- rnorm(n)
  list(C=C, M=M, b=c(C %*% x0, M %*% x0))
}

.sign_free_reference <- function(C, M, b) {
  # x = argmin ||x||^2 + ||b_M - Mx||^2 s.t. Cx = b_C (KKT system)
  k   <- nrow(C)
  n   <- ncol(C)
  K   <- rbind(cbind(diag(n) + crossprod(M), t(C)),
               cbind(C, matrix(0, k, k)))
  rhs <- c(crossprod(M, b[-seq_len(k)]), b[seq_len(k)])
  solve(K, rhs)[seq_len(n)]
}

.bvls_case <- function(kind, seed) {                   # benchmark regimes
  set.seed(seed)
  A  <- if (kind == "over_box")             matrix(rnorm(24), 6L)          else
        if (startsWith(kind, "under"))      matrix(rnorm(18), 3L)          else
        matrix(rnorm(15), 5L) %*% matrix(rnorm(15), 3L)
  b  <- rnorm(nrow(A))
  lh <- if (kind == "under_nonnegative") c(0, Inf) else c(-0.3, 0.7)
  list(A=A, b=b, lo=lh[1], hi=lh[2])
}

.bvls_gap <- function(cs) {
  # residual gap to the exact bounded least squares, bound violation, fit
  n   <- ncol(cs$A)
  opt <- .bounded_ls(cs$A, cs$b, rep(cs$lo, n), rep(cs$hi, n))$res
  out <- .warns(clsp(C=cs$A, b=cs$b, bounds=c(cs$lo, cs$hi), final=FALSE))
  z   <- as.numeric(out$value$z)
  list(gap=sqrt(sum((cs$b - cs$A %*% z)^2)) - opt,
       viol=max(0, max(cs$lo - z), max(z - cs$hi)), fit=out$value,
       msg=out$msg)
}

.cv_ap <- function(seed) {
  # AP 4x4, x >= 0, with 8 known cells observed with noise (M rows)
  set.seed(seed)
  X     <- matrix(runif(16, 0, 3), 4L, byrow=TRUE)
  X[matrix(runif(16), 4L) < 0.3] <- 0
  cells <- sample.int(16L, 8L)
  b     <- c(rowSums(X), colSums(X), as.numeric(t(X))[cells] +
             0.3 * rnorm(8))
  clsp(problem="ap", m=4, p=4, M=diag(16)[cells, ], b=b, bounds=c(0, NA))
}
