################################################################################
# Exact polish of a Step 2 point for 0 <= alpha <= 1 (alpha = 0: a linear
# program)
################################################################################
# Step 2 minimizes f(u) = (1 - alpha)·||u - u0||_1 + alpha·||u - u0||_2^2
# subject to B·u = w (B = A_k, w = w*) and lb <= u <= ub. With d = u - u0, a
# multiplier lambda and xi_j in the subdifferential of |d_j|, its KKT
# conditions read
#
#     2·alpha·d_j + (1 - alpha)·xi_j + (B'·lambda)_j = mu_j,
#
# mu_j = 0 for a free u_j, mu_j >= 0 at a lower and <= 0 at an upper bound.
# An interior-point solver meets them relative to its largest terms, so a
# small u_j next to large ones can be far from its optimum while f is
# within the solver's tolerance. .polish.en solves them by an active-set
# method from the solver's point, with every tolerance in the terms of its
# own row, cell or condition, none in the scale of the largest ones.
# (c1 and a below are the weights 1 - alpha and alpha.)
################################################################################
.row.tol <- function(B_abs, w, u, nnz, floor_row) {
  # Rounding level of each row of B·u = w at u, 10·eps·(n_i + 1)·(|B|·|u|
  # + |w|)_i + `floor_row` (n_i: the entries of row i above the noise;
  # `floor_row` a scalar, one value per row or a function of u)
  fl <- if (is.function(floor_row)) floor_row(u) else floor_row
  10 * .Machine$double.eps * (nnz + 1) *
    (as.numeric(B_abs %*% abs(u)) + abs(w)) + as.numeric(fl)
}
.row.ratio <- function(A, w, u, floor_row=0) {
  # Largest ratio of the error of a row of A·u = w to its rounding level
  # (see .row.tol; <= 1: every row met in its own terms)
  A     <- as.matrix(A)
  A_abs <- abs(A)
  u     <- as.numeric(u)
  w     <- as.numeric(w)
  nnz   <- rowSums(A_abs > max(dim(A)) * .Machine$double.eps *
                   max(A_abs, 0))
  max(abs(as.numeric(A %*% u) - w) /
      pmax(.row.tol(A_abs, w, u, nnz, floor_row), .Machine$double.xmin), 0)
}
.sets <- function(u, u0, lb, ub, t_b, t_k) {
  # Fixed (lb = ub), lower, upper, kink (d_j = 0) and free sets of u, a u_j
  # within t_b of a bound (the nearer one) or t_k of u0_j counting as on it
  # (a comparison with NaN is FALSE, as in NumPy)
  fix   <- (lb >= ub) %in% TRUE
  # the nearer bound: a cell at its upper bound 7 (lb = 0) within t_j of
  # both was taken at 0, whose sign condition then failed
  at_lb <- (!fix & is.finite(lb) & (u - lb <= t_b) &
            (u - lb <= ub - u)) %in% TRUE
  at_ub <- (!fix & is.finite(ub) & (ub - u <= t_b) & !at_lb) %in% TRUE
  kink  <- (!(fix | at_lb | at_ub) & (abs(u - u0) <= t_k)) %in% TRUE
  free  <- !(fix | at_lb | at_ub | kink)
  list(fix=fix, at_lb=at_lb, at_ub=at_ub, kink=kink, free=free)
}
.viol.abs <- function(v, d, alpha, sets, s, t_j) {
  # Violation of each KKT condition in absolute (gradient) units, for v =
  # B'·lambda; at a bound within t_j of the anchor, xi_j is free in [-1, 1]
  # and the most favourable value is taken
  c1   <- 1 - alpha
  a    <- alpha
  e    <- numeric(length(d))
  e[sets$free]  <- abs(c1 * s + 2 * a * d + v)[sets$free]
  e[sets$kink]  <- pmax(abs(v + 2 * a * d) - c1, 0)[sets$kink]
  xi_l <- ifelse(d < -t_j, -1, 1)
  xi_h <- ifelse(d > t_j, 1, -1)
  e[sets$at_lb] <- pmax(-(2 * a * d + c1 * xi_l + v), 0)[sets$at_lb]
  e[sets$at_ub] <- pmax(2 * a * d + c1 * xi_h + v, 0)[sets$at_ub]
  e
}
.lp.abs <- function(B, N, v, d, alpha, sets, t_j) {
  # Shift lambda by N·t (N spans the null space of B_F', which leaves the
  # free conditions unchanged) to minimize the sum of the violations of the
  # kink and bound conditions. The large part of t is removed first by least
  # squares on the centres of the conditions, so that HiGHS works on O(1)
  # quantities, and the conditions that HiGHS leaves active (within its
  # tolerance of 1e-10) are then met by least squares to the rounding
  # level. Returns N·t or NULL.
  kink  <- sets$kink
  at_lb <- sets$at_lb
  at_ub <- sets$at_ub
  c1    <- 1 - alpha
  a     <- alpha
  G     <- crossprod(B, N)                             # B'·N
  h     <- v + 2 * a * d
  xi_l  <- ifelse(d < -t_j, -1, 1)
  xi_h  <- ifelse(d > t_j, 1, -1)
  nf    <- kink | at_lb | at_ub
  if (!any(nf))
    return(NULL)
  # centres: 0 for a kink, a multiplier of +/-(1 - alpha) at a bound
  tgt   <- ifelse(kink, 0, ifelse(at_lb, c1 - c1 * xi_l, -c1 - c1 * xi_h))
  t0    <- .lstsq(G[nf, , drop=FALSE], tgt[nf] - h[nf])
  r     <- h + as.numeric(G %*% t0)
  Gm    <- rbind(G[kink, , drop=FALSE], -G[kink, , drop=FALSE],
                 -G[at_lb, , drop=FALSE], G[at_ub, , drop=FALSE])
  rhs   <- c((c1 - r)[kink], (c1 + r)[kink], (r + c1 * xi_l)[at_lb],
             -(r + c1 * xi_h)[at_ub])
  # the sum of the violations, not their largest: a minimax lambda shares an
  # unavoidable violation (a kink whose row multiplier is set by a free
  # cell) with conditions that could be met, and the release then picked
  # one of those (a cycle); min sum(z) s.t. Gm·t - z <= rhs, z >= 0, solved
  # by HiGHS as in scipy.optimize.linprog(method="highs")
  k     <- length(rhs)
  n_t   <- ncol(N)
  res   <- tryCatch(suppressWarnings(highs::highs_solve(
             L=c(rep(0, n_t), rep(1, k)), lower=c(rep(-Inf, n_t), rep(0, k)),
             upper=rep(Inf, n_t + k), A=cbind(Gm, -diag(1, k)),
             lhs=rep(-Inf, k), rhs=rhs,
             control=highs::highs_control(
               presolve="on", simplex_strategy=1L,     # (dual simplex)
               primal_feasibility_tolerance=1e-10,
               dual_feasibility_tolerance=1e-10))),
             error=function(e) NULL)
  # (suppressWarnings: HiGHS reports the entries <= 1e-9 that it drops, as
  # it does silently in scipy)
  if (is.null(res) || !identical(as.integer(res$status), 7L))  # kOptimal
    return(as.numeric(N %*% t0))
  t     <- res$primal_solution[seq_len(n_t)]
  vio   <- function(t) pmax(as.numeric(Gm %*% t) - rhs, 0)
  # the conditions at their limit (within the tolerance of HiGHS)
  act   <- abs(as.numeric(Gm %*% t) - rhs) <=
           1e-9 * (as.numeric(abs(Gm) %*% abs(t)) + abs(rhs) + c1)
  if (any(act)) {
    t_r <- t + .lstsq(Gm[act, , drop=FALSE],
                      rhs[act] - as.numeric(Gm[act, , drop=FALSE] %*% t))
    if (sum(vio(t_r)) <= sum(vio(t)))
      t <- t_r
  }
  as.numeric(N %*% (t0 + t))
}
.ratio.test <- function(u, p, u0, lb, ub, s, free, lim, thr) {
  # Largest step tau <= lim along p (on the free set) before a free u_j
  # reaches a bound or its kink; the blocking index (0 if none) and its kind
  # (the first index, then a bound before the kink). A component |p_j| <=
  # thr_j (rounding level of the step) does not block: noise of 1e-11 on a
  # cell of 6e4 sitting on its bound stopped every step at tau = 0 and the
  # release then cycled
  idx <- which(free)
  u_f <- u[idx]
  l_f <- lb[idx]
  h_f <- ub[idx]
  ok  <- ((p != 0) & (abs(p) > thr[idx])) %in% TRUE    # (NaN: FALSE)
  t_l <- ifelse(ok & (p < 0) & is.finite(l_f), (l_f - u_f) / p, Inf)
  t_h <- ifelse(ok & (p > 0) & is.finite(h_f), (h_f - u_f) / p, Inf)
  t_k <- ifelse(ok & (s[idx] * p < 0), (u0[idx] - u_f) / p, Inf)
  T_s <- pmax(as.numeric(rbind(t_l, t_h, t_k)), 0)     # (l, h, k) per index
  if (length(T_s) == 0L || !isTRUE(min(T_s) < lim))
    return(list(tau=lim, j=0L, kind=NULL))
  i   <- which.min(T_s)
  list(tau=T_s[i], j=idx[(i - 1L) %/% 3L + 1L],
       kind=c("lb", "ub", "kink")[(i - 1L) %% 3L + 1L])
}
.move <- function(j, kind, u, lb, ub, u0, sets, r) {
  # Fix the free cell j on its constraint (lb, ub or kink). A kink within r
  # of a bound goes on the bound, whose condition at d_j = 0 admits any xi_j
  # in [-1, 1]: an anchor of 6.5e-17 over lb = 0 cycled between the kink and
  # the release. Returns the new u and sets
  sets$free[j] <- FALSE
  if (kind == "kink" && abs(u0[j] - lb[j]) <= r) {
    kind <- "lb"
  } else if (kind == "kink" && abs(ub[j] - u0[j]) <= r) {
    kind <- "ub"
  }
  if (kind == "lb") {
    sets$at_lb[j] <- TRUE
    u[j]          <- lb[j]
  } else if (kind == "ub") {
    sets$at_ub[j] <- TRUE
    u[j]          <- ub[j]
  } else {
    sets$kink[j]  <- TRUE
    u[j]          <- u0[j]
  }
  list(u=u, sets=sets)
}
.polish.en <- function(A, w, u, u0, lb, ub, alpha, floor_row=0, it_max=NULL) {
  # Exact Step 2 point for 0 <= alpha <= 1 by a primal active-set method
  # from the verified solver point u.
  #
  # Each cell is fixed (on a bound or its kink) or free. On the free set F
  # with the signs s of d_F, the equality problem min alpha·||d_F||_2^2 +
  # (1 - alpha)·s_F'·d_F s.t. B·u = w is solved for the correction of u:
  # its rows by B_F^+ (singular values of B_F below 10·max(dim(B))·eps·
  # ||B||_2, the noise of a truncated SVD, dropped), its null-space part
  # from d_F and N·N'·s_F (N: null space of B_F) separately, so that the
  # large (1 - alpha)/(2·alpha)·s_F of a small alpha does not cancel against
  # u0, then two passes of refinement of the rows and of the free
  # conditions, each residual exact to its own terms. A step that would
  # change a sign or cross a bound stops there and fixes that cell; at a
  # full step, cells that end on (or by noise across) their kink or a bound
  # are fixed there, and then the most violated kink or bound condition is
  # released, one at a time. Rows that the free set cannot meet release one
  # fixed cell in them. For alpha = 0 (a linear program), a minimum-norm
  # step restores the rows, f decreases along -N·N'·s_F until a cell blocks,
  # and a released cell moves by a simplex-like step. A repeated active set
  # switches the release to Bland's rule.
  #
  # Every tolerance is componentwise: a row is met within 10·eps·(n_i + 1)
  # of its own terms (n_i: its entries) plus `floor_row`; a cell is on a
  # bound or its kink within t_j, the rounding level of its own value and
  # anchor plus the largest move that keeps each of its rows within its
  # tolerance; a step below the rounding level of the cell (t_j, or B_F^+
  # applied to the tolerances of the rows) does not block; a KKT condition
  # holds within the rounding level of its own terms and of lambda (as
  # propagated from the free conditions), plus 2·alpha times that of its
  # cell.
  #
  # Arguments: A, A_k (m x n); w, u, u0, lb, ub, w*, the verified solver
  # point, the anchor and the bounds (units of u; -Inf/Inf if unbounded);
  # alpha, 0 <= alpha <= 1; floor_row (default 0), the absolute floor of
  # the tolerance of each row, a scalar, one value per row or a function of
  # u that returns them (the solve: the rounding of each row's unknowns,
  # 10·eps·(|A_k|·sigma)_i, plus the noise of a truncated A_k in the row);
  # it_max (default NULL), the limit of the iterations (4·n + 20 if NULL).
  #
  # Returns list(u=<the polished point (a numeric vector, units of u)>,
  # reason=NULL) or list(u=NULL, reason=<"cycle", "limit", "overfixed",
  # "free unmet", "locked", "unbounded" or "rows">).
  eps    <- .Machine$double.eps
  B      <- as.matrix(A)
  storage.mode(B) <- "double"
  B_abs  <- abs(B)
  w      <- as.numeric(w)
  u0     <- as.numeric(u0)
  u      <- as.numeric(u)
  lb     <- as.numeric(lb)
  ub     <- as.numeric(ub)
  n      <- length(u)
  m      <- length(w)
  c1     <- 1 - alpha
  a      <- alpha
  it_max <- if (is.null(it_max)) 4 * n + 20 else it_max
  # entries above the rounding noise of a truncated SVD (as in .polish)
  a_tiny <- max(dim(B)) * eps * max(B_abs, 0)
  big    <- B_abs > a_tiny
  nnz_r  <- rowSums(big)
  nnz_c  <- colSums(big)
  B_inv  <- matrix(0, nrow(B), ncol(B))
  B_inv[big] <- 1 / B_abs[big]
  e_row  <- function(v) .row.tol(B_abs, w, v, nnz_r, floor_row)
  own    <- function(v) 4 * eps * (abs(v) + abs(u0))
  t_cell <- function(v) {
    # rounding level of each cell at v on a bound (of its value) and on its
    # kink (also of its anchor: one of 1.3e6 put a cell of 7e-11 on its
    # bound 0, a cycle), plus the largest move that keeps each of its rows
    # within its tolerance
    rho <- if (m > 0L) apply(ifelse(big, e_row(v) * B_inv, Inf), 2L, min)
           else        rep(Inf, n)
    rho <- ifelse(is.finite(rho), rho, 0)
    list(4 * eps * abs(v) + rho, own(v) + rho)
  }
  sets   <- function() list(fix=fix, at_lb=at_lb, at_ub=at_ub, kink=kink,
                            free=free)
  move   <- function(j, kind, r) {
    # .move on the state of this call (u and the sets)
    mv     <- .move(j, kind, u, lb, ub, u0, sets(), r)
    u     <<- mv$u
    at_lb <<- mv$sets$at_lb
    at_ub <<- mv$sets$at_ub
    kink  <<- mv$sets$kink
    free  <<- mv$sets$free
  }
  s_cut  <- 10 * max(dim(B)) * eps *
            (if (length(B)) svd(B, nu=0L, nv=0L)$d[1L] else 0)
  t_c    <- t_cell(u)
  st     <- .sets(u, u0, lb, ub, t_c[[1L]], t_c[[2L]])
  fix    <- st$fix
  at_lb  <- st$at_lb
  at_ub  <- st$at_ub
  kink   <- st$kink
  free   <- st$free
  s      <- sign(u - u0)
  u      <- ifelse(fix | at_lb, lb, ifelse(at_ub, ub, ifelse(kink, u0, u)))
  seen   <- character(0)
  bland  <- FALSE                                      # anti-cycling rule
  need   <- logical(n)                                 # released for rows
  for (it in seq_len(it_max)) {
    res   <- w - as.numeric(B %*% u)
    rows  <- isTRUE(all(abs(res) <= e_row(u)))         # rows met at u
    key   <- paste(paste(as.integer(c(free, at_lb, at_ub)), collapse=""),
                   paste(s[free], collapse=","), rows)
    if (key %in% seen) {
      # a degenerate vertex (cells on one common bound): the smallest
      # violated index is released from now on (Bland)
      if (bland)
        return(list(u=NULL, reason="cycle"))
      bland <- TRUE
      seen  <- character(0)
    }
    seen  <- c(seen, key)
    B_F   <- B[, free, drop=FALSE]
    n_F   <- ncol(B_F)
    sv    <- .svd(B_F)
    # A_k (a truncated SVD) carries noise of eps·||A_k|| in each entry: two
    # free columns of 1 and -1 kept a singular value of 3.5e-15, and
    # B_F^+·r moved both by 1.5e11 (an LP polish 34% worse)
    k_F   <- sv$d > max(max(dim(B_F)) * eps * max(sv$d, 0), s_cut)
    U_k   <- sv$u[, k_F, drop=FALSE]
    V_k   <- sv$v[, k_F, drop=FALSE]
    P     <- (V_k / rep(sv$d[k_F], each=n_F)) %*% t(U_k)    # B_F^+
    P_abs <- abs(P)
    V_abs <- abs(V_k)
    # terms summed in V_k'·x (nonzeros of each column) and in V_k·y
    n_V   <- colSums(V_k != 0) + ncol(V_k)
    null  <- function(x, ex) {
      # N·N'·x = x - V_k·V_k'·x with its entries at the rounding level of
      # their terms (ex: that of x) set to 0, as 1/(2·alpha) times such
      # noise is not a step (x3 = x4 split by 1.8e-4 at alpha = 1e-12,
      # identical columns)
      ex  <- rep_len(ex, length(x))
      q   <- x - as.numeric(V_k %*% crossprod(V_k, x))
      rnd <- (ex + as.numeric(V_abs %*% crossprod(V_abs, ex)) + 2 * eps *
              (abs(x) + as.numeric(V_abs %*% (n_V *
                                              crossprod(V_abs, abs(x))))))
      ifelse(abs(q) > rnd, q, 0)
    }
    s_f   <- s[free]
    d_F   <- u[free] - u0[free]
    lim   <- 1
    # the rows: a minimum-norm step, refined twice (each residual is exact
    # to its own terms, while B_F^+ mixes a row of 9 with rows of 7.6e8)
    p     <- as.numeric(P %*% res)
    for (r_ in 1:2) {
      u_r       <- u
      u_r[free] <- u_r[free] + p
      p         <- p + as.numeric(P %*% (w - as.numeric(B %*% u_r)))
    }
    # rows that the free set cannot meet in their own terms (without the
    # null-space part: noise of 1e-16 in A_k times its step of 6e5 at alpha
    # = 1e-6 missed a row by 2e-11): one cell fixed in them is released
    u_n       <- u
    u_n[free] <- u_n[free] + p
    r_n       <- w - as.numeric(B %*% u_n)
    bad       <- abs(r_n) > e_row(u_n)
    if (isTRUE(any(bad))) {
      # their residual that the free set cannot remove (on the null space
      # of B_F') and the rows that share it: a large cell on its kink left a
      # row of 7 unmet by the rounding of a row of 5e7 that both shared with
      # the free cells
      bad <- bad %in% TRUE
      q_r <- r_n - as.numeric(U_k %*% crossprod(U_k, r_n))
      inv <- bad | (abs(q_r) >= 1e-3 * max(abs(q_r[bad])))
      # the cell whose move reduces it most and is allowed: a kink in
      # either direction, a bound only inwards (releasing all of them let a
      # cell at its bound 2 run to 9.7)
      g_r <- as.numeric(crossprod(B[inv, , drop=FALSE], q_r[inv]))
      ok  <- (colSums(big[inv, , drop=FALSE]) > 0 &
              (kink | (at_lb & (g_r > 0)) | (at_ub & (g_r < 0))))
      ok  <- ok %in% TRUE
      if (!any(ok))
        return(list(u=NULL, reason="overfixed"))
      j   <- which.max(ifelse(ok, abs(g_r), -1))
      if (kink[j]) {
        s[j]     <- sign(g_r[j])
        kink[j]  <- FALSE
      } else if (at_lb[j]) {
        s[j]     <- if (isTRUE(sign(lb[j] - u0[j]) == 0)) 1
                    else sign(lb[j] - u0[j])
        at_lb[j] <- FALSE
      } else {
        s[j]     <- if (isTRUE(sign(ub[j] - u0[j]) == 0)) -1
                    else sign(ub[j] - u0[j])
        at_ub[j] <- FALSE
      }
      free[j] <- TRUE
      need[j] <- TRUE
      next
    }
    if (a > 0) {
      # the null-space part: from d_F, and from s_F times its weight; then
      # two passes of refinement of the rows and of the free conditions (by
      # their residual after the fit of lambda)
      p <- (p - (d_F - as.numeric(V_k %*% crossprod(V_k, d_F))) -
            c1 / (2 * a) * null(s_f, 0))
      for (r_ in seq_len(if (n_F) 2L else 0L)) {
        u_r       <- u
        u_r[free] <- u_r[free] + p
        d_r       <- u_r[free] - u0[free]
        g         <- 2 * a * d_r + c1 * s_f
        lam       <- -as.numeric(crossprod(P, g))
        lam       <- lam - as.numeric(crossprod(P, g + as.numeric(
                                                  crossprod(B_F, lam))))
        r_d       <- g + as.numeric(crossprod(B_F, lam))
        ex        <- 4 * eps * (nnz_c[free] + 2) * (
                     c1 + 2 * a * abs(d_r) +
                     as.numeric(crossprod(B_abs[, free, drop=FALSE],
                                          abs(lam))))
        p         <- (p + as.numeric(P %*% (w - as.numeric(B %*% u_r))) -
                      null(r_d, ex) / (2 * a))
      }
    } else if (rows) {
      # (alpha = 0) from a point that meets the rows: descend along
      # -N·N'·s_F, which keeps them
      p   <- -null(s_f, 0)
      lim <- Inf
    }
    t_c <- t_cell(u)
    t_b <- t_c[[1L]]
    t_u <- t_c[[2L]]
    # rounding level of a step on a free cell: t_j, or B_F^+ applied to the
    # tolerances of the rows (a direction: its noise is set to 0)
    acc       <- t_u
    acc[free] <- pmax(acc[free], own(u)[free] +
                                 as.numeric(P_abs %*% e_row(u)))
    if (any(is.na(p) | p != 0)) {
      thr  <- if (is.finite(lim)) acc else numeric(n)
      r_t  <- .ratio.test(u, p, u0, lb, ub, s, free, lim, thr)
      if (!is.finite(r_t$tau))
        return(list(u=NULL, reason="unbounded"))      # (LP)
      u_t       <- u
      u_t[free] <- u[free] + r_t$tau * p
      u[free]   <- pmin(pmax(u_t[free], lb[free]), ub[free])
      if (r_t$j > 0L) {
        move(r_t$j, r_t$kind, t_u[r_t$j])
        next
      }
      # a full step: free cells on (or by noise across) a bound or their
      # kink are fixed there, and the rows are met again; a cell released
      # for the rows only if across (a cell of 5e7 one ulp off its kink met
      # a row of 7 that it shares with the free cells, and on the kink
      # cycled)
      t_c  <- t_cell(u)
      t_u  <- t_c[[2L]]
      t_b  <- ifelse(need, 0, t_c[[1L]])
      t_k  <- ifelse(need, 0, t_u)
      l_lb <- (free & is.finite(lb) & (u_t - lb <= t_b)) %in% TRUE
      l_ub <- (free & is.finite(ub) & (ub - u_t <= t_b) & !l_lb) %in% TRUE
      l_k  <- (free & !(l_lb | l_ub) & (s * (u_t - u0) <= t_k)) %in% TRUE
      if (any(l_lb | l_ub | l_k)) {
        for (j in which(l_lb | l_ub | l_k))
          move(j, if (l_lb[j]) "lb" else if (l_ub[j]) "ub" else "kink",
               t_u[j])
        next
      }
      if (a == 0)
        next                                           # descend further
      acc       <- t_u
      acc[free] <- pmax(acc[free], own(u)[free] +
                                   as.numeric(P_abs %*% e_row(u)))
    }
    # multipliers of the free conditions (consistent at a full step)
    d     <- u - u0
    g_F   <- 2 * a * d[free] + c1 * s[free]
    lam   <- if (n_F) -as.numeric(crossprod(P, g_F)) else numeric(m)
    for (r_ in 1:2)                                    # refinement, as above
      if (n_F)
        lam <- lam - as.numeric(crossprod(P, g_F + as.numeric(
                                          crossprod(B_F, lam))))
    # rounding level of each condition: of its own terms, of lambda (B_F^+'
    # applied to that of the free conditions) and 2·alpha·acc_j
    T_F   <- ((nnz_c[free] + 2) * (c1 + 2 * a * abs(d[free]) +
                                   as.numeric(crossprod(
                                     B_abs[, free, drop=FALSE], abs(lam)))))
    # >= the smallest float (alpha = 1: 0/0 for a cell in no row, at u0)
    allow <- function(l) pmax(4 * eps * (
                                (nnz_c + 2) * (c1 + 2 * a * abs(d) +
                                               as.numeric(crossprod(
                                                 B_abs, abs(l)))) +
                                as.numeric(crossprod(B_abs, crossprod(
                                  P_abs, T_F)))) + 2 * a * acc,
                              .Machine$double.xmin)
    v     <- as.numeric(crossprod(B, lam))
    e     <- .viol.abs(v, d, alpha, sets(), s, t_u) / allow(lam)
    if (isTRUE(max(e[!free], 0) > 1) && m > 0L) {
      # lambda is not unique: the null space of B_F' (with the cutoff of
      # B_F^+: the own cutoff of a null space (scipy) kept directions of
      # 1e-16 that a large shift of lambda turned into violations of 4 on the
      # free cells)
      k_U <- ncol(U_k)
      N   <- if (n_F) qr.Q(qr(U_k), complete=TRUE)[, k_U + seq_len(m - k_U),
                                                   drop=FALSE]
             else     diag(1, m)
      if (ncol(N)) {
        dl <- .lp.abs(B, N, v, d, alpha, sets(), t_u)
        if (!is.null(dl)) {
          # the free conditions refitted: rounding of 1e-16 in N times a
          # shift of 1.7e7 changed the multiplier of a row of 5 by 1.9e-9
          l2 <- lam + dl
          if (n_F)
            l2 <- l2 - as.numeric(crossprod(P, g_F + as.numeric(
                                            crossprod(B_F, l2))))
          v2 <- as.numeric(crossprod(B, l2))
          e2 <- .viol.abs(v2, d, alpha, sets(), s, t_u) / allow(l2)
          # by the sum (as the LP): an unavoidable largest violation leaves
          # the largest one unchanged; the free conditions must stay met
          if (isTRUE(sum(e2) < sum(e) &&
                     max(e2[free], 0) <= max(1, max(e[free], 0)))) {
            v <- v2
            e <- e2
          }
        }
      }
    }
    if (isTRUE(max(e, 0) <= 1)) {
      if (isTRUE(any(abs(w - as.numeric(B %*% u)) > e_row(u))))
        return(list(u=NULL, reason="rows"))
      return(list(u=u, reason=NULL))
    }
    # release the most violated kink or bound condition
    e_nf  <- ifelse(kink | at_lb | at_ub, e, -1)
    j     <- if (bland && isTRUE(any(e_nf > 1))) which(e_nf > 1)[1L]
             else if (anyNA(e_nf))               which(is.na(e_nf))[1L]
             else                                which.max(e_nf)
    if (isTRUE(e_nf[j] <= 1))
      return(list(u=NULL, reason="free unmet"))
    # the move of u_j (alpha = 0): inwards from a bound (its sign of d may
    # differ: a cell at lb = 0 below an anchor of 1.5e10 moves up with d <
    # 0; moving by sign(d) stepped out and cycled)
    if (kink[j]) {
      s[j]     <- -sign(v[j] + 2 * a * d[j])
      kink[j]  <- FALSE
      dir_j    <- s[j]
    } else if (at_lb[j]) {
      # (a bound within t_j of the anchor: d_j follows the move)
      s[j]     <- if (abs(lb[j] - u0[j]) > t_u[j]) sign(lb[j] - u0[j])
                  else 1
      at_lb[j] <- FALSE
      dir_j    <- 1
    } else {
      s[j]     <- if (abs(ub[j] - u0[j]) > t_u[j]) sign(ub[j] - u0[j])
                  else -1
      at_ub[j] <- FALSE
      dir_j    <- -1
    }
    free[j] <- TRUE
    if (a == 0) {
      # a simplex-like step: u_j moves by s_j, the other free cells keep the
      # rows (if they can), then the ratio test; the entries at the noise
      # a_tiny of A_k add up to a_tiny·(||p_o||_1 + 1) to a row (a zero row
      # whose two cells are fixed at 0 was missed by 1.7e-16)
      B_j   <- B[, j]
      p_o   <- -as.numeric(P %*% B_j) * dir_j
      r_o   <- as.numeric(B_F %*% p_o) + B_j * dir_j
      t_o   <- (1e-9 * (as.numeric(abs(B_F) %*% abs(p_o)) + abs(B_j)) +
                a_tiny * (sum(abs(p_o)) + 1))
      if (isTRUE(any(abs(r_o) > t_o)))
        return(list(u=NULL, reason="locked"))
      o_F   <- free & (seq_len(n) != j)                # the other free cells
      p_all <- numeric(n)
      p_all[o_F] <- p_o
      p_all[j]   <- dir_j
      # rounding level of p_o: B_F^+ applied to the column of u_j
      thr   <- numeric(n)
      thr[o_F]   <- (10 * eps * (nnz_c[j] + ncol(V_k) + 1) *
                     as.numeric(P_abs %*% abs(B_j)))
      r_t   <- .ratio.test(u, p_all[free], u0, lb, ub, s, free, Inf, thr)
      if (!is.finite(r_t$tau))
        return(list(u=NULL, reason="unbounded"))
      u[free] <- pmin(pmax(u[free] + r_t$tau * p_all[free], lb[free]),
                      ub[free])
      if (r_t$j > 0L)
        move(r_t$j, r_t$kind, t_cell(u)[[2L]][r_t$j])
    }
  }
  list(u=NULL, reason="limit")
}
# an extra line to even the total number
