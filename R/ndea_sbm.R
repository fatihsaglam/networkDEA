# Network slacks-based measure (NSBM), Tone and Tsutsui (2009).
#
# Per node k (own intensity vector lambda_k):
#   X_k lambda_k + s-_k = x0_k ;  Y_k lambda_k - s+_k = y0_k ;  VRS: 1 lambda_k = 1
# Links, for every intermediate c with producer p and consumer q:
#   free : Zc lambda_p = Zc lambda_q
#   fixed: Zc lambda_p = zc0  and  Zc lambda_q = zc0
#   (an intermediate that is only produced or only consumed is always fixed)
# Scores, with node weights w_k (sum 1), m_k inputs and r_k outputs of node k:
#   input : min  sum_k w_k [1 - (1/m_k) sum_i s-_ik / x0_ik]
#   output: 1 / max sum_k w_k [1 + (1/r_k) sum_r s+_rk / y0_rk]
#   none  : min of the ratio of the two sums
#
# All three are solved as one linear program in (t, t lambda, t s-, t s+). The
# oriented models fix t = 1; the non-oriented model uses the Charnes-Cooper
# transformation, which sets the denominator to one.
.ndea_sbm <- function(p, network, rts, orientation, link, omega, cl) {
  nodes <- p$nodes; N <- p$N; n <- p$n; dmu <- p$dmu; sc <- p$sc
  nd_data <- p$nd_data; node_names <- p$node_names
  omega <- .sbm_weights(omega, N)
  m <- vapply(nd_data, function(d) ncol(d$X), numeric(1))
  r <- vapply(nd_data, function(d) ncol(d$Y), numeric(1))
  .sbm_check(nd_data, node_names, orientation, omega, m, r)

  fin_x <- unlist(lapply(nodes, function(nd) nd$inputs), use.names = FALSE)
  fin_y <- unlist(lapply(nodes, function(nd) nd$outputs), use.names = FALSE)
  zin <- lapply(nodes, function(nd) nd$z_in)
  zout <- lapply(nodes, function(nd) nd$z_out)
  allz <- unique(c(unlist(zout, use.names = FALSE), unlist(zin, use.names = FALSE)))
  linked <- if (link == "free") {
    intersect(unlist(zout, use.names = FALSE), unlist(zin, use.names = FALSE))
  } else character(0)

  # columns: t, lambda (node by node), input slacks, output slacks
  lam_col <- function(k) 1 + (k - 1) * n + seq_len(n)
  off_x <- 1 + N * n + c(0, cumsum(m))
  off_y <- 1 + N * n + sum(m) + c(0, cumsum(r))
  sx_col <- function(k) off_x[k] + seq_len(m[k])
  sy_col <- function(k) off_y[k] + seq_len(r[k])
  nv <- 1 + N * n + sum(m) + sum(r)

  # Constraints: the part that does not depend on the evaluated DMU is built
  # once; `rhs0` holds the data that multiply t.
  rows <- list(); rhs0 <- list()
  add <- function(M, b) {
    rows[[length(rows) + 1L]] <<- M
    rhs0[[length(rhs0) + 1L]] <<- b
  }
  for (k in seq_len(N)) {
    d <- nd_data[[k]]
    if (m[k]) {
      M <- matrix(0, m[k], nv)
      M[, lam_col(k)] <- t(d$X)
      M[cbind(seq_len(m[k]), sx_col(k))] <- 1
      add(M, t(d$X))
    }
    if (r[k]) {
      M <- matrix(0, r[k], nv)
      M[, lam_col(k)] <- t(d$Y)
      M[cbind(seq_len(r[k]), sy_col(k))] <- -1
      add(M, t(d$Y))
    }
    for (side in c("Zin", "Zout")) {
      Z <- d[[side]][, setdiff(colnames(d[[side]]), linked), drop = FALSE]
      if (ncol(Z)) {
        M <- matrix(0, ncol(Z), nv)
        M[, lam_col(k)] <- t(Z)
        add(M, t(Z))
      }
    }
    if (rts == "vrs") {
      M <- matrix(0, 1, nv)
      M[, lam_col(k)] <- 1
      add(M, matrix(1, 1, n))
    }
  }
  for (cn in linked) {
    kp <- which(vapply(zout, function(v) cn %in% v, logical(1)))
    for (kq in which(vapply(zin, function(v) cn %in% v, logical(1)))) {
      M <- matrix(0, 1, nv)
      M[, lam_col(kp)] <- nd_data[[kp]]$Zout[, cn]
      M[, lam_col(kq)] <- M[, lam_col(kq)] - nd_data[[kq]]$Zin[, cn]
      add(M, matrix(0, 1, n))
    }
  }
  A0 <- do.call(rbind, rows)
  B0 <- do.call(rbind, rhs0)

  system <- rep(NA_real_, n)
  E <- matrix(NA_real_, n, N, dimnames = list(dmu, node_names))
  lam <- stats::setNames(lapply(seq_len(N), function(k) {
    matrix(NA_real_, n, n, dimnames = list(dmu, dmu))
  }), node_names)
  s_x <- tg_x <- matrix(NA_real_, n, length(fin_x), dimnames = list(dmu, fin_x))
  s_y <- tg_y <- matrix(NA_real_, n, length(fin_y), dimnames = list(dmu, fin_y))
  tg_z <- matrix(NA_real_, n, length(allz), dimnames = list(dmu, allz))
  status <- integer(n)

  for (o in seq_len(n)) {
    cin <- cout <- numeric(nv) # coefficients of the two weighted sums
    cin[1] <- cout[1] <- 1
    for (k in seq_len(N)) {
      d <- nd_data[[k]]
      if (m[k] && orientation != "output") cin[sx_col(k)] <- -omega[k] / (m[k] * d$X[o, ])
      if (r[k] && orientation != "input") cout[sy_col(k)] <- omega[k] / (r[k] * d$Y[o, ])
    }
    A <- A0
    A[, 1] <- -B0[, o]
    norm <- if (orientation == "none") cout else c(1, numeric(nv - 1))
    res <- .solve_lp(if (orientation == "output") "max" else "min",
                     if (orientation == "output") cout else cin,
                     rbind(A, norm), rep("=", nrow(A) + 1L), c(numeric(nrow(A)), 1))
    status[o] <- res$status
    if (res$status != 0) {
      .check_status(res, dmu[o], "ndea")
      next
    }
    system[o] <- if (orientation == "output") 1 / res$objval else res$objval
    sol <- res$solution / res$solution[1]
    for (k in seq_len(N)) {
      d <- nd_data[[k]]; nd <- nodes[[k]]
      l <- sol[lam_col(k)]
      lam[[k]][o, ] <- l
      num <- den <- 1
      if (m[k]) {
        s <- sol[sx_col(k)]
        s_x[o, nd$inputs] <- s * sc[nd$inputs]
        tg_x[o, nd$inputs] <- (d$X[o, ] - s) * sc[nd$inputs]
        if (orientation != "output") num <- 1 - mean(s / d$X[o, ])
      }
      if (r[k]) {
        s <- sol[sy_col(k)]
        s_y[o, nd$outputs] <- s * sc[nd$outputs]
        tg_y[o, nd$outputs] <- (d$Y[o, ] + s) * sc[nd$outputs]
        if (orientation != "input") den <- 1 + mean(s / d$Y[o, ])
      }
      E[o, k] <- num / den
      if (length(nd$z_in)) tg_z[o, nd$z_in] <- drop(l %*% d$Zin) * sc[nd$z_in]
      if (length(nd$z_out)) tg_z[o, nd$z_out] <- drop(l %*% d$Zout) * sc[nd$z_out]
    }
  }

  eff <- data.frame(dmu = dmu, system = system, E,
                    stringsAsFactors = FALSE, check.names = FALSE)
  rownames(eff) <- NULL
  structure(list(efficiency = eff, lambda = lam,
                 slacks = list(x = s_x, y = s_y),
                 targets = list(x = tg_x, y = tg_y, z = tg_z),
                 status = status, call = cl,
                 settings = list(model = "sbm", rts = rts, orientation = orientation,
                                 link = link, omega = stats::setNames(omega, node_names),
                                 nodes = node_names),
                 network = network),
            class = "ndea")
}

.sbm_weights <- function(omega, N) {
  if (is.null(omega)) return(rep(1 / N, N))
  if (length(omega) != N || any(!is.finite(omega)) || any(omega < 0) ||
      abs(sum(omega) - 1) > 1e-8) {
    stop("For model = \"sbm\", `omega` must be non-negative with one entry per node and sum to 1.",
         call. = FALSE)
  }
  as.numeric(omega)
}

# Slacks are divided by the observed values, so those must be positive. A node
# without inputs (outputs) has no slack in an input- (output-) oriented model.
.sbm_check <- function(nd_data, node_names, orientation, omega, m, r) {
  chk <- function(side, what) {
    for (d in nd_data) {
      bad <- colnames(d[[side]])[colSums(d[[side]] <= 0) > 0]
      if (length(bad)) {
        stop("model = \"sbm\" needs strictly positive ", what, "; zero values in: ",
             paste(bad, collapse = ", "), call. = FALSE)
      }
    }
  }
  if (orientation != "output") chk("X", "inputs")
  if (orientation != "input") chk("Y", "outputs")
  empty <- switch(orientation, input = m == 0, output = r == 0, none = m + r == 0)
  if (any(empty & omega > 0)) {
    warning("Node(s) ", paste(node_names[empty & omega > 0], collapse = ", "),
            " have no final ", switch(orientation, input = "inputs", output = "outputs",
                                      none = "inputs or outputs"),
            ", so their score is always 1 and raises the system score. ",
            "Consider giving them weight 0 in `omega`.", call. = FALSE)
  }
}
