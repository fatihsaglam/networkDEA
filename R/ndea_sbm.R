# Slacks-based network models. The static model (ndea(), model = "sbm"; Tone and
# Tsutsui, 2009) and the dynamic model (ndea_dynamic(); Tone and Tsutsui, 2014)
# are solved by the same engine.
#
# A "unit" u is a node (static) or a node in one period (dynamic). It has its own
# intensity vector lambda_u and
#   X: variables whose excess counts as input inefficiency  (X lambda + s- = x0)
#   Y: variables whose shortfall counts as output inefficiency (Y lambda - s+ = y0);
#      the last `bad` columns are undesirable outputs, whose excess counts instead
#      (Y lambda + s+ = y0)
#   F: variables kept at their observed values                  (F lambda = f0)
# A "coupling" is a flow with equal amounts at both ends: za lambda_a = zb lambda_b.
#
# With unit weights w_u (sum 1), in_u = 1 - mean(s-/x0) and out_u = 1 + mean(s+/y0)
# (1 if there is nothing to average), the score is
#   input: min sum w_u in_u ;  output: 1 / max sum w_u out_u ;
#   none : min (sum w_u in_u) / (sum w_u out_u)
#
# All constraints are homogeneous in (t, t lambda, t s-, t s+). The oriented models
# fix t = 1; the non-oriented model uses the Charnes-Cooper transformation, which
# sets the denominator to one.
#
# `priority`: optional list of index vectors of units (e.g. one per period). The
# score of each group is minimized in turn, keeping the overall score and the
# scores of the groups before it.
.sbm_engine <- function(units, couplings, w, rts, orientation, dmu, priority = NULL) {
  U <- length(units); n <- length(dmu)
  m <- vapply(units, function(u) ncol(u$X), numeric(1))
  r <- vapply(units, function(u) ncol(u$Y), numeric(1))
  lam_col <- function(u) 1 + (u - 1) * n + seq_len(n)
  off_x <- 1 + U * n + c(0, cumsum(m))
  off_y <- 1 + U * n + sum(m) + c(0, cumsum(r))
  sx_col <- function(u) off_x[u] + seq_len(m[u])
  sy_col <- function(u) off_y[u] + seq_len(r[u])
  nv <- 1 + U * n + sum(m) + sum(r)

  # The part that does not depend on the evaluated DMU is built once; `rhs0`
  # holds the data that multiply t (one column per DMU).
  rows <- list(); rhs0 <- list()
  add <- function(M, b) {
    rows[[length(rows) + 1L]] <<- M
    rhs0[[length(rhs0) + 1L]] <<- b
  }
  block <- function(u, Z, slack = NULL, sign = 0) {
    if (!ncol(Z)) return(invisible())
    M <- matrix(0, ncol(Z), nv)
    M[, lam_col(u)] <- t(Z)
    if (!is.null(slack)) M[cbind(seq_along(slack), slack)] <- sign
    add(M, t(Z))
  }
  for (u in seq_len(U)) {
    block(u, units[[u]]$X, sx_col(u), 1)
    block(u, units[[u]]$Y, sy_col(u), -.y_sign(units[[u]]))
    block(u, units[[u]]$F)
    if (rts == "vrs") block(u, matrix(1, n, 1))
  }
  for (cp in couplings) {
    M <- matrix(0, 1, nv)
    M[, lam_col(cp$a)] <- cp$za
    M[, lam_col(cp$b)] <- M[, lam_col(cp$b)] - cp$zb
    add(M, matrix(0, 1, n))
  }
  A0 <- do.call(rbind, rows)
  B0 <- do.call(rbind, rhs0)

  res <- list(score = rep(NA_real_, n), status = integer(n),
              num = matrix(NA_real_, n, U), den = matrix(NA_real_, n, U),
              lambda = lapply(seq_len(U), function(u) matrix(NA_real_, n, n, dimnames = list(dmu, dmu))),
              sx = lapply(m, function(k) matrix(NA_real_, n, k)),
              sy = lapply(r, function(k) matrix(NA_real_, n, k)))
  t_row <- c(1, numeric(nv - 1))
  for (o in seq_len(n)) {
    A <- A0
    A[, 1] <- -B0[, o]
    # coefficients of sum_{u in g} w_u in_u and sum_{u in g} w_u out_u
    sums <- function(g) {
      a <- b <- numeric(nv)
      a[1] <- b[1] <- sum(w[g])
      for (u in g) {
        if (m[u] && orientation != "output") a[sx_col(u)] <- -w[u] / (m[u] * units[[u]]$X[o, ])
        if (r[u] && orientation != "input") b[sy_col(u)] <- w[u] / (r[u] * units[[u]]$Y[o, ])
      }
      list(a = a, b = b)
    }
    # Minimizes the score of a group over the columns in `on`. `rc` are the reduced
    # costs, computed from the duals so that optimality can be checked.
    solve_group <- function(s, on, duals) {
      cost <- if (orientation == "output") -s$b else s$a
      M <- rbind(A, if (orientation == "none") s$b else t_row)[, on, drop = FALSE]
      z <- .solve_lp("min", cost[on], M, rep("=", nrow(M)), c(numeric(nrow(A)), 1), duals = duals)
      if (z$status == 0) {
        z$solution <- replace(numeric(nv), on, z$solution)
        if (duals) z$rc <- cost[on] - drop(crossprod(M, z$dual))
      }
      z
    }
    s <- sums(seq_len(U))
    on <- seq_len(nv)
    sol <- solve_group(s, on, length(priority) > 0)
    res$status[o] <- sol$status
    if (sol$status != 0) {
      .check_status(sol, dmu[o], "ndea")
      next
    }
    res$score[o] <- if (orientation == "output") -1 / sol$objval else sol$objval
    # The optimal solutions are the feasible ones in which every variable with a
    # positive reduced cost is zero. Dropping those columns keeps the scores reached
    # so far without adding constraints such as "overall score <= optimum", which
    # are nearly redundant and make the programs numerically unstable.
    last <- sol
    for (g in priority) {
      if (sum(w[g]) <= 0) next
      used <- last$solution[on] > 1e-9
      ok <- min(last$rc) > -1e-6 && max(abs(last$rc[used])) < 1e-6
      if (ok) {
        on <- on[last$rc <= 1e-8 | used]
        last <- solve_group(sums(g), on, TRUE)
        ok <- last$status == 0 && last$solution[1] > 0
      }
      if (!ok) {
        warning("DMU ", dmu[o], ": the priority step failed numerically; the overall score is ",
                "not affected, but the period scores may not be the prioritized ones.", call. = FALSE)
        break
      }
      sol <- last
    }
    x <- sol$solution / sol$solution[1]
    for (u in seq_len(U)) {
      res$lambda[[u]][o, ] <- x[lam_col(u)]
      res$sx[[u]][o, ] <- x[sx_col(u)]
      res$sy[[u]][o, ] <- x[sy_col(u)]
      res$num[o, u] <- if (m[u] && orientation != "output") 1 - mean(x[sx_col(u)] / units[[u]]$X[o, ]) else 1
      res$den[o, u] <- if (r[u] && orientation != "input") 1 + mean(x[sy_col(u)] / units[[u]]$Y[o, ]) else 1
    }
  }
  res
}

# 1 for good outputs (and good carry-overs), -1 for undesirable outputs.
.y_sign <- function(u) rep(c(1, -1), c(ncol(u$Y) - u$bad, u$bad))

# Links between the nodes of one period. `Zout`, `Zin`: lists (one entry per node)
# of matrices. Returns the couplings (free links) and, per node, the matrix of
# intermediates that stay at their observed values. An intermediate that is only
# produced or only consumed is always fixed.
.sbm_links <- function(Zin, Zout, link) {
  produced <- unlist(lapply(Zout, colnames)); used <- unlist(lapply(Zin, colnames))
  linked <- if (link == "free") intersect(produced, used) else character(0)
  fixed <- Map(function(a, b) {
    cbind(a[, setdiff(colnames(a), linked), drop = FALSE],
          b[, setdiff(colnames(b), linked), drop = FALSE])
  }, Zin, Zout)
  couplings <- list()
  for (cn in linked) {
    p <- which(vapply(Zout, function(Z) cn %in% colnames(Z), logical(1)))
    for (q in which(vapply(Zin, function(Z) cn %in% colnames(Z), logical(1)))) {
      couplings[[length(couplings) + 1L]] <-
        list(a = p, za = Zout[[p]][, cn], b = q, zb = Zin[[q]][, cn])
    }
  }
  list(fixed = fixed, couplings = couplings)
}

.ndea_sbm <- function(p, network, rts, orientation, link, omega, cl) {
  nodes <- p$nodes; N <- p$N; n <- p$n; dmu <- p$dmu; sc <- p$sc
  nd <- p$nd_data; nms <- p$node_names
  omega <- .sbm_weights(omega, N)
  lk <- .sbm_links(lapply(nd, `[[`, "Zin"), lapply(nd, `[[`, "Zout"), link)
  units <- Map(function(d, f) list(X = d$X, Y = d$Y, bad = d$bad, F = f), nd, lk$fixed)
  .sbm_check(units, nms, orientation, omega)
  r <- .sbm_engine(units, lk$couplings, omega, rts, orientation, dmu)

  fin_x <- unlist(lapply(nodes, function(nd) nd$inputs), use.names = FALSE)
  fin_y <- unlist(lapply(nodes, function(nd) c(nd$outputs, nd$bad_outputs)), use.names = FALSE)
  allz <- unique(unlist(lapply(nodes, function(nd) c(nd$z_out, nd$z_in)), use.names = FALSE))
  empty <- function(v) matrix(NA_real_, n, length(v), dimnames = list(dmu, v))
  s_x <- tg_x <- empty(fin_x); s_y <- tg_y <- empty(fin_y); tg_z <- empty(allz)
  rescale <- function(M, v) sweep(M, 2, sc[v], "*")
  for (k in seq_len(N)) {
    v <- nodes[[k]]$inputs
    s_x[, v] <- rescale(r$sx[[k]], v)
    tg_x[, v] <- rescale(nd[[k]]$X - r$sx[[k]], v)
    v <- c(nodes[[k]]$outputs, nodes[[k]]$bad_outputs)
    s_y[, v] <- rescale(r$sy[[k]], v)
    tg_y[, v] <- rescale(nd[[k]]$Y + sweep(r$sy[[k]], 2, .y_sign(nd[[k]]), "*"), v)
    for (side in c("Zin", "Zout")) {
      v <- colnames(nd[[k]][[side]])
      tg_z[, v] <- rescale(r$lambda[[k]] %*% nd[[k]][[side]], v)
    }
  }
  E <- r$num / r$den
  dimnames(E) <- list(dmu, nms)
  eff <- data.frame(dmu = dmu, system = r$score, E,
                    stringsAsFactors = FALSE, check.names = FALSE)
  rownames(eff) <- NULL
  structure(list(efficiency = eff, lambda = stats::setNames(r$lambda, nms),
                 slacks = list(x = s_x, y = s_y),
                 targets = list(x = tg_x, y = tg_y, z = tg_z),
                 status = r$status, call = cl,
                 settings = list(model = "sbm", rts = rts, orientation = orientation,
                                 link = link, omega = stats::setNames(omega, nms),
                                 nodes = nms),
                 network = network),
            class = "ndea")
}

.sbm_weights <- function(omega, N, what = "omega", per = "node") {
  if (is.null(omega)) return(rep(1 / N, N))
  if (!is.numeric(omega) || length(omega) != N || any(!is.finite(omega)) || any(omega < 0) ||
      abs(sum(omega) - 1) > 1e-8) {
    stop("In slacks-based models, `", what, "` must be non-negative with one entry per ", per,
         " and sum to 1.", call. = FALSE)
  }
  as.numeric(omega)
}

# Slacks are divided by the observed values, so those must be positive. A node
# without inputs (outputs) has no slack in an input- (output-) oriented model.
.sbm_check <- function(units, node_names, orientation, omega) {
  chk <- function(side, what) {
    bad <- unique(unlist(lapply(units, function(u) colnames(u[[side]])[colSums(u[[side]] <= 0) > 0])))
    if (length(bad)) {
      stop("Slacks-based models need strictly positive ", what, "; zero values in: ",
           paste(bad, collapse = ", "), call. = FALSE)
    }
  }
  if (orientation != "output") chk("X", "inputs")
  if (orientation != "input") chk("Y", "outputs")
  m <- vapply(units, function(u) ncol(u$X), numeric(1))
  r <- vapply(units, function(u) ncol(u$Y), numeric(1))
  empty <- switch(orientation, input = m == 0, output = r == 0, none = m + r == 0)
  if (any(empty & omega > 0)) {
    warning("Node(s) ", paste(unique(node_names[empty & omega > 0]), collapse = ", "),
            " have no ", switch(orientation, input = "inputs", output = "outputs",
                                none = "inputs or outputs"),
            " that enter the score, so their score is always 1 and raises the system score. ",
            "Consider giving them weight 0 in `omega`.", call. = FALSE)
  }
}
