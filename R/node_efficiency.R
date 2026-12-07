# Multiplier form shared by model = "additive" and node_efficiency().
#
# Variables: one weight per final input and output, one price per link
# (intermediate c from its producer to one consumer; both ends use the same
# price) and, under VRS, one free intercept per node. For node k and DMU j
#   den_kj = v X_kj + w Zin_kj ;  num_kj = u Y_kj + w Zout_kj ;  num_kj <= den_kj.
# The intercept is added to num (input orientation) or den (output orientation).
#
# Shared inputs (Chen, Du, Sherman and Zhu, 2010): one price v for all nodes, and DMU
# j gives node k the proportion a_kj. The products b_kj = v a_kj are variables, which
# keeps the model linear; the last node gets the rest, v - sum b_kj. The bounds
# L v <= b_kj <= U v are added to the constraints.
# Returns, per node, the coefficient matrices of num and den (one row per DMU).
.multiplier_form <- function(p, rts, orientation) {
  N <- p$N; n <- p$n; nd <- p$nd_data
  links <- list()
  for (k in seq_len(N)) for (cn in colnames(nd[[k]]$Zout)) {
    to <- which(vapply(nd, function(d) cn %in% colnames(d$Zin), logical(1)))
    if (!length(to)) to <- NA_integer_
    for (q in to) links[[length(links) + 1L]] <- list(var = cn, from = k, to = q)
  }
  produced <- unlist(lapply(nd, function(d) colnames(d$Zout)))
  for (k in seq_len(N)) for (cn in setdiff(colnames(nd[[k]]$Zin), produced)) {
    links[[length(links) + 1L]] <- list(var = cn, from = NA_integer_, to = k)
  }
  sh <- p$shared
  own <- lapply(nd, function(d) d$X[, setdiff(colnames(d$X), names(sh)), drop = FALSE])
  m <- vapply(own, ncol, numeric(1))
  r <- vapply(nd, function(d) ncol(d$Y), numeric(1))
  ox <- c(0, cumsum(m)); oy <- sum(m) + c(0, cumsum(r)); oz <- sum(m) + sum(r)
  nw <- oz + length(links)
  nsh <- length(sh); osh <- nw + if (rts == "vrs") N else 0
  nv <- osh + nsh + sum(vapply(sh, function(B) (nrow(B) - 1) * n, numeric(1)))
  num <- den <- rep(list(matrix(0, n, nv)), N)
  for (k in seq_len(N)) {
    den[[k]][, ox[k] + seq_len(m[k])] <- own[[k]]
    num[[k]][, oy[k] + seq_len(r[k])] <- nd[[k]]$Y
    if (rts == "vrs") {
      if (orientation == "input") num[[k]][, nw + k] <- 1 else den[[k]][, nw + k] <- 1
    }
  }
  for (l in seq_along(links)) {
    e <- links[[l]]
    if (!is.na(e$from)) num[[e$from]][, oz + l] <- nd[[e$from]]$Zout[, e$var]
    if (!is.na(e$to)) den[[e$to]][, oz + l] <- nd[[e$to]]$Zin[, e$var]
  }
  # part[[i]][[k]]: coefficients (one row per DMU) of b_kj, the price times proportion
  part <- list(); bounds <- NULL; off <- osh + nsh
  for (i in seq_along(sh)) {
    B <- sh[[i]]; q <- nrow(B); v <- osh + i
    price <- matrix(0, n, nv); price[, v] <- 1
    cf <- rep(list(matrix(0, n, nv)), q)
    cf[[q]] <- price
    for (k in seq_len(q - 1)) {
      at <- cbind(seq_len(n), off + seq_len(n))
      cf[[k]][at] <- 1; cf[[q]][at] <- -1
      off <- off + n
    }
    for (k in seq_len(q)) {
      node <- match(rownames(B)[k], p$node_names)
      den[[node]] <- den[[node]] + nd[[node]]$X[, names(sh)[i]] * cf[[k]]
      if (B[k, 1] > 0 || k == q) bounds <- rbind(bounds, cf[[k]] - B[k, 1] * price)
      if (B[k, 2] < 1) bounds <- rbind(bounds, B[k, 2] * price - cf[[k]])
    }
    part[[names(sh)[i]]] <- stats::setNames(cf, rownames(B))
  }
  list(num = num, den = den, nv = nv, price = osh + seq_len(nsh), part = part, free = if (rts == "vrs") nw + seq_len(N) else integer(0),
       A = rbind(do.call(rbind, Map(`-`, den, num)), bounds), one_sided = any(vapply(links, function(e) {
         is.na(e$from) || is.na(e$to)
       }, logical(1))),
       x_cols = seq_len(sum(m)), y_cols = sum(m) + seq_len(sum(r)))
}

# Coefficients of the numerator and denominator of the system efficiency.
.system_ratio <- function(mf, model, o) {
  num <- Reduce(`+`, lapply(mf$num, function(M) M[o, ]))
  den <- Reduce(`+`, lapply(mf$den, function(M) M[o, ]))
  if (model == "classical") { # final outputs over final inputs
    num[-mf$y_cols] <- 0
    den[-mf$x_cols] <- 0
  }
  list(num = num, den = den)
}

# Homogeneous constraints ("A w >= 0") for DMU o: the technology and, if asked
# for, a minimum share of every node in the total weighted inputs (input
# orientation) or outputs (output orientation).
.mult_constraints <- function(mf, o, orientation, min_share) {
  if (min_share <= 0) return(mf$A)
  part <- lapply(if (orientation == "input") mf$den else mf$num, function(M) M[o, ])
  tot <- Reduce(`+`, part)
  rbind(mf$A, do.call(rbind, lapply(part, function(a) a - min_share * tot)))
}

.system_solve <- function(A, s, free) {
  .solve_lp("max", s$num, rbind(A, s$den), c(rep(">=", nrow(A)), "="),
            c(numeric(nrow(A)), 1), free = free)
}

# Intensities: the dual of .system_solve(), min theta subject to
#   theta den - A' mu >= num (equality for the free intercepts), mu >= 0.
# The first rows of A are the technology, n per node; their mu are the intensities. With
# output orientation they are divided by the score, so that they sum to one under VRS.
# Returns an n x N matrix, or NULL if the program fails or disagrees with the score.
.system_lambda <- function(A, s, free, n, N, score, orientation) {
  dir <- rep(">=", length(s$num)); dir[free] <- "="
  r <- .solve_lp("min", c(1, numeric(nrow(A))), cbind(s$den, -t(A)), dir, s$num)
  if (r$status != 0 || abs(r$objval - score) > 1e-6) return(NULL)
  mu <- matrix(pmax(0, r$solution[1 + seq_len(n * N)]), n, N) # pmax: rounding errors
  if (orientation == "output") mu / score else mu
}

# Additive efficiency decomposition (Chen, Cook, Li and Zhu, 2009), for networks.
.ndea_additive <- function(p, network, rts, orientation, min_share, cl) {
  if (!is.numeric(min_share) || length(min_share) != 1L || is.na(min_share) ||
      min_share < 0 || min_share > 1 / p$N) {
    stop("`min_share` must be a number between 0 and 1 / (number of nodes).", call. = FALSE)
  }
  mf <- .multiplier_form(p, rts, orientation)
  system <- rep(NA_real_, p$n)
  status <- integer(p$n)
  lam <- rep(list(matrix(NA_real_, p$n, p$n, dimnames = list(p$dmu, p$dmu))), p$N)
  names(lam) <- p$node_names
  for (o in seq_len(p$n)) {
    A <- .mult_constraints(mf, o, orientation, min_share)
    s <- .system_ratio(mf, "additive", o)
    r <- .system_solve(A, s, mf$free)
    status[o] <- r$status
    .check_status(r, p$dmu[o], "ndea")
    system[o] <- r$objval
    if (r$status != 0) next
    mu <- .system_lambda(A, s, mf$free, p$n, p$N, r$objval, orientation)
    if (is.null(mu)) {
      warning("ndea: no reference set found for DMU ", p$dmu[o], ".", call. = FALSE)
      next
    }
    for (k in seq_len(p$N)) lam[[k]][o, ] <- mu[, k]
  }
  structure(list(efficiency = data.frame(dmu = p$dmu, system = system, stringsAsFactors = FALSE),
                 lambda = lam, status = status, call = cl,
                 settings = list(model = "additive", rts = rts, orientation = orientation,
                                 min_share = min_share, nodes = p$node_names),
                 network = network),
            class = "ndea")
}

#' Node Efficiencies and Their Bounds
#'
#' Splits the system efficiency of a `"classical"` or `"additive"` network model
#' into node efficiencies. Several sets of optimal weights can give the same
#' system efficiency but different node efficiencies, so a single set of node
#' scores can be arbitrary. This function reports, for every node, the smallest
#' and largest efficiency that is compatible with the system efficiency, and one
#' decomposition that follows a stated order of priority.
#'
#' The decomposition maximizes the efficiency of the first node in `priority`
#' while keeping the system efficiency, then that of the second node while
#' keeping both, and so on (Kao and Hwang, 2008; Chen et al., 2009, for two
#' stages). All node scores of a DMU come from one common set of weights.
#'
#' * `"classical"` (CRS only): for a chain in which only the first node has final
#'   inputs and only the last one has final outputs, the system efficiency is the
#'   product of the node efficiencies.
#' * `"additive"`: the system efficiency is the mean of the node efficiencies
#'   weighted by `shares`: the arithmetic mean with each node's share of the total
#'   weighted inputs (input orientation), or the harmonic mean with its share of
#'   the total weighted outputs (output orientation).
#'
#' With shared inputs (see [network()]) the proportions are chosen together with the
#' weights. Chen et al. (2010) derive the score of the second stage from stage weights
#' of an earlier optimal solution; here all node scores, weights and proportions
#' of a DMU belong to one solution, so second-stage scores can differ from theirs.
#'
#' Prices of intermediates are restricted to be non-negative, as in the original
#' papers. `model = "classical"` with `link = "free"` allows prices of any sign. If
#' the system efficiency of a DMU can only be reached with a negative price, its
#' node efficiencies are `NA`, with a warning; `link = "disposable"` avoids this.
#'
#' @param object Result of [ndea()] with `model = "classical"` (CRS) or
#'   `model = "additive"`.
#' @param priority Node names in order of priority. Nodes left out follow in
#'   network order. Default: network order.
#' @param tol Nodes whose bounds differ by at most `tol` count as unique.
#'
#' @return An object of class `"node_efficiency"`, a list with
#'   * `efficiency`: data frame with `dmu`, `system` and one column per node (the
#'     decomposition that follows `priority`);
#'   * `lower`, `upper`: matrices with the bounds of the node efficiencies;
#'   * `unique`: logical matrix, `TRUE` where the bounds coincide;
#'   * `shares`: matrix with the node weights of the decomposition (`"additive"`);
#'   * `input_shares`: list with one matrix per shared input, the proportions that
#'     the evaluated DMU gives to each node in the decomposition. They need not be
#'     unique, and are `NA` if the input has no weight;
#'   * `priority`, `model`, `network`.
#'
#'   Entries are `NA` where a node efficiency is not defined because the node gets
#'   (almost) no weight, a share below 1e-4, in every optimal solution. This can
#'   happen if nodes have final inputs or outputs of their own: the system score
#'   then ignores the node. For `"additive"`, `min_share` in [ndea()] prevents it.
#'
#' @references
#' Kao, C. and Hwang, S.-N. (2008). Efficiency decomposition in two-stage data
#' envelopment analysis: An application to non-life insurance companies in
#' Taiwan. *European Journal of Operational Research*, 185(1), 418-429.
#'
#' Chen, Y., Cook, W. D., Li, N. and Zhu, J. (2009). Additive efficiency
#' decomposition in two-stage DEA. *European Journal of Operational Research*,
#' 196(3), 1170-1176.
#'
#' Chen, Y., Du, J., Sherman, H. D. and Zhu, J. (2010). DEA model with shared
#' resources and efficiency decomposition. *European Journal of Operational
#' Research*, 207(1), 339-349.
#'
#' @seealso [ndea()]
#' @examples
#' net <- network(
#'   node("premium", inputs = c("operation", "insurance"),
#'        z_out = c("direct", "reinsurance")),
#'   node("profit", z_in = c("direct", "reinsurance"),
#'        outputs = c("underwriting", "investment"))
#' )
#' node_efficiency(ndea(taiwan_insurance, net))
#' node_efficiency(ndea(taiwan_insurance, net, model = "additive", rts = "vrs"))
#' @export
node_efficiency <- function(object, priority = NULL, tol = 1e-4) {
  if (!inherits(object, "ndea")) stop("`object` must be a result of `ndea()`.", call. = FALSE)
  set <- object$settings
  if (!set$model %in% c("classical", "additive")) {
    stop("Node efficiencies are derived for models \"classical\" and \"additive\" only.",
         call. = FALSE)
  }
  if (set$model == "classical" && set$rts != "crs") {
    stop("For model = \"classical\", node efficiencies are available under CRS only. ",
         "Use model = \"additive\" for VRS.", call. = FALSE)
  }
  p <- object$prep; N <- p$N; n <- p$n; nms <- p$node_names
  if (anyDuplicated(priority) || !all(priority %in% nms)) {
    stop("`priority` must contain distinct node names: ", paste(nms, collapse = ", "), call. = FALSE)
  }
  ord <- match(c(priority, setdiff(nms, priority)), nms)
  mf <- .multiplier_form(p, set$rts, set$orientation)
  if (set$model == "classical" && mf$one_sided) {
    stop("Node efficiencies of model = \"classical\" need every intermediate to be ",
         "produced and consumed within the network.", call. = FALSE)
  }

  lower <- upper <- score <- shares <- matrix(NA_real_, n, N, dimnames = list(p$dmu, nms))
  system <- object$efficiency$system
  negative <- character(0)
  min_share <- if (is.null(set$min_share)) 0 else set$min_share
  input_shares <- lapply(p$shared, function(B) {
    matrix(NA_real_, n, nrow(B), dimnames = list(p$dmu, rownames(B)))
  })
  eps <- 1e-4 # smallest share at which a node counts as weighted
  for (o in seq_len(n)) {
    if (is.na(system[o])) next
    s <- .system_ratio(mf, set$model, o)
    A <- .mult_constraints(mf, o, set$orientation, min_share)
    r0 <- .system_solve(A, s, mf$free)
    if (r0$status != 0) next
    if (abs(r0$objval - system[o]) > 1e-6) {
      negative <- c(negative, p$dmu[o])
      next
    }
    num <- lapply(mf$num, function(M) M[o, ])
    den <- lapply(mf$den, function(M) M[o, ])
    tot <- Reduce(`+`, den)
    # All conditions are homogeneous in the weights, so each ratio is optimized
    # with its own denominator set to one. The minimum share `eps` keeps a node
    # whose optimal weights are all zero from being scored through the tolerance
    # on the system efficiency.
    A <- rbind(A, s$num - (r0$objval - 1e-9) * s$den)
    solve_node <- function(k, sense, A) {
      .solve_lp(sense, num[[k]], rbind(A, den[[k]] - eps * tot, den[[k]]),
                c(rep(">=", nrow(A) + 1L), "="), c(numeric(nrow(A) + 1L), 1), free = mf$free)
    }
    for (k in seq_len(N)) {
      lower[o, k] <- solve_node(k, "min", A)$objval
      upper[o, k] <- solve_node(k, "max", A)$objval
    }
    sol <- NULL
    for (k in ord) {
      r <- solve_node(k, "max", A)
      if (r$status != 0) next
      sol <- r$solution
      # keep the score of this node, and its weight, in the next steps
      A <- rbind(A, num[[k]] - (r$objval - 1e-8) * den[[k]], den[[k]] - eps * tot)
    }
    if (is.null(sol)) next
    nk <- vapply(num, function(a) sum(a * sol), numeric(1))
    dk <- vapply(den, function(a) sum(a * sol), numeric(1))
    ok <- dk >= 0.99 * eps * sum(dk)
    score[o, ok] <- nk[ok] / dk[ok]
    shares[o, ] <- if (set$orientation == "input") dk / sum(dk) else nk / sum(nk)
    for (i in seq_along(input_shares)) {
      price <- sol[mf$price[i]]
      # data are scaled to mean one, so this compares values
      if (price > 1e-7 * sum(dk)) {
        input_shares[[i]][o, ] <- vapply(mf$part[[i]], function(M) sum(M[o, ] * sol), numeric(1)) / price
      }
    }
  }
  if (length(negative)) {
    warning("No decomposition with non-negative prices of the intermediates for DMU(s): ",
            paste(negative, collapse = ", "), ". Use `ndea(..., link = \"disposable\")`.",
            call. = FALSE)
  }
  eff <- data.frame(dmu = p$dmu, system = system, score,
                    stringsAsFactors = FALSE, check.names = FALSE)
  rownames(eff) <- NULL
  structure(list(efficiency = eff, lower = lower, upper = upper,
                 unique = upper - lower <= tol,
                 shares = if (set$model == "additive") shares,
                 input_shares = if (length(input_shares)) input_shares,
                 priority = nms[ord], model = set$model, network = object$network),
            class = "node_efficiency")
}

#' @export
print.node_efficiency <- function(x, digits = 3, ...) {
  cat("Node efficiencies, model ", x$model, "; priority: ",
      paste(x$priority, collapse = " > "), "\n", sep = "")
  cat("Not unique for ", sum(rowSums(!x$unique, na.rm = TRUE) > 0), " of ", nrow(x$lower),
      " DMUs; [lower, upper] shown where not unique\n\n", sep = "")
  f <- function(v) formatC(v, digits = digits, format = "f")
  tab <- data.frame(dmu = x$efficiency$dmu, system = f(x$efficiency$system))
  for (k in colnames(x$lower)) {
    tab[[k]] <- paste0(f(x$efficiency[[k]]),
                       ifelse(x$unique[, k] %in% FALSE,
                              paste0(" [", f(x$lower[, k]), ", ", f(x$upper[, k]), "]"), ""))
  }
  print(tab, row.names = FALSE, right = FALSE)
  if (anyNA(x$efficiency[colnames(x$lower)])) {
    cat("\nNA: not defined, the node has no weight in the system efficiency",
        "(see ?node_efficiency)\n")
  }
  invisible(x)
}

#' @export
as.data.frame.node_efficiency <- function(x, ...) x$efficiency
