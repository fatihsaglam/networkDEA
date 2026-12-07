#' Dynamic Network DEA
#'
#' Slacks-based efficiency of DMUs observed over several periods (Tone and Tsutsui,
#' 2010, 2014). Within a period the nodes are connected by intermediate products,
#' as in [ndea()]; between periods each node is connected to itself by carry-overs,
#' such as capital, stocks or loans. All periods are evaluated together, so a DMU
#' is not blamed in one period for a carry-over that pays off in a later one.
#'
#' @section Carry-overs:
#' Carry-overs are declared in [node()] as a named vector, for example
#' `carry = c(capacity = "free", bad_loans = "bad")`. The column holds the amount
#' at the end of each period. The amount a node leaves in one period equals the
#' amount it takes over in the next. The type says how it enters the score:
#' * `"good"`: desirable; treated like an output, a shortfall is inefficiency;
#' * `"bad"`: undesirable; treated like an input, an excess is inefficiency;
#' * `"free"`: may rise or fall, with no direct effect on the score;
#' * `"fixed"`: stays at the observed value.
#'
#' Good, bad and fixed carry-overs of the last period are included, as in the
#' original papers. No condition is set on the carry-over into the first period.
#'
#' Undesirable outputs (`bad_outputs` in [node()]) count on the output side, as in
#' [ndea()], whereas bad carry-overs count on the input side.
#'
#' @section Scores:
#' With period weights and node weights that each sum to one, the overall score is
#' the weighted arithmetic mean (input orientation) or weighted harmonic mean
#' (output orientation) of the period scores. The overall score is unique. Period
#' and node scores need not be: `priority = "last"` follows Tone and Tsutsui (2014)
#' and minimizes the score of the last period first, then that of the period before
#' it, and so on, while keeping the overall score. This makes the period scores
#' unique; node scores within a period can still have alternatives.
#'
#' With a single node this is the dynamic slacks-based measure (Tone and Tsutsui,
#' 2010) with equal weights of inputs and of outputs; with a single period it is
#' the network slacks-based measure of [ndea()], apart from the carry-overs.
#'
#' @param data Data frame in long format: one row per DMU and period.
#' @param network A network created with [network()], or a single [node()].
#' @param dmu,period Names of the columns of `data` that identify the DMU and the
#'   period. Periods are put in increasing order (factor levels for a factor). Every
#'   DMU must be observed in every period.
#' @param rts Returns to scale: `"crs"` or `"vrs"`.
#' @param orientation `"input"`, `"output"` or `"none"` (non-oriented).
#' @param link Intermediates between nodes: `"free"` or `"fixed"`; see [ndea()].
#' @param omega Node weights, non-negative with sum 1. Default: equal.
#' @param period_weights Period weights, non-negative with sum 1. Default: equal.
#' @param priority `"last"` or `"none"`; see Scores. `"none"` is faster.
#'
#' @return An object of class `"ndea_dynamic"`, a list with
#'   * `efficiency`: data frame with `dmu`, the overall score `system` and one
#'     column per period;
#'   * `nodes`: matrix of node scores over all periods (DMUs x nodes);
#'   * `period_nodes`: array of node scores per period (DMUs x nodes x periods);
#'   * `targets`: data frame in the layout of `data` with the projected values;
#'   * `lambda`: intensities, `lambda[[period]][[node]]` (rows = evaluated DMUs);
#'   * `status`: lpSolve status codes (0 = solved);
#'   * `settings`, `network`, `call`.
#'
#' @references
#' Tone, K. and Tsutsui, M. (2010). Dynamic DEA: A slacks-based measure approach.
#' *Omega*, 38(3-4), 145-156.
#'
#' Tone, K. and Tsutsui, M. (2014). Dynamic DEA with network structure: A
#' slacks-based measure approach. *Omega*, 42(1), 124-131.
#'
#' @seealso [ndea()], [reference_sets()], [node()], [network()]
#' @examples
#' # simulated panel: 8 firms, 3 years, two nodes, capital carried over
#' set.seed(1)
#' d <- expand.grid(firm = LETTERS[1:8], year = 2021:2023)
#' d$labor <- runif(24, 10, 20)
#' d$capital <- runif(24, 20, 40)
#' d$goods <- (d$labor + d$capital) * runif(24, 0.6, 1)
#' d$staff <- runif(24, 5, 10)
#' d$sales <- (d$goods + d$staff) * runif(24, 0.6, 1)
#'
#' net <- network(
#'   node("production", inputs = "labor", z_out = "goods", carry = c(capital = "free")),
#'   node("selling", inputs = "staff", z_in = "goods", outputs = "sales")
#' )
#' r <- ndea_dynamic(d, net, dmu = "firm", period = "year", rts = "vrs")
#' r
#' r$nodes
#' @export
ndea_dynamic <- function(data, network, dmu, period, rts = c("crs", "vrs"),
                         orientation = c("input", "output", "none"),
                         link = c("free", "fixed"), omega = NULL, period_weights = NULL,
                         priority = c("last", "none")) {
  rts <- .rts(rts); orientation <- .orient(orientation)
  link <- match.arg(link); priority <- match.arg(priority)
  if (inherits(network, "ndea_node")) {
    network <- structure(list(nodes = stats::setNames(list(network), network$name)),
                         class = "ndea_network")
  }
  if (!inherits(network, "ndea_network")) {
    stop("`network` must be created with `network()` or `node()`.", call. = FALSE)
  }
  if (length(network$shared)) {
    stop("Shared inputs are only available in `ndea()` with model = \"additive\".", call. = FALSE)
  }
  nodes <- network$nodes; K <- length(nodes); nms <- names(nodes)
  P <- .panel(data, nodes, dmu, period)
  n <- length(P$dmu); Tn <- length(P$periods)
  omega <- .sbm_weights(omega, K)
  W <- .sbm_weights(period_weights, Tn, "period_weights", "period")

  # units: node k in period t, numbered (t - 1) * K + k
  id <- function(k, t) (t - 1L) * K + k
  units <- vector("list", K * Tn); couplings <- list()
  for (t in seq_len(Tn)) {
    get <- function(v) P$values[[t]][, v, drop = FALSE]
    lk <- .sbm_links(lapply(nodes, function(nd) get(nd$z_in)),
                     lapply(nodes, function(nd) get(nd$z_out)), link)
    for (cp in lk$couplings) {
      cp$a <- id(cp$a, t); cp$b <- id(cp$b, t)
      couplings[[length(couplings) + 1L]] <- cp
    }
    for (k in seq_len(K)) {
      nd <- nodes[[k]]
      type <- function(x) names(nd$carry)[nd$carry == x]
      units[[id(k, t)]] <- list(X = get(c(nd$inputs, type("bad"))),
                                Y = get(c(nd$outputs, type("good"), nd$bad_outputs)),
                                bad = length(nd$bad_outputs),
                                F = cbind(lk$fixed[[k]], get(type("fixed"))))
      if (t < Tn) for (v in names(nd$carry)) {
        z <- P$values[[t]][, v]
        couplings[[length(couplings) + 1L]] <- list(a = id(k, t), za = z, b = id(k, t + 1L), zb = z)
      }
    }
  }
  w <- as.vector(outer(omega, W))
  .sbm_check(units, rep(nms, Tn), orientation, w)
  r <- .sbm_engine(units, couplings, w, rts, orientation, P$dmu,
                   if (priority == "last" && Tn > 1) lapply(rev(seq_len(Tn)), function(t) id(seq_len(K), t)))

  arr <- function(M) array(M, c(n, K, Tn), list(P$dmu, nms, P$periods))
  num <- arr(r$num); den <- arr(r$den)
  ratio <- function(margin, wt) {
    apply(num, c(1, margin), function(v) sum(v * wt)) / apply(den, c(1, margin), function(v) sum(v * wt))
  }
  eff <- data.frame(dmu = P$dmu, system = r$score, ratio(3, omega),
                    stringsAsFactors = FALSE, check.names = FALSE)
  rownames(eff) <- NULL

  targets <- P$data
  for (t in seq_len(Tn)) for (k in seq_len(K)) {
    nd <- nodes[[k]]
    v <- c(nd$inputs, nd$outputs, nd$bad_outputs, nd$z_in, nd$z_out, names(nd$carry))
    proj <- r$lambda[[id(k, t)]] %*% P$values[[t]][, v, drop = FALSE]
    targets[P$row[, t], v] <- sweep(proj, 2, P$scale[v], "*")
  }
  lambda <- lapply(stats::setNames(seq_len(Tn), P$periods), function(t) {
    stats::setNames(r$lambda[id(seq_len(K), t)], nms)
  })
  structure(list(efficiency = eff, nodes = ratio(2, W), period_nodes = num / den,
                 targets = targets, lambda = lambda, status = r$status,
                 settings = list(rts = rts, orientation = orientation, link = link,
                                 omega = stats::setNames(omega, nms),
                                 period_weights = stats::setNames(W, P$periods),
                                 priority = priority),
                 network = network, call = match.call()),
            class = "ndea_dynamic")
}

# Validates a balanced panel and splits it by period. `row[i, t]` is the row of
# DMU i in period t; `values[[t]]` holds the scaled variables (DMUs in rows).
.panel <- function(data, nodes, dmu, period) {
  data <- as.data.frame(data)
  vars <- unique(unlist(lapply(nodes, function(nd) {
    c(nd$inputs, nd$outputs, nd$bad_outputs, nd$z_in, nd$z_out, names(nd$carry))
  }), use.names = FALSE))
  for (a in list(dmu, period)) {
    if (!is.character(a) || length(a) != 1L) {
      stop("`dmu` and `period` must be single column names of `data`.", call. = FALSE)
    }
  }
  miss <- setdiff(c(dmu, period, vars), names(data))
  if (length(miss)) {
    stop("Variable(s) not found in `data`: ", paste(miss, collapse = ", "), call. = FALSE)
  }
  if (anyNA(data[[dmu]]) || anyNA(data[[period]])) {
    stop("The DMU and period columns must not contain missing values.", call. = FALSE)
  }
  ids <- unique(as.character(data[[dmu]]))
  per <- as.character(sort(unique(data[[period]])))
  tab <- table(factor(as.character(data[[dmu]]), ids), factor(as.character(data[[period]]), per))
  if (any(tab != 1)) {
    stop("Every DMU must have exactly one row in every period.", call. = FALSE)
  }
  if (length(ids) < 2) stop("At least two DMUs are required.", call. = FALSE)
  row <- vapply(per, function(p) {
    i <- which(as.character(data[[period]]) == p)
    i[match(ids, as.character(data[[dmu]])[i])]
  }, integer(length(ids)))
  M <- .prep_matrix(data[vars], "data")
  sc <- .scale_factors(M)
  M <- sweep(M, 2, sc, "/")
  list(data = data[c(dmu, period, vars)], dmu = ids, periods = per, row = row, scale = sc,
       values = lapply(seq_along(per), function(t) {
         V <- M[row[, t], , drop = FALSE]
         rownames(V) <- ids
         V
       }))
}

#' @export
print.ndea_dynamic <- function(x, digits = 4, ...) {
  s <- x$settings
  cat("Dynamic network DEA, slacks-based measure (", toupper(s$rts), ", ",
      .orient_label(s$orientation), ", ", s$link, " links)\n", sep = "")
  cat(nrow(x$efficiency), " DMUs, ", length(s$period_weights), " periods, nodes: ",
      paste(names(s$omega), collapse = ", "), "\n", sep = "")
  cat("Node weights:  ", paste(format(s$omega, digits = 3), collapse = " "), "\n")
  cat("Period weights:", paste(format(s$period_weights, digits = 3), collapse = " "), "\n\n")
  print(format(x$efficiency, digits = digits), row.names = FALSE)
  invisible(x)
}

#' @export
as.data.frame.ndea_dynamic <- function(x, ...) x$efficiency
