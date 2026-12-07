#' Network DEA
#'
#' Efficiency of DMUs whose internal structure is an arbitrary network of
#' nodes (serial, parallel or mixed) linked by intermediate products. The
#' network is defined with [network()] and [node()]; the `model` argument
#' selects how the intermediate products are treated.
#'
#' @section Models:
#' * `"classical"` (default): the classical centralized model with *rigid synergy*
#'   (Kao and Hwang, 2008; Liang, Cook and Zhu, 2008). Each node has its own
#'   intensity vector \eqn{\lambda^{(t)}}; the amount of an intermediate
#'   produced by its producing node must be at least (`link = "disposable"`, default) or equal to
#'   (`link = "free"`) the amount used by every consuming node. In the multiplier form both nodes use
#'   one common price per intermediate, which may have any sign under `"free"` and
#'   is non-negative, as in Kao and Hwang (2008), under `"disposable"`. The two
#'   often agree, but not always; scores under `"disposable"` are never larger.
#'   `"free"` reproduces the results of an older MaxDEA version under CRS and VRS.
#'   A single radial factor is applied to the final inputs
#'   (input orientation) or final outputs (output orientation) of all nodes.
#'   Under variable returns to scale the intensities of every node sum to one.
#'   The system efficiency is at most the product of the stand-alone node
#'   efficiencies (CRS) and the decomposition into node efficiencies is
#'   generally not unique, so only the system efficiency is reported; see
#'   [node_efficiency()] for node scores and their bounds (CRS).
#' * `"additive"`: the additive decomposition of Chen, Cook, Li and Zhu (2009),
#'   applied to any network. The system efficiency is a weighted mean of the node
#'   efficiencies; the weight of a node is its share of the total weighted inputs,
#'   intermediates included (input orientation), or of the total weighted outputs
#'   (output orientation). Unlike the product form it extends to VRS. Both ends of
#'   a link use the same non-negative price. The optimal weights can ignore a node
#'   altogether; `min_share` sets a lower limit for the weight of every node.
#'   Inputs shared by several nodes in unknown proportions are allowed (Chen, Du,
#'   Sherman and Zhu, 2010); see [network()].
#' * `"leader_follower"`: the decentralized (Stackelberg) model of Liang, Cook and Zhu
#'   (2008), applied to any network. The nodes do not cooperate: the first node in
#'   `priority` gets its highest possible efficiency, the second one the highest
#'   efficiency that leaves the score of the first unchanged, and so on. Both ends of
#'   a link use the same non-negative price. For a given order the node scores are
#'   unique. A score is `NA` if the nodes before it leave the node (almost) no weight,
#'   which can happen under VRS. The system score is the product of the node scores
#'   under CRS if the network is a chain without final inputs after the first node or
#'   final outputs before the last; otherwise it is not defined (`NA`).
#' * `"sbm"`: the network slacks-based measure of Tone and Tsutsui (2009). Inputs
#'   and outputs need not change proportionally: the score is built from the
#'   slacks of every single input and output. Each node has its own intensity
#'   vector. The system score is the weighted arithmetic mean (input
#'   orientation) or weighted harmonic mean (output orientation) of the node
#'   scores, with node weights `omega` that sum to one; `orientation = "none"`
#'   uses input and output slacks together. `link` says how the intermediates
#'   behave: `"free"` lets them change as long as produced and used amounts are
#'   equal, `"fixed"` keeps them at their observed values. The system score is
#'   unique, the node scores are not always. Inputs (outputs) that enter the
#'   score must be strictly positive. Undesirable outputs (`bad_outputs` in [node()])
#'   are treated as in Tone (2003): they may not exceed their observed values, and
#'   their relative excess is averaged with the relative shortfalls of the node's
#'   good outputs. Like these, it affects the score only in the output-oriented and
#'   non-oriented versions.
#' * `"fixed_intermediate"`: network DEA with the intermediates held fixed at
#'   their observed values (Faere and Grosskopf, 2000, type). Each node has its
#'   own technology; no node can change the intermediates, so nodes are
#'   effectively independent and only the final inputs (or outputs) are scaled
#'   radially. The system score is therefore driven by the nodes that use final
#'   inputs (input orientation) or produce final outputs (output orientation).
#' * `"generalized"`: the generalized network DEA model of the
#'   MaxDEA Team (2026). Every node is first evaluated on its own, treating its
#'   intermediate inputs as inputs and its intermediate outputs as outputs
#'   (stand-alone node efficiencies \eqn{E^{(t)*}}). A network model then
#'   couples the nodes through a single conservation constraint on the total
#'   value of the intermediates and measures the *synergy loss* `D*` (zero or
#'   negative):
#'   * `D* = 0` (**lossless synergy**): the stand-alone node efficiencies can
#'     all be attained simultaneously. Node efficiencies are unique and the
#'     system efficiency is \eqn{E^* = \prod_t (E^{(t)*})^{\omega_t}}.
#'   * `D* < 0` (**lossy synergy**): the node efficiencies of the network model
#'     are smaller than the stand-alone ones and generally **not unique**; the
#'     values reported come from one optimal solution of the linear program. A
#'     typical cause is a zero weight on an intermediate product.
#'
#'   The node weights \eqn{\omega_t} (`omega`) express the role of each node:
#'   all 1 (default) gives the product of node efficiencies, suited to serial
#'   structures; \eqn{\omega_t = 1/N} gives the geometric mean, suited to
#'   parallel structures. They must satisfy \eqn{1 \le \sum_t \omega_t \le N}.
#'   For a two-node chain this is the two-stage model with *flexible synergy*:
#'   only the total value of the intermediates must match between the stage that
#'   produces them and the stage that consumes them.
#'   This model has not been peer reviewed; treat it as experimental.
#'
#' `"classical"` and `"fixed_intermediate"` reproduce, on simulated data, the
#' results of the classical two-stage model and of the "Free Intermediate Type"
#' and "Fixed Intermediate Type" network options of an older MaxDEA version
#' (input orientation checked, CRS and VRS). The CRS formulation of
#' `"classical"` is the one in the MaxDEA manual (9.26); its VRS version and
#' `"fixed_intermediate"` were inferred from the observed results.
#'
#' Not provided: reference sets and targets for `"leader_follower"` and `"generalized"`,
#' targets for `"additive"` (see [reference_sets()]), and models based on
#' full-dimensional efficient facets (FDEF). Data are internally rescaled by column means; scores do not depend on
#' measurement units.
#'
#' @param data Data frame with one row per DMU and one column per variable.
#' @param network A network created with [network()].
#' @param model `"classical"`, `"additive"`, `"leader_follower"`, `"sbm"`,
#'   `"fixed_intermediate"` or `"generalized"`; see Models.
#' @param rts Returns to scale: `"crs"` or `"vrs"`.
#' @param orientation `"input"`, `"output"` or, for `model = "sbm"` only,
#'   `"none"` (non-oriented).
#' @param link Treatment of the intermediates: `"disposable"` (produced amounts are
#'   at least the used ones; `"classical"` only), `"free"` (produced and used
#'   amounts are equal) or `"fixed"` (observed values are kept; `"sbm"` only).
#'   Default (`NULL`): `"disposable"` for `"classical"`, `"free"` for `"sbm"`. Not
#'   used by the other models.
#' @param omega Numeric vector of node weights \eqn{\omega_t} (one per node,
#'   in the order of the nodes). `"sbm"`: non-negative, sum 1, default equal
#'   weights. `"generalized"`: positive, default all 1. Not used by the other
#'   models.
#' @param min_share Smallest weight of a node in `model = "additive"`, between 0
#'   (default, no limit) and 1 / number of nodes. Large values can make the model
#'   infeasible for some DMUs; their scores are `NA`, with a warning.
#' @param priority Node names in order of priority, the leader first
#'   (`"leader_follower"` only). Nodes left out follow in network order. Default:
#'   network order.
#' @param dmu Optional DMU names. Defaults to the row names of `data`.
#' @param tol Tolerance for declaring `D* = 0` (`"generalized"` only).
#'
#' @return An object of class `"ndea"`, a list with
#'   * `efficiency`: data frame with `dmu` and `system`; for `"leader_follower"`, `"sbm"` and
#'     `"generalized"` also one column per node; for `"generalized"` also
#'     `D_star` and `synergy` (`"lossless"` / `"lossy"`);
#'   * `standalone`: matrix of stand-alone node efficiencies (`"generalized"`);
#'   * `weights`: list (one entry per DMU) of lists (one per node) with the
#'     multipliers (shadow prices) in original units (`"generalized"`);
#'   * `lambda`: list with one matrix per node (rows = evaluated DMUs, columns =
#'     reference DMUs) (not for `"leader_follower"` and `"generalized"`); see
#'     [reference_sets()] for a table;
#'   * `targets`: targets of the final inputs `x`, final outputs `y` and intermediates `z`
#'     in original units (`"classical"`, `"sbm"` and `"fixed_intermediate"`). For
#'     `"classical"` and `"fixed_intermediate"`, `x` and `y` are radial, without
#'     remaining slacks. For `"classical"`, `z` is the amount made by the producing node,
#'     which covers the use of every consuming node; it need not be unique.
#'     `"fixed_intermediate"` leaves `z` at the observed values;
#'   * `slacks`: input and output slacks in original units (`"sbm"`). Undesirable
#'     outputs are included in `y`; their slack is the excess;
#'   * `status`: lpSolve status codes (0 = solved);
#'   * `prep`: the prepared data, used by [node_efficiency()].
#'
#' @references
#' Kao, C. and Hwang, S.-N. (2008). Efficiency decomposition in two-stage data
#' envelopment analysis: An application to non-life insurance companies in
#' Taiwan. *European Journal of Operational Research*, 185(1), 418-429.
#'
#' Liang, L., Cook, W. D. and Zhu, J. (2008). DEA models for two-stage processes:
#' Game approach and efficiency decomposition. *Naval Research Logistics*, 55(7),
#' 643-653.
#'
#' Faere, R. and Grosskopf, S. (2000). Network DEA. *Socio-Economic Planning
#' Sciences*, 34(1), 35-49.
#'
#' Chen, Y., Cook, W. D., Li, N. and Zhu, J. (2009). Additive efficiency
#' decomposition in two-stage DEA. *European Journal of Operational Research*,
#' 196(3), 1170-1176.
#'
#' Tone, K. and Tsutsui, M. (2009). Network DEA: A slacks-based measure approach.
#' *European Journal of Operational Research*, 197(1), 243-252.
#'
#' Chen, Y., Du, J., Sherman, H. D. and Zhu, J. (2010). DEA model with shared
#' resources and efficiency decomposition. *European Journal of Operational
#' Research*, 207(1), 339-349.
#'
#' Tone, K. (2003). Dealing with undesirable outputs in DEA: A slacks-based measure
#' (SBM) approach. GRIPS Research Report Series I-2003-0005.
#'
#' MaxDEA Team (2026). Innovative Two-Stage and Generalized Network DEA.
#' MaxDEA Software Ltd. (Not peer reviewed.)
#'
#' @seealso [node_efficiency()], [reference_sets()], [ndea_dynamic()], [node()], [network()], [taiwan_insurance], [power_companies],
#'   [us_banks]
#' @examples
#' # two-stage process: system efficiencies of Kao and Hwang (2008)
#' net <- network(
#'   node("premium", inputs = c("operation", "insurance"),
#'        z_out = c("direct", "reinsurance")),
#'   node("profit", z_in = c("direct", "reinsurance"),
#'        outputs = c("underwriting", "investment"))
#' )
#' ndea(taiwan_insurance, net)
#' # the profit stage leads, the premium stage follows
#' ndea(taiwan_insurance, net, model = "leader_follower", priority = "profit")
#'
#' # three nodes, slacks-based: Tone and Tsutsui (2009), free links
#' net3 <- network(
#'   node("generation", inputs = "labor1", z_out = "link12"),
#'   node("transmission", inputs = "labor2", z_in = "link12",
#'        outputs = "large", z_out = "link23"),
#'   node("distribution", inputs = "labor3", z_in = "link23", outputs = "small")
#' )
#' ndea(power_companies, net3, model = "sbm", rts = "vrs", link = "free",
#'      omega = c(0.4, 0.2, 0.4))
#'
#' # undesirable output (made-up data)
#' plants <- data.frame(fuel = c(10, 12, 9, 14), staff = c(4, 3, 5, 4),
#'                      power = c(8, 9, 8, 10), co2 = c(5, 7, 4, 6), sales = c(6, 8, 7, 8))
#' ndea(plants, network(
#'   node("generation", inputs = "fuel", z_out = "power", bad_outputs = "co2"),
#'   node("selling", inputs = "staff", z_in = "power", outputs = "sales")
#' ), model = "sbm", orientation = "none")
#' @export
ndea <- function(data, network,
                 model = c("classical", "additive", "leader_follower", "sbm",
                           "fixed_intermediate", "generalized"),
                 rts = c("crs", "vrs"), orientation = c("input", "output", "none"),
                 link = NULL, omega = NULL, min_share = 0, dmu = NULL,
                 tol = 1e-6, priority = NULL) {
  model <- match.arg(model)
  rts <- .rts(rts)
  orientation <- .orient(orientation)
  if (is.null(link)) link <- if (model == "classical") "disposable" else "free"
  link <- match.arg(link, c("free", "fixed", "disposable"))
  if (link == "fixed" && model == "classical") {
    stop("link = \"fixed\" is not available for model = \"classical\"; ",
         "use model = \"fixed_intermediate\".", call. = FALSE)
  }
  if (link == "disposable" && model == "sbm") {
    stop("link = \"disposable\" is not available for model = \"sbm\".", call. = FALSE)
  }
  if (orientation == "none" && model != "sbm") {
    stop("orientation = \"none\" is only available for model = \"sbm\".", call. = FALSE)
  }
  if (!model %in% c("sbm", "generalized") && !is.null(omega)) {
    warning("`omega` is only used by models \"sbm\" and \"generalized\" and is ignored.", call. = FALSE)
    omega <- NULL
  }
  if (model != "leader_follower" && !is.null(priority)) {
    warning("`priority` is only used by model \"leader_follower\" and is ignored; ",
            "see also `node_efficiency()`.", call. = FALSE)
  }
  if (inherits(network, "ndea_network")) {
    if (length(network$shared) && model != "additive") {
      stop("Shared inputs are only available for model = \"additive\". If the division among the ",
           "nodes is known, use one column per node.", call. = FALSE)
    }
    if (model != "sbm" && any(lengths(lapply(network$nodes, `[[`, "bad_outputs")) > 0)) {
      stop("Undesirable outputs are only available for model = \"sbm\".", call. = FALSE)
    }
  }
  p <- .ndea_prep(data, network, dmu)
  out <- if (model == "generalized") {
    .ndea_generalized(p, network, rts, orientation, omega, tol, match.call())
  } else if (model == "additive") {
    .ndea_additive(p, network, rts, orientation, min_share, match.call())
  } else if (model == "leader_follower") {
    .ndea_leader(p, network, rts, orientation, priority, match.call())
  } else if (model == "sbm") {
    .ndea_sbm(p, network, rts, orientation, link, omega, match.call())
  } else {
    .ndea_envelopment(p, network, model, rts, orientation, link, match.call())
  }
  out$prep <- p
  out
}

# Common data preparation: validation, scaling, per-node data matrices.
.ndea_prep <- function(data, network, dmu) {
  if (!inherits(network, "ndea_network")) {
    stop("`network` must be created with `network()`.", call. = FALSE)
  }
  nodes <- network$nodes
  if (any(lengths(lapply(nodes, `[[`, "carry")) > 0)) {
    stop("The network has carry-overs between periods; use `ndea_dynamic()`.", call. = FALSE)
  }
  data <- as.data.frame(data)
  vars <- unique(unlist(lapply(nodes, function(nd) {
    c(nd$inputs, nd$outputs, nd$bad_outputs, nd$z_in, nd$z_out)
  })))
  miss <- setdiff(vars, names(data))
  if (length(miss)) {
    stop("Variable(s) not found in `data`: ", paste(miss, collapse = ", "), call. = FALSE)
  }
  n <- nrow(data)
  if (n < 2) stop("At least two DMUs are required.", call. = FALSE)
  if (is.null(dmu)) {
    dmu <- rownames(data)
    if (is.null(dmu)) dmu <- as.character(seq_len(n))
  }
  if (length(dmu) != n) stop("`dmu` must have one name per row.", call. = FALSE)
  # per-variable scale factors (shared by all nodes that use a variable)
  sc <- vapply(vars, function(v) .scale_factors(.prep_matrix(data[v], v)), numeric(1))
  getm <- function(cols) {
    if (!length(cols)) return(matrix(0, n, 0))
    m <- .prep_matrix(data[cols], "v")
    colnames(m) <- cols
    sweep(m, 2, sc[cols], "/")
  }
  nd_data <- lapply(nodes, function(nd) {
    list(name = nd$name, X = getm(nd$inputs), Zin = getm(nd$z_in),
         Y = getm(c(nd$outputs, nd$bad_outputs)), bad = length(nd$bad_outputs), Zout = getm(nd$z_out))
  })
  list(nodes = nodes, N = length(nodes), n = n, dmu = dmu, sc = sc,
       nd_data = nd_data, node_names = names(nodes), shared = network$shared)
}

# Generalized network model (MaxDEA manual 9.3).
.ndea_generalized <- function(p, network, rts, orientation, omega, tol, cl) {
  nodes <- p$nodes; N <- p$N; n <- p$n; dmu <- p$dmu; sc <- p$sc
  nd_data <- p$nd_data; node_names <- p$node_names
  if (is.null(omega)) omega <- rep(1, N)
  if (length(omega) != N || any(!is.finite(omega)) || any(omega <= 0)) {
    stop("`omega` must be a positive vector with one entry per node.", call. = FALSE)
  }
  if (sum(omega) < 1 - 1e-8 || sum(omega) > N + 1e-8) {
    stop("The node weights must satisfy 1 <= sum(omega) <= number of nodes.", call. = FALSE)
  }

  E_sa <- matrix(NA_real_, n, N, dimnames = list(dmu, node_names))
  E_net <- E_sa
  D_star <- rep(NA_real_, n)
  synergy <- rep(NA_character_, n)
  status <- integer(n)
  wts <- vector("list", n)
  names(wts) <- dmu

  for (o in seq_len(n)) {
    sa <- vapply(nd_data, function(d) .node_standalone(d, o, rts, orientation), numeric(1))
    E_sa[o, ] <- sa
    if (anyNA(sa)) { status[o] <- 99L; next }
    net <- .net_solve(nd_data, o, rts, orientation, sa)
    status[o] <- net$status
    if (net$status != 0) {
      warning(sprintf("ndea: the network linear program for DMU %s did not solve (lpSolve status %d).",
                      dmu[o], net$status), call. = FALSE)
      next
    }
    D_star[o] <- net$D
    lossless <- abs(net$D) <= tol
    synergy[o] <- if (lossless) "lossless" else "lossy"
    E_net[o, ] <- if (lossless) sa else net$E_node
    # weights back to original units
    w <- net$weights
    for (t in seq_len(N)) {
      nd <- nodes[[t]]
      w[[t]]$v <- w[[t]]$v / sc[nd$inputs]
      w[[t]]$w_in <- w[[t]]$w_in / sc[nd$z_in]
      w[[t]]$u <- w[[t]]$u / sc[nd$outputs]
      w[[t]]$w_out <- w[[t]]$w_out / sc[nd$z_out]
    }
    wts[[o]] <- w
  }

  system <- apply(E_net, 1, function(e) prod(e^omega))
  eff <- data.frame(dmu = dmu, system = unname(system), E_net,
                    D_star = D_star, synergy = synergy,
                    stringsAsFactors = FALSE, check.names = FALSE)
  rownames(eff) <- NULL
  out <- list(efficiency = eff, standalone = E_sa, weights = wts,
              status = status, call = cl,
              settings = list(model = "generalized", rts = rts,
                              orientation = orientation,
                              omega = stats::setNames(omega, node_names),
                              nodes = node_names, tol = tol),
              network = network)
  class(out) <- "ndea"
  out
}

# Coefficient matrices of a node ---------------------------------------------
# Weight vector layout per node: v (inputs), w_in (z_in), u (outputs), w_out
# (z_out). den_j = v X_j + w_in Zin_j ; num_j = u Y_j + w_out Zout_j.
.node_mats <- function(d, o) {
  n <- nrow(d$X); m <- ncol(d$X); kin <- ncol(d$Zin)
  s <- ncol(d$Y); kout <- ncol(d$Zout)
  den <- cbind(d$X, d$Zin, matrix(0, n, s + kout))
  num <- cbind(matrix(0, n, m + kin), d$Y, d$Zout)
  list(den = den, num = num, den0 = den[o, ], num0 = num[o, ],
       sizes = c(m = m, kin = kin, s = s, kout = kout))
}

# Stand-alone efficiency of one node (MaxDEA manual 9.43). Input orientation
# E = max (num0 - u0)/den0 ; output orientation E = max num0/(den0 + u0), subject
# to den_j - num_j + u0 >= 0; u0 = 0 under constant returns to scale.
.node_standalone <- function(d, o, rts, orientation) {
  vrs <- rts == "vrs"
  M <- .node_mats(d, o)
  n <- nrow(M$den); nb <- ncol(M$den); nv <- nb + vrs
  A <- cbind(M$den - M$num, if (vrs) 1)
  dir <- rep(">=", n); rhs <- rep(0, n)
  if (orientation == "input") {
    obj <- c(M$num0, if (vrs) -1)
    nrm <- c(M$den0, if (vrs) 0)
    sense <- "max"
  } else {
    obj <- c(M$den0, if (vrs) 1)
    nrm <- c(M$num0, if (vrs) 0)
    sense <- "min"
  }
  A <- rbind(A, nrm); dir <- c(dir, "="); rhs <- c(rhs, 1)
  r <- .solve_lp(sense, obj, A, dir, rhs, free = if (vrs) nv else integer(0))
  if (r$status != 0) return(NA_real_)
  if (orientation == "input") r$objval else 1 / r$objval
}

# Network model (MaxDEA manual 9.44 / 9.45 with theta = stand-alone efficiency).
# Returns D* (<= 0) and, for lossy synergy, the node efficiencies implied by the
# optimal weights.
.net_solve <- function(nd_data, o, rts, orientation, E_sa) {
  vrs <- rts == "vrs"
  N <- length(nd_data)
  mats <- lapply(nd_data, .node_mats, o = o)
  sizes <- vapply(mats, function(M) ncol(M$den), numeric(1))
  nvt <- sizes + vrs
  offs <- c(0, cumsum(nvt))
  nv <- offs[N + 1]
  n <- nrow(mats[[1]]$den)
  obj <- numeric(nv)
  cons <- numeric(nv)
  Ablocks <- list(); dirs <- character(); rhs <- numeric()
  u0cols <- integer(0)
  for (t in seq_len(N)) {
    M <- mats[[t]]; d <- nd_data[[t]]
    cols <- offs[t] + seq_len(sizes[t])
    Ab <- matrix(0, n, nv)
    Ab[, cols] <- M$den - M$num
    nrm <- numeric(nv)
    if (orientation == "input") {
      obj[cols] <- M$num0 - E_sa[t] * M$den0
      nrm[cols] <- M$den0
    } else {
      obj[cols] <- M$num0 / E_sa[t] - M$den0
      nrm[cols] <- M$num0
    }
    m <- M$sizes[["m"]]; kin <- M$sizes[["kin"]]; s <- M$sizes[["s"]]; kout <- M$sizes[["kout"]]
    cons[offs[t] + m + seq_len(kin)] <- d$Zin[o, ]
    cons[offs[t] + m + kin + s + seq_len(kout)] <- -d$Zout[o, ]
    if (vrs) {
      u0 <- offs[t] + sizes[t] + 1
      u0cols <- c(u0cols, u0)
      Ab[, u0] <- 1
      obj[u0] <- -1
      # the intercept enters the intermediate conservation constraint of nodes
      # whose intercept sits on the intermediate side (no y under input
      # orientation; no x under output orientation)
      eta <- if (orientation == "input") s == 0 else m == 0
      if (eta) cons[u0] <- 1
    }
    Ablocks <- c(Ablocks, list(Ab, nrm))
    dirs <- c(dirs, rep(">=", n), ">=")
    rhs <- c(rhs, rep(0, n), 1)
  }
  A <- do.call(rbind, c(Ablocks, list(cons)))
  dirs <- c(dirs, "="); rhs <- c(rhs, 0)
  r <- .solve_lp("max", obj, A, dirs, rhs, free = u0cols)
  if (r$status != 0) return(list(status = r$status))
  sol <- r$solution
  E_node <- numeric(N)
  weights <- vector("list", N)
  for (t in seq_len(N)) {
    M <- mats[[t]]
    cols <- offs[t] + seq_len(sizes[t])
    wv <- sol[cols]
    u0v <- if (vrs) sol[offs[t] + sizes[t] + 1] else 0
    den0 <- sum(M$den0 * wv); num0 <- sum(M$num0 * wv)
    E_node[t] <- if (orientation == "input") (num0 - u0v) / den0 else num0 / (den0 + u0v)
    m <- M$sizes[["m"]]; kin <- M$sizes[["kin"]]; s <- M$sizes[["s"]]; kout <- M$sizes[["kout"]]
    weights[[t]] <- list(
      v = stats::setNames(wv[seq_len(m)], colnames(nd_data[[t]]$X)),
      w_in = stats::setNames(wv[m + seq_len(kin)], colnames(nd_data[[t]]$Zin)),
      u = stats::setNames(wv[m + kin + seq_len(s)], colnames(nd_data[[t]]$Y)),
      w_out = stats::setNames(wv[m + kin + s + seq_len(kout)], colnames(nd_data[[t]]$Zout)),
      u0 = u0v)
  }
  names(weights) <- vapply(nd_data, function(d) d$name, character(1))
  list(status = 0L, D = r$objval, E_node = E_node, weights = weights)
}

#' @export
print.ndea <- function(x, digits = 4, ...) {
  s <- x$settings
  lab <- c(generalized = "Generalized network DEA",
           classical = "Network DEA, classical (rigid synergy)",
           additive = "Network DEA, additive decomposition",
           leader_follower = "Network DEA, leader-follower",
           sbm = "Network DEA, slacks-based measure",
           fixed_intermediate = "Network DEA, fixed intermediates")[[s$model]]
  cat(lab, " (", toupper(s$rts), ", ", .orient_label(s$orientation),
      if (!is.null(s$link)) paste0(", ", s$link, " links"), "), ",
      length(s$nodes), " nodes: ", paste(s$nodes, collapse = ", "), "\n", sep = "")
  e <- x$efficiency
  if (!is.null(s$omega)) {
    cat("Node weights (omega):", paste(format(s$omega, digits = 3), collapse = " "), "\n")
  }
  if (!is.null(s$priority)) cat("Priority:", paste(s$priority, collapse = " > "), "\n")
  if (s$model == "generalized") {
    cat("Synergy: ", sum(e$synergy == "lossless", na.rm = TRUE), " lossless, ",
        sum(e$synergy == "lossy", na.rm = TRUE), " lossy DMUs\n", sep = "")
  }
  cat("\n")
  print(format(e, digits = digits), row.names = FALSE)
  invisible(x)
}

#' @export
summary.ndea <- function(object, ...) {
  e <- object$efficiency
  cols <- intersect(c("system", object$settings$nodes), names(e))
  cols <- cols[!vapply(e[cols], function(v) all(is.na(v)), logical(1))]
  tab <- t(vapply(cols, function(cn) {
    v <- e[[cn]]
    c(Mean = mean(v, na.rm = TRUE), SD = stats::sd(v, na.rm = TRUE),
      Min = min(v, na.rm = TRUE), Max = max(v, na.rm = TRUE),
      `# efficient` = sum(v > 1 - 1e-6, na.rm = TRUE))
  }, numeric(5)))
  structure(list(table = tab, settings = object$settings, n = nrow(e),
                 synergy = if ("synergy" %in% names(e)) table(e$synergy)),
            class = "summary.ndea")
}

#' @export
print.summary.ndea <- function(x, digits = 4, ...) {
  s <- x$settings
  cat("Network DEA, model ", s$model, " (", toupper(s$rts), ", ", .orient_label(s$orientation),
      "), ", x$n, " DMUs\n\n", sep = "")
  print(round(x$table, digits))
  if (!is.null(x$synergy)) {
    cat("\nSynergy:\n")
    print(x$synergy)
  }
  invisible(x)
}

#' @export
as.data.frame.ndea <- function(x, ...) x$efficiency
