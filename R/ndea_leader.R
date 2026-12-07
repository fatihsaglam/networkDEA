# Leader-follower (Stackelberg, decentralized) model: Liang, Cook and Zhu (2008) for two
# stages, here for any network and order of nodes. Uses the multiplier form of
# node_efficiency.R. The efficiency of the first node in `priority` is maximized, then
# that of the second while the first keeps its score, and so on. Each score is the
# optimal value of one linear program, so the scores are unique for a given order.
.ndea_leader <- function(p, network, rts, orientation, priority, cl) {
  nms <- p$node_names; N <- p$N; n <- p$n
  if (anyDuplicated(priority) || !all(priority %in% nms)) {
    stop("`priority` must contain distinct node names: ", paste(nms, collapse = ", "), call. = FALSE)
  }
  ord <- match(c(priority, setdiff(nms, priority)), nms)
  mf <- .multiplier_form(p, rts, orientation)
  E <- matrix(NA_real_, n, N, dimnames = list(p$dmu, nms))
  status <- integer(n)
  # Variables: the weights, a second copy of the free intercepts with the opposite sign,
  # and the surplus of every constraint "A w >= 0". All are non-negative and, apart from
  # the normalization "denominator = 1", all constraints are homogeneous equations.
  # Keeping the score of a node then means dropping the variables with a positive
  # reduced cost (see .sbm_engine()). A constraint "score >= optimum - tolerance"
  # would be simpler, but the weights can grow until the tolerance matters.
  m <- nrow(mf$A)
  widen <- function(M) cbind(M, -M[, mf$free, drop = FALSE])
  eq <- cbind(widen(mf$A), -diag(m))
  for (o in seq_len(n)) {
    on <- seq_len(ncol(eq))
    for (k in ord) {
      num <- c(widen(mf$num[[k]][o, , drop = FALSE]), numeric(m))
      den <- c(widen(mf$den[[k]][o, , drop = FALSE]), numeric(m))
      M <- rbind(eq, den)[, on, drop = FALSE]
      r <- .solve_lp("max", num[on], M, rep("=", m + 1L), c(numeric(m), 1), duals = TRUE)
      if (r$status == 2) next # infeasible: the node gets no weight
      ok <- r$status == 0
      if (ok) {
        rc <- drop(crossprod(M, r$dual)) - num[on]
        used <- r$solution > 1e-9
        ok <- min(rc) > -1e-6 && max(abs(rc[used])) < 1e-6
      }
      if (!ok) {
        status[o] <- if (r$status != 0) r$status else 5L
        warning("ndea: the linear program of node ", nms[k], " for DMU ", p$dmu[o],
                " did not solve; this score and those of the nodes after it are NA.", call. = FALSE)
        break
      }
      # output orientation: no weight on the outputs of the node
      if (orientation == "output" && r$objval < 1e-9) next
      E[o, k] <- r$objval
      on <- on[rc <= 1e-8 | used]
    }
  }
  system <- if (rts == "crs" && .is_chain(p$nodes)) apply(E, 1, prod) else rep(NA_real_, n)
  eff <- data.frame(dmu = p$dmu, system = unname(system), E, stringsAsFactors = FALSE, check.names = FALSE)
  rownames(eff) <- NULL
  structure(list(efficiency = eff, status = status, call = cl,
                 settings = list(model = "leader_follower", rts = rts, orientation = orientation,
                                 priority = nms[ord], nodes = nms),
                 network = network),
            class = "ndea")
}

# Is the network a chain in which only the first node has final inputs, only the last
# one has final outputs, and each node passes everything on to the next? Only then is
# the product of the node efficiencies the ratio of outputs to inputs of the system.
.is_chain <- function(nodes) {
  N <- length(nodes)
  first <- which(lengths(lapply(nodes, `[[`, "z_in")) == 0)
  if (length(first) != 1L) return(FALSE)
  k <- first; seen <- k
  while (length(nodes[[k]]$z_out)) {
    nxt <- which(vapply(nodes, function(nd) setequal(nd$z_in, nodes[[k]]$z_out), logical(1)))
    if (length(nxt) != 1L || nxt %in% seen || length(nodes[[k]]$outputs) || length(nodes[[nxt]]$inputs)) {
      return(FALSE)
    }
    k <- nxt; seen <- c(seen, k)
  }
  length(seen) == N
}
