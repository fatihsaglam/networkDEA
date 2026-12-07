#' Reference Sets
#'
#' Lists the reference DMUs (peers) of every DMU and node, with their intensities.
#' A peer is a DMU whose node is part of the best practice with which the node of the
#' evaluated DMU is compared.
#'
#' Reference sets come from one optimal solution and need not be unique. Under VRS the
#' intensities of a node sum to one.
#'
#' For `"additive"` the intensities are those of the dual (envelopment) program. They name
#' the peers but do not give a projection: with the evaluated DMU's intermediates
#' \eqn{z_0} and an input-oriented score \eqn{\theta} (`min_share = 0`), the amounts that the producing and
#' the using node reach differ by \eqn{(1 - \theta) z_0} or more. Targets are
#' therefore available for `"classical"`, `"fixed_intermediate"` and `"sbm"` only.
#'
#' @param object Result of [ndea()] with model `"classical"`, `"additive"`, `"sbm"` or
#'   `"fixed_intermediate"`, or of [ndea_dynamic()].
#' @param tol Intensities up to `tol` count as zero.
#'
#' @return A data frame with one row per DMU, node and peer, and the columns `dmu`,
#'   `period` (for [ndea_dynamic()]), `node`, `peer` and `lambda`. The peers of a node are
#'   sorted by decreasing intensity. DMUs whose program was not solved have no rows.
#'
#' @seealso [ndea()], [ndea_dynamic()]
#' @examples
#' net <- network(
#'   node("premium", inputs = c("operation", "insurance"),
#'        z_out = c("direct", "reinsurance")),
#'   node("profit", z_in = c("direct", "reinsurance"),
#'        outputs = c("underwriting", "investment"))
#' )
#' r <- ndea(taiwan_insurance, net)
#' peers <- reference_sets(r)
#' head(peers)
#' # how often each company is a peer, per node
#' table(peers$peer, peers$node)
#' @export
reference_sets <- function(object, tol = 1e-6) {
  dynamic <- inherits(object, "ndea_dynamic")
  if (!dynamic && !inherits(object, "ndea")) {
    stop("`object` must be a result of `ndea()` or `ndea_dynamic()`.", call. = FALSE)
  }
  if (is.null(object$lambda)) {
    stop("Model \"", object$settings$model, "\" has no reference sets.", call. = FALSE)
  }
  long <- function(lam) {
    do.call(rbind, lapply(seq_along(lam), function(k) {
      at <- which(lam[[k]] > tol, arr.ind = TRUE)
      data.frame(o = at[, 1], k = rep(k, nrow(at)), node = rep(names(lam)[k], nrow(at)),
                 peer = colnames(lam[[k]])[at[, 2]], lambda = lam[[k]][at],
                 stringsAsFactors = FALSE)
    }))
  }
  if (dynamic) {
    periods <- names(object$lambda)
    res <- do.call(rbind, lapply(seq_along(periods), function(t) {
      r <- long(object$lambda[[t]])
      cbind(r, t = rep(t, nrow(r)))
    }))
    res$period <- periods[res$t]
  } else {
    res <- long(object$lambda)
    res$t <- rep(1L, nrow(res))
  }
  res$dmu <- object$efficiency$dmu[res$o]
  res <- res[order(res$o, res$t, res$k, -res$lambda),
             c("dmu", if (dynamic) "period", "node", "peer", "lambda")]
  rownames(res) <- NULL
  res
}
