#' Plot a Network and Its Efficiency Scores
#'
#' Draws the nodes of a network as boxes, from left to right in the direction of the
#' flow, with final inputs above and final outputs below each node and the names of
#' the intermediates on the links. For results, the boxes show the node efficiencies
#' and are shaded accordingly (darker is more efficient).
#'
#' Shared inputs, undesirable outputs and carry-overs are marked in brackets. Links
#' that lead back to an earlier node run below the diagram. The text is made smaller
#' if the diagram does not fit on the device.
#'
#' @param x A network created with [network()], or a result of [ndea()],
#'   [node_efficiency()] or [ndea_dynamic()]. `"classical"` and `"additive"` results
#'   of [ndea()] have no node scores; use [node_efficiency()] to get them.
#' @param scores Optional named numeric vector with one value between 0 and 1 for some
#'   or all of the nodes.
#' @param dmu Name of the DMU whose scores are shown. Default: the mean scores of all
#'   DMUs.
#' @param period Name of the period whose scores are shown. Default: the scores over
#'   all periods.
#' @param digits Number of decimals of the scores.
#' @param col Fill color of the boxes without scores.
#' @param palette Two colors, for scores 0 and 1. Scores in between are interpolated.
#' @param cex Text size, relative to `par("cex")`. The largest size used.
#' @param main Title.
#' @param ... For the methods of results: further arguments of the network method,
#'   such as `digits` or `cex`. Not used by the network method.
#'
#' @return Invisibly, a data frame with the node names, their scores and the positions
#'   of the boxes (centers, in inches from the lower left corner of the plot region).
#' @seealso [network()], [ndea()], [node_efficiency()], [ndea_dynamic()]
#' @examples
#' net <- network(
#'   node("generation", inputs = "labor1", z_out = "link12"),
#'   node("transmission", inputs = "labor2", z_in = "link12",
#'        outputs = "large", z_out = "link23"),
#'   node("distribution", inputs = "labor3", z_in = "link23", outputs = "small")
#' )
#' plot(net)
#'
#' r <- ndea(power_companies, net, model = "sbm", rts = "vrs")
#' plot(r)
#' plot(r, dmu = "B")
#' @export
plot.ndea_network <- function(x, scores = NULL, digits = 3, col = "grey95",
                              palette = c("white", "#6BAED6"), cex = 1, main = NULL, ...) {
  nms <- names(x$nodes)
  if (!is.null(scores) &&
      (!is.numeric(scores) || is.null(names(scores)) || !all(names(scores) %in% nms) ||
       anyDuplicated(names(scores)) || any(scores < -1e-6 | scores > 1 + 1e-6, na.rm = TRUE))) {
    stop("`scores` must be a numeric vector with values between 0 and 1, named by nodes.", call. = FALSE)
  }
  g <- .graph(x)
  val <- rep(NA_real_, length(nms))
  if (!is.null(scores)) val[match(names(scores), nms)] <- scores
  text2 <- if (is.null(scores)) nms else {
    paste0(nms, "\n", ifelse(is.na(val), "NA", formatC(val, digits = digits, format = "f")))
  }
  fill <- rep(col, length(nms))
  ok <- !is.na(val)
  fill[ok] <- grDevices::rgb(grDevices::colorRamp(palette)(pmin(pmax(val[ok], 0), 1)), maxColorValue = 255)

  op <- graphics::par(mar = c(0.5, 0.5, if (is.null(main)) 0.5 else 2.5, 0.5))
  on.exit(graphics::par(op))
  graphics::plot.new()
  # All sizes are in inches. They are computed for `cex` and reduced together if
  # the diagram is larger than the plot region.
  pin <- graphics::par("pin")
  L <- .layout_net(g, text2, cex)
  for (i in 1:4) { # text does not always scale exactly with cex
    f <- min(pin / L$size)
    if (f >= 1) break
    cex <- cex * min(f, 0.99)
    L <- .layout_net(g, text2, cex)
  }
  graphics::plot.window(c(0, pin[1]), c(0, pin[2]), xaxs = "i", yaxs = "i")
  dx <- (pin[1] - L$size[1]) / 2; dy <- (pin[2] - L$size[2]) / 2
  X <- L$x + dx; Y <- L$y + dy; N <- length(nms)
  arr <- function(x0, y0, x1, y1) {
    graphics::arrows(x0, y0, x1, y1, length = 0.08 * min(1, cex), angle = 22)
  }
  label <- function(x, y, s) {
    graphics::rect(x - L$sw(s) / 2 - 0.02, y - L$sh(s) / 2 - 0.02, x + L$sw(s) / 2 + 0.02,
                   y + L$sh(s) / 2 + 0.02, col = if (graphics::par("bg") == "transparent") "white" else graphics::par("bg"), border = NA)
    graphics::text(x, y, s, cex = cex * 0.85, font = 3)
  }

  tags <- list()
  for (i in seq_along(g$edges)) {
    e <- g$edges[[i]]
    if (e$back) {
      low <- L$lane[i] + dy
      xo <- X[e$from] + L$w[e$from] / 2; xi <- X[e$to] - L$w[e$to] / 2
      px <- c(xo, xo + L$stub, xo + L$stub, xi - L$stub, xi - L$stub, xi)
      py <- c(Y[e$from], Y[e$from], low, low, Y[e$to], Y[e$to])
      tags[[i]] <- list((xo + xi) / 2, low, e$label)
    } else {
      px <- X[e$from] + L$w[e$from] / 2; py <- Y[e$from]
      for (v in e$via) {
        px <- c(px, X[v] - L$w[v] / 2, X[v] + L$w[v] / 2); py <- c(py, Y[v], Y[v])
      }
      px <- c(px, X[e$to] - L$w[e$to] / 2); py <- c(py, Y[e$to])
      # nearer to the source if the link crosses another one
      crosses <- any(vapply(g$edges, function(q) {
        !q$back && !length(q$via) && g$layer[q$from] == g$layer[e$from] &&
          (Y[q$from] - Y[e$from]) * (Y[q$to] - Y[e$to]) < 0
      }, logical(1)))
      a <- if (crosses) 0.25 else 0.47
      tags[[i]] <- if (length(e$via)) list(X[e$via[1]], Y[e$via[1]], e$label) else {
        list(px[1] + a * diff(px), py[1] + a * diff(py), e$label)
      }
    }
    k <- length(px)
    if (k > 2) graphics::lines(px[-k], py[-k])
    arr(px[k - 1], py[k - 1], px[k], py[k])
  }
  for (s in tags) label(s[[1]], s[[2]], s[[3]])
  for (k in seq_len(N)) {
    top <- Y[k] + L$h / 2; bottom <- Y[k] - L$h / 2
    if (nzchar(g$above[k])) {
      arr(X[k], top + L$arrow, X[k], top)
      graphics::text(X[k], top + L$arrow + L$pad / 2 + L$sh(g$above[k]) / 2, g$above[k], cex = cex * 0.85)
    }
    if (nzchar(g$below[k])) {
      arr(X[k], bottom, X[k], bottom - L$arrow)
      graphics::text(X[k], bottom - L$arrow - L$pad / 2 - L$sh(g$below[k]) / 2, g$below[k], cex = cex * 0.85)
    }
    graphics::rect(X[k] - L$w[k] / 2, bottom, X[k] + L$w[k] / 2, top, col = fill[k])
    graphics::text(X[k], Y[k], text2[k], cex = cex)
  }
  if (!is.null(main)) graphics::title(main = main)
  invisible(data.frame(node = nms, score = val, x = X[seq_len(N)], y = Y[seq_len(N)],
                       stringsAsFactors = FALSE))
}

#' @rdname plot.ndea_network
#' @export
plot.ndea <- function(x, dmu = NULL, main = NULL, ...) {
  .plot_scores(x$network, x$efficiency, x$settings$nodes, dmu, main, ...)
}

#' @rdname plot.ndea_network
#' @export
plot.node_efficiency <- function(x, dmu = NULL, main = NULL, ...) {
  .plot_scores(x$network, x$efficiency, colnames(x$lower), dmu, main, ...)
}

#' @rdname plot.ndea_network
#' @export
plot.ndea_dynamic <- function(x, dmu = NULL, period = NULL, main = NULL, ...) {
  e <- x$efficiency
  if (is.null(period)) {
    sys <- e$system; E <- x$nodes
  } else {
    period <- as.character(period)
    if (length(period) != 1L || !period %in% names(x$settings$period_weights)) {
      stop("`period` must be one of: ", paste(names(x$settings$period_weights), collapse = ", "),
           call. = FALSE)
    }
    sys <- e[[period]]
    E <- matrix(x$period_nodes[, , period], nrow(e))
  }
  nms <- names(x$network$nodes)
  colnames(E) <- nms
  .plot_scores(x$network, data.frame(dmu = e$dmu, system = sys, E, check.names = FALSE, row.names = NULL),
               nms, dmu, main, period = period, ...)
}

.plot_scores <- function(network, eff, nodes, dmu, main, ..., period = NULL) {
  if (is.null(dmu)) {
    row <- rep(TRUE, nrow(eff)); who <- "Mean"
  } else {
    row <- eff$dmu == as.character(dmu)[1]
    if (length(dmu) != 1L || !any(row)) stop("`dmu` must be the name of one DMU.", call. = FALSE)
    who <- as.character(dmu)
  }
  avg <- function(v) if (all(is.na(v[row]))) NA_real_ else mean(v[row], na.rm = TRUE)
  if (is.null(main)) {
    sys <- avg(eff$system)
    main <- paste0(who, if (!is.null(period)) paste0(", ", period),
                   if (!is.na(sys)) paste0(": system efficiency ", formatC(sys, digits = 3, format = "f")))
  }
  has <- all(nodes %in% names(eff))
  plot.ndea_network(network, scores = if (has) vapply(eff[nodes], avg, numeric(1)), main = main, ...)
}

# Structure of the diagram: one edge per pair of linked nodes, the layer (column) of
# every node, and the labels above and below the boxes. An edge that skips layers
# passes through placeholders ("via"), which take up room like nodes.
.graph <- function(network) {
  nodes <- network$nodes; N <- length(nodes)
  zin <- lapply(nodes, `[[`, "z_in"); zout <- lapply(nodes, `[[`, "z_out")
  edges <- list()
  for (a in seq_len(N)) for (b in seq_len(N)) {
    v <- intersect(zout[[a]], zin[[b]])
    if (length(v)) {
      edges[[length(edges) + 1L]] <- list(from = a, to = b, label = paste(v, collapse = "\n"),
                                          back = FALSE, via = integer(0))
    }
  }
  # depth-first search: edges that close a cycle are drawn as feedback
  state <- integer(N)
  visit <- function(k) {
    state[k] <<- 1L
    for (i in seq_along(edges)) if (edges[[i]]$from == k) {
      to <- edges[[i]]$to
      if (state[to] == 1L) edges[[i]]$back <<- TRUE else if (state[to] == 0L) visit(to)
    }
    state[k] <<- 2L
  }
  for (k in seq_len(N)) if (state[k] == 0L) visit(k)
  layer <- rep(1L, N)
  for (pass in seq_len(N)) for (e in edges) {
    if (!e$back) layer[e$to] <- max(layer[e$to], layer[e$from] + 1L)
  }
  for (i in seq_along(edges)) {
    e <- edges[[i]]
    skip <- if (e$back) 0L else layer[e$to] - layer[e$from] - 1L
    if (skip > 0L) {
      edges[[i]]$via <- length(layer) + seq_len(skip)
      layer <- c(layer, layer[e$from] + seq_len(skip))
    }
  }
  # order within the layers: mean position of the neighbours, a few sweeps
  nb <- rep(list(integer(0)), length(layer))
  for (e in edges) if (!e$back) {
    p <- c(e$from, e$via, e$to)
    for (j in seq_len(length(p) - 1L)) {
      nb[[p[j]]] <- c(nb[[p[j]]], p[j + 1L]); nb[[p[j + 1L]]] <- c(nb[[p[j + 1L]]], p[j])
    }
  }
  pos <- stats::ave(seq_along(layer), layer, FUN = function(v) seq_along(v) - (length(v) + 1) / 2)
  for (sweep in 1:4) for (l in if (sweep %% 2) seq_len(max(layer)) else rev(seq_len(max(layer)))) {
    k <- which(layer == l)
    side <- if (sweep %% 2) l - 1L else l + 1L
    m <- vapply(k, function(i) {
      q <- nb[[i]][layer[nb[[i]]] == side]
      if (length(q)) mean(pos[q]) else pos[i]
    }, numeric(1))
    pos[k[order(m, pos[k])]] <- seq_along(k) - (length(k) + 1) / 2
  }
  tag <- function(v, s) if (length(v)) paste0(v, " (", s, ")")
  lines <- function(...) paste(c(...), collapse = "\n")
  sh <- names(network$shared)
  list(N = N, edges = edges, layer = layer, pos = pos,
       above = vapply(nodes, function(nd) {
         lines(setdiff(nd$inputs, sh), tag(intersect(nd$inputs, sh), "shared"),
               tag(setdiff(nd$z_in, unlist(zout)), "intermediate"))
       }, "", USE.NAMES = FALSE),
       below = vapply(nodes, function(nd) {
         lines(nd$outputs, tag(nd$bad_outputs, "undesirable"),
               tag(setdiff(nd$z_out, unlist(zin)), "intermediate"),
               if (length(nd$carry)) paste0(names(nd$carry), " (carry-over, ", nd$carry, ")"))
       }, "", USE.NAMES = FALSE))
}

# Sizes and positions in inches for text size `cex`; needs an open plot.
.layout_net <- function(g, text, cex) {
  sw <- function(s) ifelse(nzchar(s), graphics::strwidth(s, "inches", cex = cex * 0.85, font = 3), 0)
  sh <- function(s) ifelse(nzchar(s), graphics::strheight(s, "inches", cex = cex * 0.85), 0)
  em <- graphics::strheight("M", "inches", cex = cex)
  pad <- 0.9 * em; arrow <- 2.4 * em; stub <- 1.2 * em
  V <- length(g$layer); real <- seq_len(g$N)
  w <- rep(0, V)
  w[real] <- graphics::strwidth(text, "inches", cex = cex) + 2 * pad
  h <- max(graphics::strheight(text, "inches", cex = cex)) + 2 * pad
  full <- w # width including the labels above and below
  full[real] <- pmax(w[real], sw(g$above), sw(g$below))
  up <- dn <- rep(h / 2, V) # room needed above and below the center
  part <- function(s) ifelse(nzchar(s), arrow + pad + sh(s), 0)
  up[real] <- h / 2 + part(g$above); dn[real] <- h / 2 + part(g$below)
  for (e in g$edges) for (v in e$via) {
    up[v] <- dn[v] <- sh(e$label) / 2 + pad / 2
    w[v] <- full[v] <- sw(e$label) + pad
  }
  nl <- max(g$layer)
  colw <- vapply(seq_len(nl), function(l) max(full[g$layer == l]), numeric(1))
  # gap after each layer: room for the labels of the links that cross it
  gap <- rep(0, nl); left <- right <- 0
  for (e in g$edges) {
    if (!e$back && !length(e$via)) {
      gap[g$layer[e$from]] <- max(gap[g$layer[e$from]], sw(e$label) + 6 * pad)
    }
    if (e$back) {
      if (g$layer[e$from] == nl) right <- 2 * stub
      if (g$layer[e$to] == 1L) left <- 2 * stub
    }
  }
  if (nl > 1) gap[-nl] <- pmax(gap[-nl], 4 * stub)
  start <- left + c(0, cumsum(colw + gap))[seq_len(nl)]
  x <- start[g$layer] + colw[g$layer] / 2
  y <- numeric(V)
  for (l in seq_len(nl)) {
    k <- which(g$layer == l); k <- k[order(g$pos[k])] # top to bottom
    if (length(k) > 1) y[k] <- -c(0, cumsum(dn[k[-length(k)]] + up[k[-1]] + 1.5 * pad))
    y[k] <- y[k] - (max(y[k]) + min(y[k])) / 2
  }
  low <- min(y - dn)
  lane <- rep(NA_real_, length(g$edges))
  for (i in seq_along(g$edges)) if (g$edges[[i]]$back) {
    s <- sh(g$edges[[i]]$label)
    lane[i] <- low - pad - s / 2
    low <- lane[i] - s / 2
  }
  low <- low - pad / 2
  list(x = x, y = y - low, w = w, h = h, lane = lane - low, pad = pad, arrow = arrow, stub = stub,
       size = c(sum(colw) + sum(gap[-nl]) + left + right, max(y + up) - low + pad / 2), sw = sw, sh = sh)
}
