# Envelopment-form network models: "classical" (rigid synergy) and
# "fixed_intermediate". Each node t has its own intensity vector lambda^(t).
# Variables: [theta (input orientation) or phi (output orientation),
# lambda^(1), ..., lambda^(N)]. All data are pre-scaled (see .ndea_prep()).
#
# Per node t (input orientation):
#   X_t lambda_t <= theta x0_t ;  Y_t lambda_t >= y0_t ;  VRS: 1 lambda_t = 1
# Intermediates:
#   fixed_intermediate: Zin_t lambda_t <= zin0_t ; Zout_t lambda_t >= zout0_t
#   classical (rigid synergy, MaxDEA manual 9.26 generalised to networks): for
#     every intermediate c with producer p and consumer q,
#       Zc lambda_p - Zc lambda_q = 0   (link = "free")
#       Zc lambda_p - Zc lambda_q >= 0  (link = "disposable");
#     an intermediate that is only produced or only consumed inside the network
#     is held fixed as above.
.ndea_envelopment <- function(p, network, model, rts, orientation, link, cl) {
  nodes <- p$nodes; N <- p$N; n <- p$n; dmu <- p$dmu; sc <- p$sc
  nd_data <- p$nd_data; node_names <- p$node_names
  nv <- 1 + N * n
  col <- function(t) 1 + (t - 1) * n + seq_len(n)

  fin_x <- unique(unlist(lapply(nodes, function(nd) nd$inputs)))
  fin_y <- unique(unlist(lapply(nodes, function(nd) nd$outputs)))
  tg_x <- matrix(NA_real_, n, length(fin_x), dimnames = list(dmu, fin_x))
  tg_y <- matrix(NA_real_, n, length(fin_y), dimnames = list(dmu, fin_y))
  allz <- unique(unlist(lapply(nodes, function(nd) c(nd$z_out, nd$z_in)), use.names = FALSE))
  tg_z <- matrix(NA_real_, n, length(allz), dimnames = list(dmu, allz))
  lam <- lapply(seq_len(N), function(t) matrix(NA_real_, n, n, dimnames = list(dmu, dmu)))
  names(lam) <- node_names
  eff <- data.frame(dmu = dmu, system = NA_real_, stringsAsFactors = FALSE)
  status <- integer(n)

  # intermediate links for the classical model
  zin_of <- lapply(nd_data, function(d) colnames(d$Zin))
  zout_of <- lapply(nd_data, function(d) colnames(d$Zout))
  producer <- function(cname) which(vapply(zout_of, function(v) cname %in% v, logical(1)))
  consumers <- function(cname) which(vapply(zin_of, function(v) cname %in% v, logical(1)))
  linked <- character(0)
  if (model == "classical") {
    linked <- allz[vapply(allz, function(cn) length(producer(cn)) == 1L &&
                            length(consumers(cn)) >= 1L, logical(1))]
  }

  for (o in seq_len(n)) {
    A <- NULL; dir <- character(); rhs <- numeric()
    add <- function(M, dr, b) {
      A <<- rbind(A, M); dir <<- c(dir, rep(dr, nrow(M))); rhs <<- c(rhs, b)
    }
    for (t in seq_len(N)) {
      d <- nd_data[[t]]; cl_t <- col(t)
      blk <- function(Mat, first = 0) {
        r <- matrix(0, ncol(Mat), nv); r[, cl_t] <- t(Mat); r[, 1] <- first; r
      }
      if (ncol(d$X)) {
        if (orientation == "input") add(blk(d$X, -d$X[o, ]), "<=", rep(0, ncol(d$X)))
        else add(blk(d$X), "<=", d$X[o, ])
      }
      if (ncol(d$Y)) {
        if (orientation == "input") add(blk(d$Y), ">=", d$Y[o, ])
        else add(blk(d$Y, -d$Y[o, ]), ">=", rep(0, ncol(d$Y)))
      }
      keep_in <- setdiff(colnames(d$Zin), linked)
      keep_out <- setdiff(colnames(d$Zout), linked)
      if (length(keep_in))  add(blk(d$Zin[, keep_in, drop = FALSE]), "<=", d$Zin[o, keep_in])
      if (length(keep_out)) add(blk(d$Zout[, keep_out, drop = FALSE]), ">=", d$Zout[o, keep_out])
      if (rts == "vrs") {
        r <- matrix(0, 1, nv); r[, cl_t] <- 1
        add(r, "=", 1)
      }
    }
    for (cn in linked) {
      tp <- producer(cn)
      for (tq in consumers(cn)) {
        r <- numeric(nv)
        r[col(tp)] <- nd_data[[tp]]$Zout[, cn]
        r[col(tq)] <- r[col(tq)] - nd_data[[tq]]$Zin[, cn]
        add(matrix(r, nrow = 1), if (link == "disposable") ">=" else "=", 0)
      }
    }
    r <- .solve_lp(if (orientation == "input") "min" else "max",
                   c(1, rep(0, nv - 1)), A, dir, rhs)
    status[o] <- r$status
    if (r$status != 0) {
      warning(sprintf("ndea: the linear program for DMU %s did not solve (lpSolve status %d).",
                      dmu[o], r$status), call. = FALSE)
      next
    }
    f <- r$objval
    eff$system[o] <- if (orientation == "input") f else 1 / f
    for (t in seq_len(N)) lam[[t]][o, ] <- r$solution[col(t)]
    for (v in fin_x) {
      tt <- which(vapply(nodes, function(nd) v %in% nd$inputs, logical(1)))
      tg_x[o, v] <- (if (orientation == "input") f else 1) * nd_data[[tt]]$X[o, v] * sc[[v]]
    }
    for (v in fin_y) {
      tt <- which(vapply(nodes, function(nd) v %in% nd$outputs, logical(1)))
      tg_y[o, v] <- (if (orientation == "input") 1 else f) * nd_data[[tt]]$Y[o, v] * sc[[v]]
    }
    # linked intermediates: what the producing node makes, which is enough for every
    # consumer; the others are held at their observed values
    for (v in allz) {
      tp <- producer(v)[1]
      z <- if (is.na(tp)) nd_data[[consumers(v)[1]]]$Zin[, v] else nd_data[[tp]]$Zout[, v]
      tg_z[o, v] <- (if (v %in% linked) sum(lam[[tp]][o, ] * z) else z[o]) * sc[[v]]
    }
  }
  out <- list(efficiency = eff, lambda = lam, targets = list(x = tg_x, y = tg_y, z = tg_z),
              status = status, call = cl,
              settings = list(model = model, rts = rts, orientation = orientation,
                              link = if (model == "classical") link,
                              nodes = node_names),
              network = network)
  class(out) <- "ndea"
  out
}
