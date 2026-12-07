# Comparison of networkDEA with the CRAN package DJL (Lim). Not part of the package.
# Run from the package root with DJL and pkgload installed:
#   Rscript data-raw/compare_DJL.R
#
# What the two packages have in common:
#   dm.network.dea(type = "co")  two-stage centralized model without extra inputs or
#                                outputs  <->  ndea(model = "classical", link = "disposable")
#   dm.sbm()                     slacks-based measure of a single process  <->
#                                ndea_dynamic() with one node and one period, and
#                                ndea(model = "sbm") for nodes without links
# Not comparable: dm.network.dea() with extra inputs or outputs in a stage maximizes
# the product of the stage scores by a grid search; dm.dynamic.bc() is a model with
# budget constraints.
pkgload::load_all(".", quiet = TRUE)
suppressPackageStartupMessages(library(DJL))
cat("DJL", as.character(packageVersion("DJL")), "\n")

two_stage <- function(n, seed) {
  set.seed(seed)
  d <- data.frame(x1 = runif(n, 10, 50), x2 = runif(n, 5, 20))
  d$z1 <- (0.6 * d$x1 + d$x2) * runif(n, 0.5, 1); d$z2 <- sqrt(d$x1 * d$x2) * runif(n, 0.4, 1)
  d$y1 <- (d$z1 + d$z2)^0.9 * runif(n, 0.4, 1); d$y2 <- d$z2 * runif(n, 0.3, 1)
  d
}
net <- network(node("s1", inputs = c("x1", "x2"), z_out = c("z1", "z2")),
               node("s2", z_in = c("z1", "z2"), outputs = c("y1", "y2")))
x <- c("x1", "x2"); z <- c("z1", "z2"); y <- c("y1", "y2")

# DJL returns stage scores and weights; the system score follows from the weights.
djl_system <- function(d, rts, o) {
  # unit-mean data, as in networkDEA, so that scaling does not decide the outcome
  d <- as.data.frame(lapply(d, function(v) v / mean(v)))
  r <- dm.network.dea(d[x], zdata = d[z], ydata.s2 = d[y], rts = rts, orientation = o, type = "co")
  vx <- rowSums(r$v.s1 * d[x]); uy <- rowSums(r$u.s2 * d[y]); w <- r$w.s1[, 1] + r$w.s2[, 1]
  list(system = if (o == "i") (uy - w) / vx else uy / (vx + w), s1 = r$eff.s1[, 1], s2 = r$eff.s2[, 1])
}

cat("\n1. Centralized two-stage model, 20 simulated data sets of 30 DMUs\n")
for (rts in c("crs", "vrs")) for (o in c("input", "output")) {
  gap <- unlist(lapply(1:20, function(s) {
    d <- two_stage(30, s)
    ndea(d, net, rts = rts, orientation = o)$efficiency$system - djl_system(d, rts, substr(o, 1, 1))$system
  }))
  cat(sprintf("%s %-6s  largest difference %.1e; above 1e-6: %d of %d; NA: %d\n", rts, o,
              max(abs(gap), na.rm = TRUE), sum(abs(gap) > 1e-6, na.rm = TRUE), length(gap), sum(is.na(gap))))
}

cat("\n2. Stage 1 scores of DJL (CRS, input) against the bounds of node_efficiency()\n")
bounds <- function(name, d, xs, zs, ys) {
  g <- network(node("s1", inputs = xs, z_out = zs), node("s2", z_in = zs, outputs = ys))
  e <- node_efficiency(ndea(d, g))
  u <- as.data.frame(lapply(d, function(v) v / mean(v)))
  s1 <- dm.network.dea(u[xs], zdata = u[zs], ydata.s2 = u[ys], type = "co")$eff.s1[, 1]
  lo <- e$lower[, 1]; up <- e$upper[, 1]
  cat(sprintf("%-16s within the bounds: %d of %d; not unique: %d; widest interval %.3f\n", name,
              sum(s1 >= lo - 1e-4 & s1 <= up + 1e-4), nrow(d), sum(!e$unique[, 1]), max(up - lo)))
  k <- which(!e$unique[, 1])
  if (length(k)) print(round(data.frame(lower = lo, upper = up, DJL = s1)[k, ], 3))
}
bounds("taiwan_insurance", taiwan_insurance, c("operation", "insurance"), c("direct", "reinsurance"),
       c("underwriting", "investment"))
bounds("us_banks", us_banks, c("assets", "it", "employees"), "deposits", c("profit", "recovered"))
for (s in 1:5) { # few DMUs, many variables, coarse data
  set.seed(s)
  v <- c("x1", "x2", "z1", "z2", "z3", "y1", "y2", "y3")
  d <- as.data.frame(matrix(sample(1:6, 12 * 8, TRUE), 12, dimnames = list(NULL, v)))
  bounds(paste("integers, seed", s), d, v[1:2], v[3:5], v[6:8])
}

cat("\n3. Slacks-based measure, one node and one period, 20 data sets of 30 DMUs\n")
for (rts in c("crs", "vrs")) for (o in c("input", "output", "none")) {
  gap <- unlist(lapply(1:20, function(s) {
    d <- two_stage(30, s); p <- cbind(d, id = 1:30, t = 1)
    a <- ndea_dynamic(p, node("all", inputs = x, outputs = y), "id", "t", rts = rts, orientation = o)
    a$efficiency$system - dm.sbm(d[x], d[y], rts = rts, orientation = substr(o, 1, 1))$eff[, 1]
  }))
  cat(sprintf("%s %-6s  largest difference %.1e; above 1e-6: %d of %d; NA: %d\n", rts, o,
              max(abs(gap), na.rm = TRUE), sum(abs(gap) > 1e-6, na.rm = TRUE), length(gap), sum(is.na(gap))))
}

cat("\n4. Network SBM with two unlinked nodes: weighted mean of separate dm.sbm() scores\n")
par2 <- network(node("a", inputs = "x1", outputs = "y1"), node("b", inputs = "x2", outputs = "y2"))
w <- c(0.3, 0.7)
for (rts in c("crs", "vrs")) for (o in c("input", "output")) {
  gap <- unlist(lapply(1:20, function(s) {
    d <- two_stage(30, s)
    E <- sapply(1:2, function(k) dm.sbm(d[x[k]], d[y[k]], rts = rts, orientation = substr(o, 1, 1))$eff[, 1])
    sep <- if (o == "input") E %*% w else 1 / ((1 / E) %*% w)
    ndea(d, par2, model = "sbm", rts = rts, orientation = o, omega = w)$efficiency$system - sep[, 1]
  }))
  cat(sprintf("%s %-6s  largest difference %.1e\n", rts, o, max(abs(gap))))
}

cat("\n5. Seconds (median of 3 runs), CRS; two-stage input-oriented, SBM non-oriented\n")
sec <- function(expr) {
  f <- substitute(expr); e <- parent.frame()
  stats::median(vapply(1:3, function(i) system.time(eval(f, e))[["elapsed"]], numeric(1)))
}
for (n in c(50, 100, 200, 400)) {
  d <- two_stage(n, 1); p <- cbind(d, id = seq_len(n), t = 1)
  cat(sprintf("n = %3d  two-stage: networkDEA %6.2f, DJL %6.2f | SBM: networkDEA %6.2f, DJL %6.2f\n", n,
              sec(ndea(d, net)), sec(dm.network.dea(d[x], zdata = d[z], ydata.s2 = d[y], type = "co")),
              sec(ndea_dynamic(p, node("all", inputs = x, outputs = y), "id", "t", orientation = "none")),
              sec(dm.sbm(d[x], d[y]))))
}
