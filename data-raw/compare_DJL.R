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
#   dm.network.dea(type = "nc")  leader-follower model  <->  ndea(model = "leader_follower")
# Not comparable: the centralized dm.network.dea() with extra inputs or outputs in a stage maximizes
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

cat("\n6. Leader-follower model, 20 simulated data sets of 30 DMUs, and taiwan_insurance\n")
# Two lines of dm.network.dea() (DJL 3.9) matter under VRS. (a) Second stage leads, input
# orientation: the constraint that keeps the leader's score uses the intercept of stage
# 1 (id.w.s1) instead of stage 2. (b) DMUs whose follower score is undefined are taken
# out of `o`, and with it out of the reference set ("for (d in o)"). `fixed` is a copy
# with (a) and (b) corrected.
src <- paste(deparse(dm.network.dea, width.cutoff = 500L), collapse = "\n")
fix <- function(s, from, to, times) {
  hits <- lengths(regmatches(s, gregexpr(from, s, perl = TRUE)))
  if (hits != times) stop("DJL has changed: pattern found ", hits, " times: ", from)
  gsub(from, to, s, perl = TRUE)
}
src <- fix(src, "id\\.u\\.s2,\\s+id\\.w\\.s1\\)", "id.u.s2, id.w.s2)", 1)
src <- fix(src, "for \\(d in o\\)", "for (d in seq_len(n))", 6)
fixed <- eval(parse(text = src), asNamespace("DJL"))
lead <- function(f, d, v, rts, o, first) {
  u <- as.data.frame(lapply(d, function(a) a / mean(a)))
  r <- f(u[v$x], zdata = u[v$z], ydata.s2 = u[v$y], rts = rts, orientation = o, type = "nc",
         leader = c("1st", "2nd")[first])
  E <- cbind(r$eff.s1[, 1], r$eff.s2[, 1])
  E[abs(E) > 1e29] <- -99 # no solution found by DJL
  if (o == "o") E <- ifelse(E == -99, E, 1 / E)
  E
}
sets <- c(lapply(1:20, function(s) list(d = two_stage(30, s), v = list(x = x, z = z, y = y))),
          list(list(d = taiwan_insurance, v = list(x = c("operation", "insurance"), z = c("direct", "reinsurance"),
                                                   y = c("underwriting", "investment")))))
for (rts in c("crs", "vrs")) for (o in c("input", "output")) for (first in 1:2) {
  res <- do.call(rbind, lapply(seq_along(sets), function(i) {
    d <- sets[[i]]$d; v <- sets[[i]]$v
    g <- network(node("s1", inputs = v$x, z_out = v$z), node("s2", z_in = v$z, outputs = v$y))
    E <- as.matrix(ndea(d, g, model = "leader_follower", rts = rts, orientation = o,
                        priority = paste0("s", first))$efficiency[c("s1", "s2")])
    q <- lead(dm.network.dea, d, v, rts, substr(o, 1, 1), first); k <- lead(fixed, d, v, rts, substr(o, 1, 1), first)
    f <- 3 - first
    data.frame(set = i, dmu = seq_len(nrow(d)), leader = E[, first] - q[, first], ours = E[, f], DJL = q[, f], fixed = k[, f])
  }))
  failed <- res$fixed %in% -99
  res <- res[!failed & !res$DJL %in% -99, ]
  big <- function(a) max(c(0, abs(a)), na.rm = TRUE)
  cat(sprintf(paste("%s %-6s stage %d leads | leader: %.1e | follower, DJL: %.1e (%d above 1e-5) | corrected DJL: %.1e (%d)",
                    "| undefined: ours %d, DJL %d, both %d, of %d | unsolved by DJL: %d\n"), rts, o, first, big(res$leader),
              big(res$ours - res$DJL), sum(abs(res$ours - res$DJL) > 1e-5, na.rm = TRUE),
              big(res$ours - res$fixed), sum(abs(res$ours - res$fixed) > 1e-5, na.rm = TRUE),
              sum(is.na(res$ours)), sum(is.na(res$fixed)), sum(is.na(res$ours) & is.na(res$fixed)), nrow(res), sum(failed)))
}
