# Comparison of undesirable outputs with the CRAN package deaR (Coll-Serrano, Bolos and
# Benitez). Not part of the package. Run from the package root:
#   Rscript data-raw/compare_deaR.R
#
# deaR has no network models. Its slacks-based measure with undesirable outputs,
# model_sbmeff(ud_outputs = ), is compared with ndea_dynamic() for one node and one
# period, and with ndea(model = "sbm") for two nodes without links.
pkgload::load_all(".", quiet = TRUE)
suppressPackageStartupMessages(library(deaR))
cat("deaR", as.character(packageVersion("deaR")), "\n")

dear <- function(d, x, y, b, rts, o) {
  dat <- make_deadata(data.frame(id = paste0("u", seq_len(nrow(d))), d[c(x, y, b)]), dmus = 1,
                      inputs = 1 + seq_along(x), outputs = 1 + length(x) + seq_along(c(y, b)),
                      ud_outputs = length(y) + seq_along(b))
  model_sbmeff(dat, rts = rts, orientation = c(input = "io", output = "oo", none = "no")[[o]])
}
score <- function(...) unname(efficiencies(dear(...)))
ours <- function(d, x, y, b, rts, o) {
  ndea_dynamic(cbind(d, id = seq_len(nrow(d)), t = 1), node("all", inputs = x, outputs = y, bad_outputs = b),
               "id", "t", rts = rts, orientation = o)
}

cat("\n1. Example of Tone (2003), data set Tone2003 of deaR, VRS, non-oriented\n")
d <- as.data.frame(Tone2003); v <- names(d)[-1]
a <- ours(d, v[1], v[2], v[3], "vrs", "none"); r <- dear(d, v[1], v[2], v[3], "vrs", "none")
tg <- targets(r)
print(cbind(d, deaR = round(unname(efficiencies(r)), 6), networkDEA = round(a$efficiency$system, 6)), row.names = FALSE)
cat("largest difference: scores", format(max(abs(a$efficiency$system - efficiencies(r))), digits = 2),
    " targets", format(max(abs(as.matrix(a$targets[v]) - cbind(tg$target_input, tg$target_output))), digits = 2), "\n")

sim <- function(n, seed) {
  set.seed(seed); u <- function(a, b) runif(n, a, b)
  d <- data.frame(x1 = u(10, 50), x2 = u(5, 20))
  d$y1 <- (d$x1 + d$x2) * u(.4, 1); d$y2 <- d$x2 * u(.3, 1)
  d$b1 <- d$x1 * u(.1, .5); d$b2 <- d$x2 * u(.1, .6)
  d
}
report <- function(rts, o, gap) {
  cat(sprintf("%s %-6s  largest difference %.1e; NA: %d of %d\n", rts, o, max(abs(gap), na.rm = TRUE),
              sum(is.na(gap)), length(gap)))
}
x <- c("x1", "x2"); y <- c("y1", "y2"); b <- c("b1", "b2")

cat("\n2. One node, 2 inputs, 2 good and 2 bad outputs, 20 data sets of 30 DMUs\n")
for (rts in c("crs", "vrs")) for (o in c("input", "output", "none")) {
  report(rts, o, unlist(lapply(1:20, function(s) {
    d <- sim(30, s)
    ours(d, x, y, b, rts, o)$efficiency$system - score(d, x, y, b, rts, o)
  })))
}

cat("\n3. Two nodes without links: weighted means of separate deaR scores\n")
net <- network(node("a", inputs = "x1", outputs = "y1", bad_outputs = "b1"),
               node("b", inputs = "x2", outputs = "y2", bad_outputs = "b2"))
w <- c(0.3, 0.7)
for (rts in c("crs", "vrs")) for (o in c("input", "output")) {
  report(rts, o, unlist(lapply(1:20, function(s) {
    d <- sim(30, s)
    E <- sapply(1:2, function(k) score(d, x[k], y[k], b[k], rts, o))
    sep <- if (o == "input") E %*% w else 1 / ((1 / E) %*% w)
    ndea(d, net, model = "sbm", rts = rts, orientation = o, omega = w)$efficiency$system - sep[, 1]
  })))
}
