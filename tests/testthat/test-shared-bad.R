bank_net <- function() {
  x <- c("assets", "it", "employees")
  network(node("deposit", inputs = x, z_out = "deposits"),
          node("loan", inputs = x, z_in = "deposits", outputs = c("profit", "recovered")),
          shared = list(assets = list(deposit = c(0.4, 0.6)), it = list(deposit = c(0.25, 0.75)),
                        employees = list(deposit = c(0.55, 0.75))))
}

test_that("shared inputs reproduce Chen, Du, Sherman and Zhu (2010), Tables 2 to 5", {
  pub <- list(
    vrs = list(
      system = c(.817416, .884392, .745634, 1, .998006, .810887, 1, .758876, 1, .641277, .638457,
                 .891486, .950591, .680918, .804134, 1, 1, 1, .822764, 1, 1, 1, 1, 1, .767069, .872988, 1),
      deposit = c(.902544, .894746, .697699, 1, 1, 1, 1, .769498, 1, .700543, .696925, .970490, 1,
                  .850776, .869254, 1, 1, 1, 1, 1, 1, 1, 1, 1, .890467, 1, 1),
      loan = c(.980472, 1, 1, 1, 1, .864725, 1, 1, 1, .928921, .925161, 1, .921401, .738354,
               .916907, 1, 1, 1, .834647, 1, 1, 1, 1, 1, 1, .782699, 1)),
    crs = list(
      system = c(.809051, .855189, .730706, .904087, .857950, .750373, 1, .749277, .611823, .635599,
                 .633172, .773044, .927622, .629430, .696454, .721130, .897636, 1, .815065, 1, 1,
                 .949163, .958367, .922196, .734708, .866254, 1),
      deposit = c(.877548, .893773, .711527, .713145, .641374, .984808, 1, .736279, .723234, .680372,
                  .677297, .622073, 1, .773005, .859753, .884557, 1, 1, 1, 1, 1, .899387, .869308, 1,
                  .910991, 1, 1),
      loan = c(.981248, 1, .969374, 1, 1, .795236, 1, 1, .716969, .936330, .933029, 1, .911212,
               .710535, .778255, .808384, 1, 1, .823204, 1, 1, 1, 1, 1, .899980, .772493, 1)))
  for (rts in names(pub)) {
    r <- ndea(us_banks, bank_net(), model = "additive", rts = rts)
    expect_lt(max(abs(r$efficiency$system - pub[[rts]]$system)), 1e-6)
    for (k in c("deposit", "loan")) { # score of the node that takes priority
      d <- abs(node_efficiency(r, priority = k)$efficiency[[k]] - pub[[rts]][[k]])
      # Bank 16, CRS, loan: printed .808384, here .807986. The dual program confirms
      # the lower value; the printed one needs a system score about 4e-6 below the optimum.
      if (rts == "crs" && k == "loan") {
        expect_lt(d[16], 4.1e-4)
        d <- d[-16]
      }
      expect_lt(max(d), 1e-4)
    }
  }
})

test_that("proportions respect their bounds and scores are consistent", {
  for (o in c("input", "output")) for (rts in c("crs", "vrs")) {
    r <- ndea(us_banks, bank_net(), model = "additive", rts = rts, orientation = o)
    e <- node_efficiency(r)
    for (v in names(e$input_shares)) {
      S <- e$input_shares[[v]]; S <- S[!is.na(S[, 1]), , drop = FALSE]
      B <- bank_net()$shared[[v]]
      expect_gt(nrow(S), 0)
      expect_equal(unname(rowSums(S)), rep(1, nrow(S)), tolerance = 1e-8)
      expect_true(all(S[, 1] >= B[1, 1] - 1e-6 & S[, 1] <= B[1, 2] + 1e-6))
    }
    E <- as.matrix(e$efficiency[c("deposit", "loan")])
    ok <- !is.na(rowSums(E))
    m <- if (o == "input") rowSums(E * e$shares) else 1 / rowSums(e$shares / E)
    expect_equal(unname(m[ok]), r$efficiency$system[ok], tolerance = 1e-6)
  }
})

three <- function(bounds) {
  network(node("A", inputs = c("x1", "s"), z_out = "z1"),
          node("B", inputs = "s", z_in = "z1", z_out = "z2", outputs = "y1"),
          node("C", inputs = c("x2", "s"), z_in = "z2", outputs = "y2"), shared = bounds)
}
three_data <- function(n = 12) {
  set.seed(7); u <- function(a, b) runif(n, a, b)
  d <- data.frame(x1 = u(5, 10), x2 = u(2, 6), s = u(10, 30))
  d$z1 <- (d$x1 + 0.3 * d$s) * u(.6, 1); d$y1 <- d$z1 * u(.2, .5)
  d$z2 <- d$z1 * u(.5, 1); d$y2 <- (d$z2 + d$x2 + 0.2 * d$s) * u(.6, 1)
  d
}

test_that("an input shared by three nodes", {
  d <- three_data(); a <- c(A = 0.5, B = 0.2, C = 0.3)
  fixed <- list(s = lapply(a, function(v) c(v, v)))
  # independent program with known proportions: weights v1, v2, vs, u1, u2, w1, w2
  X <- as.matrix(d[c("x1", "x2", "s", "y1", "y2", "z1", "z2")])
  num <- list(A = c(0, 0, 0, 0, 0, 1, 0), B = c(0, 0, 0, 1, 0, 0, 1), C = c(0, 0, 0, 0, 1, 0, 0))
  den <- list(A = c(1, 0, a[["A"]], 0, 0, 0, 0), B = c(0, 0, a[["B"]], 0, 0, 1, 0),
              C = c(0, 1, a[["C"]], 0, 0, 0, 1))
  tech <- do.call(rbind, Map(function(p, q) sweep(X, 2, q - p, "*"), num, den))
  oracle <- vapply(seq_len(nrow(d)), function(o) {
    lpSolve::lp("max", X[o, ] * Reduce(`+`, num), rbind(tech, X[o, ] * Reduce(`+`, den)),
                c(rep(">=", nrow(tech)), "="), c(numeric(nrow(tech)), 1))$objval
  }, numeric(1))
  f <- function(b) ndea(d, three(b), model = "additive")$efficiency$system
  expect_equal(f(fixed), oracle, tolerance = 1e-7)
  # wider bounds can only raise the score
  mid <- f(list(s = list(A = c(0.4, 0.6), B = c(0.1, 0.3))))
  expect_true(all(mid >= f(fixed) - 1e-8))
  expect_true(all(f("s") >= mid - 1e-8))
  expect_gt(max(f("s") - f(fixed)), 1e-3)
})

test_that("shared inputs are validated", {
  expect_error(three(NULL), "shared")
  expect_error(three(list(s = list(D = c(0, 1)))), "named by nodes")
  expect_error(three(list(s = list(A = c(0.6, 0.4)))), "lower <= upper")
  expect_error(three(list(s = list(A = c(0.6, 1), B = c(0.6, 1)))), "sum to one")
  expect_error(three(c("s", "x1")), "at least two nodes")
  for (m in c("classical", "sbm", "fixed_intermediate", "generalized")) {
    expect_error(ndea(three_data(), three("s"), model = m), "Shared inputs")
  }
  d <- cbind(three_data(), id = 1:12, t = 1)
  expect_error(ndea_dynamic(d, three("s"), "id", "t"), "Shared inputs")
  expect_output(print(bank_net()), "Shared input 'assets': deposit [0.4, 0.6]", fixed = TRUE)
})

# ---- undesirable outputs ----

bad_data <- function(n = 14, seed = 3) {
  set.seed(seed); u <- function(a, b) runif(n, a, b)
  d <- data.frame(x1 = u(5, 10), x2 = u(2, 6))
  d$z <- d$x1 * u(.5, 1); d$y1 <- d$x1 * u(.2, .6); d$b1 <- d$x1 * u(.1, .4)
  d$y2 <- (d$z + d$x2) * u(.5, 1); d$b2 <- d$z * u(.1, .5); d$b3 <- d$x2 * u(.1, .5)
  d
}
bad_net <- function() {
  network(node("A", inputs = "x1", z_out = "z", outputs = "y1", bad_outputs = "b1"),
          node("B", inputs = "x2", z_in = "z", outputs = "y2", bad_outputs = c("b2", "b3")))
}

# Independent formulation without slack variables. The relative excess of a bad
# output is 1 - projection / observation.
bad_oracle <- function(d, o, rts, orientation, link, w) {
  n <- nrow(d); nv <- 1 + 2 * n
  at <- function(k, v) { r <- numeric(nv); r[1 + (k - 1) * n + seq_len(n)] <- v; r }
  s0 <- function(v) c(v, numeric(nv - 1))
  A <- NULL; dir <- NULL
  con <- function(r, s) { A <<- rbind(A, r); dir <<- c(dir, s) }
  keep <- function(v, k, s) con(at(k, d[[v]]) - s0(d[[v]][o]), s)
  keep("x1", 1, "<="); keep("x2", 2, "<="); keep("y1", 1, ">="); keep("y2", 2, ">=")
  keep("b1", 1, "<="); keep("b2", 2, "<="); keep("b3", 2, "<=")
  if (link == "free") con(at(1, d$z) - at(2, d$z), "=") else { keep("z", 1, "="); keep("z", 2, "=") }
  if (rts == "vrs") for (k in 1:2) con(at(k, 1) - s0(1), "=")
  rel <- function(v, k) at(k, d[[v]] / d[[v]][o])
  inp <- w[1] * rel("x1", 1) + w[2] * rel("x2", 2)
  out <- w[1] * (rel("y1", 1) + s0(2) - rel("b1", 1)) / 2 +
    w[2] * (rel("y2", 2) + s0(4) - rel("b2", 2) - rel("b3", 2)) / 3
  nrm <- if (orientation == "none") out else s0(1)
  z <- lpSolve::lp(if (orientation == "output") "max" else "min", if (orientation == "output") out else inp,
                   rbind(A, nrm), c(dir, "="), c(numeric(nrow(A)), 1))
  stopifnot(z$status == 0)
  if (orientation == "output") 1 / z$objval else z$objval
}

test_that("undesirable outputs: system score equals an independent linear program", {
  d <- bad_data(); w <- c(0.3, 0.7)
  for (rts in c("crs", "vrs")) for (o in c("input", "output", "none")) for (l in c("free", "fixed")) {
    r <- ndea(d, bad_net(), model = "sbm", rts = rts, orientation = o, link = l, omega = w)
    expect_true(all(r$status == 0))
    expect_equal(r$efficiency$system,
                 vapply(seq_len(nrow(d)), function(i) bad_oracle(d, i, rts, o, l, w), numeric(1)),
                 tolerance = 1e-6)
  }
})

test_that("undesirable outputs: example of Tone (2003), VRS, non-oriented", {
  # data set Tone2003 of the package deaR; the scores are those of deaR 1.5.4, whose
  # documentation describes them as a replication of Tone (2003), pp. 10-11
  d <- data.frame(id = LETTERS[1:9], t = 1, x = 1, yg = c(1, 2, 6, 8, 9, 5, 4, 6, 4),
                  yb = c(1, 1, 2, 4, 7, 2, 3, 4, 6))
  r <- ndea_dynamic(d, node("all", inputs = "x", outputs = "yg", bad_outputs = "yb"), "id", "t",
                    rts = "vrs", orientation = "none")
  expect_equal(r$efficiency$system, c(2 / 3, 1, 1, 1, 1, 0.909091, 0.705882, 0.8, 0.6), tolerance = 1e-6)
})

test_that("undesirable outputs: targets, slacks and monotonicity", {
  d <- bad_data(); b <- c("b1", "b2", "b3")
  r <- ndea(d, bad_net(), model = "sbm", rts = "vrs", orientation = "none")
  B <- as.matrix(d[b])
  expect_true(all(r$slacks$y >= -1e-7))
  expect_equal(unname(r$targets$y[, b]), unname(B - r$slacks$y[, b]), tolerance = 1e-8)
  expect_equal(unname(r$targets$y[, "b1"]), as.vector(r$lambda$A %*% d$b1), tolerance = 1e-6)
  # more of a bad output cannot help an evaluated unit
  i <- which.min(r$efficiency$system)
  d2 <- d; d2$b2[i] <- 1.5 * d$b2[i]
  expect_lt(ndea(d2, bad_net(), model = "sbm", rts = "vrs", orientation = "none")$efficiency$system[i],
            r$efficiency$system[i])
})

test_that("undesirable outputs in the dynamic model", {
  d <- bad_data(); p <- cbind(d, id = seq_len(nrow(d)), t = 1)
  for (o in c("input", "output", "none")) {
    expect_equal(ndea_dynamic(p, bad_net(), "id", "t", rts = "vrs", orientation = o)$efficiency$system,
                 ndea(d, bad_net(), model = "sbm", rts = "vrs", orientation = o)$efficiency$system,
                 tolerance = 1e-7)
  }
  # good carry-over next to a bad output: the signs must not be mixed up
  q <- rbind(p, cbind(bad_data(seed = 5), id = seq_len(nrow(d)), t = 2))
  q$g <- q$y1 * rep(c(0.2, 0.3, 0.25, 0.4), length.out = nrow(q))
  net <- network(node("A", inputs = "x1", z_out = "z", outputs = "y1", bad_outputs = "b1",
                      carry = c(g = "good")),
                 node("B", inputs = "x2", z_in = "z", outputs = "y2", bad_outputs = c("b2", "b3")))
  tg <- ndea_dynamic(q, net, "id", "t", rts = "vrs", orientation = "none")$targets
  expect_true(all(tg$g >= q$g - 1e-5) && all(tg$y1 >= q$y1 - 1e-5))
  expect_true(all(as.matrix(tg[c("b1", "b2", "b3")] - q[c("b1", "b2", "b3")]) <= 1e-5))
})

test_that("undesirable outputs are validated", {
  for (m in c("classical", "additive", "fixed_intermediate", "generalized")) {
    expect_error(ndea(bad_data(), bad_net(), model = m), "Undesirable outputs")
  }
  expect_error(network(node("A", inputs = "x1", z_out = "z", bad_outputs = "b1"),
                       node("B", z_in = "z", outputs = "b1")), "more than one node")
  expect_error(node("A", inputs = "x", bad_outputs = "b"), "at least one output")
  expect_output(print(bad_net()), "bad outputs [b2, b3]", fixed = TRUE)
})
