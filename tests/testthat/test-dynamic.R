panel <- function(n = 9, years = 3, seed = 4) {
  set.seed(seed)
  d <- expand.grid(firm = paste0("F", seq_len(n)), year = 2000 + seq_len(years))
  N <- nrow(d); e <- function() runif(N, 0.6, 1)
  d$x1 <- runif(N, 10, 20); d$x2 <- runif(N, 5, 10)
  d$k <- runif(N, 20, 40); d$b <- runif(N, 1, 3)
  d$z <- (d$x1 + d$k) * e(); d$y <- (d$z + d$x2) * e(); d$g <- d$y * runif(N, 0.1, 0.3)
  d
}
dyn_net <- function(k = "free", b = "bad", g = "good") {
  network(node("A", inputs = "x1", z_out = "z", carry = c(k = k)),
          node("B", inputs = "x2", z_in = "z", outputs = "y", carry = c(b = b, g = g)))
}
run <- function(d, net = dyn_net(), ...) ndea_dynamic(d, net, dmu = "firm", period = "year", ...)
w <- c(0.6, 0.4); W <- c(0.2, 0.3, 0.5)

# Independent formulation for dyn_net(): no slack variables. The projected values
# are linear in lambda, so the scores are written directly in terms of them.
oracle <- function(d, o, rts, orientation, link) {
  years <- sort(unique(d$year)); n <- length(unique(d$firm)); Tn <- length(years)
  v <- function(name, t) d[d$year == years[t], name]
  nv <- 1 + 2 * Tn * n
  at <- function(node, t, x) { r <- numeric(nv); r[1 + ((t - 1) * 2 + node - 1) * n + seq_len(n)] <- x; r }
  A <- NULL; dir <- NULL; rhs <- NULL
  con <- function(r, dr, b = 0) { A <<- rbind(A, r); dir <<- c(dir, dr); rhs <<- c(rhs, b) }
  s0 <- function(x) c(x, numeric(nv - 1))
  inp <- out <- numeric(nv) # weighted means of projection / observation
  for (t in seq_len(Tn)) {
    use <- function(name, node, dr) con(at(node, t, v(name, t)) - s0(v(name, t)[o]), dr)
    use("x1", 1, "<="); use("x2", 2, "<="); use("y", 2, ">="); use("b", 2, "<="); use("g", 2, ">=")
    if (link == "fixed") { use("z", 1, "="); use("z", 2, "=") } else con(at(1, t, v("z", t)) - at(2, t, v("z", t)), "=")
    if (t < Tn) {
      con(at(1, t, v("k", t)) - at(1, t + 1, v("k", t)), "=")
      for (nm in c("b", "g")) con(at(2, t, v(nm, t)) - at(2, t + 1, v(nm, t)), "=")
    }
    if (rts == "vrs") for (k in 1:2) con(at(k, t, 1) - s0(1), "=")
    rel <- function(name, node) at(node, t, v(name, t) / v(name, t)[o])
    inp <- inp + W[t] * (w[1] * rel("x1", 1) + w[2] * (rel("x2", 2) + rel("b", 2)) / 2)
    out <- out + W[t] * (s0(w[1]) + w[2] * (rel("y", 2) + rel("g", 2)) / 2)
  }
  con(if (orientation == "none") out else s0(1), "=", 1)
  z <- lpSolve::lp(if (orientation == "output") "max" else "min",
                   if (orientation == "output") out else inp, A, dir, rhs)
  stopifnot(z$status == 0)
  if (orientation == "output") 1 / z$objval else z$objval
}

test_that("overall score equals an independent linear program", {
  d <- panel()
  for (rts in c("crs", "vrs")) for (o in c("input", "output", "none")) for (l in c("free", "fixed")) {
    r <- suppressWarnings( # node A has no outputs
      run(d, rts = rts, orientation = o, link = l, omega = w, period_weights = W, priority = "none"))
    expect_true(all(r$status == 0))
    expect_equal(r$efficiency$system, vapply(1:9, function(i) oracle(d, i, rts, o, l), numeric(1)),
                 tolerance = 1e-6)
  }
})

power <- function() {
  network(node("d1", inputs = "labor1", z_out = "link12"),
          node("d2", inputs = "labor2", z_in = "link12", outputs = "large", z_out = "link23"),
          node("d3", inputs = "labor3", z_in = "link23", outputs = "small"))
}

test_that("one period equals the static network model", {
  d <- cbind(firm = rownames(power_companies), year = 1, power_companies)
  for (l in c("free", "fixed")) for (o in c("input", "none")) {
    s <- ndea(power_companies, power(), model = "sbm", rts = "vrs", orientation = o, link = l)
    r <- run(d, power(), rts = "vrs", orientation = o, link = l)
    expect_equal(r$efficiency$system, s$efficiency$system, tolerance = 1e-8)
  }
})

test_that("without carry-overs the periods are separate", {
  d <- panel()
  net <- network(node("A", inputs = "x1", z_out = "z"), node("B", inputs = "x2", z_in = "z", outputs = "y"))
  r <- run(d, net, rts = "vrs", omega = w, period_weights = W)
  sep <- sapply(2001:2003, function(y) {
    ndea(d[d$year == y, ], net, model = "sbm", rts = "vrs", omega = w)$efficiency$system
  })
  expect_equal(unname(as.matrix(r$efficiency[c("2001", "2002", "2003")])), sep, tolerance = 1e-6)
  expect_equal(r$efficiency$system, as.vector(sep %*% W), tolerance = 1e-7)
})

test_that("period and node scores aggregate to the overall score", {
  d <- panel(); p <- c("2001", "2002", "2003")
  i <- run(d, rts = "vrs", omega = w, period_weights = W)
  expect_equal(as.vector(as.matrix(i$efficiency[p]) %*% W), i$efficiency$system, tolerance = 1e-6)
  expect_equal(as.vector(i$nodes %*% w), i$efficiency$system, tolerance = 1e-6)
  expect_equal(unname(apply(i$period_nodes, c(1, 3), function(v) sum(v * w))),
               unname(as.matrix(i$efficiency[p])), tolerance = 1e-8)
  o <- run(d, dyn_net(), rts = "vrs", orientation = "output", omega = c(0, 1), period_weights = W)
  expect_equal(1 / as.vector((1 / as.matrix(o$efficiency[p])) %*% W), o$efficiency$system, tolerance = 1e-6)
})

test_that("priority keeps the overall score and lowers the last period", {
  d <- panel(seed = 12)
  for (o in c("input", "none")) {
    a <- run(d, rts = "vrs", orientation = o, priority = "none")$efficiency
    b <- run(d, rts = "vrs", orientation = o, priority = "last")$efficiency
    expect_equal(a$system, b$system, tolerance = 1e-8)
    expect_true(all(b[["2003"]] <= a[["2003"]] + 1e-6))
  }
})

test_that("priority steps are numerically stable", {
  # with "score <= optimum" constraints lpSolve returned infeasible solutions here
  p <- c("2001", "2002", "2003")
  for (seed in c(3, 4, 7, 8, 11)) for (rts in c("crs", "vrs")) {
    d <- panel(seed = seed)
    expect_no_warning(i <- run(d, rts = rts, omega = w, period_weights = W))
    expect_equal(as.vector(as.matrix(i$efficiency[p]) %*% W), i$efficiency$system, tolerance = 1e-7)
    expect_no_warning(o <- run(d, rts = rts, orientation = "output", omega = c(0, 1), period_weights = W))
    expect_equal(1 / as.vector((1 / as.matrix(o$efficiency[p])) %*% W), o$efficiency$system, tolerance = 1e-7)
  }
})

test_that("targets respect the carry-over types and are continuous", {
  d <- panel()
  for (type in c("free", "fixed", "good", "bad")) {
    r <- run(d, dyn_net(k = type), rts = "vrs")
    tg <- r$targets
    expect_identical(tg$firm, d$firm)
    diff <- tg$k - d$k
    if (type == "fixed") expect_lt(max(abs(diff)), 1e-5)
    if (type == "good") expect_gt(min(diff), -1e-5)
    if (type == "bad") expect_lt(max(diff), 1e-5)
    expect_true(all(tg$x1 <= d$x1 + 1e-5) && all(tg$y >= d$y - 1e-5))
    k1 <- d$k[d$year == 2001]
    expect_equal(r$lambda[["2001"]]$A %*% k1, r$lambda[["2002"]]$A %*% k1, tolerance = 1e-6)
  }
  # fixing a carry-over can only raise the score
  f <- function(k) run(d, dyn_net(k = k), rts = "vrs", priority = "none")$efficiency$system
  expect_true(all(f("free") <= f("fixed") + 1e-7))
})

test_that("a single node, row order and units", {
  d <- panel()
  one <- node("all", inputs = c("x1", "x2"), outputs = "y", carry = c(k = "bad"))
  a <- run(d, one, rts = "vrs")
  expect_named(a$efficiency, c("dmu", "system", "2001", "2002", "2003"))
  d2 <- d; d2$x1 <- d2$x1 * 1e4; d2$k <- d2$k / 1e3
  expect_equal(a$efficiency$system, run(d2, one, rts = "vrs")$efficiency$system, tolerance = 1e-6)
  set.seed(1); s <- sample(nrow(d))
  b <- run(d[s, ], one, rts = "vrs")
  expect_equal(b$efficiency$system[match(a$efficiency$dmu, b$efficiency$dmu)], a$efficiency$system,
               tolerance = 1e-7)
  expect_equal(b$targets$x1, a$targets$x1[s], tolerance = 1e-4)
})

test_that("validation and methods", {
  d <- panel()
  expect_error(run(d[-1, ]), "exactly one row")
  expect_error(run(rbind(d, d[1, ])), "exactly one row")
  expect_error(run(d, period_weights = c(1, 1, 1)), "period_weights")
  expect_error(ndea_dynamic(d, dyn_net(), "firm", "nope"), "not found")
  expect_error(node("A", inputs = "x", outputs = "y", carry = c(k = "ugly")), "carry")
  expect_error(node("A", inputs = "x", outputs = "y", carry = "good"), "carry")
  expect_error(network(node("A", inputs = "x", z_out = "z", carry = c(z = "free")),
                       node("B", z_in = "z", outputs = "y")), "carry-over")
  expect_error(ndea(d, dyn_net()), "ndea_dynamic")
  r <- run(d)
  expect_output(print(r), "3 periods")
  expect_output(print(dyn_net()), "k (free)", fixed = TRUE)
  expect_s3_class(as.data.frame(r), "data.frame")
})
