two_node <- function() {
  network(node("s1", inputs = c("x1", "x2"), z_out = c("z1", "z2")),
          node("s2", z_in = c("z1", "z2"), outputs = c("y1", "y2")))
}
three_node <- function() {
  network(node("A", inputs = c("x1", "x2"), z_out = "za"),
          node("B", z_in = "za", z_out = "zb"),
          node("C", z_in = "zb", outputs = c("y1", "y2")))
}
make_three <- function(n = 20, seed = 3) {
  set.seed(seed)
  d <- data.frame(x1 = runif(n, 10, 100), x2 = runif(n, 10, 100))
  d$za <- (0.6 * d$x1 + 0.2 * d$x2) * exp(-abs(rnorm(n, 0, .25)))
  d$zb <- 0.5 * d$za * exp(-abs(rnorm(n, 0, .25)))
  d$y1 <- 0.8 * d$zb * exp(-abs(rnorm(n, 0, .25)))
  d$y2 <- (0.3 * d$zb + 0.1 * d$za) * exp(-abs(rnorm(n, 0, .25)))
  rownames(d) <- paste0("D", seq_len(n))
  d
}

test_that("hand-computed example (MaxDEA manual 9.1.5 setup) for all models", {
  # A: 100 -> 100 -> 100 ; B: 100 -> 10 -> 9
  dat <- data.frame(x = c(100, 100), z = c(100, 10), y = c(100, 9))
  net <- network(node("s1", inputs = "x", z_out = "z"), node("s2", z_in = "z", outputs = "y"))
  for (ori in c("input", "output")) {
    g <- ndea(dat, net, orientation = ori, model = "generalized")
    expect_equal(g$efficiency$system, c(1, 0.09), tolerance = 1e-8)
    expect_equal(g$efficiency$s1, c(1, 0.1), tolerance = 1e-8)
    expect_equal(g$efficiency$s2, c(1, 0.9), tolerance = 1e-8)
    cl <- ndea(dat, net, model = "classical", orientation = ori)
    expect_equal(cl$efficiency$system, c(1, 0.09), tolerance = 1e-8)
  }
})

test_that("classical model equals the independent two-stage rigid-synergy LP", {
  d <- ndea_simulate(n = 25, m = 2, k = 2, s = 2, seed = 7)
  dat <- data.frame(d$x, d$z, d$y)
  sc <- function(M) sweep(as.matrix(M), 2, colMeans(as.matrix(M)), "/")
  X <- sc(d$x); Z <- sc(d$z); Y <- sc(d$y)
  for (ori in c("input", "output")) {
    r <- ndea(dat, two_node(), model = "classical", link = "free", rts = "crs", orientation = ori)
    ref <- vapply(1:25, function(o) rigid_two_stage(X, Z, Y, o, ori), numeric(1))
    expect_true(all(r$status == 0))
    expect_equal(r$efficiency$system, ref, tolerance = 1e-7)
  }
  # VRS: sum of lambdas of each stage equals one
  rv <- ndea(dat, two_node(), model = "classical", link = "free", rts = "vrs", orientation = "input")
  refv <- vapply(1:25, function(o) rigid_two_stage(X, Z, Y, o, "input", "vrs"), numeric(1))
  expect_equal(rv$efficiency$system, refv, tolerance = 1e-7)
  rvo <- ndea(dat, two_node(), model = "classical", link = "free", rts = "vrs", orientation = "output")
  refo <- vapply(1:25, function(o) rigid_two_stage(X, Z, Y, o, "output", "vrs"), numeric(1))
  expect_equal(rvo$efficiency$system, refo, tolerance = 1e-7)
  expect_true(all(rv$efficiency$system >= r$efficiency$system - 1e-8))
  # CRS: orientation does not matter
  a <- ndea(dat, two_node(), model = "classical", orientation = "input")$efficiency$system
  b <- ndea(dat, two_node(), model = "classical", orientation = "output")$efficiency$system
  expect_equal(a, b, tolerance = 1e-7)
})

test_that("classical (rigid) is bounded by the generalized model and the stage product", {
  d <- ndea_simulate(n = 25, seed = 42)
  dat <- data.frame(d$x, d$z, d$y)
  net <- network(node("s1", inputs = colnames(d$x), z_out = colnames(d$z)),
                 node("s2", z_in = colnames(d$z), outputs = colnames(d$y)))
  g <- ndea(dat, net, rts = "crs", model = "generalized")$efficiency
  r <- ndea(dat, net, model = "classical", rts = "crs")$efficiency
  expect_true(all(r$system <= g$system + 1e-7))
  expect_true(all(r$system <= g$s1 * g$s2 + 1e-7))
  expect_true(all(r$system > 0 & r$system <= 1 + 1e-8))
})

test_that("classical model works on a three-node chain and generalizes the two-node LP", {
  dat <- make_three()
  r <- ndea(dat, three_node(), model = "classical", rts = "crs")$efficiency$system
  g <- ndea(dat, three_node(), rts = "crs", model = "generalized")$efficiency
  expect_true(all(r <= g$system + 1e-7))
  expect_true(all(r > 0 & r <= 1 + 1e-8))
})

test_that("fixed_intermediate: input orientation equals the first node's own score", {
  dat <- make_three()
  for (rts in c("crs", "vrs")) {
    f <- ndea(dat, three_node(), model = "fixed_intermediate", rts = rts, orientation = "input")
    a <- ndea(dat, three_node(), rts = rts, orientation = "input", model = "generalized")$efficiency$A
    expect_equal(f$efficiency$system, a, tolerance = 1e-6)
  }
})

test_that("fixed_intermediate scores lie in (0, 1] and VRS >= CRS", {
  dat <- make_three()
  for (o in c("input", "output")) {
    c1 <- ndea(dat, three_node(), model = "fixed_intermediate", rts = "crs", orientation = o)$efficiency$system
    v1 <- ndea(dat, three_node(), model = "fixed_intermediate", rts = "vrs", orientation = o)$efficiency$system
    expect_true(all(c1 > 0 & c1 <= 1 + 1e-8))
    expect_true(all(v1 >= c1 - 1e-8))
  }
})

test_that("classical and fixed_intermediate: scores do not depend on units; lambdas and targets", {
  dat <- make_three()
  dat2 <- dat; dat2$x1 <- dat2$x1 * 1000; dat2$zb <- dat2$zb * 0.01; dat2$y2 <- dat2$y2 * 7
  for (mod in c("classical", "fixed_intermediate")) for (o in c("input", "output")) {
    a <- ndea(dat, three_node(), model = mod, orientation = o)
    b <- ndea(dat2, three_node(), model = mod, orientation = o)
    expect_equal(a$efficiency$system, b$efficiency$system, tolerance = 1e-7)
  }
  r <- ndea(dat, three_node(), model = "fixed_intermediate", rts = "vrs", orientation = "input")
  expect_named(r$lambda, c("A", "B", "C"))
  for (t in r$lambda) expect_equal(unname(rowSums(t)), rep(1, nrow(dat)), tolerance = 1e-7)
  expect_equal(r$targets$x[, "x1"], r$efficiency$system * dat$x1, tolerance = 1e-7, ignore_attr = TRUE)
  expect_equal(r$targets$y[, "y1"], dat$y1, tolerance = 1e-7, ignore_attr = TRUE)
  ro <- ndea(dat, three_node(), model = "classical", orientation = "output")
  expect_equal(ro$targets$y[, "y1"], dat$y1 / ro$efficiency$system, tolerance = 1e-7, ignore_attr = TRUE)
})

test_that("model argument validation", {
  dat <- make_three()
  expect_error(ndea(dat, three_node(), model = "nonsense"))
  expect_warning(ndea(dat, three_node(), model = "classical", omega = c(1, 1, 1)), "omega")
})

test_that("methods work for every model", {
  dat <- make_three()
  for (mod in c("generalized", "classical", "fixed_intermediate")) {
    r <- ndea(dat, three_node(), model = mod)
    expect_output(print(r), "network DEA|Network DEA", ignore.case = TRUE)
    expect_output(print(summary(r)), "system")
    expect_s3_class(as.data.frame(r), "data.frame")
  }
})
