sbm_net <- function() {
  network(node("d1", inputs = "labor1", z_out = "link12"),
          node("d2", inputs = "labor2", z_in = "link12", outputs = "large", z_out = "link23"),
          node("d3", inputs = "labor3", z_in = "link23", outputs = "small"))
}
run <- function(dat = power_companies, ...) ndea(dat, sbm_net(), model = "sbm", ...)
grid <- expand.grid(rts = c("crs", "vrs"), orientation = c("input", "output", "none"),
                    link = c("free", "fixed"), stringsAsFactors = FALSE)
w <- c(0.5, 0.2, 0.3)
quiet <- function(expr) suppressWarnings(expr) # d1 has no outputs (output orientation)

test_that("system score aggregates slacks of the reported solution, which is feasible", {
  for (i in seq_len(nrow(grid))) {
    g <- grid[i, ]
    r <- quiet(run(rts = g$rts, orientation = g$orientation, link = g$link, omega = w))
    expect_true(all(r$status == 0))
    d <- power_companies
    num <- 1 - as.vector((r$slacks$x / as.matrix(d[colnames(r$slacks$x)])) %*% w)
    den <- 1 + as.vector((r$slacks$y / as.matrix(d[colnames(r$slacks$y)])) %*% w[2:3])
    sc <- switch(g$orientation, input = num, output = 1 / den, none = num / den)
    expect_equal(r$efficiency$system, sc, tolerance = 1e-6)
    expect_true(all(sc > 0 & sc <= 1 + 1e-8))
    expect_true(all(unlist(r$slacks) >= -1e-9))
    # targets are the intensity-weighted observed data, links agree on both sides
    L <- r$lambda
    expect_equal(unname(L$d1 %*% d$labor1), unname(r$targets$x[, "labor1", drop = FALSE]), tolerance = 1e-6)
    expect_equal(unname(L$d3 %*% d$small), unname(r$targets$y[, "small", drop = FALSE]), tolerance = 1e-6)
    expect_equal(L$d1 %*% d$link12, L$d2 %*% d$link12, tolerance = 1e-6)
    expect_equal(L$d2 %*% d$link23, L$d3 %*% d$link23, tolerance = 1e-6)
    if (g$rts == "vrs") expect_equal(unname(rowSums(L$d2)), rep(1, 10), tolerance = 1e-7)
  }
})

test_that("orderings: free <= fixed, CRS <= VRS, non-oriented <= oriented", {
  sc <- function(...) quiet(run(..., omega = w))$efficiency$system
  for (o in c("input", "output", "none")) {
    for (rts in c("crs", "vrs")) {
      expect_true(all(sc(rts = rts, orientation = o, link = "free") <=
                        sc(rts = rts, orientation = o, link = "fixed") + 1e-7))
    }
    for (l in c("free", "fixed")) {
      expect_true(all(sc(rts = "crs", orientation = o, link = l) <=
                        sc(rts = "vrs", orientation = o, link = l) + 1e-7))
    }
  }
  n <- sc(rts = "vrs", orientation = "none")
  expect_true(all(n <= pmin(sc(rts = "vrs", orientation = "input"),
                            sc(rts = "vrs", orientation = "output")) + 1e-7))
})

test_that("node scores aggregate to the system score in the oriented models", {
  i <- run(rts = "vrs", orientation = "input", omega = w)$efficiency
  expect_equal(i$system, as.vector(as.matrix(i[c("d1", "d2", "d3")]) %*% w), tolerance = 1e-7)
  o <- quiet(run(rts = "vrs", orientation = "output", omega = w))$efficiency
  expect_equal(1 / o$system, as.vector((1 / as.matrix(o[c("d1", "d2", "d3")])) %*% w), tolerance = 1e-7)
})

test_that("scores do not depend on measurement units or node order", {
  d2 <- power_companies
  d2$labor1 <- d2$labor1 * 1e4; d2$link12 <- d2$link12 * 1e-3; d2$small <- d2$small * 50
  for (o in c("input", "none")) {
    a <- run(rts = "vrs", orientation = o)$efficiency$system
    expect_equal(a, run(d2, rts = "vrs", orientation = o)$efficiency$system, tolerance = 1e-6)
    rev_net <- do.call(network, unname(rev(sbm_net()$nodes)))
    expect_equal(a, ndea(power_companies, rev_net, model = "sbm", rts = "vrs",
                         orientation = o)$efficiency$system, tolerance = 1e-6)
  }
})

test_that("validation and methods", {
  expect_error(run(omega = c(1, 1, 1)), "sum to 1")
  expect_error(run(omega = c(-0.5, 1, 0.5)), "non-negative")
  expect_error(ndea(power_companies, sbm_net(), orientation = "none"), "only available")
  z <- power_companies; z$labor1[1] <- 0
  expect_error(run(z), "strictly positive")
  expect_warning(run(orientation = "output"), "always 1")
  expect_no_warning(run(orientation = "output", omega = c(0, 0.5, 0.5)))
  r <- run(orientation = "none")
  expect_output(print(r), "non-oriented, free links")
  expect_output(print(summary(r)), "system")
})
