ins <- function(zs = c("direct", "reinsurance")) {
  network(node("s1", inputs = c("operation", "insurance"), z_out = zs),
          node("s2", z_in = zs, outputs = c("underwriting", "investment")))
}
lf <- function(d, net, ...) ndea(d, net, model = "leader_follower", ...)

test_that("the leader gets its stand-alone score", {
  p <- ndea(taiwan_insurance, ins())$prep
  for (rts in c("crs", "vrs")) for (o in c("input", "output")) {
    alone <- sapply(1:2, function(k) {
      vapply(1:24, function(i) networkDEA:::.node_standalone(p$nd_data[[k]], i, rts, o), numeric(1))
    })
    a <- lf(taiwan_insurance, ins(), rts = rts, orientation = o)$efficiency
    b <- lf(taiwan_insurance, ins(), rts = rts, orientation = o, priority = "s2")$efficiency
    expect_equal(a$s1, alone[, 1], tolerance = 1e-6)
    expect_equal(b$s2, alone[, 2], tolerance = 1e-6)
    expect_true(all(a$s2 <= alone[, 2] + 1e-6, na.rm = TRUE))
    expect_true(all(b$s1 <= alone[, 1] + 1e-6, na.rm = TRUE))
  }
})

test_that("relation to the centralized model (Liang, Cook and Zhu, 2008)", {
  ctr <- ndea(taiwan_insurance, ins())$efficiency$system
  for (first in c("s1", "s2")) {
    r <- lf(taiwan_insurance, ins(), priority = first)$efficiency
    expect_equal(r$system, r$s1 * r$s2)
    expect_true(all(r$system <= ctr + 1e-6))
    expect_gt(max(ctr - r$system), 0.01)
    # with a single intermediate all three models give the same scores
    one <- lf(taiwan_insurance, ins("direct"), priority = first)$efficiency
    expect_equal(one$system, ndea(taiwan_insurance, ins("direct"))$efficiency$system, tolerance = 1e-6)
  }
})

test_that("the orientation does not matter under CRS", {
  a <- lf(taiwan_insurance, ins())$efficiency
  b <- lf(taiwan_insurance, ins(), orientation = "output")$efficiency
  expect_equal(a[-1], b[-1], tolerance = 1e-5)
})

test_that("any network and order; scores agree with independent programs", {
  net <- network(node("d1", inputs = "labor1", z_out = "link12"),
                 node("d2", inputs = "labor2", z_in = "link12", outputs = "large", z_out = "link23"),
                 node("d3", inputs = "labor3", z_in = "link23", outputs = "small"))
  X <- as.matrix(power_companies[c("labor1", "labor2", "labor3", "large", "small", "link12", "link23")])
  num <- list(d1 = c(0, 0, 0, 0, 0, 1, 0), d2 = c(0, 0, 0, 1, 0, 0, 1), d3 = c(0, 0, 0, 0, 1, 0, 0))
  den <- list(d1 = c(1, 0, 0, 0, 0, 0, 0), d2 = c(0, 1, 0, 0, 0, 1, 0), d3 = c(0, 0, 1, 0, 0, 0, 1))
  tech <- do.call(rbind, Map(function(a, b) sweep(X, 2, b - a, "*"), num, den))
  for (ord in list(c("d1", "d2", "d3"), c("d3", "d1", "d2"), c("d2", "d3", "d1"))) {
    r <- lf(power_companies, net, priority = ord)
    expect_true(all(is.na(r$efficiency$system))) # nodes have inputs and outputs of their own
    # dual programs: min t with t den - y A >= num, y >= 0
    O <- t(vapply(1:10, function(o) {
      A <- tech; e <- numeric(0)
      for (k in ord) {
        dn <- X[o, ] * den[[k]]
        z <- lpSolve::lp("min", c(1, -1, numeric(nrow(A))), cbind(dn, -dn, -t(A)),
                         rep(">=", ncol(A)), X[o, ] * num[[k]])
        stopifnot(z$status == 0)
        e[k] <- z$objval
        A <- rbind(A, X[o, ] * (num[[k]] - z$objval * den[[k]]))
      }
      e[names(num)]
    }, numeric(3)))
    expect_equal(unname(as.matrix(r$efficiency[names(num)])), unname(O), tolerance = 1e-6)
  }
})

test_that("methods and validation", {
  r <- lf(taiwan_insurance, ins(), priority = "s2")
  expect_output(print(r), "Priority: s2 > s1")
  expect_equal(rownames(summary(r)$table), c("system", "s1", "s2"))
  v <- lf(taiwan_insurance, ins(), rts = "vrs")
  expect_equal(rownames(summary(v)$table), c("s1", "s2"))
  expect_error(lf(taiwan_insurance, ins(), priority = "s3"), "priority")
  expect_warning(ndea(taiwan_insurance, ins(), priority = "s2"), "priority")
  expect_false(networkDEA:::.is_chain(network(
    node("a", inputs = "x", z_out = c("z1", "z2")), node("b", z_in = "z1", outputs = "y1"),
    node("c", z_in = "z2", outputs = "y2"))$nodes))
})
