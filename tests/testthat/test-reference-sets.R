ins <- network(node("s1", inputs = c("operation", "insurance"), z_out = c("direct", "reinsurance")),
               node("s2", z_in = c("direct", "reinsurance"), outputs = c("underwriting", "investment")))
pow <- network(node("d1", inputs = "labor1", z_out = "link12"),
               node("d2", inputs = "labor2", z_in = "link12", outputs = "large", z_out = "link23"),
               node("d3", inputs = "labor3", z_in = "link23", outputs = "small"))
cases <- list(list(d = taiwan_insurance, net = ins), list(d = power_companies, net = pow))
vars <- function(net, what) unique(unlist(lapply(net$nodes, `[[`, what), use.names = FALSE))
num <- function(d, v) as.matrix(d[v])

test_that("classical: every node can reach the targets, and the targets are efficient", {
  for (cs in cases) for (rts in c("crs", "vrs")) for (o in c("input", "output")) for (l in c("disposable", "free")) {
    r <- ndea(cs$d, cs$net, rts = rts, orientation = o, link = l)
    tg <- as.data.frame(do.call(cbind, r$targets))
    expect_false(anyNA(tg))
    for (nd in cs$net$nodes) {
      L <- r$lambda[[nd$name]]
      use <- c(nd$inputs, nd$z_in); make <- c(nd$outputs, nd$z_out)
      expect_true(all(L %*% num(cs$d, use) <= num(tg, use) * (1 + 1e-6) + 1e-6))
      expect_true(all(L %*% num(cs$d, make) >= num(tg, make) * (1 - 1e-6) - 1e-6))
    }
    # observed and projected units together: old scores do not change, projections score 1
    v <- names(tg)
    both <- ndea(rbind(cs$d[v], tg[v]), cs$net, rts = rts, orientation = o, link = l,
                 dmu = seq_len(2 * nrow(tg)))$efficiency$system
    expect_equal(both, c(r$efficiency$system, rep(1, nrow(tg))), tolerance = 1e-6)
  }
})

test_that("fixed_intermediate keeps the intermediates", {
  r <- ndea(power_companies, pow, model = "fixed_intermediate")
  expect_equal(unname(r$targets$z), unname(num(power_companies, colnames(r$targets$z))), tolerance = 1e-9)
})

test_that("additive: intensities satisfy the envelopment program and attain the score", {
  for (cs in cases) for (rts in c("crs", "vrs")) for (o in c("input", "output")) {
    r <- ndea(cs$d, cs$net, model = "additive", rts = rts, orientation = o)
    e <- r$efficiency$system
    # input: x reached <= e x0, y >= y0; output: x <= x0, y >= y0 / e
    fx <- if (o == "input") e else 1; fy <- if (o == "input") 1 else 1 / e
    made <- used <- list()
    for (nd in cs$net$nodes) {
      L <- r$lambda[[nd$name]]
      expect_true(all(L >= 0))
      if (rts == "vrs") expect_equal(unname(rowSums(L)), rep(1, nrow(L)), tolerance = 1e-7)
      for (v in nd$inputs) expect_true(all(L %*% cs$d[[v]] <= fx * cs$d[[v]] * (1 + 1e-6)))
      for (v in nd$outputs) expect_true(all(L %*% cs$d[[v]] >= fy * cs$d[[v]] * (1 - 1e-6) - 1e-6))
      for (v in nd$z_out) made[[v]] <- drop(L %*% cs$d[[v]])
      for (v in nd$z_in) used[[v]] <- drop(L %*% cs$d[[v]])
    }
    for (v in names(made)) {
      gap <- (fy - fx) * cs$d[[v]]
      expect_true(all(made[[v]] - used[[v]] >= gap - 1e-6 * cs$d[[v]]))
    }
  }
})

test_that("additive: peers are efficient in the node, also with min_share and shared inputs", {
  x <- c("assets", "it", "employees")
  banks <- network(node("deposit", inputs = x, z_out = "deposits"),
                   node("loan", inputs = x, z_in = "deposits", outputs = c("profit", "recovered")),
                   shared = list(assets = list(deposit = c(0.4, 0.6)), it = list(deposit = c(0.25, 0.75)),
                                 employees = list(deposit = c(0.55, 0.75))))
  runs <- list(list(d = us_banks, net = banks, s = 0), list(d = power_companies, net = pow, s = 0.2))
  for (u in runs) for (rts in c("crs", "vrs")) for (o in c("input", "output")) {
    r <- ndea(u$d, u$net, model = "additive", rts = rts, orientation = o, min_share = u$s)
    mf <- networkDEA:::.multiplier_form(r$prep, rts, o)
    for (i in seq_len(nrow(u$d))) {
      w <- networkDEA:::.system_solve(networkDEA:::.mult_constraints(mf, i, o, u$s),
                                      networkDEA:::.system_ratio(mf, "additive", i), mf$free)$solution
      for (k in seq_along(r$lambda)) {
        peer <- r$lambda[[k]][i, ] > 1e-6
        gap <- drop((mf$den[[k]] - mf$num[[k]]) %*% w) # zero: on the frontier of the node
        expect_lt(max(0, gap[peer] * r$lambda[[k]][i, peer]), 1e-6)
      }
      if (rts == "vrs") {
        expect_equal(vapply(r$lambda, function(L) sum(L[i, ]), 0), rep(1, length(r$lambda)),
                     tolerance = 1e-7, ignore_attr = TRUE)
      }
    }
  }
})

test_that("reference_sets() lists the positive intensities", {
  for (m in c("classical", "additive", "sbm", "fixed_intermediate")) {
    r <- ndea(power_companies, pow, model = m, rts = "vrs")
    s <- reference_sets(r)
    expect_named(s, c("dmu", "node", "peer", "lambda"))
    expect_equal(nrow(s), sum(vapply(r$lambda, function(L) sum(L > 1e-6), 0)))
    expect_equal(s$lambda, mapply(function(a, k, b) r$lambda[[k]][a, b], s$dmu, s$node, s$peer),
                 ignore_attr = TRUE)
    expect_equal(unique(s$dmu), r$efficiency$dmu)
    expect_false(is.unsorted(-s$lambda[s$dmu == s$dmu[1] & s$node == "d1"]))
  }
  expect_error(reference_sets(ndea(power_companies, pow, model = "leader_follower")), "no reference sets")
  expect_error(reference_sets(ndea(power_companies, pow, model = "generalized")), "no reference sets")
  expect_error(reference_sets(1), "ndea")
})

test_that("reference_sets() for several periods", {
  set.seed(1)
  d <- expand.grid(firm = LETTERS[1:6], year = 2021:2022)
  d$x <- runif(12, 10, 20); d$k <- runif(12, 20, 40); d$y <- (d$x + d$k) * runif(12, 0.6, 1)
  r <- ndea_dynamic(d, node("a", inputs = "x", outputs = "y", carry = c(k = "free")),
                    dmu = "firm", period = "year", rts = "vrs")
  s <- reference_sets(r)
  expect_named(s, c("dmu", "period", "node", "peer", "lambda"))
  expect_equal(unname(c(tapply(s$lambda, paste(s$dmu, s$period), sum))), rep(1, 12), tolerance = 1e-6)
  expect_equal(s$lambda[1], r$lambda[[s$period[1]]]$a[s$dmu[1], s$peer[1]])
})
