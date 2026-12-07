ins_net <- function() {
  network(node("s1", inputs = c("operation", "insurance"), z_out = c("direct", "reinsurance")),
          node("s2", z_in = c("direct", "reinsurance"), outputs = c("underwriting", "investment")))
}
near <- function(a, b, tol = 0.00051) expect_lt(max(abs(unname(a) - unname(b))), tol)

# Chen, Cook, Li and Zhu (2009): Table 3 (results of Kao and Hwang, 2008),
# Table 2 (CRS) and Table 4 (VRS); columns: system, (w1,) stage 1, stage 2.
# Table 4 prints .780 as the system score of DMU 10, but its own stage scores and
# weights give .538 * .862 + .462 * .727 = .800, which is used here.
kh <- matrix(c(.699,.993,.704, .625,.998,.626, .690,.690,1, .304,.724,.420, .767,.831,.923,
  .390,.961,.406, .277,.671,.412, .275,.663,.415, .223,1,.223, .466,.862,.541, .164,.647,.253,
  .760,1,.760, .208,.672,.309, .289,.670,.431, .614,1,.614, .320,.886,.362, .360,.628,.574,
  .259,.794,.326, .411,1,.411, .547,.933,.586, .201,.732,.274, .590,.590,1, .420,.843,.499,
  .135,.429,.314), ncol = 3, byrow = TRUE)
crs <- matrix(c(.849,.502,.993,.704, .812,.500,.998,.626, .817,.592,.690,1, .596,.580,.724,.420,
  .873,.546,.831,.923, .689,.510,.961,.406, .580,.571,.752,.352, .579,.580,.726,.378,
  .612,.500,1,.223, .713,.537,.862,.541, .509,.578,.729,.207, .880,.500,1,.760,
  .557,.552,.811,.243, .577,.580,.725,.374, .807,.500,1,.614, .639,.530,.886,.362,
  .613,.580,.723,.460, .587,.558,.794,.326, .706,.500,1,.411, .765,.517,.933,.586,
  .541,.571,.751,.262, .742,.629,.590,1, .685,.543,.843,.499, .544,.500,1,.087),
  ncol = 4, byrow = TRUE)
vrs <- matrix(c(.867,.503,.990,.743, .856,.500,1,.711, .818,.587,.690,1, .599,.581,.726,.424,
  1,.483,1,1, .732,.511,.964,.490, .684,.571,.752,.593, .754,.523,.783,.722, .639,.501,1,.276,
  .800,.538,.862,.727, .614,.576,.741,.443, .887,.511,.968,.803, .804,.494,.846,.763,
  .654,.581,.725,.555, .940,.503,1,.880, .676,.526,.911,.417, .840,.581,.724,1,
  .618,.517,.850,.369, .833,.515,1,.657, .946,.548,.902,1, .679,.575,.913,.362, 1,.634,1,1,
  .815,.547,.976,.620, .564,.517,1,.098), ncol = 4, byrow = TRUE)

test_that("classical: stage efficiencies of Kao and Hwang (2008)", {
  for (l in c("free", "disposable")) {
    e <- node_efficiency(ndea(taiwan_insurance, ins_net(), link = l))
    near(as.matrix(e$efficiency[c("system", "s1", "s2")]), kh)
  }
})

test_that("additive: CRS and VRS results of Chen et al. (2009)", {
  for (rts in c("crs", "vrs")) {
    pub <- if (rts == "crs") crs else vrs
    e <- node_efficiency(ndea(taiwan_insurance, ins_net(), model = "additive", rts = rts))
    near(as.matrix(e$efficiency[c("system", "s1", "s2")]), pub[, c(1, 3, 4)])
    near(e$shares[, "s1"], pub[, 2])
    expect_true(all(e$unique)) # as stated in the paper
  }
})

test_that("additive: minimum shares, infeasible DMUs as reported by Chen et al. (2009)", {
  f <- function(a) suppressWarnings(
    ndea(taiwan_insurance, ins_net(), model = "additive", min_share = a))$efficiency$system
  expect_identical(which(is.na(f(0.4))), 22L)
  expect_true(all(f(0.2) <= f(0) + 1e-8))
  expect_warning(ndea(taiwan_insurance, ins_net(), model = "additive", min_share = 0.4), "Aisa")
  expect_error(ndea(taiwan_insurance, ins_net(), model = "additive", min_share = 0.6), "min_share")
})

mixed <- function() {
  set.seed(8); n <- 15
  e <- function() exp(-abs(rnorm(n, 0, .3)))
  d <- data.frame(x1 = runif(n, 10, 50), x2 = runif(n, 10, 50), x3 = runif(n, 5, 20))
  d$za <- (d$x1 + 0.5 * d$x2) * e(); d$zb <- (0.3 * d$x1 + d$x2) * e()
  d$yB <- (d$za + d$x3) * e(); d$zc <- (0.5 * d$za + d$x3) * e()
  d$yC <- (d$zb + d$zc) * e(); d$yC2 <- (0.2 * d$zb + 2 * d$zc) * e()
  d
}
# za is used by one node, zb by two
mixed_net <- function() {
  network(node("A", inputs = c("x1", "x2"), z_out = c("za", "zb")),
          node("B", inputs = "x3", z_in = c("za", "zb"), outputs = "yB", z_out = "zc"),
          node("C", z_in = c("zb", "zc"), outputs = c("yC", "yC2")))
}

test_that("bounds hold on a mixed network for every order of priority", {
  d <- mixed()
  cases <- list(list("classical", "crs", "input"), list("additive", "crs", "input"),
                list("additive", "vrs", "input"), list("additive", "vrs", "output"))
  for (cs in cases) {
    r <- ndea(d, mixed_net(), model = cs[[1]], rts = cs[[2]], orientation = cs[[3]],
              link = if (cs[[1]] == "classical") "disposable" else "free",
              min_share = if (cs[[1]] == "classical") 0 else 0.1)
    expect_true(all(r$efficiency$system > 0 & r$efficiency$system <= 1 + 1e-8))
    for (first in c("A", "B", "C")) {
      e <- node_efficiency(r, priority = first)
      s <- as.matrix(e$efficiency[c("A", "B", "C")])
      # a score is missing only if the node never has weight
      expect_identical(unname(is.na(s)), unname(is.na(e$upper)))
      if (cs[[1]] == "additive") {
        expect_false(anyNA(s))
        expect_true(all(e$shares >= 0.1 - 1e-6))
      }
      expect_true(all(s <= 1 + 1e-6, na.rm = TRUE))
      expect_true(all(s >= e$lower - 1e-5 & s <= e$upper + 1e-5, na.rm = TRUE))
      expect_equal(unname(s[, first]), unname(e$upper[, first]), tolerance = 1e-5)
      if (cs[[1]] == "additive") {
        agg <- if (cs[[3]] == "input") rowSums(e$shares * s) else 1 / rowSums(e$shares / s)
        expect_equal(unname(agg), r$efficiency$system, tolerance = 1e-5)
      }
    }
  }
})

test_that("classical: product form on a three-node chain", {
  set.seed(3); n <- 20
  f <- function() exp(-abs(rnorm(n, 0, .25)))
  d <- data.frame(x1 = runif(n, 10, 100), x2 = runif(n, 10, 100))
  d$a1 <- (d$x1 + d$x2) * f(); d$a2 <- (d$x1 + 2 * d$x2) * f()
  d$b1 <- (d$a1 + d$a2) * f(); d$b2 <- (2 * d$a1 + d$a2) * f()
  d$y <- (d$b1 + d$b2) * f()
  net <- network(node("A", inputs = c("x1", "x2"), z_out = c("a1", "a2")),
                 node("B", z_in = c("a1", "a2"), z_out = c("b1", "b2")),
                 node("C", z_in = c("b1", "b2"), outputs = "y"))
  e <- node_efficiency(ndea(d, net))
  expect_equal(e$efficiency$system, with(e$efficiency, A * B * C), tolerance = 1e-6)
})

test_that("additive: CRS does not depend on orientation, VRS >= CRS, units do not matter", {
  d <- mixed(); net <- mixed_net()
  sc <- function(dat = d, ...) ndea(dat, net, model = "additive", ...)$efficiency$system
  expect_equal(sc(), sc(orientation = "output"), tolerance = 1e-8)
  for (o in c("input", "output")) expect_true(all(sc(rts = "vrs", orientation = o) >= sc() - 1e-8))
  d2 <- d; d2$x1 <- d2$x1 * 1e4; d2$zb <- d2$zb / 1e3; d2$yC <- d2$yC * 7
  expect_equal(sc(), sc(d2), tolerance = 1e-6)
})

test_that("classical: disposable <= free; NA where only a negative price supports the score", {
  d <- mixed(); net <- mixed_net()
  free <- ndea(d, net, link = "free"); disp <- ndea(d, net)
  gap <- free$efficiency$system - disp$efficiency$system
  expect_true(all(gap >= -1e-8))
  expect_true(any(gap > 1e-4))
  expect_warning(e <- node_efficiency(free), "non-negative prices")
  expect_true(all(is.na(e$upper[gap > 1e-6, ])))
  expect_true(all(rowSums(!is.na(e$upper[gap <= 1e-6, ])) > 0))
  expect_error(ndea(d, net, link = "fixed"), "fixed_intermediate")
  expect_error(ndea(d, net, model = "sbm", link = "disposable"), "not available")
})

test_that("validation and methods", {
  d <- mixed(); net <- mixed_net()
  expect_error(node_efficiency(1), "ndea")
  expect_error(node_efficiency(ndea(d, net, model = "fixed_intermediate")), "only")
  expect_error(node_efficiency(ndea(d, net, rts = "vrs")), "CRS only")
  expect_error(node_efficiency(ndea(d, net), priority = "Z"), "distinct node names")
  expect_error(node_efficiency(ndea(d, net), priority = c("A", "A")), "distinct")
  e <- node_efficiency(ndea(d, net), priority = "C")
  expect_identical(e$priority, c("C", "A", "B"))
  expect_output(print(e), "C > A > B")
  expect_s3_class(as.data.frame(e), "data.frame")
  expect_output(print(ndea(d, net, model = "additive")), "additive")
})

test_that("print counts nodes without weight as undefined, not as not unique", {
  net <- network(node("g", inputs = "labor1", z_out = "link12"),
                 node("t", inputs = "labor2", z_in = "link12", outputs = "large", z_out = "link23"),
                 node("d", inputs = "labor3", z_in = "link23", outputs = "small"))
  e <- node_efficiency(ndea(power_companies, net))
  expect_true(anyNA(e$unique))
  expect_output(print(e), paste("Not unique for", sum(rowSums(!e$unique, na.rm = TRUE) > 0), "of 10 DMUs"))
})
