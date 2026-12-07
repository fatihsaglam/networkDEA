# Published results, printed to three decimals (some to fewer).
tol3 <- 0.00051
expect_published <- function(actual, published, tol = tol3) {
  expect_lt(max(abs(unname(as.matrix(actual)) - unname(as.matrix(published)))), tol)
}

insurance_net <- function() {
  network(node("s1", inputs = c("operation", "insurance"), z_out = c("direct", "reinsurance")),
          node("s2", z_in = c("direct", "reinsurance"), outputs = c("underwriting", "investment")))
}
power_net <- function() {
  network(node("d1", inputs = "labor1", z_out = "link12"),
          node("d2", inputs = "labor2", z_in = "link12", outputs = "large", z_out = "link23"),
          node("d3", inputs = "labor3", z_in = "link23", outputs = "small"))
}
w <- c(0.4, 0.2, 0.4)
cols <- c("system", "d1", "d2", "d3")

test_that("classical model reproduces Kao and Hwang (2008)", {
  pub <- c(.699, .625, .690, .304, .767, .390, .277, .275, .223, .466, .164, .760,
           .208, .289, .614, .320, .360, .259, .411, .547, .201, .590, .420, .135)
  for (o in c("input", "output")) {
    expect_published(ndea(taiwan_insurance, insurance_net(), orientation = o)$efficiency$system, pub)
  }
})

test_that("sbm, fixed links, VRS reproduces Tone and Tsutsui (2009), Table 3", {
  pub <- rbind(c(.478, .633, .339, .393), c(.739, .349, 1, 1), c(.968, 1, 1, .919),
               c(.719, .297, 1, 1), c(.456, .263, 1, .377), c(.719, 1, .403, .596),
               c(.947, 1, 1, .868), c(.969, .922, 1, 1), c(.832, 1, 1, .581),
               c(.590, .288, .377, 1))
  r <- ndea(power_companies, power_net(), model = "sbm", rts = "vrs", link = "fixed", omega = w)
  expect_published(r$efficiency$system, pub[, 1])
  # d1 of B (0.34848) and J (0.28745) are printed as .349 and .288: the printed
  # data are themselves rounded to three decimals
  expect_published(r$efficiency[cols], pub, tol = 0.0006)
  expect_equal(r$targets$z[, c("link12", "link23")],
               as.matrix(power_companies[c("link12", "link23")]), tolerance = 1e-7)
})

test_that("sbm, free links, VRS reproduces Tone and Tsutsui (2009), Table 4", {
  pub <- rbind(c(.385, .383, .383, .389), c(.433, .260, .341, .652), c(.968, 1, 1, .919),
               c(.719, .297, 1, 1), c(.456, .263, 1, .377), c(.484, .406, .420, .593),
               c(.778, .712, .740, .863), c(.969, .922, 1, 1), c(.832, 1, 1, .581),
               c(.506, .271, .338, .825))
  link <- cbind(c(.836, .836, .836, .869, .693, .836, .836, .756, 1.191, .821),
                c(.355, .207, .207, .516, .407, .267, .254, .103, .402, .188))
  r <- ndea(power_companies, power_net(), model = "sbm", rts = "vrs", link = "free", omega = w)
  expect_published(r$efficiency[cols], pub)
  expect_published(r$targets$z[, c("link12", "link23")], link)
})

test_that("sbm, free links, CRS reproduces Tone and Tsutsui (2009), Tables 5 to 7", {
  d <- data.frame(labor1 = c(3, 14, 16, 19), labor2 = c(10, 1, 2, 0.5), large = c(2, 1, 2, 2),
                  labor3 = c(5, 5, 11, 7), small = c(2, 5, 4, 4),
                  link12 = c(8, 9, 7, 11), link23 = c(2, 5, 4, 4), row.names = c("K", "L", "M", "N"))
  pub <- rbind(c(.710, .875, .2, .8), c(.672, .368, .625, 1), c(.299, .258, .25, .364),
               c(.515, .217, 1, .571))
  r <- ndea(d, power_net(), model = "sbm", rts = "crs", link = "free", omega = w)
  expect_published(r$efficiency[cols], pub)
  expect_published(r$targets$x[, "labor1"], c(2.625, 5.156, 4.125, 4.125))
})
