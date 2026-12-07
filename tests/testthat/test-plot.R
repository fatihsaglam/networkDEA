local_device <- function(width = 7, height = 5, env = parent.frame()) {
  f <- tempfile(fileext = ".pdf")
  grDevices::pdf(f, width = width, height = height)
  withr_defer <- function() { grDevices::dev.off(); unlink(f) }
  do.call(on.exit, list(as.call(list(withr_defer)), add = TRUE), envir = env)
}
chain <- function() {
  network(node("d1", inputs = "labor1", z_out = "link12"),
          node("d2", inputs = "labor2", z_in = "link12", outputs = "large", z_out = "link23"),
          node("d3", inputs = "labor3", z_in = "link23", outputs = "small"))
}

test_that("nodes are placed in the direction of the flow, whatever their order", {
  local_device()
  p <- plot(chain())
  expect_true(all(diff(p$x) > 0))
  expect_equal(diff(range(p$y)), 0)
  nd <- unname(chain()$nodes)
  q <- plot(do.call(network, nd[c(3, 1, 2)]))
  expect_equal(q$x[match(p$node, q$node)], p$x)
  # parallel nodes share a column; a link that skips it does not add a node
  m <- plot(network(node("A", inputs = "x", z_out = c("z1", "z2", "z5")),
                    node("B", z_in = "z1", z_out = "z3"), node("C", z_in = "z2", z_out = "z4"),
                    node("D", z_in = c("z3", "z4", "z5"), outputs = "y")))
  expect_equal(nrow(m), 4)
  expect_equal(m$x[2], m$x[3])
  expect_gt(abs(m$y[2] - m$y[3]), 0.1)
})

test_that("feedback links and self-links can be drawn", {
  local_device()
  p <- plot(network(node("make", inputs = "x1", z_in = "scrap", z_out = "goods"),
                    node("sell", z_in = "goods", z_out = "used", outputs = "y"),
                    node("recycle", z_in = c("used", "rest"), z_out = c("scrap", "rest"))))
  expect_true(all(diff(p$x) > 0))
})

test_that("the diagram is reduced to fit a small device", {
  local_device(2, 1.5)
  p <- plot(chain())
  expect_true(all(p$x > 0 & p$x < 2 & p$y > 0 & p$y < 1.5))
})

test_that("graphical parameters are restored", {
  local_device()
  old <- par("mar")
  plot(chain(), main = "title")
  expect_equal(par("mar"), old)
})

test_that("results are drawn with the right scores", {
  local_device()
  r <- ndea(power_companies, chain(), model = "sbm", rts = "vrs")
  k <- c("d1", "d2", "d3")
  expect_equal(plot(r, dmu = "B")$score, unlist(r$efficiency[2, k], use.names = FALSE))
  expect_equal(plot(r)$score, unname(colMeans(r$efficiency[k])))
  cl <- ndea(power_companies, chain())
  expect_true(all(is.na(plot(cl)$score)))
  ne <- node_efficiency(cl)
  expect_equal(plot(ne, dmu = "C")$score, unlist(ne$efficiency[3, k], use.names = FALSE))
  d <- rbind(cbind(id = rownames(power_companies), t = 1, power_companies),
             cbind(id = rownames(power_companies), t = 2, power_companies * 1.1))
  dy <- ndea_dynamic(d, chain(), "id", "t", rts = "vrs")
  expect_equal(plot(dy, dmu = "B")$score, unname(dy$nodes["B", ]))
  expect_equal(plot(dy, dmu = "B", period = 2)$score, unname(dy$period_nodes["B", , "2"]))
  expect_error(plot(dy, period = 3), "period")
  expect_error(plot(r, dmu = "Z"), "dmu")
  expect_error(plot(chain(), scores = c(d1 = 2)), "scores")
  expect_error(plot(chain(), scores = c(0.1, 0.2, 0.3)), "scores")
})

test_that("a dynamic model with a single node can be drawn", {
  local_device()
  d <- data.frame(id = rep(1:4, 2), t = rep(1:2, each = 4), x = c(2, 3, 4, 5, 2, 4, 4, 6),
                  y = c(1, 2, 2, 3, 2, 2, 3, 3), k = 1:8)
  r <- ndea_dynamic(d, node("all", inputs = "x", outputs = "y", carry = c(k = "free")), "id", "t")
  expect_equal(plot(r, dmu = 2)$score, unname(r$nodes["2", 1]))
  expect_equal(plot(r, dmu = 2, period = 1)$score, unname(r$period_nodes["2", 1, "1"]))
})
