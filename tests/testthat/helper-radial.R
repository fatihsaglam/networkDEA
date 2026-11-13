# Independent stand-alone radial (CCR/BCC) envelopment model used as a test oracle.
radial_env <- function(X, Y, o, rts, orientation) {
  n <- nrow(X); m <- ncol(X); s <- ncol(Y)
  obj <- c(1, rep(0, n))
  if (orientation == "input") {
    A <- rbind(cbind(-X[o, ], t(X)), cbind(0, t(Y)))
    rhs <- c(rep(0, m), Y[o, ]); sense <- "min"
  } else {
    A <- rbind(cbind(0, t(X)), cbind(-Y[o, ], t(Y)))
    rhs <- c(X[o, ], rep(0, s)); sense <- "max"
  }
  dir <- c(rep("<=", m), rep(">=", s))
  if (rts == "vrs") { A <- rbind(A, c(0, rep(1, n))); dir <- c(dir, "="); rhs <- c(rhs, 1) }
  r <- lpSolve::lp(sense, obj, A, dir, rhs)
  if (orientation == "input") r$objval else 1 / r$objval
}

# Independent two-stage classical (rigid synergy) model, manual 9.26.
rigid_two_stage <- function(X, Z, Y, o, orientation, rts = "crs") {
  n <- nrow(X); m <- ncol(X); k <- ncol(Z); s <- ncol(Y)
  nv <- 1 + 2 * n; i1 <- 1 + seq_len(n); i2 <- 1 + n + seq_len(n)
  Ax <- matrix(0, m, nv); Ax[, i1] <- t(X)
  Az <- matrix(0, k, nv); Az[, i1] <- t(Z); Az[, i2] <- -t(Z)
  Ay <- matrix(0, s, nv); Ay[, i2] <- t(Y)
  if (orientation == "input") { Ax[, 1] <- -X[o, ]; rhs <- c(rep(0, m + k), Y[o, ]); sense <- "min" }
  else { Ay[, 1] <- -Y[o, ]; rhs <- c(X[o, ], rep(0, k + s)); sense <- "max" }
  A <- rbind(Ax, Az, Ay); dir <- c(rep("<=", m), rep("=", k), rep(">=", s))
  if (rts == "vrs") {
    for (i in list(i1, i2)) { r1 <- numeric(nv); r1[i] <- 1; A <- rbind(A, r1); dir <- c(dir, "="); rhs <- c(rhs, 1) }
  }
  r <- lpSolve::lp(sense, c(1, rep(0, nv - 1)), A, dir, rhs)
  if (orientation == "input") r$objval else 1 / r$objval
}
