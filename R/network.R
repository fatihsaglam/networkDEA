#' Define a Node of a Network
#'
#' A node is one sub-process of a DMU. It consumes inputs and/or intermediate
#' products and produces final outputs and/or intermediate products. Variables
#' are referred to by the column names of the data frame passed to [ndea()].
#' An intermediate product links two nodes by appearing as `z_out` in the node
#' that produces it and as `z_in` in the node that consumes it.
#'
#' @param name Node name (a short label).
#' @param inputs Column names of the final inputs the node uses. An input that several
#'   nodes use together is listed in each of them and declared in [network()].
#' @param outputs Column names of the final outputs the node produces.
#' @param z_in Column names of the intermediate products the node consumes.
#' @param z_out Column names of the intermediate products the node produces.
#' @param carry Carry-overs from one period to the next, for [ndea_dynamic()] only:
#'   a named character vector whose names are column names and whose values are
#'   `"good"`, `"bad"`, `"free"` or `"fixed"`.
#' @param bad_outputs Column names of undesirable final outputs, such as emissions or
#'   bad loans, of which less is better. Slacks-based models only (`model = "sbm"` in
#'   [ndea()], and [ndea_dynamic()]).
#'
#' @return An object of class `"ndea_node"`.
#' @seealso [network()], [ndea()], [ndea_dynamic()]
#' @examples
#' node("A", inputs = c("labour", "capital"), z_out = "interim")
#' node("B", z_in = "interim", outputs = "sales")
#' node("plant", inputs = "coal", outputs = "power", bad_outputs = "co2")
#' @export
node <- function(name, inputs = character(), outputs = character(),
                 z_in = character(), z_out = character(),
                 carry = character(), bad_outputs = character()) {
  if (!is.character(name) || length(name) != 1L || !nzchar(name)) {
    stop("`name` must be a single non-empty string.", call. = FALSE)
  }
  nd <- list(name = name, inputs = as.character(inputs),
             outputs = as.character(outputs), z_in = as.character(z_in),
             z_out = as.character(z_out), carry = carry,
             bad_outputs = as.character(bad_outputs))
  if (length(carry) &&
      (!is.character(carry) || is.null(names(carry)) || any(!nzchar(names(carry))) ||
       anyDuplicated(names(carry)) || !all(carry %in% c("good", "bad", "free", "fixed")))) {
    stop("`carry` must be a named vector such as c(capital = \"free\"), with types ",
         "\"good\", \"bad\", \"free\" or \"fixed\".", call. = FALSE)
  }
  if (length(nd$inputs) + length(nd$z_in) == 0L) {
    stop("Node '", name, "' needs at least one input or incoming intermediate (`inputs` or `z_in`).",
         call. = FALSE)
  }
  if (length(nd$outputs) + length(nd$z_out) == 0L) {
    stop("Node '", name, "' needs at least one output or outgoing intermediate (`outputs` or `z_out`).",
         call. = FALSE)
  }
  structure(nd, class = "ndea_node")
}

#' @export
print.ndea_node <- function(x, ...) {
  f <- function(v) if (length(v)) paste(v, collapse = ", ") else "-"
  cat("Node '", x$name, "': inputs [", f(x$inputs), "], z_in [", f(x$z_in),
      "] -> outputs [", f(x$outputs), "], z_out [", f(x$z_out), "]",
      if (length(x$bad_outputs)) paste0(", bad outputs [", f(x$bad_outputs), "]"),
      if (length(x$carry)) paste0(", carry [", f(paste0(names(x$carry), " (", x$carry, ")")), "]"),
      "\n", sep = "")
  invisible(x)
}

#' Define a Network of Nodes
#'
#' Collects [node()] definitions into a network structure for [ndea()].
#'
#' Checks performed: node names are unique; a final input or output belongs to
#' only one node, except for inputs declared in `shared`; an intermediate that is
#' only produced or only consumed gives a warning.
#'
#' @section Shared inputs:
#' Some inputs, such as staff or buildings, serve several nodes and only their total
#' is known. List such an input in the `inputs` of every node that uses it and
#' declare it in `shared`. Each DMU divides it among these nodes in unknown
#' proportions that sum to one. The model chooses the proportions, for every DMU, in
#' favour of the evaluated DMU (Chen, Du, Sherman and Zhu, 2010), within the bounds
#' given in `shared`. Available for `model = "additive"` in [ndea()]. If the
#' division is known, use one column per node instead, which works with every model.
#'
#' @param ... [node()] objects.
#' @param shared Inputs shared by several nodes. Either a character vector of column
#'   names (proportions between 0 and 1), or a named list with one entry per shared
#'   input. An entry is itself a named list that gives, for some or all of the nodes,
#'   the lower and upper bound of the node's proportion, for example
#'   `list(staff = list(production = c(0.4, 0.6)))`.
#' @references
#' Chen, Y., Du, J., Sherman, H. D. and Zhu, J. (2010). DEA model with shared
#' resources and efficiency decomposition. *European Journal of Operational
#' Research*, 207(1), 339-349.
#'
#' @return An object of class `"ndea_network"`.
#' @seealso [node()], [ndea()]
#' @examples
#' net <- network(
#'   node("A", inputs = c("labour", "capital"), z_out = "interim"),
#'   node("B", z_in = "interim", outputs = "sales")
#' )
#' net
#'
#' # staff works for both nodes; A gets between 40 and 60 percent of it
#' network(
#'   node("A", inputs = c("capital", "staff"), z_out = "interim"),
#'   node("B", inputs = "staff", z_in = "interim", outputs = "sales"),
#'   shared = list(staff = list(A = c(0.4, 0.6)))
#' )
#' @export
network <- function(..., shared = NULL) {
  nodes <- list(...)
  if (length(nodes) < 2L) stop("A network needs at least two nodes.", call. = FALSE)
  if (!all(vapply(nodes, inherits, logical(1), "ndea_node"))) {
    stop("All arguments of `network()` must be created with `node()`.", call. = FALSE)
  }
  nms <- vapply(nodes, function(nd) nd$name, character(1))
  if (anyDuplicated(nms)) stop("Node names must be unique.", call. = FALSE)
  names(nodes) <- nms
  shared <- .shared_bounds(shared, nodes)
  fin <- unlist(lapply(nodes, function(nd) {
    c(setdiff(nd$inputs, names(shared)), nd$outputs, nd$bad_outputs)
  }))
  fin <- c(fin, names(shared))
  if (anyDuplicated(fin)) {
    stop("Final input/output variable(s) used by more than one node: ",
         paste(unique(fin[duplicated(fin)]), collapse = ", "),
         ". Declare inputs used by several nodes in `shared`.", call. = FALSE)
  }
  zin <- unlist(lapply(nodes, function(nd) nd$z_in))
  zout <- unlist(lapply(nodes, function(nd) nd$z_out))
  if (anyDuplicated(zout)) {
    stop("An intermediate is produced by more than one node: ",
         paste(unique(zout[duplicated(zout)]), collapse = ", "), call. = FALSE)
  }
  both_final <- intersect(fin, c(zin, zout))
  if (length(both_final)) {
    stop("Variable(s) used both as final and as intermediate: ",
         paste(both_final, collapse = ", "), call. = FALSE)
  }
  car <- unlist(lapply(unname(nodes), function(nd) names(nd$carry)))
  clash <- c(car[duplicated(car)], intersect(car, c(fin, zin, zout)))
  if (length(clash)) {
    stop("A carry-over must belong to one node and have no other role: ",
         paste(unique(clash), collapse = ", "), call. = FALSE)
  }
  lonely <- c(setdiff(zout, zin), setdiff(zin, zout))
  if (length(lonely)) {
    warning("Intermediate(s) not both produced and consumed within the network: ",
            paste(lonely, collapse = ", "), call. = FALSE)
  }
  structure(list(nodes = nodes, shared = shared), class = "ndea_network")
}

# Validates `shared`. Returns a named list: per shared input a matrix of bounds
# (one row per node that uses it, columns lower and upper).
.shared_bounds <- function(shared, nodes) {
  if (!length(shared)) return(list())
  if (is.character(shared)) shared <- stats::setNames(rep(list(list()), length(shared)), shared)
  if (!is.list(shared) || is.null(names(shared)) || any(!nzchar(names(shared))) ||
      anyDuplicated(names(shared))) {
    stop("`shared` must be a character vector or a named list with one entry per shared input.",
         call. = FALSE)
  }
  bad <- function(v, ...) stop("Shared input '", v, "': ", ..., call. = FALSE)
  Map(function(b, v) {
    use <- names(nodes)[vapply(nodes, function(nd) v %in% nd$inputs, logical(1))]
    if (length(use) < 2L) bad(v, "it must be listed in the `inputs` of at least two nodes.")
    B <- cbind(lower = rep(0, length(use)), upper = 1)
    rownames(B) <- use
    if (length(b) && (!is.list(b) || is.null(names(b)) || anyDuplicated(names(b)) ||
                      !all(names(b) %in% use))) {
      bad(v, "give the bounds as a list named by nodes that use it (", paste(use, collapse = ", "), ").")
    }
    for (k in names(b)) {
      x <- b[[k]]
      if (!is.numeric(x) || length(x) != 2L || anyNA(x) || x[1] < 0 || x[2] > 1 || x[1] > x[2]) {
        bad(v, "bounds must be two numbers, 0 <= lower <= upper <= 1.")
      }
      B[k, ] <- x
    }
    if (sum(B[, 1]) > 1 + 1e-9 || sum(B[, 2]) < 1 - 1e-9) {
      bad(v, "no proportions within these bounds sum to one.")
    }
    B
  }, shared, names(shared))
}

#' @export
print.ndea_network <- function(x, ...) {
  cat("Network with", length(x$nodes), "nodes\n")
  for (nd in x$nodes) print(nd)
  for (v in names(x$shared)) {
    B <- x$shared[[v]]
    cat("Shared input '", v, "': ", paste0(rownames(B), " [", format(B[, 1], trim = TRUE), ", ",
                                          format(B[, 2], trim = TRUE), "]", collapse = ", "), "\n", sep = "")
  }
  invisible(x)
}
