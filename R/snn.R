# Preserve the historical overlap coefficient while avoiding a dense all-pairs
# denominator. Only entries on the candidate edges can have nonzero weights.
#' @keywords internal
sharedNeighborOverlap <- function(m1, m2, edges) {
  x <- as(as(as((m1 %*% m2) * edges, "dMatrix"), "generalMatrix"), "CsparseMatrix")
  rows <- x@i + 1L
  cols <- rep.int(seq_len(ncol(x)), diff(x@p))
  x@x <- x@x / pmax(pmin(Matrix::rowSums(m1)[rows], Matrix::colSums(m2)[cols]), 1)
  return(x)
}

#' @keywords internal
rescaleSnnWeights <- function(weights, probs) {
  if (is.null(probs) || length(weights) == 0L) return(weights)
  q <- stats::quantile(weights, probs=probs, names=FALSE)
  if (q[2] == q[1]) return(as.numeric(weights > 0 & weights >= q[2]))
  return(pmax(0, pmin(1, (weights-q[1]) / (q[2]-q[1]))))
}
