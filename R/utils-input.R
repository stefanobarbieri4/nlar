is_matrix <- function(A) {
  (inherits(A, "matrix") && is.numeric(A)) || (inherits(A, "Matrix"))
}

is_square <- function(A) {
  nrow(A) == ncol(A)
}
