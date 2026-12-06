#' Find the lower and upper bandwidth of a matrix
#'
#' @param A matrix. The matrix (e.g. `base` or `Matrix`) for which you wish to
#'   calculate the bandwidth.
#'
#' @details The bandwidth of a matrix \eqn{A} is the smallest non-negative
#'   integer \eqn{k} such that \eqn{a_{i, j} = 0} for \eqn{|i- j| > k}.
#'
#'   \itemize{
#'     \item The `lower` bandwidth is the smallest \eqn{k_1 \ge 0} such that
#'       \eqn{a_{i, j} = 0} if \eqn{j < i - k_1}.
#'
#'     \item The `upper` bandwidth is the smallest \eqn{k_2 \ge 0} such that
#'       \eqn{a_{i, j} = 0} if \eqn{j > i + k_2}.
#'
#'   }
#'
#' The bandwidth gives information on the sparsity of the matrix - for example,
#' if \eqn{k_1 = k_2 = 0}, then the matrix is diagonal; if instead
#' \eqn{k_1 = 0, k_2 = n-1}, then the matrix is an upper triangular matrix,
#' \eqn{R}. This can then be used to find an optimal solver.
#'
#' @returns named list. The integer values of the `lower` and `upper` bandwidth.
#'
#' @examples
#'
#' m1 <- Matrix::Matrix(
#'   c(
#'     1, 2, 0,
#'     2, -5, 6,
#'     0, 6 , 5
#'   ),
#'   nrow = 3,
#'   ncol = 3
#' )
#'
#' bandwidth(m1)
#'
#' m2 <- diag(1:5)
#'
#' bandwidth(m2)
#'
#' @export
bandwidth <- function(A) {
  UseMethod("bandwidth")
}

#' @export
bandwidth.sparseMatrix <- function(A) {

  A <- A |>
    methods::as("CsparseMatrix") |>
    methods::as("generalMatrix") |>
    methods::as("dMatrix") |>
    Matrix::drop0()

  d <- A@i + 1L - rep(seq_len(ncol(A)), diff(A@p))

  list(
    lower = max(0L, d),
    upper = max(0L, -d)
  )

}

bandwidth_dense <- function(A) {

  n <- nrow(A)
  nz0 <- which(A != 0) - 1L
  d <- nz0 %% n - nz0 %/% n

  list(
    lower = max(0L, d),
    upper = max(0L, -d)
  )

}

#' @export
bandwidth.denseMatrix <- function(A) {
  bandwidth_dense(as.matrix(A))
}

#' @export
bandwidth.matrix <- function(A) {
  bandwidth_dense(A)
}
