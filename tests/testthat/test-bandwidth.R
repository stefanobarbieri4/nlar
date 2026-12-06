test_that("diagonal matrices have bandwidth (0, 0)", {

  dense <- diag(1:5)
  sparse <- Matrix::Diagonal(500)

  expect_identical(bandwidth(dense), list(lower = 0L, upper = 0L))
  expect_identical(bandwidth(sparse), list(lower = 0L, upper = 0L))

})

test_that("tridiagonal matrices have bandwidth (1, 1)", {

  sparse <- Matrix::bandSparse(
    n = 10,
    k = (-1):1,
    diagonals = list(
      rep(1, 9),
      rep(2, 10),
      rep(3, 9)
    )
  )

  dense <- as.matrix(sparse)
  dense_matrix <- Matrix::Matrix(dense, sparse = FALSE)

  expect_identical(bandwidth(sparse), list(lower = 1L, upper = 1L))
  expect_identical(bandwidth(dense), list(lower = 1L, upper = 1L))
  expect_identical(bandwidth(dense_matrix), list(lower = 1L, upper = 1L))

})

test_that("lower and upper bandwidths are not swapped", {

  sparse <- Matrix::bandSparse(
    n = 10,
    k = (-2):1,
    diagonals = list(
      rep(1, 8),
      rep(2, 9),
      rep(3, 10),
      rep(4, 9)
    )
  )

  dense <- as.matrix(sparse)

  expect_identical(bandwidth(sparse), list(lower = 2L, upper = 1L))
  expect_identical(bandwidth(dense), list(lower = 2L, upper = 1L))

})

test_that("triangular and full matrices span the whole matrix", {

  n <- 10L

  full <- matrix(1, nrow = n, ncol = n)

  lower_tri <- full
  lower_tri[upper.tri(lower_tri)] <- 0

  upper_tri <- full
  upper_tri[lower.tri(upper_tri)] <- 0

  expect_identical(bandwidth(full), list(lower = n - 1L, upper = n - 1L))
  expect_identical(bandwidth(lower_tri), list(lower = n - 1L, upper = 0L))
  expect_identical(bandwidth(upper_tri), list(lower = 0L, upper = n - 1L))

})

test_that("upper Hessenberg matrices have lower bandwidth 1", {

  n <- 6L

  hessenberg <- matrix(1, nrow = n, ncol = n)
  hessenberg[row(hessenberg) - col(hessenberg) > 1] <- 0

  expect_identical(bandwidth(hessenberg), list(lower = 1L, upper = n - 1L))

})

test_that("symmetric storage counts both triangles", {

  sparse <- Matrix::bandSparse(
    n = 6,
    k = 0:2,
    diagonals = list(
      rep(1, 6),
      rep(2, 5),
      rep(3, 4)
    )
  ) |>
    Matrix::forceSymmetric()

  dense <- Matrix::Matrix(
    c(
      1, 2, 0,
      2, -5, 6,
      0, 6, 5
    ),
    nrow = 3,
    ncol = 3
  )

  expect_s4_class(sparse, "dsCMatrix")
  expect_s4_class(dense, "dsyMatrix")

  expect_identical(bandwidth(sparse), list(lower = 2L, upper = 2L))
  expect_identical(bandwidth(dense), list(lower = 1L, upper = 1L))

})

test_that("explicitly stored zeros are ignored", {

  sparse <- Matrix::sparseMatrix(
    i = c(1, 2, 5),
    j = c(1, 2, 1),
    x = c(1, 1, 0),
    dims = c(5, 5)
  )

  expect_identical(length(sparse@x), 3L) # the zero really is stored
  expect_identical(bandwidth(sparse), list(lower = 0L, upper = 0L))

})

test_that("triplet and pattern matrices are supported", {

  sparse <- Matrix::bandSparse(
    n = 5,
    k = (-1):0,
    diagonals = list(
      rep(1, 4),
      rep(2, 5)
    )
  )

  triplet <- methods::as(sparse, "TsparseMatrix")
  pattern <- methods::as(sparse, "nMatrix")

  expect_identical(bandwidth(triplet), list(lower = 1L, upper = 0L))
  expect_identical(bandwidth(pattern), list(lower = 1L, upper = 0L))

})

test_that("rectangular matrices are supported", {

  tall <- matrix(0, nrow = 6, ncol = 3)
  tall[6, 1] <- 1
  tall[1, 3] <- 1

  wide <- t(tall)

  expect_identical(bandwidth(tall), list(lower = 5L, upper = 2L))
  expect_identical(bandwidth(wide), list(lower = 2L, upper = 5L))

  expect_identical(
    bandwidth(Matrix::Matrix(tall, sparse = TRUE)),
    list(lower = 5L, upper = 2L)
  )

  expect_identical(
    bandwidth(Matrix::Matrix(wide, sparse = TRUE)),
    list(lower = 2L, upper = 5L)
  )

})

test_that("zero, 1 x 1 and empty matrices have bandwidth (0, 0)", {

  zero <- matrix(0, nrow = 3, ncol = 3)
  one_by_one <- matrix(7)
  empty <- matrix(numeric(), nrow = 0, ncol = 0)

  empty_sparse <- Matrix::sparseMatrix(
    i = integer(),
    j = integer(),
    x = numeric(),
    dims = c(0, 0)
  )

  expect_identical(bandwidth(zero), list(lower = 0L, upper = 0L))
  expect_identical(bandwidth(one_by_one), list(lower = 0L, upper = 0L))
  expect_identical(bandwidth(empty), list(lower = 0L, upper = 0L))
  expect_identical(bandwidth(empty_sparse), list(lower = 0L, upper = 0L))

})

test_that("dense and sparse methods agree", {

  set.seed(1)

  for (dims in list(c(8, 8), c(10, 4), c(4, 10))) {

    sparse <- Matrix::rsparsematrix(dims[[1]], dims[[2]], density = 0.3)
    dense <- as.matrix(sparse)

    expect_identical(bandwidth(sparse), bandwidth(dense))

  }

})

test_that("non-matrix input is an error", {

  expect_error(bandwidth(1:3))

})
