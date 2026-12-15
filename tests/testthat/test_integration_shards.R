test_that("feature shards preserve ordered anchor pairs and stored zeros", {
  a <- Matrix::Matrix(matrix(1:30, 5), sparse = TRUE)
  b <- a
  b[, 3] <- 0
  a@x[1] <- 0
  dimnames(a) <- list(letters[1:5], NULL)
  dimnames(b) <- list(LETTERS[1:5], NULL)
  i <- c('e', 'a', 'a', 'd', 'e')
  j <- c('B', 'C', 'B', 'A', 'B')
  # Widths 1, 4, 5 and the exact direct-path boundary (2 * 5 * 6).
  for (limit in c(10, 40, 59, 60)) {
    actual <- SubtractAnchorPairs(a, b, i, j, triplet.limit = limit)
    expect_true(identical(actual, b[j, ] - a[i, ], num.eq = FALSE))
  }
  expect_error(SubtractAnchorPairs(a, b, i, j, 9), 'single feature')
})

test_that("large sparse dimensions trigger automatic sharding without integer overflow", {
  # More than INT_MAX potential triplets, but only two stored entries per input.
  a <- Matrix::sparseMatrix(i = c(1, 50000), j = c(1, 22000), x = c(2, 3),
                            dims = c(50000, 22000))
  b <- a * 2
  rows <- seq_len(nrow(a))
  expect_identical(SubtractAnchorPairs(a, b, rows, rows), b - a)
})

test_that("invalid selectors, shapes and index budgets cannot bypass shard bounds", {
  a <- Matrix::Matrix(matrix(1:12, 3), sparse = TRUE)
  expect_error(SubtractAnchorPairs(a, a[, 1:3], 1:3, 1:3), 'matching')
  expect_error(SubtractAnchorPairs(a, a, 1, 1:3), 'paired')
  for (bad in list(-1, TRUE, 0, 1.5, 4, NA_integer_, 'missing')) {
    expect_error(SubtractAnchorPairs(a, a, bad, bad), 'positive row')
  }
  for (limit in c(6, 24)) {
    expect_error(SubtractAnchorPairs(a, a, 1:3, 1:3, limit, 11), 'final integration')
    expect_identical(SubtractAnchorPairs(a, a, 1:3, 1:3, limit, 12), a - a)
  }
  for (bad in list(-1, NA, Inf, 1:2, 1.5, 2^31)) {
    expect_error(SubtractAnchorPairs(a, a, 1, 1, bad), 'limit')
  }
})

test_that("CSC assembly preserves metadata, special values and empty dimensions", {
  a <- Matrix::Matrix(matrix(c(1, 0, 3, 0, 0, 0, 4, 5, 6, 7, 8, 9), 3), sparse = TRUE)
  b <- a
  b@x[1:5] <- c(NA_real_, NaN, Inf, -Inf, -0.0)
  labels <- list(cell = letters[1:3], gene = c(k1 = 'a', k2 = 'b', k3 = 'b', k4 = 'd'))
  for (side in c('left', 'right', 'neither', 'both')) {
    dimnames(a) <- if (side %in% c('left', 'both')) labels else list(NULL, NULL)
    dimnames(b) <- if (side %in% c('right', 'both')) labels else list(NULL, NULL)
    for (rows in list(integer(), 2L, c(3L, 1L, 3L))) {
      actual <- SubtractAnchorPairs(a, b, rows, rows, 2 * length(rows))
      expected <- b[rows, , drop = FALSE] - a[rows, , drop = FALSE]
      expect_true(identical(actual, expected, num.eq = FALSE))
      expect_true(validObject(actual))
    }
  }
  for (cols in list(integer(), 1L, 2L, rep(2L, 25))) {
    x <- a[, cols, drop = FALSE]
    expect_identical(SubtractAnchorPairs(x, x, 1:3, 1:3, 6), x - x)
  }
  dense <- as.matrix(a)
  expect_identical(SubtractAnchorPairs(dense, dense, 1:3, 1:3, 1), dense[1:3, ] - dense[1:3, ])
})
