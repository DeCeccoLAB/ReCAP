test_that("js_similarity returns 1 for identical distributions", {
  p <- c(A = 0.5, B = 0.5)

  res <- js_similarity(p, p)

  expect_equal(res, 1)
})

test_that("js_similarity is symmetric", {
  p <- c(A = 0.8, B = 0.2)
  q <- c(A = 0.3, B = 0.7)

  expect_equal(
    js_similarity(p, q),
    js_similarity(q, p),
    tolerance = 1e-12
  )
})

test_that("js_similarity returns value between 0 and 1", {
  p <- c(A = 1, B = 0)
  q <- c(A = 0, B = 1)

  res <- js_similarity(p, q)

  expect_true(is.numeric(res))
  expect_length(res, 1)
  expect_gte(res, 0)
  expect_lte(res, 1)
})

test_that("js_similarity handles zero probabilities", {
  p <- c(A = 1, B = 0, C = 0)
  q <- c(A = 0.5, B = 0.5, C = 0)

  res <- js_similarity(p, q)

  expect_true(is.numeric(res))
  expect_false(is.na(res))
  expect_gte(res, 0)
  expect_lte(res, 1)
})

test_that("js_similarity returns NA if p contains missing values", {
  p <- c(A = 0.5, B = NA)
  q <- c(A = 0.5, B = 0.5)

  expect_true(is.na(js_similarity(p, q)))
})

test_that("js_similarity returns NA if q contains missing values", {
  p <- c(A = 0.5, B = 0.5)
  q <- c(A = 0.5, B = NA)

  expect_true(is.na(js_similarity(p, q)))
})

test_that("js_similarity gives expected value for known distributions", {
  p <- c(A = 0.5, B = 0.5)
  q <- c(A = 0.8, B = 0.2)

  m <- (p + q) / 2

  kl_pm <- sum(p * log(p / m))
  kl_qm <- sum(q * log(q / m))
  expected <- 1 - sqrt((kl_pm + kl_qm) / 2)

  expect_equal(
    js_similarity(p, q),
    expected,
    tolerance = 1e-12
  )
})

test_that("js_similarity decreases for more different distributions", {
  p <- c(A = 0.5, B = 0.5)
  q_close <- c(A = 0.6, B = 0.4)
  q_far <- c(A = 1, B = 0)

  expect_gt(
    js_similarity(p, q_close),
    js_similarity(p, q_far)
  )
})
