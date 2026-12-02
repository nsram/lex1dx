# 0.1.7 guarded numerical edge cases. Expected bounds and SSE are the optimum from exact
# rational enumeration of all partitions of the binary64 inputs.
pin <- function(x, k, bounds, sse, guarded, w = NULL, modes = c("exact", "tuned"),
                solvers = c("wilber", "ckmeans")) {
  for (m in modes) for (s in solvers) {
    r <- if (m == "tuned") cluster(x, k, mode = m, sig = 0, weights = w, solver = s)
         else cluster(x, k, mode = m, weights = w, solver = s)
    expect_identical(as.integer(r$bounds), as.integer(bounds), info = paste(m, s))
    # ratio to 1: expect_equal on a tiny SSE alone would fall back to an absolute 1e-12
    expect_equal(r$sse / sse, 1, tolerance = 1e-12, info = paste(m, s))
    expect_identical(r$guarded, guarded, info = paste(m, s))
    expect_true(r$solver_used %in% c("wilber", "ckmeans"))
  }
}

test_that("value guard pins (1e20, 1e10, 1e9, six-point, two-sided, eight-point, e12)", {
  pin(c(0, 1, 11, 1e20), 3L, c(0, 2, 3, 4), 0.5, TRUE)
  pin(c(0, 1, 4, 1e10), 3L, c(0, 2, 3, 4), 0.5, TRUE)
  pin(c(0, 1, 4, 1e9), 3L, c(0, 2, 3, 4), 0.5, TRUE)
  A <- 1e10
  pin(c(0, A, A + 1, A + 4, A + 4.5, A + 9), 4L, c(0, 1, 3, 5, 6), 0.625, TRUE)
  pin(c(-1e10, 0, 1, 4, 1e10), 4L, c(0, 1, 3, 4, 5), 0.5, TRUE)
  pin(c(0, 15, 19, 22, 23, 30, 43, 1e10), 3L, c(0, 5, 7, 8), 435.3, TRUE, modes = "tuned")
  pin(c(0, 1e12 + c(4, 15, 16, 22, 23, 36)), 3L, c(0, 1, 4, 7), 632 / 3, TRUE)
})

test_that("weighted pins (w1e14 both guards; zero and tiny weights: weight guard only)", {
  pin(c(0, 1, 3, 1e14), 3L, c(0, 2, 3, 4), 9.999999900000001e-05, TRUE, w = c(1e4, 1e-4, 1e-4, 1e4))
  pin(c(0, 5e7, 5e7 + 1), 1L, c(0, 3), 0.5, TRUE, w = c(0, 1, 1))
  pin(c(0, 1e8, 1e8 + 1, 2e8, 2e8 + 1), 2L, c(0, 3, 5), 1.0, TRUE, w = c(0, 1, 1, 1, 1))
  pin(c(0, 5e7, 5e7 + 1), 1L, c(0, 3), 0.5000000025000001, TRUE, w = c(1e-24, 1, 1))
  pin(c(0, 5e7, 5e7 + 1), 2L, c(0, 2, 3), 2.4999999999999996e-09, TRUE, w = c(1e-24, 1, 1))
})

test_that("regression A: underflowing scaled weight keeps the exact ckmeans optimum", {
  x <- c(-1e10, 7, 15, 18); w <- c(1, 1e160, 1e-200, 1)
  r <- cluster(x, 3L, mode = "exact", solver = "ckmeans", weights = w)
  expect_identical(r$candidate, 0L)
  expect_identical(as.integer(r$bounds), c(0L, 1L, 2L, 4L))
  expect_true(r$sse != 0)
  expect_equal(r$sse / 8.999999999999999e-200, 1, tolerance = 1e-12)
})

test_that("regression C: subnormal scaled weight, full ckmeans keeps Candidate 0", {
  # 7e-224 / 1e100 is the smallest subnormal. Rational: b=0,1,2,4 3.43e-222, b=0,1,3,4 4.48e-222.
  x <- c(-1e10, 7, 15, 22); w <- c(1, 1e100, 7e-224, 1)
  # scorer, no DP: k=1 on one bin (weight guard fires, SSE from the stable two-pass residual)
  r <- cluster(c(7, 15), 1L, weights = c(1e100, 7e-224))
  expect_true(r$guarded)
  expect_equal(r$sse / 4.48e-222, 1, tolerance = 1e-12)
  r <- cluster(c(15, 22), 1L, weights = c(7e-224, 1))
  expect_equal(r$sse / 3.43e-222, 1, tolerance = 1e-12)
  for (m in c("tuned", "exact")) {
    r <- cluster(x, 3L, mode = m, solver = "ckmeans", weights = w)
    expect_identical(r$candidate, 0L, info = m)
    expect_identical(as.integer(r$bounds), c(0L, 1L, 2L, 4L), info = m)
    expect_equal(r$sse / 3.43e-222, 1, tolerance = 1e-12, info = m)
  }
  pin(x, 3L, c(0, 1, 3, 4), 4.48e-222, TRUE, w = w, solvers = "wilber")
  # the ratio form rejects a wrong tiny SSE that an absolute 1e-12 would accept
  expect_false(isTRUE(all.equal(3.162020133383978e-222 / 3.43e-222, 1, tolerance = 1e-12)))
  expect_false(isTRUE(all.equal(0 / 9e-200, 1, tolerance = 1e-12)))
})

test_that("regression B: equal-SSE tie and a 1-ulp weight keep Candidate 0", {
  x <- c(-1e14, 12, 15, 16, 19)
  pin(x, 3L, c(0, 1, 4, 5), 12, TRUE, w = c(2, 1, 3, 3, 1), modes = "tuned")
  wu <- c(2, 1 - 2^-53, 3, 3, 1)
  pin(x, 3L, c(0, 1, 4, 5), 11.999999999999998, TRUE, w = wu, modes = "tuned")
  for (s in c("wilber", "ckmeans"))
    expect_identical(cluster(x, 3L, weights = wu, solver = s)$candidate, 0L)
})

test_that("no guard: 1e16 shift and [0,1,2]", {
  pin(1e16 + c(0, 2, 4, 8), 2L, c(0, 3, 4), 8, FALSE)
  pin(c(0, 1, 2), 2L, c(0, 2, 3), 0.5, FALSE, modes = "tuned")
  r <- cluster(sin((0:1999) * 0.37) * 100, 16L)
  expect_false(r$guarded)
  expect_identical(r$candidate, 0L)
})
