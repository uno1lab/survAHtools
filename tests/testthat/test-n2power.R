test_that("n2power mode 3 (rate + period) returns the expected structure and power", {
  out <- n2power(acc_rate = 200, acc_period = 3, tot_time = 4, tau = 3,
                 shape0 = 1, scale0 = 1 / 0.34657,
                 shape1 = 1, scale1 = 1 / 0.24260,
                 shapeC = 1, scaleC = 1 / 0.03046,
                 p1 = 0.5, one_sided_alpha = 0.025)

  expect_s3_class(out, "n2power")
  expect_equal(out$acc_number, 600)                 # ceiling(200 * 3)
  expect_equal(dim(out$result1), c(2, 3))
  expect_equal(dim(out$result2), c(2, 1))
  expect_true(as.numeric(out$power_ratio) > 0 && as.numeric(out$power_ratio) < 1)
  expect_equal(as.numeric(out$power_ratio), 0.8032, tolerance = 1e-2)
})

test_that("n2power requires exactly two accrual parameters", {
  base <- list(tot_time = 4, tau = 3, scale0 = 1 / 0.34657, scale1 = 1 / 0.24260)

  # all three supplied
  expect_error(
    do.call(n2power, c(base, list(acc_rate = 200, acc_period = 3, acc_number = 600))),
    "exactly two"
  )
  # only one supplied
  expect_error(
    do.call(n2power, c(base, list(acc_rate = 200))),
    "exactly two"
  )
  # none supplied
  expect_error(do.call(n2power, base), "exactly two")
})

test_that("n2power requires tot_time and tau", {
  expect_error(
    n2power(acc_rate = 200, acc_period = 3, tau = 3,
            scale0 = 1 / 0.34657, scale1 = 1 / 0.24260),
    "'tot_time' and 'tau' must be specified"
  )
  expect_error(
    n2power(acc_rate = 200, acc_period = 3, tot_time = 4,
            scale0 = 1 / 0.34657, scale1 = 1 / 0.24260),
    "'tot_time' and 'tau' must be specified"
  )
})
