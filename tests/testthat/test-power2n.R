test_that("power2n mode 2 (period given) solves for the target power", {
  out <- power2n(power = 0.8, acc_period = 3, tot_time = 4, tau = 3,
                 shape0 = 1, scale0 = 1 / 0.34657,
                 shape1 = 1, scale1 = 1 / 0.24260,
                 shapeC = 1, scaleC = 1 / 0.03046,
                 p1 = 0.5, one_sided_alpha = 0.025, measure = "ratio")

  expect_s3_class(out, "n2power")
  expect_true(out$acc_rate > 0)
  expect_equal(as.numeric(out$power_ratio), 0.8, tolerance = 1e-2)
})

test_that("power2n result is consistent with n2power (round trip)", {
  solved <- power2n(power = 0.8, acc_period = 3, tot_time = 4, tau = 3,
                    scale0 = 1 / 0.34657, scale1 = 1 / 0.24260,
                    scaleC = 1 / 0.03046, measure = "ratio")

  back <- n2power(acc_rate = solved$acc_rate, acc_period = 3, tot_time = 4, tau = 3,
                  scale0 = 1 / 0.34657, scale1 = 1 / 0.24260, scaleC = 1 / 0.03046)

  expect_equal(as.numeric(back$power_ratio), as.numeric(solved$power_ratio),
               tolerance = 1e-2)
})

test_that("power2n requires power and exactly one of acc_rate / acc_period", {
  base <- list(power = 0.8, tot_time = 4, tau = 3,
               scale0 = 1 / 0.34657, scale1 = 1 / 0.24260)

  # neither acc_rate nor acc_period
  expect_error(do.call(power2n, base), "exactly one")
  # both acc_rate and acc_period
  expect_error(
    do.call(power2n, c(base, list(acc_rate = 200, acc_period = 3))),
    "exactly one"
  )
  # missing power
  expect_error(
    power2n(acc_period = 3, tot_time = 4, tau = 3,
            scale0 = 1 / 0.34657, scale1 = 1 / 0.24260),
    "'power' must be specified"
  )
})
