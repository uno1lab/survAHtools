test_that("ana_timing returns the expected object (tool 3)", {
  out <- ana_timing(example_present_data,
                    planned_acc_rate = 1, planned_acc_period = 300,
                    planned_acc_number = NULL, planned_tot_time = 400, tau = 200,
                    shape0 = 1, scale0 = 240, shape1 = 1, scale1 = 400,
                    shapeC = 1, scaleC = 1898.244,
                    p1 = 0.5, one_sided_alpha = 0.025, monitoring_tool = 3)

  expect_s3_class(out, "ana_timing")
  expect_equal(dim(out$result), c(3, 1))
  expect_equal(out$monitoring_tool, 3)
  expect_true(is.numeric(out$Y_target) && out$Y_target > 0)
  expect_true(out$planned_acc_period == 300)
  expect_true(out$tau == 200)
  # actual accrual period = last - first enrollment time
  expect_equal(out$actual_acc_period,
               max(example_present_data$enrollment_time) -
                 min(example_present_data$enrollment_time))
})

test_that("ana_timing validates its inputs", {
  pd <- example_present_data

  expect_error(
    ana_timing(NULL, planned_acc_rate = 1, planned_acc_period = 300,
               planned_tot_time = 400, tau = 200,
               scale0 = 240, scale1 = 400, scaleC = 1898.244, monitoring_tool = 1),
    "'present_data' must be specified"
  )
  expect_error(
    ana_timing(pd, planned_acc_rate = 1, planned_acc_period = 300,
               planned_tot_time = 400, tau = 200,
               scale0 = 240, scale1 = 400, scaleC = 1898.244, monitoring_tool = 4),
    "'monitoring_tool' must be 1, 2, or 3"
  )
  expect_error(
    ana_timing(pd[, c("enrollment_time", "study_time")],
               planned_acc_rate = 1, planned_acc_period = 300,
               planned_tot_time = 400, tau = 200,
               scale0 = 240, scale1 = 400, scaleC = 1898.244, monitoring_tool = 1),
    "must contain the columns"
  )
  expect_error(
    ana_timing(pd, planned_acc_rate = 1, planned_acc_period = 300,
               planned_tot_time = 400,
               scale0 = 240, scale1 = 400, scaleC = 1898.244, monitoring_tool = 1),
    "'tau' must be specified"
  )
})
