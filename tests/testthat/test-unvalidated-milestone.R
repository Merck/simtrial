test_that("milestone() returns z = -Inf when both arms lack a standard error", {
  # Both Kaplan-Meier curves drop to 0 before `ms_time`, so the standard
  # errors of both arms at `ms_time` are not available
  x <- data.frame(
    tte = c(5, 6, 7, 8, 9, 10),
    event = 1,
    treatment = rep(c("control", "experimental"), 3)
  )

  for (test_type in c("log-log", "naive")) {
    observed <- milestone(x, ms_time = 20, test_type = test_type)
    expect_identical(observed$method, "milestone")
    expect_identical(observed$parameter, 20)
    expect_identical(observed$estimate, NA_real_)
    expect_identical(observed$se, NA_real_)
    expect_identical(observed$z, -Inf)
  }
})
