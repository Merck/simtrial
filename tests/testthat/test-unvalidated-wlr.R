test_that("wlr() accepts tte_data and counting_process objects as input", {
  # cut_data_by_event()
  x <- sim_pw_surv(n = 300) |> cut_data_by_event(100)
  expect_s3_class(x, "tte_data")
  results_tte_data <- x |> wlr(weight = fh(0, 0.5))

  x <- x |> counting_process(arm = "experimental")
  expect_s3_class(x, "counting_process")
  results_counting_process <- x |> wlr(weight = fh(0, 0.5))

  expect_equal(results_tte_data, results_counting_process)

  # cut_data_by_date()
  x <- sim_pw_surv(n = 300) |> cut_data_by_date(cut_date = 300)
  expect_s3_class(x, "tte_data")
  results_tte_data <- x |> wlr(weight = fh(0, 0.5))

  x <- x |> counting_process(arm = "experimental")
  expect_s3_class(x, "counting_process")
  results_counting_process <- x |> wlr(weight = fh(0, 0.5))

  expect_equal(results_tte_data, results_counting_process)
})

test_that("wlr() rejects input object without proper columns", {
  x <- mtcars
  expect_error(
    wlr(x),
    'Input must have the columns "tte", "event", and "treatment"'
  )
})

test_that("wlr() accepts unclassed input object with proper columns", {
  # Users should be able to pass unclassed custom objects
  x <- sim_pw_surv(n = 300) |> cut_data_by_event(100)
  expected <- wlr(x, weight = fh(0, 0.5))
  class(x) <- "data.frame"
  observed <- wlr(x, weight = fh(0, 0.5))
  expect_equal(observed, expected)
})

test_that("wlr() uses argument ratio", {
  x <- data.frame(
    treatment = ifelse(ex1_delayed_effect$trt == 1, "experimental", "control"),
    stratum = rep("All", nrow(ex1_delayed_effect)),
    tte = ex1_delayed_effect$month,
    event = ex1_delayed_effect$evntd
  )
  wlr_w_ratio <- x |> wlr(weight = fh(rho = 0, gamma = 0.5), ratio = 2)
  wlr_wo_ratio <- x |> wlr(weight = fh(rho = 0, gamma = 0.5))
  expect_false(isTRUE(all.equal(wlr_w_ratio, wlr_wo_ratio)))
})

test_that("cut_data_by_date() and cut_data_by_event() return the same classes", {
  x <- sim_pw_surv(n = 300)
  data_by_event <- cut_data_by_event(x, 100)
  data_by_date <- cut_data_by_date(x, cut_date = 300)

  expect_identical(class(data_by_event), class(data_by_date))
})

test_that("wlr() formula argument can rename columns", {
  x <- sim_pw_surv(n = 300) |> cut_data_by_event(100)
  expected <- wlr(x, weight = fh(0, 0.5))

  # Rearrange and rename columns to simulate custom user data. Also remove class
  # "tte_data"
  y <- x[, rev(colnames(x))]
  colnames(y) <- toupper(colnames(y))
  class(y) <- "data.frame"

  observed <- wlr(y, weight = fh(0, 0.5), formula =  Surv(TTE, EVENT) ~ TREATMENT)

  # Sometimes info0 is off by ~2e-5
  expect_equal(observed, expected, tolerance = 1e-4)
})

test_that("wlr() accepts formula for unstratified design", {
  data("ex1_delayed_effect", package = "simtrial", envir = environment())
  ex1_delayed_effect$trt <- ifelse(
    ex1_delayed_effect$trt == 1,
    "experimental",
    "control"
  )

  # Use ex1_delayed_effect directly via the argument `formula`
  observed <- wlr(
    data = ex1_delayed_effect,
    formula = Surv(month, evntd) ~ trt,
    weight = fh(0, 0.5)
  )

  # Convert ex1_delayed_effect to tte_data class
  ex1_delayed_effect_tte_data <- as.data.frame(ex1_delayed_effect)
  colnames(ex1_delayed_effect_tte_data) <- c("id", "tte", "event", "treatment")
  ex1_delayed_effect_tte_data$stratum <- "All"
  class(ex1_delayed_effect_tte_data) <- c("tte_data", "data.frame")

  expected <- wlr(ex1_delayed_effect_tte_data, weight = fh(0, 0.5))

  expect_equal(observed, expected)
})

test_that("wlr() accepts formula for stratified design", {
  data("ex1_delayed_effect", package = "simtrial", envir = environment())
  ex1_delayed_effect$trt <- ifelse(
    ex1_delayed_effect$trt == 1,
    "experimental",
    "control"
  )
  ex1_delayed_effect$strtm <- sample(
    x = c("biomarker positive", "biomarker negative"),
    size = nrow(ex1_delayed_effect),
    replace = TRUE,
    prob = c(0.6, 0.4)
  )

  # Use ex1_delayed_effect directly via the argument `formula`
  observed <- wlr(
    data = ex1_delayed_effect,
    formula = Surv(month, evntd) ~ trt + strata(strtm),
    weight = fh(0, 0.5)
  )

  # Convert ex1_delayed_effect to tte_data class
  ex1_delayed_effect_tte_data <- as.data.frame(ex1_delayed_effect)
  colnames(ex1_delayed_effect_tte_data) <- c("id", "tte", "event", "treatment", "stratum")
  class(ex1_delayed_effect_tte_data) <- c("tte_data", "data.frame")

  expected <- wlr(ex1_delayed_effect_tte_data, weight = fh(0, 0.5))

  expect_equal(observed, expected)
})

test_that("wlr() warns when formula argument is ignored", {
  x <- sim_pw_surv(n = 300) |> cut_data_by_event(100)
  expect_warning(
    wlr(x, weight = fh(0, 0.5), formula = Surv(tte, event) ~ treatment),
    "The formula argument was ignored"
  )

  y <- counting_process(x, arm = "experimental")
  expect_warning(
    wlr(y, weight = fh(0, 0.5), formula = Surv(tte, event) ~ treatment),
    "The formula argument was ignored"
  )
})

test_that("wlr.default() and wlr.tte_data() require arm='experimental'", {
  x <- sim_pw_surv(n = 300) |> cut_data_by_event(100)
  x$treatment <- ifelse(x$treatment == "experimental", "test", x$treatment)

  expect_error(
    wlr(x, weight = fh(0, 0.5)),
    "counting_process: arm is not a valid treatment group value."
  )
  expect_error(
    wlr(as.data.frame(x), weight = fh(0, 0.5), formula = Surv(tte, event) ~ treatment),
    "counting_process: arm is not a valid treatment group value."
  )

  # To use a different value for arm, have to manually run counting_process()
  y <- counting_process(x, arm = "test")
  expect_silent(wlr(y, weight = fh(0, 0.5)))
})

test_that("wlr() uses each dose's planned ratio at shared multi-arm cuts", {
  set.seed(55)
  arms <- c("dose1", "dose2", "control")
  rates <- data.frame(
    stratum = "All", period = 1, treatment = arms, duration = 100, rate = log(2) / 12
  )
  trial <- sim_pw_surv(
    n = 360, block = rep(arms, c(1, 2, 3)),
    fail_rate = rates, dropout_rate = transform(rates, rate = 0.001)
  )
  expect_null(attr(trial, "ratio"))

  for (events in c(100, 200)) {
    cut <- cut_data_by_event(trial, events)
    for (j in 1:2) {
      pair <- cut[cut$treatment %in% c(arms[j], "control"), ]
      pair$treatment[pair$treatment == arms[j]] <- "experimental"
      cp <- counting_process(pair, arm = "experimental")
      expect_error(wlr(pair, fh()), "ratio")
      expect_error(wlr(cp, fh()), "ratio")

      ratio <- j / 3
      direct <- wlr(pair, fh(), ratio = ratio)
      via_cp <- wlr(cp, fh(), ratio = ratio)
      expect_equal(direct, via_cp)
      expect_equal(direct$info0, sum(cp$event_total) * ratio / (1 + ratio)^2)
    }
  }
})

test_that("wlr() distinguishes a two-arm block from one containing an extra dose", {
  set.seed(55)
  block <- c("experimental", "experimental", "control")
  cut <- sim_pw_surv(n = 180, block = block) |> cut_data_by_event(100)
  cp <- counting_process(cut, arm = "experimental")
  expect_equal(wlr(cut, fh())$info0, sum(cp$event_total) * 2 / 9)
  expect_equal(wlr(cut, fh(), ratio = 1)$info0, sum(cp$event_total) / 4)
  expect_equal(wlr(cut, fh(), ratio = 1), wlr(cp, fh(), ratio = 1))

  rates <- data.frame(
    stratum = "All", period = 1, treatment = c("experimental", "control", "dose2"),
    duration = 100, rate = 0.1
  )
  trial <- sim_pw_surv(
    n = 180, block = c(block, "dose2"), fail_rate = rates,
    dropout_rate = transform(rates, rate = 0.001)
  )
  expect_null(attr(trial, "ratio"))
})

test_that("wlr() rejects invalid ratios and can override an old zero attribute", {
  set.seed(55)
  cut <- sim_pw_surv(n = 100) |> cut_data_by_event(50)
  attr(cut, "ratio") <- 0
  cp <- counting_process(cut, arm = "experimental")
  expect_equal(wlr(cut, fh(), ratio = 0.5)$info0, sum(cp$event_total) * 2 / 9)
  for (bad in list(NULL, numeric(), 0, -1, NA_real_, Inf, c(1, 2), "1", matrix(1))) {
    expect_error(wlr(cut, fh(), ratio = bad), "ratio")
    expect_error(wlr(cp, fh(), ratio = bad), "ratio")
  }
})
