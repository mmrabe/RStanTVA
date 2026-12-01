test_that("generated prediction and likelihood functions share threshold parameters", {
  for(task in c("wr", "pr")) {
    m <- stantva_code(locations = 2, task = task, t0_mode = "shifted_exponential")
    args <- if(task == "pr") "S, D, T - t0, [1/mu0]', [K]', v" else "S, T - t0, [1/mu0]', [K]', v"
    expect_match(m@code, sprintf("tva_%s_log(R, %s)", task, args), fixed = TRUE)
    expect_match(m@code, sprintf("tva_%s_score_log(score, %s)", task, args), fixed = TRUE)
    expect_match(m@code, sprintf("tva_%s_rng(%s)", task, args), fixed = TRUE)
    expect_true(rstan::stanc(model_code = m@code, isystem = m@include_path)$status)
  }
})

test_that("regression parameters are passed to Stan one trial at a time", {
  m <- new("stantvamodel",
           code = stantva_code(locations = 2, task = "wr", t0_mode = "constant",
                               formula = list(t0 ~ 1 + is_masked)),
           initializers = list2env(list(score_log_single = function(score, S, T, t0) {
             stopifnot(length(t0) == 1L)
             stats::dbinom(score, sum(S), (T - t0) / 100, log = TRUE)
           })))
  trials <- tibble::tibble(condition = 1:2, is_masked = 0:1, S = matrix(1L, 2L, 2L))
  fit <- list(par = c(t0_Intercept = 10, t0_is_masked = 5))
  p <- tva_predict_score_by_list(list(30, 60), trials, m, fit)
  expect_equal(p$score, c(0.4, 0.9))
  p <- tva_predict_score_by_list(list(NULL, 60), trials, m, fit)
  expect_equal(p$score, 0.9)
})

test_that("item probabilities marginalize over reports and preserve trial dimensions", {
  # Independent two-target example with known item marginals; no C++ compiler needed.
  m <- new("stantvamodel", code = stantva_code(locations = 3, task = "pr"),
           initializers = list2env(list(log_lik_single = function(S, D, R, T, nS, C, w) {
             stopifnot(nS == sum(S), C == 50, length(w) == 3)
             targets <- as.logical(S) & !D
             sum(stats::dbinom(R[targets], 1, c(0.2, 0.7, 0.4)[targets], log = TRUE))
           })))
  trials <- tibble::tibble(S = matrix(1L, 1L, 3L), D = matrix(c(0L, 0L, 1L), 1L), T = 100)
  fit <- list(par = c(C = 50, `w[1]` = 0.2, `w[2]` = 0.3, `w[3]` = 0.5))

  p <- tva_item_prob(trials, m, fit, item = c(2, 3, 1))
  expect_equal(p, matrix(c(0.7, 0, 0.2), 1L,
                         dimnames = list(NULL, c("Location 2", "Location 3", "Location 1"))))
  expect_equal(as.numeric(tva_item_prob(trials, m, fit, item = 3, log_p = TRUE)), -Inf)
  expect_error(tva_item_prob(trials, m, fit, item = 4), "location indices")
})

test_that("score predictions by condition work without attaching tidyverse", {
  m <- new("stantvamodel", code = stantva_code(locations = 2, task = "pr"),
           initializers = list2env(list(score_log_single = function(score, S, D, T) {
             stats::dbinom(score, sum(S - D), T / 100, log = TRUE)
           })))
  trials <- tibble::tibble(condition = 1:4, is_masked = 0L,
                           S = matrix(1L, 4L, 2L), D = cbind(rep(0L, 4), rep(1L, 4)))
  p <- tva_predict_score_by_list(list(c(20, 80)), trials, m, list(par = numeric()))
  expect_equal(p$T, c(20, 80))
  expect_equal(p$score, c(0.2, 0.8))

  p <- tva_predict_score_by_list(list(list(c(20, 80)), list(NULL), NULL, list(50)),
                                 trials, m, list(par = numeric()))
  expect_equal(p$condition, c(1L, 1L, 4L))
  expect_equal(p$T, c(20, 80, 50))
  expect_equal(p$score, c(0.2, 0.8, 0.5))
  p <- tva_predict_score_by_list(list(NULL, list(NULL), numeric(), list()),
                                 trials, m, list(par = numeric()))
  expect_equal(nrow(p), 0L)
})
