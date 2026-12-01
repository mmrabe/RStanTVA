test_that("generated Stan code can find its bundled includes", {
  model <- stantva_code(locations = 6, task = "pr", K_mode = "free", t0_mode = "constant")

  headers <- c("tva.stan", "freeK.stan", "constantt0.stan")
  expect_true(all(file.exists(file.path(model@include_path, headers))))
  expect_true(rstan::stanc(model_code = model@code, isystem = model@include_path)$status)
})
