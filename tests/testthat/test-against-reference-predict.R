# Tests if the outputs from predict against the Ornstein2D data, matches the results previously obtained and stored in reference-data-predict.rda.

# Load data
# ------------------
df <- make_ornstein2d_50()
load(test_path("data", "reference-data-predict.rda"))
od <- ref

model <- create.Ornstein2D.model()
methods <- c("ekf","lkf","ukf")

testthat::test_that("Testing predict",{
  # Skip if test is not the author
  testthat::skip_if_not(Sys.getenv("USER") == "pbrve", "Author test - skipping due to minor numerical inconsistencies across operating systems and versions")

  # ZERO ORDER HOLD
  for(m in methods) testthat::expect_equal(model$predict(df, method = m, silent=TRUE), od[[m]])

    # FIRST ORDER HOLD
  for(m in methods) testthat::expect_equal(model$predict(df, method = m, silent=TRUE, first.order.input.hold = TRUE, ode.timestep=diff(df$t)/2), od[[paste0(m,"_foh")]])

})
