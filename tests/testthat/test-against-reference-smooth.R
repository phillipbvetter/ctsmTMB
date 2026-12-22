# Tests if the outputs from smooth against the Ornstein2D data, matches the results previously obtained and stored in reference-data-smooth.rda.

# Load data
# ------------------
df <- make_ornstein2d_50()
load(test_path("data", "reference-data-smooth.rda"))
od <- ref

model <- create.Ornstein2D.model()
methods <- setdiff(get.inference.algos("all"), "ukf")

testthat::test_that("Testing smooth",{
  # Skip if test is not the author
  testthat::skip_if_not(Sys.getenv("USER") == "pbrve", "Author test - skipping due to minor numerical inconsistencies across operating systems and versions")

  # ZERO ORDER HOLD
  for(m in methods) testthat::expect_equal(model$smooth(df, method = m, silent=TRUE), od[[m]])
  
    # FIRST ORDER HOLD
  for(m in methods) testthat::expect_equal(model$smooth(df, method = m, silent=TRUE, first.order.input.hold = TRUE, ode.timestep=diff(df$t)/2), od[[paste0(m,"_foh")]])

})
