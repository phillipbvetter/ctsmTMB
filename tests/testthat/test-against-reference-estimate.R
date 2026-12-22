# Data
# ------------------
df <- make_ornstein2d_50()

# Load reference results
# ------------------
load(test_path("data", "reference-data-estimate.rda"))
ed <- ref

tol <- 1e-6

# Helper: strip the non-serialisable private environment from a fit object
strip_fit = function(fit) {
  out = fit[setdiff(names(fit), "private")]
  class(out) = class(fit)
  out
}

model <- create.Ornstein2D.model()
methods <- get.inference.algos(type="all")
arglist <- list(data = df, method=NULL, silent=TRUE, trace=0)

testthat::test_that("Check estimate vs reference (ZOH)",{
  # Author only test
  testthat::skip_if_not(Sys.getenv("USER") == "pbrve", "Author test - skipping due to minor numerical inconsistencies across operating systems and versions")

  # ZERO ORDER HOLD
  for (m in methods) {
    arglist$method <- m
    fit <- do.call(model$estimate, arglist)
    testthat::expect_equal(strip_fit(fit), ed[[m]], tolerance=tol)
  }

})

testthat::test_that("Check estimate vs reference (FOH)",{
  # Author only test
  testthat::skip_if_not(Sys.getenv("USER") == "pbrve", "Author test - skipping due to minor numerical inconsistencies across operating systems and versions")

  # FIRST ORDER HOLD
  arglist$first.order.input.hold <- TRUE
  for (m in methods) {
    arglist$method <- m
    fit <- do.call(model$estimate, arglist)
    testthat::expect_equal(strip_fit(fit), ed[[paste0(m,"_foh")]], tolerance=tol)
  }
})

