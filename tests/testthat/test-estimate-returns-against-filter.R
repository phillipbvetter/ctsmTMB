# The estimate method gets states, residuals and observations from the C++ backend via the 'filter' method but by calling the underlying C++ backend function directly. Check that we made no errors, and set things up correctly by comparing with the results obtained by actually calling the entirety of the 'filter' method.
# Load data
# ------------------
df <- make_ornstein2d_50()

model <- create.Ornstein2D.model()
methods <- get.inference.algos(type="kalman")
fields <- c("states","observations","residuals")
arglist <- list(data=df, silent=TRUE, trace=0, first.order.input.hold=FALSE)

testthat::test_that("Check if estimation filter matches filter (ZOH)",{
  for(m in methods){
    arglist$method <- m
    fit <- do.call(model$estimate, arglist)[fields]
    filt <- do.call(model$filter,  arglist)[fields]
    testthat::expect_equal(fit, filt)
  }
})

arglist$first.order.input.hold <- TRUE
testthat::test_that("Check if estimation filter matches filter (FOH",{
  for(m in methods){
    fit <- do.call(model$estimate, arglist)[fields]
    filt <- do.call(model$filter, arglist)[fields]
    testthat::expect_equal(fit, filt)
  }
})

