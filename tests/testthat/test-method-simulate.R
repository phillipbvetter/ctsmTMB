# In this script we run the estimate function on four different models with
# number of states and observations as follows:
# States / Observations:
# 1 / 1
# 2 / 2
# 2 / 3
# 3 / 2
# It is of particular important to run models with different number of states
# to make sure matrix dimensions are correctly coded etc.

# ----------------------------------------
# Data and models (shared setup, includes NA observations)
# ----------------------------------------
td <- make_test_models_and_data()
model11 <- td$models[["11"]]; df11 <- td$data[["11"]] # 1 / 1
model22 <- td$models[["22"]]; df22 <- td$data[["22"]] # 2 / 2
model23 <- td$models[["23"]]; df23 <- td$data[["23"]] # 2 / 3
model32 <- td$models[["32"]]; df32 <- td$data[["32"]] # 3 / 2

# ----------------------------------------
# Simulate
# ----------------------------------------
arglist <- list(data=NULL, method=NULL, silent=TRUE, trace=0)

methods <- get.inference.algos(type="kalman")

# 1 / 1
arglist$data = df11
testthat::test_that("Checking for 'simulate' errors in 1/1 model",{
  for (m in methods) {
    arglist$method <- m
    testthat::expect_no_error(do.call(model11$simulate, arglist))
    }
})

# 2 / 2
arglist$data = df22
testthat::test_that("Checking for 'simulate' errors in 2/2 model",{
  for (m in methods) {
    arglist$method <- m
    testthat::expect_no_error(do.call(model22$simulate, arglist))
    }
})

# 2 / 3
arglist$data = df23
testthat::test_that("Checking for 'simulate' errors in 2/3 model",{
  for (m in methods) {
    arglist$method <- m
    testthat::expect_no_error(do.call(model23$simulate, arglist))
    }
})

# 3 / 2
arglist$data = df32
testthat::test_that("Checking for 'simulate' errors in 3/2 model",{
  for (m in methods) {
    arglist$method <- m
    testthat::expect_no_error(do.call(model32$simulate, arglist))
    }
})

