# Shared setup for the filter/predict/simulate/smooth test files.
# Creates the four test models (1/1, 2/2, 2/3, 3/2 states/observations) and
# their associated data sets in one place, so the test files do not repeat
# the code. Each observed variable gets one NA value; for the two-observation
# data sets this covers a row where only one observation is NA and a row where
# both are NA.

make_test_models_and_data <- function(how.many.rows = 10) {

  data(Ornstein)
  data(Ornstein2D)

  # We need a data-set for each of the model
  df11 <- Ornstein[1:how.many.rows,]          # 1 / 1
  df22 <- Ornstein2D[1:how.many.rows,]       # 2 / 2
  df23 <- df22; df23$y3 <- df23$y1 + df23$y2 # 2 / 3
  df32 <- df22                               # 3 / 2

  # One NA per observed variable; for 2-observation data sets also a row where both observations are NA
  df11[2, "y"]  <- NA
  # 
  df22[2, "y1"] <- NA
  df22[3, "y2"] <- NA
  df22[4, "y1"] <- NA; df22[4, "y2"] <- NA
  # 
  df23[2, "y1"] <- NA
  df23[3, "y2"] <- NA
  df23[4, "y3"] <- NA
  # 
  df32[2, "y1"] <- NA
  df32[3, "y2"] <- NA
  df32[4, "y1"] <- NA; df32[4, "y2"] <- NA

  # Models
  model11 <- create.Ornstein1D.model() # 1 / 1
  model22 <- create.Ornstein2D.model() # 2 / 2
  model23 <- create.Ornstein2D.model() # 2 / 3
  model23$addObs(y3 ~ x1 + x2)
  model23$setVariance(y3 ~ sigma_y1^2 + sigma_y2^2)
  model32 <- create.Ornstein2D.model() # 3 / 2
  model32$addSystem(dx3 ~ (theta+alpha)*(x2-x3) * dt + sigma_x1 * dw1 + sigma_x2 * dw2 + dw3)
  model32$setInitialState(list(rep(1,3), 1e-1*diag(3)))

  list(
    models = list("11" = model11, "22" = model22, "23" = model23, "32" = model32),
    data   = list("11" = df11,   "22" = df22,   "23" = df23,   "32" = df32)
  )
}

# 50-row version of Ornstein2D with missing observations (previously shipped
# as data set Ornstein2D_50, now generated here for tests only)
make_ornstein2d_50 <- function() {
  data(Ornstein2D)
  df <- Ornstein2D[seq_len(50), ]
  df[1, c("y1", "y2")] <- NA
  df[2, "y1"] <- NA
  df[3, "y2"] <- NA
  df
}
