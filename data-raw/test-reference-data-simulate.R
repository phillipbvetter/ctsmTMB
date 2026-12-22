## Generate reference outputs for the simulate tests using the Ornstein2D data.
# Load data
# ------------------
data(Ornstein2D)
df <- Ornstein2D[seq_len(50),]
df[1,c("y1","y2")] <- NA
df[2,"y1"] <- NA
df[3,"y2"] <- NA

# -----------------------------------------------------------------------
# 2D Ornstein model
# -----------------------------------------------------------------------

model <- create.Ornstein2D.model()
methods <- get.inference.algos(type="kalman")
ref <- list()

arglist <- list(
  data=df,
  method=NULL,
  silent=TRUE,
  first.order.input.hold = FALSE,
  ode.timestep = diff(df$t),
  cpp.seeds = c(123, 456)
)

# ZERO ORDER HOLD
for(m in methods) {
  arglist["method"] <- m
  ref[[m]] <- do.call(model${m}, arglist)
}

# FIRST ORDER HOLD
arglist$first.order.input.hold <- TRUE
arglist$ode.timestep <- diff(df$t)/2
for(m in methods) {
  arglist["method"] <- m
  ref[[paste0(m,"_foh")]] <- do.call(model${m}, arglist)
}

# test fixture, not shipped in data/ - save to tests/testthat/data/
save(ref, file = "tests/testthat/data/reference-data-simulate.rda")
