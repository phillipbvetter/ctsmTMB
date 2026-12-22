## Generate reference outputs for estimate() tests.

# Load data
# ------------------
data(Ornstein2D)
df <- Ornstein2D[seq_len(50),]
df[1,c("y1","y2")] <- NA
df[2,"y1"] <- NA
df[3,"y2"] <- NA

# Helper: strip private environment from a fit object
strip_fit = function(fit) {
  out = fit[setdiff(names(fit), "private")]
  class(out) = class(fit)
  out
}

model <- create.Ornstein2D.model()
methods <- get.inference.algos(type="all")

EstimateReferenceData = list()
arglist <- list(
  data =  df, silent=TRUE, trace=0
)

for (m in methods) {
  arglist$method <- m
  fit <- do.call(model$estimate, arglist)
  EstimateReferenceData[[m]] <- strip_fit(fit)
}

arglist$first.order.input.hold <- TRUE
for (m in methods) {
  arglist$method <- m
  str <- paste0(m,"_foh")
  fit <- do.call(model$estimate, arglist)
  EstimateReferenceData[[str]] <- strip_fit(fit)
}

usethis::proj_set("~/github/ctsmTMB")
# test fixture, not shipped in data/ - save to tests/testthat/data/
ref <- EstimateReferenceData
save(ref, file = "tests/testthat/data/reference-data-estimate.rda")
