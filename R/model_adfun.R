signature_ad_graph <- function(self, private) {
  list1 <- with(
    private$algo.settings,
    named_list(
      method,
      ode.solver,
      loss,
      estimate.initial,
      ukf.hyperpars,
      first.order.input.hold,
      train.against.full.prediction,
      advanced.settings
    )
  )
  list2 <- list(
    model.version = private$versions$model,
    data = private$data,
    ode.stepsizes = private$algo.settings$ode.stepsizes,
    ode.n.steps = private$algo.settings$ode.number.of.steps,
    iobs = private$algo.settings$iobs,
    tmb.init = private$algo.settings$tmb.initial.state,
    initial.state = private$algo.settings$initial.state,
    fixed.parameters = private$model$fixed.pars
  )
  c(list1,list2)
}

build_ad_fun <- function(self, private) {
  key <- "ad.graph"

  # Check against old signature for changes
  new.sig <- signature_ad_graph(self, private)
  old.sig <- private$signatures[[key]]
  if (identical(new.sig, old.sig)) {
    return(invisible(self))
  }

  if (!private$algo.settings$silent) {
    message("Compiling AD graph...")
  }

  # Rebuild AD function
  list_of_adfuns <- get_adfun_constructors()
  comptime <- system.time(
    list_of_adfuns[[private$algo.settings$method]](self, private),
    gcFirst = FALSE
  )
  private$timers$construct_adfun <- comptime

  private$signatures[[key]] <- new.sig

  return(invisible(self))
}

# List of callable MakeADFun functions for the different methods
get_adfun_constructors <- function(){
  x <- list(
    ekf = MakeADFun_EKF,
    lkf = MakeADFun_LKF,
    ukf = MakeADFun_UKF,
    laplace = MakeADFun_Laplace,
    laplace.thygesen = MakeADFun_Laplace_thygesen
    # ukf.knudsen = MakeADFun_UKF2
  )
  return(x)
}