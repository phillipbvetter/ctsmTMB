signature_model <- function(self, private) {
  list(
    # model components
    sys.eqs = private$model$sys.eqs,
    obs.eqs = private$model$obs.eqs,
    obs.var = private$model$obs.var,
    # transformations
    alg.eqs = private$model$alg.eqs,
    lamperti = private$model$lamperti,
    # variables
    inputs = private$model$inputs,
    parnames = private$names$parameters
  )
}

build_model <- function(self, private) {
  key <- "model"

  # Check model against old signature to check if any changes
  new.sig <- signature_model(self, private)
  old.sig <- private$signatures[[key]]
  if (identical(new.sig, old.sig)) return(invisible(self))

  # Create and compile new model
  if (!private$algo.settings$silent) message("Creating model...")

  basic_model_check(self, private)

  # build model equations, transformations, function strings...
  apply_algebraic_equations(self, private)
  apply_lamperti_transform(self, private)

  # last check (needs obs.eqs.trans / sys.eqs.trans populated above)
  final_build_check(self, private)

  # create state space functions for RTMB and Rcpp Back-end
  create_model_funs(self, private)
  create_rcpp_model_funs(self, private)
  compile_rcpp_functions(self, private)

  # bump model version
  private$versions[[key]] <- private$versions[[key]] + 1L
  private$signatures[[key]] <- new.sig

  return(invisible(self))
}

#######################################################
# FIRST FUNCTION TO RUN WHEN BUILDING
#######################################################

basic_model_check = function(self, private) {

  # system eqs
  if(private$dims$states == 0) {
    stop("There were no specified system equations - use 'addSystem'.")
  }

  # obs eqs
  if(private$dims$observations == 0) {
    stop("There were no specified observation equations - use 'addObs'.")
  }

  # obs var
  missing.var = sapply(private$model$obs.var, length) == 0
  if (any(missing.var)) {
    missing.names = paste(private$names$obs[missing.var], collapse=", ")
    stop("There are no observation variances specified for the observation(s): \n\t", missing.names)
  }

  # parameters
  if(private$dims$pars == 0) {
    stop("There are no parameters in the model.")
  }

  return(invisible(self))
}

#######################################################
# LAST CHECK BEFORE COMPILING
#######################################################

# We perform a series of basics checks to see if the model satisfies assumings e.g.
# 1. The observation equation must have at least one state on the rhs
# 2. There are no observations on the rhs of an observation equation
# 3. We check that all variables in the model are declared as states, inputs or parameters


final_build_check <- function(self, private) {

  # Verify that all observations relate to a state (have a state on their rhs)
  bool = unlist(lapply(private$model$obs.eqs.trans, function(x) any(private$names$states %in% x$allvars)))
  if (any(!bool)) {
    stop("Error: There are no states on the right-hand side of the following observation equation(s) : \n\t ",paste(private$names$obs[!bool],collapse=", "))
  }

  # Verify that observations dont have other observations on their rhs
  bool = unlist(lapply(private$model$obs.eqs.trans, function(x) any(private$names$obs %in% x$allvars)))
  if (any(bool)) {
    stop("The following observation(s) attempt to observe other observations! \n\t ",paste(private$names$obs[!bool],collapse=", "))
  }

  # Verify that all variables on the rhs of system, obs and obs.variance equations
  # have been provided. They can either be inputs, parameters and states
  vars = list()
  vars[[1]] = unlist(lapply(private$model$sys.eqs.trans, function(x) x$allvars))
  vars[[2]] = unlist(lapply(private$model$obs.eqs.trans, function(x) x$allvars))
  vars[[3]] = unlist(lapply(private$model$obs.var.trans, function(x) x$allvars))
  rhs.vars = unique(unlist(vars))
  given.vars = c("pi", private$names$parameters, private$names$inputs, private$names$states)
  bool = rhs.vars %in% given.vars
  if (any(!bool)) {
    stop("Error: The following variables(s) in the model have not been declared as parameters, inputs or states: \n\t ",
         paste(rhs.vars[!bool],collapse=", "))
  }

  # return
  return(invisible(self))
}
