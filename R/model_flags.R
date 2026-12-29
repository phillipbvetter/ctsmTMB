
standard_procedure <- function(args, proc, data, par.vec, k.ahead, self, private){

  set_flags(proc, args, self, private)

  build_model(self, private)

  build_data(data, self, private)
  
  set_aux_arguments(par.vec, k.ahead, self, private)

}

set_aux_arguments <- function(par.vec, k.ahead, self, private) {
  if (private$procedure %in% c("filter", "smooth", "predict", "simulate")) {
    set_parameters(par.vec, self, private)
  }

  if (private$procedure %in% c("predict", "simulate")) {
    set_k_ahead(k.ahead, self, private)
  }

  return(invisible(self))
}

set_flags <- function(proc, args, self, private){

  # Procedure is "estimation", "filtration", "simulation" etc...
  private$set_procedure(proc)

  # EKF, LKF, UKF, Laplace, Laplace Thygesen
  private$set_method(args$method)

  # The inital state value is the prior state for Kalman filtering, or the initial guess for all states in the Laplace methods
  private$set_initial_state(args$initial.state)
  private$set_initial_state_estimation(args$estimate.initial.state)

  # ODE / SDE settings
  private$set_ode_solver(args$ode.solver)
  private$set_first_order_hold(args$first.order.input.hold)
  private$set_timestep("ode", args$ode.timestep)

  # Utilities
  private$set_silence(args$silent)

  # likelihood
  # ----------------------------------- #
  if (proc == "likelihood") {
    private$set_loss(args$loss, args$loss_c)
  }

  # estimate
  # ----------------------------------- #
  if (proc == "estimate") {
    private$set_loss(args$loss, args$loss_c)
    private$set_control(args$control)
    private$use_hessian(args$use.hessian)
    private$set_unconstrained_optim(args$unconstrained.optim)
  }

  # simulate
  # ----------------------------------- #
  if (proc == "simulate") {
    private$set_timestep("sim", args$sim.timestep)
    private$set_cpp_seed(args$cpp.seed)
  }

  # not smoother
  # ----------------------------------- #
  if (proc != "smooth") {
    private$set_ukf_hyperpars(args$ukf.hyperpars)
  }


}
