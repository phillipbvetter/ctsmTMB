# integrator for time update
# ------------------------------------
laplace.construct.ode.integrator <- function(self, private){

  n.states <- private$dims$states
  n.pars   <- private$dims$pars
  n.inputs <- private$dims$inputs
  funs <- private$model$state.space.funs
  eps <- 1e-8 * diag(n.states)

  arglist <- list(
    numeric(n.states),
    numeric(n.states),
    numeric(n.pars),
    numeric(n.inputs),
    1 # IMPORTANT!: dt CAN'T BE INITIALIZED ZERO OTHERWISE THE TAPE
    # IS WRONG BECAUSE RTMB::dmvnorm decomposes matrix differently when V is zero!
  )
  step.tape <- RTMB::MakeTape(function(z) {
    x0 <- z[[1]]
    x1 <- z[[2]]
    p <- z[[3]]
    u <- z[[4]]
    dt <- z[[5]]
    f <- funs$f(x0, p, u)
    G <- funs$g(x0, p, u)
    e <- x1 - (x0 + f * dt)
    V <- (G %*% t(G) + eps) * dt
    -RTMB::dmvnorm(e, Sigma = V, log = TRUE)
  }, arglist)

  time.update <- function(X, p, u, du, steps, dt){
    nll <- 0
    for (j in seq_len(steps)) {
      nll <- nll + step.tape(list(X[j,], X[j+1,], p, u, dt))
      u <- u + du
    }
    return(nll)
  }
  return(time.update)
}

laplace.construct.data.updater <- function(self, private){

  funs <- private$model$state.space.funs
  dims <- private$dims

  arglist <- list(
    numeric(dims$states),
    numeric(dims$pars),
    numeric(dims$inputs),
    numeric(dims$observations),
    numeric(dims$observations)
  )

  obs.tape <- RTMB::MakeTape(function(z) {
    y <- z[[4]]
    m <- z[[5]]
    h <- do.call(funs$h,z[1:3])
    sd <- sqrt(do.call(funs$hvar, z[1:3]) + (1-m))
    -sum(m * RTMB::dnorm(y, mean = h, sd = sd, log = TRUE))
  }, arglist)


  update.fun <- function(x,p,u,y,m){
    nll <- obs.tape(list(x,p,u,y,m))
    return(nll)
  }

  return(update.fun)
}

# setup function
# ------------------------------------
laplace.setup <- function(self, private){

  settings <- list(
    first.order.hold = private$algo.settings$first.order.input.hold,
    estimate.initial.state = private$algo.settings$estimate.initial
  )

  advanced.settings <- list(
    nllreport = private$algo.settings$advanced.settings$nllreport,
    force.ad.on.input = private$algo.settings$advanced.settings$force.ad.on.input
  )

  dims <- list(
    n.pars = private$dims$pars,
    n.obs = private$dims$observations
  )

  data <- list(
    x = private$algo.settings$initial.state$x0,
    P = private$algo.settings$initial.state$p0,
    U = as.matrix(private$data[private$names$inputs]),
    Y = as.matrix(private$data[private$names$obs]),
    dts = private$algo.settings$ode.stepsizes,
    nsteps = private$algo.settings$ode.number.of.steps,
    nsteps.cumsum = private$algo.settings$ode.number.of.steps.cumsum
  )
  data$dU <- with(c(data,settings),
                  if(first.order.hold) rbind(diff(U)/nsteps,0) else array(0,dim=dim(U)))
  data$M <- with(data,1*!is.na(Y))
  data$Y0 <- with(data, {Y[is.na(Y)]<-0;Y})
  data$K <- with(data, unname(which(rowSums(M)>0)))

  algorithms <- list(
    time.update = laplace.construct.ode.integrator(self, private),
    data.update = laplace.construct.data.updater(self, private),
    stationary.solver = construct.initial.state.estimators(self, private)
  )

  # return
  return(named_list(dims, data,settings,advanced.settings,algorithms))
}

MakeADFun_Laplace <- function(self, private)
{

  # Settings
  configure_ad_tape("RTMB", self, private)
  setup <- laplace.setup(self, private)
  dims <- setup$dims
  data <- setup$data
  settings <- setup$settings
  advanced.settings <- setup$advanced.settings
  algorithms <- setup$algorithms

  # likelihood function --------------------------------------
  laplace.nll = function(p_fixed_and_random){

    ####### Sometimes necessary to avoid rtmb errors #######
    "[<-" <- RTMB::ADoverload("[<-")
    "diag<-" <- RTMB::ADoverload("diag<-")
    "c" <- RTMB::ADoverload("c")

    # Convert random effects list to matrix

    X <- do.call(cbind, p_fixed_and_random[(dims$n.pars+1):length(p_fixed_and_random)])
    # Convert fixed effects list to vector
    p <- do.call(c, p_fixed_and_random[1:dims$n.pars])
    # Set likelihood to zero
    nll <- 0

    # Cast initial state and inputs to AD
    # (NOTE: Doesnt appear to be necessary here - we leave this option in case of issues)
    if(advanced.settings$force.ad.on.input) {
      data$x <- RTMB::AD(data$x)
      data$P <- RTMB::AD(data$P)
      data$U <- RTMB::AD(data$U)
    }

    # Estimate initial conditions as stationary solution with first input
    # This estimate is, as with the user provided initial state, assumed to be
    # the prior mean and covariance x_{0 | -1} and P_{0 | -1}
    if (any(settings$estimate.initial.state)) {
      get.cov <- settings$estimate.initial.state[2]
      sol <- algorithms$stationary.solver(p, data$U[1,], get.cov=get.cov, get.mean=settings$estimate.initial.state[1], x0=data$x)
      data$x <- sol[,1]
      if(get.cov) data$P <- sol[,-1, drop=FALSE]
    }

    # prior contribution
    nll <- nll - RTMB::dmvnorm(X[1,] - data$x, Sigma=data$P, log=TRUE)
    for(i in 1:(nrow(data$Y)-1)) {
      # time update
      X0 <- X[data$nsteps.cumsum[i]:data$nsteps.cumsum[i+1] + 1, , drop=FALSE]
      nll0 <- algorithms$time.update(X0, p, data$U[i,], data$dU[i,], data$nsteps[i], data$dts[i])
      nll <- nll + nll0
    }
    # data update
    # Y = RTMB::OBS(Y)
    for(i in data$K){
      nll0 <- algorithms$data.update(X[data$nsteps.cumsum[i]+1,,drop=FALSE],p,data$U[i,],data$Y0[i,],data$M[i,])
      nll <- nll + nll0
    }

    # RTMB::REPORT(X)

    # return
    return(nll)
  }

  ################################################
  # Construct Neg. Log-Likelihood
  ################################################

  parameters <- c(
    lapply(private$model$parameters, function(x) x$initial),
    private$algo.settings$tmb.initial.state
  )
  map <- lapply(private$model$fixed.pars, function(x) x$factor)
  nll = RTMB::MakeADFun(func = laplace.nll,
                        parameters=parameters,
                        random=private$names$states,
                        map = map,
                        silent=TRUE)

  # save objective function
  private$nll = nll

  # return
  return(invisible(self))

}
