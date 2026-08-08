estimate <- function(model, data, ode.timestep=1/6, use.hessian=TRUE, rerun=FALSE){
  val <- list(model$getParameters()[-2],
              model$getInitialState(),
              model$getAlgebraics(),
              model$getVariances(),
              model$getObservations(),
              model$getSystems())
  
  filename_or_fit <- cache_load(rerun, val, data, ode.timestep, use.hessian)
  
  # if filename_or_fit is a loaded fit, then just return it
  if(class(filename_or_fit) == "ctsmTMB.fit"){
    # its a fit!
    fit <- filename_or_fit
  } else {
    # if filename_or_fit is a filename, then use it to name a new estimated fit
    filename <- filename_or_fit
    fit <- model$estimate(data = data, ode.timestep = ode.timestep, use.hessian = use.hessian)
    cache_save(fit, filename)
  }
  
  return(fit)
}
