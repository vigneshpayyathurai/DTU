estimate <- function(obj, 
                     data, 
                     method="lkf"){
    obj$estimate(data=data, 
                 method=method)
}

## estimate <- function(obj, 
##                      data, 
##                      method="ekf", 
##                      use.hessian=FALSE, 
##                      ode.timestep=1/24,
##                      ode.solver="rk4",
##                      loss="quadratic", 
##                      maxiter=1500, 
##                      trace=10){
##     obj$estimate(data=data, 
##                  method=method, 
##                  use.hessian=use.hessian, 
##                  ode.timestep=ode.timestep, 
##                  ode.solver=ode.solver,
##                  loss=loss, 
##                  control=list(eval.max=maxiter, iter.max=maxiter, trace=trace)
##                  )
## }
