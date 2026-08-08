initmore.ctsmr <- function(obj){
    # Add inputs
    obj$addInput(Ta, Ps, Ph)
    obj$alg.eqs = list(
        sigmaTe  = quote(exp(logsigmaTe)),
        sigmaTi  = quote(exp(logsigmaTi)),
        sigmaTm  = quote(exp(logsigmaTm)),
        sigmaTh  = quote(exp(logsigmaTh)),
        sigmaTs  = quote(exp(logsigmaTs)),
        sigmaYTi = quote(exp(logsigmaYTi))
    )
}

