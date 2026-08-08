initmore <- function(obj){
    # Specify algebraic relations
    obj$setAlgebraics(
        sigmaTe ~ exp(logsigmaTe),
        sigmaTi ~ exp(logsigmaTi),
        sigmaTm ~ exp(logsigmaTm),
        sigmaTh ~ exp(logsigmaTh),
        sigmaTs ~ exp(logsigmaTs),
        sigmaYTi ~ exp(logsigmaYTi)
    )
    # Add inputs
    obj$addInput(Ta, Ps, Ph)
}

