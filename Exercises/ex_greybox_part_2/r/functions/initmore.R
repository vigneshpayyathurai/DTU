initmore <- function(obj){
    # Specify algebraic relations
    obj$setAlgebraics(
            sigmaGA ~ exp(logsigmaGA),
            sigmaTw ~ exp(logsigmaTw),
            sigmaTe ~ exp(logsigmaTe),
            sigmaTi ~ exp(logsigmaTi),
            sigmaTm ~ exp(logsigmaTm),
            sigmaTh ~ exp(logsigmaTh),
            sigmaTs ~ exp(logsigmaTs),
            sigmaYTi ~ exp(logsigmaYTi)
        )

    # Set the names of the inputs
    obj$addInput(Te,Qi)
}
