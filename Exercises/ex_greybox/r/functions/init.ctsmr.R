init.ctsmr <- function(name){
    # Do everything that is similar for all the models in this function
    obj <- ctsmr::ctsm$new()

    # Add observation equations
    obj$addObs(YTi ~ Ti)

    # Set observation equation variances
    obj$setVariance(YTi ~ exp(logsigmaYTi)^2)

    return(obj)
}
