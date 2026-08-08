init <- function(name){
    # Do everything that is similar for all the models in this function
    obj = ctsmTMB$new()

    # Modelname
    obj$setModelname(name)

    # Set location path for C++ file generation
    # Just use the default "ctsmTMB_cppfiles", but be set with: obj$set_cppfile_directory("tmpcache")

    # Add observation equations
    obj$addObs(
            YTi ~ Ti
        )

    # Set observation equation variances
    obj$setVariance(
            YTi ~ sigmaYTi^2
        )

    return(obj)
}
