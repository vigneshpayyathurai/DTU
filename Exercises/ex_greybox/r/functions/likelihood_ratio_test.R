likelihood_ratio_test <- function(small, large){
    #----------------------------------------------------------------
    # Perform a likelihood ratio test: lambda = lik(smallerModel)/lik(largerModel) ,
    # where the smallerModel is submodel of the largerModel and lambda is chi2(f)
    # distributed with f=dim(smallerModel)-dim(largerModel). Page 20 in Madsen2006.

    # The logLikelihood for both models from their fit
    (llSmallModel <- -small$nll)
    (llLargeModel <- -large$nll)
    # Calculate lambda which follows the chisquare distribution if no difference (i.e. under H_0)
    (lambda <- -2 * (llSmallModel - llLargeModel))
    # It this gives a p-value smaller than confidence limit, i.e. 5\%, then the
    # larger model is significant better than the smaller model
    prmdiff <- length(large$par.fixed) - length(small$par.fixed)
    # The p-value of the test, if it is <0.05 the larger model should be preferred over the smaller
    1 - pchisq(lambda, prmdiff)
}
