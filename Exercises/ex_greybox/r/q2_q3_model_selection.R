#----------------------------------------------------------------
# Init by deleting all variables and functions
rm(list=ls())

# Set the working directory
setwd(dirname(rstudioapi::documentPath()))

# Source the scripts with functions in the "functions" and "models" folder
files <- dir("functions", full.names=TRUE)
for(i in 1:length(files)) source(files[i])

# Use the packages
library(ctsmTMB)

# Read the data into a data.frame
D <- read.csv("inputPRBS1.csv", sep=";", header=TRUE)
D$timedate <- asP("2009-02-05 14:26:00)") + D$t * 3600

#----------------------------------------------------------------
# Fit extended models and save the fits (so this part can be commented out afterwards, and the cached fits just read from a file)

# Set the code below to run, it can take a while.

#--------
# While the code below is running, then open the files:
# - functions/model.R
# - functions/estimate.R
#
# See how we organized the code to repeat as little code as possible (we should basically avoid repeating code to have as few places to edit).
#--------

# Make a folder for saving fits
dir.create("tmpcache", showWarnings=FALSE)

# Run the parameter optimization for one-state models
fitTi <- estimate(model("Ti"), D)
saveRDS(fitTi, file="tmpcache/fitTi")

# Run the parameter optimization for two-state models
fitTiTe <- estimate(model("TiTe"), D)
saveRDS(fitTiTe, file="tmpcache/fitTiTe")

fitTiTm <- estimate(model("TiTm"), D)
saveRDS(fitTiTm, file="tmpcache/fitTiTm")

fitTiTh <- estimate(model("TiTh"), D)
saveRDS(fitTiTh, file="tmpcache/fitTiTh")

fitTiTs <- estimate(model("TiTs"), D)
saveRDS(fitTiTs, file="tmpcache/fitTiTs")

# Run the parameter estimation for three-state models
# Note, in principle we would first run these after choosing the two-state model to select, however, this is not the first time around, so can already fit them now...
fitTiThTe <- estimate(model("TiThTe"), D)
saveRDS(fitTiThTe, file="tmpcache/fitTiThTe")

fitTiThTm <- estimate(model("TiThTm"), D)
saveRDS(fitTiThTm, file="tmpcache/fitTiThTm")

fitTiThTs <- estimate(model("TiThTs"), D)
saveRDS(fitTiThTs, file="tmpcache/fitTiThTs")
#----------------------------------------------------------------


#----------------------------------------------------------------
# Q2: Model extension
# First, load all the saved fits into a list
L <- list()
for(fil in dir("tmpcache/", "^fit")){
    L[[fil]] <- readRDS(paste0("tmpcache/", fil))
}
names(L) <- gsub("\\.rds$","", names(L))

# The ACF and cumulated periodogram for the single-state model
validateACF(L$fitTi)

# The ACF and cumulated periodogram for the two-state models
validateACF(L$fitTiTe)
validateACF(L$fitTiTm)
validateACF(L$fitTiTh)
validateACF(L$fitTiTs)

validateObsVsInputs(L$fitTiTe)
validateObsVsInputs(L$fitTiTm)
validateObsVsInputs(L$fitTiTh)
validateObsVsInputs(L$fitTiTs)

#remove all plot windows with the command below
# graphics.off()

# Two-state model summaries
L[["fitTiTe"]]
L[["fitTiTm"]]
L[["fitTiTh"]]
L[["fitTiTs"]]
#----------------------------------------------------------------


#----------------------------------------------------------------
# Q3: Likelihood ratio test

# We want to find out which extension to go for
# Simple principle is to choose the extension with highest likelihood
-L[["fitTiTe"]]$nll
-L[["fitTiTm"]]$nll
-L[["fitTiTh"]]$nll
-L[["fitTiTs"]]$nll

#----------------------------------------------------------------
# Likelihood ratio tests

# We now want to use a statistical test to determine if the extended model is a significant improvement
# Take the fit of both models: The smaller model must be a submodel of the larger
small <- L[["fitTi"]]
large <- L[["fitTiTh"]]
# The logLikelihood for both models from their fit
(llSmallModel <- -small$nll)
(llLargeModel <- -large$nll)
# Calculate lambda which follows the chisquare distribution if no difference (i.e. under H_0)
(lambda <- -2 * (llSmallModel - llLargeModel))
# It this gives a p-value smaller than confidence limit, i.e. 5\%, then the
# larger model is significant better than the smaller model
prmdiff <- length(large$par.fixed) - length(small$par.fixed)
# The p-value of the test, if it is < 0.05 the larger model should be preferred over the smaller
1 - pchisq(lambda, prmdiff)
#----------------------------------------------------------------

#----------------------------------------------------------------
# liklihood ratio test wrapped in a function
likelihood_ratio_test(L[["fitTi"]], L[["fitTiTh"]])
#----------------------------------------------------------------

#----------------------------------------------------------------
# PROCEED the forward selection
# The models which could be used in the next step are implemented in the following functions
# Validate the models extended from TiTh
validateACF(L[["fitTiThTe"]])
validateACF(L[["fitTiThTm"]])
validateACF(L[["fitTiThTs"]])

# Which one of the three extended models should we select?
# Take the one with the highest likelihood, as in previous step.
-L[["fitTiThTe"]]$nll
-L[["fitTiThTm"]]$nll
-L[["fitTiThTs"]]$nll

# Check that the extension has a significant increase in the loglikelihood function
likelihood_ratio_test(L[["fitTiTh"]], L[["fitTiThTe"]])

# From here we could keep on extending the model, but it's not implemented here.
# As seen, the "heater part" have some issues, something seems to be unidentifiable.
# From this points it is also likely that extensions to linear models compensate for non-linear or time-dependent effects.
# 
# See the article "Identifying suitable models for heat dynamics", it is included in the .zip file, the performance (i.e. ACF(e_k) etc.) '
# doesn't really change for models larger than TiThTe compared to the larger tested linear model.
# Note, that a different software was used for the estimation and the results are different!
# The ctsmr package was used in the paper, most likely it is the objective function, which is different because
# the ctsm has a penalty function, which kicks in close to boundaries, which happens for the 3 state models.
# Parameter values, likelihood, choosen model, etc., well that's usually something we have to
# live with for "advanced" data-driven modelling!
#
# Another way to progress would look in residuals for non-linear or transformations of the inputs in order to model 
# the effects which are not described well in the current model, like the solar radiation.
#----------------------------------------------------------------


#----------------------------------------------------------------
# How the standard error of the parameters are calculated
obj <- model("TiTh")
nll <- obj$likelihood(D, method="lkf")

fit <- L[["fitTiTh"]]
# The Hessian of the negative log-likelihood is the Fisher's information matrix
H <- fit$nll.hessian
# It's inverse is the covariance matrix of the parameter estimates
V <- qr.solve(H)
# Correlation matrix of the estimates
cov2cor(V)
# Standard error (Standard deviation estimate of the parameters)
stderror <- sqrt(diag(V))
names(stderror) <- names(fit$par.fixed)
# Compare with the standard errors from the fit
cbind(stderror, fit$sd.fixed)


#----------------------------------------------------------------
# The estimated HLC-value for a model
fit <- L[["fitTiTh"]]
# The heat loss coefficient
HLC <- 1 / fit$par.fixed["Ria"]
HLC * 1000 # W/C
# 95% confidence interval
tmp <- fit$par.fixed["Ria"] + c(-1,1) * qnorm(0.975) * fit$sd.fixed["Ria"]
sort(1/tmp * 1000) # W/C

# or with more than one resistance, use 1/R = 1/(R1+R2)
fit <- L[["fitTiThTe"]]
i <- which(names(fit$par.fixed) %in% c("Rie","Rea"))
# The heat loss coefficient
HLC <- 1 / sum(fit$par.fixed[i])
HLC * 1000 # W/C

# Use for TiThTe to calculate the std. error and confidence interval (1/R = 1/R1 + 1/R2)
# The covariance for the two estimated R values
fit <- L[["fitTiThTe"]]
i <- which(names(fit$par.fixed) %in% c("Rie","Rea"))
cov <- fit$cov.fixed[i,i]
# Calculate the uncertainty of the HLC value with a linear approximation to the covariance
# The Jacobian, the derived of the HLC-value with respect to each estimate in the fit
J <- t( sapply(1:length(i), function(ii,x){ -1/sum(x)^2 }, x = fit$par.fixed[i]) )
# The estimated variance of HLC
varHLC <- J %*% cov %*% t(J)    
# and standard deviance
sdHLC <- sqrt(varHLC)
# Return the confidence interval
c(HLC-1.96*sdHLC, HLC+1.96*sdHLC) * 1000
#
# Calculate the uncertainty of the HLC value with a simulation approach
require(MASS) # Needed for multivariate normal distribution simulation
# Generate multivariate normal random values
Rsim <- MASS::mvrnorm(n=1000000, mu=fit$par.fixed[i], Sigma=cov)
# For each realization calculate the HLC-value
HLCsim <- 1 / apply(Rsim,1,sum)
# Estimate the 2.5% and 97.5% quantiles of the simulated values as a confidence interval
quantile(HLCsim, probs=c(0.025,0.975)) * 1000
#----------------------------------------------------------------

