#----------------------------------------------------------------
# Init by deleting all variables and functions
rm(list=ls())
# Set the working directory
setwd(".")

# Periodic splines
library(pbs)
# Use onlineforecast package
library(onlineforecast)
# Use this function from the package directly (notice the ':::' those are functions not exported)
lp_vector_cpp <- onlineforecast:::lp_vector_cpp

# Function for fitting a recursive least squares estimation
source("functions/rls.R")

# Load the data
D <- readRDS("data_soenderborg.RDS")

# Make a training set, first 3 month, and a test set
tstart <- "2010-11-01"
ttest <- "2011-02-01"
tend <- "2011-03-01"

# Cut only the necessary period
D <- subset(D, in_range(tstart,D$t,tend))
#----------------------------------------------------------------


#----------------------------------------------------------------
# RLS for load forecasting

# Make a data.frame with observations and lagged NWPs to be synced
k <- 1
X <- data.frame(t = D$t, P = D$P4, Ta = lagvec(D$Ta[ ,pst("k",k)],k), I = lagvec(D$I[ ,pst("k",k)],k), tday = D$tday$k0)
X[1,-1] <- NA

# Keep indexes
itrain <- in_range(tstart, X$t, ttest)
itest <- in_range(ttest, X$t, tend)

# Fit with RLS, use periodic base splines for the diurnal curve
fit <- rls(P ~ 0 + pbs(tday,df=4,Boundary.knots=c(0,24),intercept=TRUE) + Ta + I, lambda = 0.99, data = X, k = k)

# Predictions
X$yhat <- fit$y - fit$residuals

## # Plot them for a period
i <- in_range("2010-11-01",X$t,"2010-12-01")
plot(X$t[i], X$P[i], type = "l")
lines(X$t[i], X$yhat[i], type = "l", col = 2)

# The tracked coefficients
plot.ts(fit$Theta[i, ])
#----------------------------------------------------------------


#----------------------------------------------------------------
# Check the prediction for the first period
plot(X$t[i], X$P[i], type = "l")
lines(X$t[i], X$yhat[i], type = "l", col = 2)
#----------------------------------------------------------------


#----------------------------------------------------------------
# Define an objective function for tuning the prm (i.e. lp coefficients and lambda)

# Extend the objective function to have a "burn-in" period (the score is only evaluated on indexes in ieval)
obj <- function(prm, frml, data, k, returnfit = FALSE, ieval = 1:nrow(data)) {
    print(prm)
    # Apply transformation by a low-pass filter on the input
    data$Ta <- lp_vector_cpp(data$Ta, a1 = prm[1])
    data$I <- lp_vector_cpp(data$I, a1 = prm[2])
    # The forgetting factor
    lambda <- prm[3]
    # Fit with the rls function
    fit <- rls(as.formula(frml), lambda, data, k)
    # Evaluate only on the ieval rows
    print(score <- rmse(fit$residuals[ieval]))
    if(returnfit){
        return(fit)
    }else{
        return(score)
    }
}

# Set ieval (i.e. create a brun-in period in the training period, i.s. score is not evaluated on the first 14 days)
ieval <- itrain
ieval[1:(24*14)] <- FALSE

# Test objective function
frml <- "P ~ 0 + pbs(tday,df=4,Boundary.knots=c(0,24),intercept=TRUE) + Ta + I"
obj(c(0.95,0.95,0.99), frml, X[itrain, ], k = k, ieval = ieval)

# Tune the parameters
result <- optim(c(0.95,0.95,0.99), obj, lower = c(0.5,0.2,0.9), upper = c(0.999,0.999,0.99999), frml = frml, data = X[itrain, ], k = k, ieval = ieval, method = "L-BFGS-B")

# Return the fit for analysis
fit <- obj(result$par, frml, X, k = k, returnfit = TRUE)

# Predictions
X$PhatRls <- fit$y - fit$residuals

# Plot the test set
plot(X$t[itest], X$P[itest], type = "l")
lines(X$t[itest], X$PhatRls[itest], col = 2)

# The score on the test set
rmse(X$P[itest] - X$PhatRls[itest])

# See how the coefficients changed over time
# Plot for the test set
plot(X$t[itest], X$P[itest], ylim=range(fit$Theta[itest, ],na.rm=TRUE), type = "n")
lines(X$t[itest], fit$Theta[itest,1], col = 1)
lines(X$t[itest], fit$Theta[itest,2], col = 2)
lines(X$t[itest], fit$Theta[itest,3], col = 3)
#----------------------------------------------------------------



#----------------------------------------------------------------
# Calculate the forecasts for using the onlineforecast package

# Generate a new model object
model <- forecastmodel$new()
# Set the name of the output variable
model$output = "P4"
# Define inputs with transformations
model$add_inputs(Ta   = "lp(Ta, a1=0.9)", 
                 I    = "lp(I, a1=0.7)",
                 tday = "pbspline(tday, df=4, bknots=c(0,24), intercept=TRUE)")
# The rls parameter
model$add_regprm("rls_prm(lambda=0.9)")
# Bounds for the parameters to be optimized
model$add_prmbounds(Ta__a1 = c(0.5, 0.95, 0.999),
                    I__a1 =  c(0.2, 0.95, 0.999),
                    lambda = c(0.9, 0.99, 0.99999))

# Set the period to evaluate the scorefunction and check it
D$scoreperiod <- ieval
plot_ts(D, c("P4","scoreperiod"))

# Take only the data needed for the 1-step horizon (runs faster)
k <- 1
Dtrain <- subset(D, which(itrain), kseq=k)
# Optimize the parameters
rls_optim(model, Dtrain, kseq=k)$par
# The optimized parameters are now in
model$prm

# Run on the entire period
model$kseq <- k
val <- rls_fit(model$prm, model, D, returnanalysis = TRUE)
# Calculate the score for the test period only
score(residuals(val), itest)

# Compare the predictions to the package results
plot(lagvec(val$Yhat$k1,1)[itest] - X$PhatRls[itest])

rmse((D$P4 - lagvec(val$Yhat$k1, 1))[itest])
rmse((D$P4 - X$PhatRls)[itest])
#----------------------------------------------------------------


#----------------------------------------------------------------
# Multi-step forecasts: Run a model for each horizon

# First, run the optimization of the parameters using just two horizons
kseq <- c(3,18)
Dtrain <- subset(D, which(itrain), kseq=kseq)
rls_optim(model, Dtrain, kseq=kseq)$par

# Run on the entire period on all horizons
model$kseq <- 1:36
val <- rls_fit(model$prm, model, D)

# Calculate the score for the test period only
score(residuals(val), itest)

# Plot the 1 and 24 step forecasts
D$Yhat <- val$Yhat
plot_ts(D, c("P4|Yhat"), c(ttest,tend), kseq=c(1,24))

# Plot in an interactive plot
#install.packages("plotly")
#library(plotly)
#plotly_ts(D, c("P4|Yhat"), c(ttest,tend), kseq=c(1,24))
#----------------------------------------------------------------
