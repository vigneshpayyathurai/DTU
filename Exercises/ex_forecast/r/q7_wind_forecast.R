#----------------------------------------------------------------
# Init by deleting all variables and functions
rm(list=ls())
# Set the working directory
setwd(".")

# Use onlineforecast package
library(onlineforecast)
# Use splines
library(splines)
# Use this function from the package directly (notice the ':::' those are functions not exported)
lp_vector_cpp <- onlineforecast:::lp_vector_cpp

# Function for fitting a recursive least squares estimation
source("functions/rls.R")
source("functions/obj_kernel.R")
source("functions/epanechnikov.R")

# Load the data
D <- readRDS("data_soenderborg.RDS")

# Make a training set, and a test set
tstart <- "2010-09-01"
ttest <- "2011-01-01"
tend <- "2011-03-01"

# Cut only the necessary period
D <- subset(D, in_range(tstart,D$t,tend))
#----------------------------------------------------------------


#----------------------------------------------------------------
# Make a data.frame with synced observations and NWPs
k <- 4
X <- data.frame(t=D$t, Pw=D$Pw, Ws=lagvec(D$Ws[ ,pst("k",k)],k))

# Keep indexes of the periods
itrain <- in_range(tstart, X$t, ttest)
itest <- in_range(ttest, X$t, tend)

# Plot
plot_ts(X, c("Pw|Ws"))

# See the scatter plot
plot(X$Ws, X$Pw)

# Fit a linear regression model
fit <- lm(Pw ~ Ws, X[itrain, ])
abline(fit)

# Predict
tmp <- predict(fit, X)
# Chop below 0
tmp[tmp < 0] <- 0
X$residualsLm <- X$Pw - tmp
# The score
rmse(X$residualsLm[itest])

# Plot
tmp <- X[itest, ]
plot(tmp$Pw, type = "l")
lines(tmp$Pw - tmp$residualsLm, col = 2)
#----------------------------------------------------------------


#----------------------------------------------------------------
# Use a spline model to make it non-linear in the wind speed
fitLmBs <- lm(Pw ~ bs(Ws, df=4, Boundary.knots=c(0,15)), X[itrain, ])
X$residualsLmBs <- X$Pw - predict(fitLmBs, X)

# Improvements?
rmse(X$residualsLmBs[itest])
rmse(X$residualsLm[itest])

# Plot
tmp <- X[itest, ]
plot(tmp$Pw, type = "l")
lines(tmp$Pw - tmp$residualsLmBs, col = 2)
#----------------------------------------------------------------



#----------------------------------------------------------------
# Base spline model with rls
obj <- function(prm, frml, data, k, ieval = 1:nrow(data)) {
    print(prm)
    # Fit it
    fit <- rls(as.formula(frml), lambda=prm[1], data, k)
    # Evaluate only on the ieval rows
    score <- rmse(fit$residuals[ieval])
    print(pst("Score = ",score))
    return(score)
}

frml <- "Pw ~ bs(Ws, df=4)"

# To have a "burn-in" period, then set ieval
ieval <- itrain
ieval[1:(24*5)] <- FALSE

result <- optimize(obj, lower = 0.98, upper = 1, frml = frml, data = X[itrain, ], k = k, ieval = ieval)
result$minimum

# Calculate the forecasts
fit <- rls(as.formula(frml), lambda = result$minimum, X, k)
X$residualsRlsBs <- fit$residuals

# Plot
tmp <- X[itest, ]
plot(tmp$Pw, type = "l")
lines(tmp$Pw - tmp$residualsRlsBs, col = 2)
lines(tmp$Pw - tmp$residualsLmBs, col = 3)

# Improvements
rmse(X$residualsRlsBs[itest])
rmse(X$residualsLmBs[itest])
#----------------------------------------------------------------



#----------------------------------------------------------------
# Using the onlineforecast package
# Generate a new model object
model <- forecastmodel$new()
# Set the name of the output variable
model$output = "Pw"
# Define inputs with transformations
model$add_inputs(Ws = "bspline(Ws, df=4)",
                 mu = "one()")
# The rls parameter
model$add_regprm("rls_prm(lambda=0.99)")
# Bounds for the parameters to be optimized
model$add_prmbounds(lambda = c(0.9, 0.99, 0.99999))

# Set the period to evaluate the scorefunction and check it
D$scoreperiod <- ieval

# Run the optimization for the k-step horizon
model$kseq <- c(3,18)
# Take only the data needed (runs faster)
Dtrain <- subset(D, itrain, kseq=model$kseq)
# Optimize the parameters
model$prm <- rls_optim(model, Dtrain)$par

# Run on the entire period on all horizons
model$kseq <- 1:36
val <- rls_fit(model$prm, model, D, returnanalysis = TRUE)
# Calculate the score for the test period only

# Plot the score as a function of the horizon
plot(model$kseq, score(residuals(val$Yhat, D[[model$output]]), itest))
#----------------------------------------------------------------



## #----------------------------------------------------------------
## # What about a kernel model?

## # Use this somewhat generalized function (see functions/obj_kernel.R)
## obj_kernel

## # Define model
## frml <- "Pw ~ Ws"
## h <- c(Ws=3)
## ieval <- itrain[-1:-(24*14)]
## obj_kernel(h, frml, X, k, which(ieval))

## # Optimize
## result <- optim(h, obj_kernel, lower = 3, upper = 5, frml = frml, data = X[itrain, ], ieval = ieval, k = k)
## result

## # Calculate forecasts
## X$residualsKernel <- X$Pw - obj_kernel(h=result$par, frml, X, k, return_yhat = TRUE)

## # Compare
## tmp <- X[itest, ]
## plot(tmp$Pw, type = "l")
## lines(tmp$Pw - tmp$residualsRlsBs, col = 2)
## lines(tmp$Pw - tmp$residualsLmBs, col = 3)
## lines(tmp$Pw - tmp$residualsKernel, col = 4)

## # Improvements?
## rmse(X$residualsKernel[itest])
## rmse(X$residualsLmBs[itest])
## rmse(X$residualsRlsBs[itest])
## #----------------------------------------------------------------
