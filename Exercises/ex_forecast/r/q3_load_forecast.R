#----------------------------------------------------------------
# Init by deleting all variables and functions
rm(list=ls())
# Set the working directory
setwd(".")

# Use functions from the onlineforecast package
library(onlineforecast)
lp_vector_cpp <- onlineforecast:::lp_vector_cpp

# Load the data
D <- readRDS("data_soenderborg.RDS")

# Make the k = 1 "design matrix"
X <- data.frame(t = D$t, P = D$P4, Ta = lagvec(D$Ta$k1,1), I = lagvec(D$I$k1,1), tday = D$tday$k0)

# Make a training set, first 3 month, and a test set
# Just keep the indexes
tstart <- "2010-12-01"
ttest <- "2011-02-01"
tend <- "2011-04-01"

# Cut only the necessary period
X <- X[in_range(tstart,X$t,tend), ]

# Index vectors for the two sets
itrain <- in_range(tstart, X$t, ttest)
itest <- in_range(ttest, X$t, tend)
#----------------------------------------------------------------


#----------------------------------------------------------------
# We know that there are dynamics from Ta to P

# The low-pass filter function is from the onlineforecast package

# Apply a low-pass filter on the input
X$TaLp <- lp_vector_cpp(X$Ta, a1 = 0.99)
# and plot the test set
plot(X$t[itest], X$Ta[itest], type = "l")
lines(X$t[itest], X$TaLp[itest], col = 2)

# Use it to make a model
# Fit a linear model on the training set
fit <- lm(P ~ TaLp + I, X[itrain, ])

# Are the coefficients significant?
summary(fit)

# Predict (keep the predictions in X for later comparison with other forecasts from other models)
X$PhatLp <- predict(fit, X)

# and plot
plot(X$t[itest], X$P[itest], type = "l")
lines(X$t[itest], X$PhatLp[itest], col = 2)

# The score for the test set
rmse(X$P[itest] - X$PhatLp[itest])

# Are we happy now?
#----------------------------------------------------------------



#----------------------------------------------------------------
# We have to tune the low-pass coefficient, do it with an optimizer
# We need our objective function, note that it can either:
#   - Return fit for analysis (for analysis)
#   - Return the RMSE score (for optimizer)
#
obj <- function(prm, frml, data, itrain, returnfit = FALSE) {
    # Inputs to lowpass filter
    # Just overwrite the column in data
    for(nm in names(prm)){
        data[ ,nm] <- lp_vector_cpp(data[ ,nm], a1 = prm[nm])
    }
    # Fit the model, ONLY on the training set
    fit <- lm(frml, data[itrain, ])
    # Calculate the objective function
    print(val <- rmse(fit$residuals))
    # Either return the fit and more
    if(returnfit){
        return(list(val = val,
                    fit = fit,
                    yhat = predict(fit, data)))
    }else{
        # Or just return the score
        return(val)
    }
}

# The formula in the model
frml <- "P ~ Ta + I"

# Check that it returns the RMSE score
obj(c(Ta=0.98, I=0.98), frml, X[itrain, ])

# Run the optimizer to tune the filter coefficients
result <- optim(c(Ta=0.98,I=0.98), obj, lower = c(0.3,0.1), upper = c(0.999,0.999), frml=frml, data=X[itrain, ], method="L-BFGS-B")

# The optimizer result
result
#----------------------------------------------------------------



#----------------------------------------------------------------
# Now let's analyse the predictions

# Use the objective function, but now get the fit and the predictions
L <- obj(result$par, frml, X, itrain, returnfit = TRUE)

# Coefficients
summary(L$fit)

# Keep the predictions
X$PhatLpOpt <- L$yhat

# Plot the predictions for the test set
plot(X$t[itest], X$P[itest], type = "l")
lines(X$t[itest], X$PhatLpOpt[itest], col = 2)

# The score
rmse(X$P[itest] - X$PhatLpOpt[itest])

# Did we improve?
#----------------------------------------------------------------



#----------------------------------------------------------------
# We miss something: a diurnal curve

# Use periodic base splines
#install.packages("pbs")
library(splines)
library(pbs)

# We have the hour of the day
X$tday

# Hey that's simple now! Add periodic base splines to the formula
frml <- as.formula(P ~ 0 + pbs(tday,df=5,intercept = TRUE) + Ta + I)

# Tune the low-pass coefficients
result <- optim(c(Ta=0.98,I=0.98), obj, lower = c(0.3,0.1), upper = c(0.999,0.999), frml=frml, data=X[itrain, ], method="L-BFGS-B")

result

# Get the fit and the predictions
L <- obj(result$par, frml, X, itrain, returnfit = TRUE)

summary(L$fit)

X$PhatDiurnal <- L$yhat

# Plot the predictions for the test set
plot(X$t[itest], X$P[itest], type = "l")
lines(X$t[itest], X$PhatDiurnal[itest], col = 2)

# The score, compare it to the "simpler" models
rmse(X$P[itest] - X$PhatLp[itest])
rmse(X$P[itest] - X$PhatLpOpt[itest])
rmse(X$P[itest] - X$PhatDiurnal[itest])
#----------------------------------------------------------------



#----------------------------------------------------------------
# (Out of scope for reporting) We can use Fourier series as base functions

# Fourier series for one day of hourly values
x <- (0:23 + 0.5) / 24
nharmonics <- 4
L <- lapply(1:nharmonics, function(i) {
    val <- data.frame(sin(i * x * 2 * pi), cos(i * x * 2 * pi))
    names(val) <- paste0(c("sin", "cos"), i)
    return(val)
})
Xtmp <- do.call("cbind", L)
#
par(mfrow = c(2,1))
plot(Xtmp$sin1, type = "b")
for(i in 2:ncol(Xtmp)) {
    lines(Xtmp[ ,i], col = i, type = "b")
}
#
plot(Xtmp[ ,ncol(Xtmp)], type = "b")
# A linear combination can form any harmonic function
plot(apply(runif(nharmonics * 2) * t(Xtmp), 2, sum), type = "b")

# How many harmonics make sense to maximum include when the period is in 24 steps?
#----------------------------------------------------------------


#----------------------------------------------------------------
# Fit a diurnal curve with Fourier series as base functions
tmp <- fs(X$tday/24, nharmonics=3)
tmp <- do.call("cbind", tmp)

Xfit <- cbind(X,tmp)

frml <- as.formula(P ~ sin1 + cos1 + sin2 + cos2 + sin3 + cos3 + Ta + I)

# Tune the low-pass coefficients
result <- optim(c(Ta=0.98,I=0.98), obj, lower = c(0.3,0.1), upper = c(0.999,0.999), frml=frml, data=Xfit[itrain, ], method="L-BFGS-B")

result

# But now we can also get the fit and the predictions
L <- obj(result$par, frml, Xfit, itrain, returnfit = TRUE)

summary(L$fit)

X$PhatDiurnalFS <- L$yhat

# Plot the predictions for the test set
plot(X$t[itest], X$P[itest], type = "l")
lines(X$t[itest], X$PhatDiurnalFS[itest], col = 2)

# The score, compare it to the "simpler" models
rmse(X$P[itest] - X$PhatLp[itest])
rmse(X$P[itest] - X$PhatLpOpt[itest])
rmse(X$P[itest] - X$PhatDiurnal[itest])
rmse(X$P[itest] - X$PhatDiurnalFS[itest])
#----------------------------------------------------------------
