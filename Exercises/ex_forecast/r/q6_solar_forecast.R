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

# Load the data
D <- readRDS("data_allinge.RDS")
attr(D$t, "tzone") <- "GMT"

# Make a training set of 3 months, and a then test set with 1 month
tstart <- "2009-01-01"
ttest <- "2009-07-01"
tend <- "2009-09-01"

# Cut only the necessary period
D <- subset(D, in_range(tstart,D$t,tend))
#----------------------------------------------------------------


#----------------------------------------------------------------
# RLS for solar forecasting

# Go for 24 hours ahead, so take the 24-step global radiation NWP (in I) and lag it to sync with the observations
k <- 24
X <- data.frame(t=D$t, Ps=D$Ps, I=lagvec(D$I[ ,pst("k",k)],k), Iobs = D$Iobs, tday=D$tday$k0)

# Keep indexes of the periods
itrain <- in_range(tstart, X$t, ttest)
itest <- in_range(ttest, X$t, tend)

# Plot for the entire period
par(mfrow = c(2,1))
plot(X$t, X$Ps, type = "l")
plot(X$t, X$I, type = "l", col = "yellow")

# Plot a shorter period
with(subset(X, as.Date(t) >= "2009-06-01" & as.Date(t) < "2009-08-01"),{
    par(mfrow = c(2,1))
    # Plot the series
    plot(t, Ps, type = "b", col = "black")
    # Plot the averages for each hour of the day
    dummy <- cbind(tday, Iobs)
    IobsAv <- aggregate(Iobs~tday,NULL, mean)
    IAv <- aggregate(I~tday,NULL, mean)
    plot(IAv, type = "b", col = "gold", main = "Average Solar Radiation obsvered and forecasted per hour")
    lines(IobsAv[,1], IobsAv[,2], type = "b", col = "black", lty = 2)
    legend("topleft", legend=c("Forecast", "Observation"),
           col=c("gold", "black"), lty=1, cex=1, bty = "n")
    par(mfrow = c(1,1))
})

# See the scatter plot
plot(X$I, X$Ps)
# Fit a linear regression model
fit <- lm(Ps ~ 0 + I, X[itrain, ])
abline(fit)

# RMSE on test set
X$residualsLm <- X$Ps - predict(fit, X)
cat("lm RMSE: ",rmse(X$residualsLm[itest]), "\n")

# Take a look at the residuals, is there a pattern?
with(X[itrain, ][1:300,], {
    par(mfrow = c(3,1))
    plot(t, Ps, type = "l", col = "black")
    plot(t, I, type = "l", col = "gold")
    plot(t, residualsLm, type = "p")
    par(mfrow = c(1,1))
})

#----------------------------------------------------------------



#----------------------------------------------------------------
# Explore the residuals more, is there a pattern depeding on the time of day?
with(X[itrain[1:300], ], {
    par(mfrow = c(2,1))
    plot(tday, residualsLm)
    abline(h = 0, col = "red")
    boxplot(residualsLm ~ tday)
    par(mfrow = c(1,1))
})

# Divide data into morning and afternoon and see if the relation change
# Only morning
Xmorning <- X[aslt(X$t)$hour <= 12, ]
plot(Xmorning$I, Xmorning$Ps)
abline(lm(Ps ~ I, Xmorning))
# Afternoon
Xafternoon <- X[aslt(X$t)$hour > 12, ]
points(Xafternoon$I, Xafternoon$Ps, col = 2)
abline(lm(Ps ~ I, Xafternoon), col = 2)
#----------------------------------------------------------------


#----------------------------------------------------------------
# Use a base spline model with lm
# Use the time of day to calculate base splines and multiply with I
#   in this way the function between Ps and I can change conditional on time of day

# Fit and predict
frml <- "Ps ~ 0 + bs(tday, df=5, Boundary.knots=c(5,20)) : I"
fitLmBs <- lm(frml, X[itrain, ])
summary(fitLmBs)
X$residualsLmBs <- X$Ps - predict(fitLmBs, X)

# The score in the test period
cat("lm spline RMSE: ", rmse(X$residualsLmBs[itest]), "\n")

# See if that helps on the residuals
par(mfrow = c(2,1))
boxplot(X$residualsLm ~ X$tday)
boxplot(X$residualsLmBs ~ X$tday)
par(mfrow = c(1,1))

# Plot forecasts for the test set
with(X[itest, ], {
    plot(t, Ps, type="l")
    lines(t, Ps - residualsLm, col=2)
    lines(t, Ps -residualsLmBs, col=3)
    legend("topleft", legend=c("Obs", "lm", "lm splines"),
           col=c("black", "red", "green"), lty=1, cex=1, bty = "n")
})

# A shorter period
with(X[itest,][24:(24*5),], {
    plot(t, Ps, type="l")
    lines(t, Ps - residualsLm, col=2)
    lines(t, Ps -residualsLmBs, col=3)
    legend("topleft", legend=c("Obs", "lm", "lm splines"),
           col=c("black", "red", "green"), lty=1, cex=1, bty = "n")
})
#----------------------------------------------------------------



#----------------------------------------------------------------
# Use a base spline model with rls

# Write an objective function calculating the score
obj <- function(prm, frml, data, k, ieval = 1:nrow(data)) {
    print("--------")
    print(paste("prm =",prm))
    # Run the RLS
    fit <- rls(as.formula(frml), lambda=prm[1], data, k)
    # Evaluate only on the ieval rows
    print(paste("score =",score <- rmse(fit$residuals[ieval])))
    return(score)
}

# To have a "burn-in" period, then set ieval, such the first 5 days are not included in calculating the score
ieval <- itrain
ieval[1:(24*5)] <- FALSE

# Optimize the forgetting factor lambda
result <- optimize(obj, lower = 0.98, upper = 0.999, frml = frml, data = X[itrain, ], k = k, ieval = ieval)

cat("optimal lambda:", result$minimum, "\n")
# Calculate the forecasts and keep the residuals
fit <- rls(as.formula(frml), lambda = result$minimum, X, k)
X$residualsRlsBs <- fit$residuals

# Plot the forecasts
with(X[itest, ], {
    plot(Ps, type = "l")
    lines(Ps - residualsRlsBs, col = 2)
    lines(Ps - residualsLmBs, col = 3)
})

# Plot a shorter period
with(X[itest, ][(24*10):(24*15),], {
    plot(t,Ps, type = "l")
    lines(t,Ps - residualsRlsBs, col = 2)
    lines(t,Ps - residualsLmBs, col = 3)
    legend("topleft", legend=c("Obs", "rls splines", "lm splines"),
           col=c("black", "red", "green"), lty=1, cex=1, bty = "n")
})

# Any improvement?
cat("lm splines RMSE: ", rmse(X$residualsLmBs[itest]), "\n")
cat("rls splines RMSE: ", rmse(X$residualsRlsBs[itest]), "\n")
#----------------------------------------------------------------


#----------------------------------------------------------------
# Use the onlineforecast package

# Generate a new model object
model <- forecastmodel$new()
# Set the name of the output variable
model$output = "Ps"
# Define inputs with transformations
model$add_inputs(I = "bspline(tday, df=10, Boundary.knots=c(5,18)) %**% I")
# The rls parameter
model$add_regprm("rls_prm(lambda=0.9)")
# Bounds for the parameters to be optimized
model$add_prmbounds(lambda = c(0.95, 0.99, 0.99999))
# Calculate forecasts for the k horizon
model$kseq <- k

# Set the period to evaluate the scorefunction and check it
D$scoreperiod <- ieval

# Take only the data needed (runs faster)
Dtrain <- subset(D, itrain, kseq=model$kseq)
# Optimize the parameters for the k-step horizon
rls_optim(model, Dtrain)$par

# Fit on the entire period
val <- rls_fit(model$prm, model, D, returnanalysis = TRUE)
# Calculate the score for the test period only
X$residualsOnline <- unlist(residuals(val$Yhat, D[[model$output]]))
    
cat("onlineforecast RMSE: ", rmse(X$residualsOnline[itest]), "\n")
#----------------------------------------------------------------


#----------------------------------------------------------------
# Compare the predictions to the package results
iplot <- which(itest)[1:(5*24)]
plot(X$t[iplot], X$Ps[iplot], type="l", lwd=1.5)#, xlim=c(ct("2011-03-01"),ct("2011-04-05")))
lines(X$t[iplot], X$Ps[iplot] - X$residualsOnline[iplot], col=2)
lines(X$t[iplot], X$Ps[iplot] - X$residualsRlsBs[iplot], col=3)
## The difference
legend("topright", c("Obs.","Online","RLS"), col=1:3, lty=1, bg="white")


# The RMSE scores
# To compare it's important to take the exact same points
# so find the ones that are not NA for all of them
iok <- apply(X[ ,grep("residuals", names(X))], 1, function(x){all(!is.na(x))})
#
iok <- itest & iok
cat("lm RMSE: ", rmse(X$residualsLm[iok]), "\n")
cat("lm splines RMSE: ",rmse(X$residualsLmBs[iok]), "\n")
cat("rls splines RMSE: ",rmse(X$residualsRlsBs[iok]), "\n")
cat("onlineforecast RMSE: ",rmse(X$residualsOnline[iok]), "\n")
#----------------------------------------------------------------


#----------------------------------------------------------------
# Forecasts for multi-horizons
model$kseq <- 1:35
# Run on the entire period
val <- rls_fit(model$prm, model, D, returnanalysis = TRUE)

# Calculate the RMSE score as a function of the horizon (for the test period only)
plot(score(residuals(val), itest))

# See the forecasts
D$Yhat <- val$Yhat
plot_ts(D, "Ps|Yhat", c("2009-05-01","2009-05-07"), kseq=c(1,12,24,36))

# See the RMSE as a function of the horizon on the entire period (only complete cases)
plot(model$kseq, score(residuals(val)))
#----------------------------------------------------------------
