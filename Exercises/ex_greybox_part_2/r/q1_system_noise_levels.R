#----------------------------------------------------------------
# Setup
rm(list=ls())

# Set working dir.
setwd(dirname(rstudioapi::documentPath()))

# Source functions
sapply(dir("functions",full.names=TRUE), source)

# Load the package
library(ctsmTMB)

# Averaging period Ts is in minutes
D <- prepare_data(readSeries("X5", Ts=10, nlags=NA), samples_after_Qi_step = 5)

# Change time from seconds to hours
D$t <- D$t/(3600)

# Plot it
plotmulti(D, c("YTi","Te","Qi","G","stepQi"), xnm="timedate", ylab=c("Ti (c)","Te (C)","Qi (W)","Gv (W/m2)","stepQi"))
#----------------------------------------------------------------


#----------------------------------------------------------------
# Compare the two models: with and without changing system noise level
sample.dt <- D$t[2] - D$t[1]
dt.reduction.factor <- 10
ode.dt <- sample.dt / dt.reduction.factor

# TiTw with constant system noise
TiTw <- model("TiTw")

# First check the initial parameter values with a simulation
pred <- TiTw$predict(D, ode.timestep=ode.dt, ode.solver="rk4")
plot(pred$observations[ ,"YTi"], col="tomato", type="l")
points(D$YTi, pch=16, cex=0.8)

# Now estimate the parameters
fit1 <- TiTw$estimate(data = D, ode.timestep = ode.dt, ode.solver="rk4")

# TiTw with two levels of system noise
TiTwSigmalevels <- model("TiTwSigmalevels")
fit2 <- TiTwSigmalevels$estimate(data = D, ode.timestep = ode.dt, ode.solver="rk4")

# Make predictions for both models and investigate the results
pred1 <- TiTw$predict(D, ode.solver="rk4", ode.timestep=ode.dt)$observations
pred2 <- TiTwSigmalevels$predict(D, ode.solver="rk4", ode.timestep=ode.dt)$observations

# See the estimated parameters and likelihoods
summary(fit1)
summary(fit2)
fit1$nll
fit2$nll


# Plot
par(mfrow=c(3,1))
plot(D$t, D$Ti, type="s", xlab="Time", ylab="Ti")
title(main="Observations and simulations")
lines(pred1[ ,"t.j"], pred1[ ,"YTi"], col="red", type="s")
lines(pred2[ ,"t.j"], pred2[ ,"YTi"], col="blue", type="s")
legend("topright", c("Observation","Simulation1","Simulation2"), lty=1, col=c("black","red","blue"))
# Plot residuals of constant noise level model
plot(fit1$residuals$residuals[ ,"t"], fit1$residuals$residuals[ ,"YTi"], xlab="Time", ylab="Residuals")
title(main="Constant level system noise")
lines(fit1$residuals$sd[ ,"t"], fit1$residuals$sd[ ,"YTi"], col="blue", type="s")
legend("topright", c("Residuals","Noise standard deviation"), lty=c(-1,1), pch=c(1,-1), col=c(1,4))
# Plot residuals of two-level noise model
plot(fit2$residuals$residuals[ ,"t"], fit2$residuals$residuals[ ,"YTi"], xlab="Time", ylab="Residuals")
title(main="Two level system noise")
lines(fit2$residuals$sd[ ,"t"], fit2$residuals$sd[ ,"YTi"], col="blue", type="s")
legend("topright", c("Residuals","Noise standard deviation"), lty=c(-1,1), pch=c(1,-1), col=c(1,4))
#----------------------------------------------------------------


#----------------------------------------------------------------
# Examine the residuals from the two-level model
par(mfrow=c(3,1))
t <- fit2$residuals$residuals[ ,"t"]
# The one-step prediction residuals
plot(t, fit2$residuals$residuals[ ,"YTi"])
title(main="One-step residuals")
# The normalized (or standardized) one-step prediction residuals
plot(t, fit2$residuals$normalized[ ,"YTi"])
title(main="Normalized one-step residuals")
# Calculated in another way
# Get the variance of the one-step prediction residuals
varresiduals <- c(do.call("rbind", fit2$residuals$cov))
# Get the standard deviation
sdresiduals <- sqrt(varresiduals)
# Standardize and plot
plot(t, fit2$residuals$residuals[ ,"YTi"] / sdresiduals)
title(main="Standardized one-step residuals")

# ACF and cumulated periodogram of the residuals
res <- fit2$residuals$normalized[ ,"YTi"]
acf(res, lag.max=8*24, main="")
title(main="ACF of residuals", line=0.5)
# The cumulated periodogram 
cpgram(res, main="")
title(main="Cumulated periodogram", line=0.5)
plot(fit2)

# The estimated HLC-value for the TiThTe model
i <- grep("^R", names(fit2$par.fixed))
x <- fit2$par.fixed[i]
HLC <- 1/sum(x)
print(HLC) # W/C

# The covariance for the two estimated R values
cov <- fit2$cov.fixed[i,i]

# Calculate the uncertainty of the HLC value with a linear approximation to the covariance
# The Jacobian, the derived of the HLC-value with respect to each estimate in fit$xm[i]
J <- t( sapply(1:length(x), function(ii,x){ -1/sum(x)^2 }, x=x) )
# The estimated variance of HLC
varHLC <- J %*% cov %*% t(J)    
# and standard deviance
sdHLC <- sqrt(varHLC)
# The 95% confidence interval
print(c(HLC-1.96*sdHLC, HLC+1.96*sdHLC))

# Calculate the uncertainty of the HLC value with a simulation approach
# Needed for multivariate normal distribution simulation
require(MASS)
# Generate multivariate normal random values
Rsim <- mvrnorm(n=1000000, mu=x, Sigma=cov)
# For each realization calculate the HLC-value
HLCsim <- 1/apply(Rsim, 1, sum)
# Estimate the 2.5% and 97.5% quantiles of the simulated values as a confidence interval
quantile(HLCsim, probs=c(0.025,0.975))
#----------------------------------------------------------------
