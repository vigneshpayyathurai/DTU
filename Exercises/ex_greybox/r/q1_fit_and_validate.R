#----------------------------------------------------------------
# Init by deleting all variables and functions
rm(list=ls())

# Set the working directory (works in RStudio)
setwd(dirname(rstudioapi::documentPath()))

# Source the scripts with functions in the "functions" and "models" folder
files <- dir("functions", full.names=TRUE)
for(i in 1:length(files)) source(files[i])
#----------------------------------------------------------------


#----------------------------------------------------------------
# Install the packages used
# Comment out to install
# install.packages("ctsmTMB")
# - Or directly from github
# install.packages("remotes")
# remotes::install_github(repo="phillipbvetter/ctsmTMB", dependencies=TRUE)
#----------------------------------------------------------------


#----------------------------------------------------------------
# Load the package
library(ctsmTMB)
#----------------------------------------------------------------


#----------------------------------------------------------------
# The documentation is found by
?ctsmTMB
#----------------------------------------------------------------


#----------------------------------------------------------------
# Plot the data
# Read the data into a data.frame
D <- read.csv("inputPRBS1.csv", sep=";", header=TRUE)
D$timedate <- asP("2009-02-05 14:26:00)") + D$t * 3600
# Plot the time series see the function in the file "functions/plotdata.R"
plotdata(D)
#----------------------------------------------------------------


#----------------------------------------------------------------
# Define a first order SDE model (one-state model)
obj = ctsmTMB$new()

# Modelname
obj$setModelname("Ti")

# Add system equations
obj$addSystem(
      dTi ~ ( 1/(Ci*Ria)*(Ta-Ti) + gA/Ci*Ps + 1/Ci*Ph )*dt + sigmaTi*dw1
)

# Add observation equations
obj$addObs(
      YTi ~ Ti
)

# Set observation equation variances
obj$setVariance(
      YTi ~ sigmaYTi^2
)

# Specify algebraic relations (non-negative parameters, which can get close to zero should have exp() for the optimizer)
obj$setAlgebraics(
      sigmaTi ~ exp(logsigmaTi),
      sigmaYTi ~ exp(logsigmaYTi)
)

# Add inputs
obj$addInput(Ta, Ps, Ph)

# Set initial state (both the mean and covariance)
obj$setInitialState(list(D$YTi[1]-5, 10*diag(1)))

# Specify parameter initial values and lower/upper bounds in estimation
obj$setParameter(
      Ci =  c(init=10  ,lb=1E-2  ,ub=200),
      Ria = c(init=15  ,lb=10  ,ub=200),
      gA =  c(init=20  ,lb=1E-2  ,ub=200),
      logsigmaTi =  c(init=1  ,lb=-50  ,ub=10),
      logsigmaYTi = c(init=1  ,lb=-50 ,ub=10)
    )

# Predict (simulation) with the initial parameters
val <- obj$predict(D, k.ahead = nrow(D))
colnames(val$observations)
head(val$observations)

# Plot the measured and predicted temperature
plot(D$t, D$YTi, xlab="t", ylab="YTi", type="l", ylim=c(10,40))
lines(val$observations[ ,"t.j"], val$observations[ ,"YTi"], col="red")

# Go back to the description
#----------------------------------------------------------------


#----------------------------------------------------------------
# Carry out parameter estimation using linear Kalman filter method
# The nlminb() function is used and convergence message "(3)", "(4)", and "(5)" are favorable.
fit <- obj$estimate(D, method="lkf")
# Go back to the description
#----------------------------------------------------------------


#----------------------------------------------------------------
# Check the sigma estimates (take the exp to the estimated values which are prefixed with "log")
logpars2real = function(x){
    ilog <- grep("^log", names(x))
    names(x) <- gsub("^log", "", names(x))
    x[ilog] <- exp(x[ilog])
    return(x)
}
logpars2real(fit$par.fixed)

# Go back to the description
#----------------------------------------------------------------


#----------------------------------------------------------------
# Now we need to analyse the residuals to validate the model
# The default validation plot is simply
plot(fit)

# We don't want to take the first predictions into account, since the residuals can be high because of the initial state
# So we remove the first three observations with the 'residual.burnin' argument.
plot(fit, residual.burnin = 3)

# However, it can be a real good idea to see the residuals with the inputs. This is done
# with the argument 'residual.vs.obs.and.inputs'
plot(fit, residual.vs.obs.and.inputs=TRUE, residual.burnin = 3)

# The acf and cpgram plots can be manually created as follows:
# Note that instead of a burn-in period, we can use the standardized residuals (in priciple we should use them)
residuals <- fit$residuals$residuals[ ,"YTi"] / fit$residuals$sd[ ,"YTi"]
plot(residuals, type="l")
# Plot the auto-correlation function and cumulated periodogram in a new window
par(mfrow=c(1,2))
# The blue lines indicates the 95% confidence interval, meaning that if it is
#  white noise, then approximately 19 out of 20 lag correlations will be inside.
acf(residuals, na.action=na.pass)
# The cumulated periodogram 
cpgram(residuals)

# Finally, it is always a good idea to verify the model with a simulation
val <- obj$predict(D, fit$par.fixed, k.ahead = nrow(D))
# Plot the measured and predicted temperature
plot(D$t, D$YTi, xlab="t", ylab="YTi", type="l", ylim=c(10,40))
lines(val$observations[ ,"t.j"], val$observations[ ,"YTi"], col="red")

# Go back to the description
#----------------------------------------------------------------


#----------------------------------------------------------------
# Different solvers of the differential equations are available.
# They are set via the 'method' and 'ode.solver' argument:
#   1. Linear Kalman filter (method="lkf") - analytic linear - if the model is linear it should be the prefered method.
#   2. Extended Kalman filter (method="ekf", ode.solver='rk4') - numerical - Explicit 4th order Runge-Kutta () - semi-fast, better accuracy, and improved stability.
#   3. Extended Kalman filter (method="ekf", ode.solver='euler') - numerical - Explicit Euler - its fast, however can be less accurate.
fit.lkf <- fit
fit.rk4 <- obj$estimate(D, method="ekf", ode.solver="rk4")
fit.euler <- obj$estimate(D, method="ekf", ode.solver="euler")

# The differences between estimations because of different solvers
fit.lkf
fit.rk4
fit.euler

fit.rk4$nll
fit.euler$nll
fit.lkf$nll

# For non-linear models an important argument to tune is the "ode.timestep",
# especially using Euler method:
#   + A large time-step yields inaccuracy in the ODE solution, and it may be unstable.
#   - The smaller the time-step the longer the computation time, in particular the compilation time.
# For more information see the HELP for all functions "?ctsmTMB"

# The thumb rule is to start with the largest step possible, and then half it and see if it has an impact
# Keep on until it stabilizes

# Here we start with the sampling time in the data: 1/12
data.sampling.time <- D$t[2] - D$t[1]
data.sampling.time

# This is the default sampling time, so what we already used.

# Let's reduce the time step take 10 times shorter steps and see if
# there are any changes to the result of the estimation
# Notice the compilation and computation time increases <- 10
reducedtimestep <- data.sampling.time / 10
fit.rk4.reducedtimestep <- obj$estimate(D, ode.timestep=reducedtimestep)
fit.euler.reducedtimestep <- obj$estimate(D, ode.solver = "euler", ode.timestep=reducedtimestep)

# Compare
fit.rk4
fit.rk4.reducedtimestep
fit.euler
fit.euler.reducedtimestep
fit.lkf

# Go back to the description
#----------------------------------------------------------------
