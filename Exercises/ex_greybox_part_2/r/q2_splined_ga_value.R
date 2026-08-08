# -------------------------------------------------------------------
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

# Change time from seconds to 100's of hours (better than hours for the optimizer)
D$t <- D$t/(3600)/(100)

# Plot it
plotmulti(D, c("YTi","Te","Qi","G","stepQi"), xnm="timedate", ylab=c("Ti (c)","Te (C)","Qi (W)","Gv (W/m2)","stepQi"))

# Plot the different solar radiation measuresments
plotmulti(D ,c("sunElevation$","Gh.1|Gv"))

# Set solar radiation to 0 when sun is below horizon
D$Gv[ D$sunElevation < 0 ] <- 0
D$Gh.1[ D$sunElevation < 0 ] <- 0
D$Gh[ D$sunElevation < 0 ] <- 0
# -------------------------------------------------------------------


# -------------------------------------------------------------------
# Investigate how gA change

# Note, that here we set up the model directly (i.e. not wrapped in a function)

# Generate a new object of class ctsmTMB
obj <- init("TiTwGARandomWalk")
# Add system equations and thereby also states
obj$addSystem(dTi ~ ( 1/(Ci*Riw)*(Tw-Ti) + GA/Ci*Gh + 1/Ci*Qi )*dt + (1+(stepQi*sigmalevel)) * sigmaTi*dw1,
              dTw ~ ( 1/(Cw*Riw)*(Ti-Tw) + 1/(Cw*Rwe)*(Te-Tw) )*dt + (1+(stepQi*sigmalevel)) * sigmaTw*dw2,
              dGA ~ sigmaGA*dw3)
# Set the names of the inputs
obj$addInput(Te,Gh,Qi,stepQi)

# Set the observation equation: Ti is the state, YTi is the measured output
obj$addObs(YTi ~ Ti)

# Set the variance of the measurement error
obj$setVariance(YTi ~ sigmaYTi)

# Set algebraic etc.
initmore(obj)

# Set the initial value (for the optimization) of the value of the state at the starting time point
obj$setParameter(
  Ci = c(init=10 ,lb=1e-5  ,ub=1e4),
  Cw = c(init=10 ,lb=1e-5  ,ub=1e4),
  Riw = c(init=10,lb=1E-5  ,ub=1e4),
  Rwe = c(init=10,lb=1E-5  ,ub=1e4),
  logsigmaTi = c(init=1   ,lb=-50   ,ub=10), 
  logsigmaTw = c(init=1   ,lb=-50   ,ub=10), 
  logsigmaGA = c(init=1   ,lb=-50   ,ub=10), 
  logsigmaYTi = c(init=-1  ,lb=-50   ,ub=10), 
  sigmalevel= c(init=1  ,lb=0    ,ub=100) )

# Set initial state mean and covariance
obj$setInitialState(list(x0 = c(Ti=D$YTi[1], Tw=D$YTi[1], GA=0),
                         p0 = 10*diag(3)))

# Get sampling time and reduce it for the ode solvers
sample.dt <- D$t[2] - D$t[1]  # sampling time 600 seconds
dt.reduction.factor <- 1
ode.dt <- sample.dt / dt.reduction.factor

# Estimate the parameters 
fit <- obj$estimate(D, ode.timestep=ode.dt, ode.solver="rk4")

# Plot the gA state (filtered, i.e. after each data update - k.ahead=0)
dev.off()
par(mfrow=c(3,1))
val <- data.frame(GA = fit$states$mean$posterior[ ,"GA"],
                  sd.GA = fit$states$sd$posterior[ ,"GA"])

# plot Gh
plot(D$timedate, D$Gh, ylab = "Gh", xlab = "Time")
# Plot GA with 95% confidence region
plot(D$timedate, val$GA, ylab = "gA", xlab = "Time", type="n", ylim=c(-0.1,0.1))
polygon(c(D$timedate, rev(D$timedate)), c(val$GA + 1.96*val$sd.GA,rev(val$GA - 1.96*val$sd.GA)), col="grey", border=NA)
lines(D$timedate, val$GA, ylab = "gA", xlab = "Time")
# Plot angle vs gA
plot(D$sunAzimuth, val$GA, ylab = "gA", xlab = expression("Sun Azimuth ("*degree*")"))
abline(h=0)
# -------------------------------------------------------------------


# -------------------------------------------------------------------
# Splined gA curve

# Model using base splines
library(splines)

dev.off()
plot(D$sunAzimuth, D$sunElevation)
abline(h = 0)

# Uncomment and inset the boundary angles (in radians) below
# azimuth_boundary <- c(?, ?)

# Create base splines
Dbs <- as.data.frame(bs(D$sunAzimuth,
                        df=4,
                        Boundary.knots=c(azimuth_boundary[1], azimuth_boundary[2]),
                        intercept=TRUE))

# Name the columns and bind together with the data
names(Dbs) <- paste0("Gbs",names(Dbs))
D <- cbind(D,Dbs)

# Play around with the value of the spline coefficients and see how they affect the gA curve
gAcoef <- c(1.7, 0.2, 1, 1.2)
# Plot spline function
with(subset(D, as.POSIXlt(D$timedate)$yday == 179),{
  plot(sunAzimuth, (gAcoef[1] * ifelse(sunElevation > 0, Gbs1, NA) +
                      gAcoef[2] * ifelse(sunElevation > 0, Gbs2, NA) +
                      gAcoef[3] * ifelse(sunElevation > 0, Gbs3, NA) +
                      gAcoef[4] * ifelse(sunElevation > 0, Gbs4, NA)),
       type = "l", ylab = "y")
})


# Fit model with a spline gA-curve ------------------------------------------------


# Generate a new object of class ctsmTMB
obj <- init("TiTwGASplines")
# Add system equations and thereby also states
obj$addSystem(dTi ~ ( 1/(Ci*Riw)*(Tw-Ti) + 1/Ci*Qi + Gh * (gA1 * Gbs1 + gA2 * Gbs2 + gA3 * Gbs3 + gA4 * Gbs4)/Ci)*dt + (1+(stepQi*sigmalevel))* sigmaTi*dw1)
obj$addSystem(dTw ~ ( 1/(Cw*Riw)*(Ti-Tw) + 1/(Cw*Rwe)*(Te-Tw) )*dt + (1+(stepQi*sigmalevel))*sigmaTw*dw2)


# Set the names of the inputs
obj$addInput(Te, Gbs1, Gbs2, Gbs3, Gbs4, Qi, stepQi, Gh)

# Set the observation equation: Ti is the state, YTi is the measured output
obj$addObs(YTi ~ Ti)
# Set the variance of the measurement error
obj$setVariance(YTi ~ sigmaYTi)

# Add algebraic eqs.
initmore(obj)

# Set the initial value (for the optimization) of the value of the state at the starting time point
# NOTE:: The gA1 and gA3 parameters is fixed at zero for a better fit.
obj$setParameter(
  Ci = c(init=10 ,lb=1e-5  ,ub=1e4),
  Cw = c(init=10 ,lb=1e-5  ,ub=1e4),
  Riw = c(init=10,lb=1E-5  ,ub=1e4),
  Rwe = c(init=10,lb=1E-5  ,ub=1e4),
  # 
  gA1 = c(init=1e-1 ,lb=1e-10 ,ub=10),
  gA2 = c(init=1e-1 ,lb=1e-10 ,ub=10),
  gA3 = c(init=1e-1 ,lb=1e-10 ,ub=10),
  gA4 = c(init=1e-1 ,lb=1e-10 ,ub=10),
  # 
  logsigmaTi = c(init=1   ,lb=-50   ,ub=10),
  logsigmaTw = c(init=1   ,lb=-50   ,ub=10),
  logsigmaYTi = c(init=-1  ,lb=-50   ,ub=10),
  sigmalevel= c(init=1  ,lb=0    ,ub=100)
)

# Set initial state mean and covariance
obj$setInitialState(list(x0 = c(Ti=D$YTi[1], Tw=D$YTi[1]),
                         p0 = 10*diag(2)))

# Get sampling time and reduce it for the ode solvers
sample.dt <- D$t[2]-D$t[1]
dt.reduction.factor <- 1
ode.dt <- sample.dt / dt.reduction.factor

# Estimate
fit2 <- obj$estimate(D, ode.timestep=ode.dt, ode.solver="rk4")
# Note: Look at the maximum gradient component of this fit - its quite large.
# Now follow the instructions below

# Inspect the fit, and notice that the parameter gA1 is basically zero.
fit2

# It is better to fix gA1 to zero, to reduce parameter space and help the optimizer
# Run the line below to overwrite the previous set parameter value
obj$setParameter(
  gA1 = c(init=1e-20)
)

# Then rerun the estimation
fit2 <- obj$estimate(D, ode.timestep=ode.dt, ode.solver="rk4")
# Is the convergence better now? What happened to the maximum gradient component?

# Plot the estimated gA curve ----------------------------------------------------
pars0 <- obj$getParameters()
pars <- pars0[,"estimate"]
names(pars) <- rownames(pars0)
bscoef <- pars[c("gA1","gA2","gA3","gA4")]
bscoef.sd <- fit2$sd.fixed[c("gA1","gA2","gA3","gA4")]
bscoef.sd[is.na(bscoef.sd)] <- 0 #set the standard deviation of gA1 to zero
xseq <- seq(1, 5, len = 100)
Dbs_seq <- bs(xseq, df=4, Boundary.knots=c(1,5), intercept=TRUE)
y.mean <- Dbs_seq %*% bscoef
y.lower <- Dbs_seq %*% (bscoef - 1.96 * bscoef.sd)
y.upper <- Dbs_seq %*% (bscoef + 1.96 * bscoef.sd)
plot(xseq * 180 / (pi), y.mean,
     ylab = "gA splined", xlab = expression("Sun Azimuth ("*degree*")"), xlim = c(0, 360), ylim=c(-0.05, 0.2), type = "l")
lines(xseq * 180 / (pi), y.lower,lty="dashed")
lines(xseq * 180 / (pi), y.upper,lty="dashed")


# You can now try to run the estimation again with using Gv instead of Gh ----------------------------------------------------
# Quick way is simply to replace the time series, instead of re-coding the model (model could be more generic coded)
# and the re-running the model fitting code above. 
# Uncomment and run the line below:
# D$Gh <- D$Gv
