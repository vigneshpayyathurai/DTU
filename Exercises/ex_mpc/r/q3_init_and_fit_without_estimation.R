# ----------------------------------------------------------------
# Read libraries and initiate functions
# Don't estimate the parameters
#library(ctsmr)

# For calculating matrix exponentials
# install.packages("expm")
library(expm)

# For solving linear programs
# install.packages("lpSolve")
library(lpSolve)

# Source the scripts with functions in the "functions" folder
setwd(".")
files <- dir("functions", full.names=TRUE)
for(i in 1:length(files)) source(files[i])
# ----------------------------------------------------------------


# ----------------------------------------------------------------
# OPTIONAL FOR A FASTER SOLVER (maybe use it later)
# If you have a working GLPK solver on your system and want to implement a computationally more optimized controller use the following
# install.packages("curl")
# install.packages("devtools")
# library(devtools)
# install_version("slam",version="0.1-40", repos = "http://cran.us.r-project.org")
# Now install the Rglpk which is used for solving linear programs
# install.packages("Rglpk")
# library(Rglpk)
# ----------------------------------------------------------------


# ----------------------------------------------------------------
# The grey-box model (Not used in this script the estimated result is read from a saved file, see "q3_init_and_fit.R" for the fitting)
data <- read.csv("data.csv",stringsAsFactors=FALSE)
## # Actually it was a two-rooms building, however we only use one of the rooms,
## #   so remove heating and temperature from the other room
data <- data[ ,c(-3,-7)]
# Give names to the series 
names(data) <- c("timedate","yTi","Ta","Gv","Ph")

## # timedate is the time in POSIXct, make t in hours since begining
data$timedate <- as.POSIXct(data$timedate, tz="GMT")
data$t <- as.double(data$timedate-data$timedate[1], units="hours")

## # Init and set the system equations
## model <- ctsm()
## model$addSystem(dTi ~ (1/(Ci*Rm)*(Tm-Ti) + 1/(Ci*Ri)*(Ta-Ti) + 1/Ci*Ph + eta*Aw/Ci*Gv)*dt + exp(p11)/Ci*dw11)
## model$addSystem(dTm ~ (1/(Cm*Rm)*(Ti-Tm) + (1-eta)*Aw/Cm*Gv)*dt + exp(p22)/Cm*dw22)
## # Set the names of the inputs
## model$addInput(Ta,Ph,Gv)
## # Set the observation equation: Tia is the state, yTi is the measured output
## model$addObs(yTi ~ Ti)

## # Set the variance of the measurement error
## model$setVariance(yTi ~ exp(e11))

## # Set the initial value (for the optimization) of the value of the state at the starting time point
## model$setParameter(  Ti0 = c(init=25  ,lb=0     ,ub=35 ) )
## model$setParameter(  Tm0 = c(init=25  ,lb=0     ,ub=35 ) )

## # Set the initial value for the optimization
## model$setParameter( Ci = c(init=6   ,lb=1E-5  ,ub=20) )
## model$setParameter( Cm = c(init=12   ,lb=1  ,ub=50) )
## model$setParameter( Ri = c(init=10   ,lb=1     ,ub=80) )
## model$setParameter( Rm = c(init=1   ,lb=1E-10     ,ub=10) )
## model$setParameter( Aw = c(init=1   ,lb=1E-10     ,ub=10) )
## model$setParameter( eta = c(init=0.5   ,lb=0     ,ub=1) )
## model$setParameter( p11 = c(init=1   ,lb=-30   ,ub=10 ) )
## model$setParameter( p22 = c(init=1   ,lb=-30   ,ub=10 ) )
## model$setParameter( e11 = c(init=-1  ,lb=-50   ,ub=10 ) )
## # Run the parameter optimization
## fit1 <- model$estimate(data)

## Estimated <- list2env(as.list(fit1$xm))

## A <- matrix(sapply(fit1$model$sys.eqs$amat,eval,envir=Estimated), nrow=length(fit1$model$states))
## B <- matrix(sapply(fit1$model$sys.eqs$bmat,eval,envir=Estimated), nrow=length(fit1$model$states))
## C <- matrix(sapply(fit1$model$obs.eqs$cmat,eval,envir=Estimated), nrow=length(fit1$model$outputs))
## D <- matrix(sapply(fit1$model$obs.eqs$dmat,eval,envir=Estimated), nrow=length(fit1$model$outputs))

# Load the matrices
L <- readRDS("EstimatedParamters.RDS")
A <- L$A
B <- L$B
C <- L$C
D <- L$D
fit1 <- L$fit1
# ----------------------------------------------------------------


# ----------------------------------------------------------------
# Change from air heating to floor heating
altB <- B
altB[1,2] <- 0
altB[2,2] <- 1/fit1$xm["Cm"]
# ----------------------------------------------------------------


# ----------------------------------------------------------------
# Parameters of continous time model
A
B    # Air heating 
altB # floor heating
C
D

# Discretize the model to the sampling time of the data 

# The sampling time (it's in hours to match the units of the grey-box model)
dt <- diff(data$t)[1] 

# Calculate the discrete matrices
# State-transition matrix
Ad <- expm(A*dt)
# Input matrix with air heating
Bd <- solve(A)%*%(Ad-diag(dim(A)[1]))%*%B
# Input matrix with floor heating
altBd <- solve(A)%*%(Ad-diag(dim(A)[1]))%*%altB
# Observation matrices
Cd <- C
Dd <- D

# Parameters of Discrete time model
Ad
Bd    # Air heating
altBd # Floor heating
Cd
Dd
# ----------------------------------------------------------------
