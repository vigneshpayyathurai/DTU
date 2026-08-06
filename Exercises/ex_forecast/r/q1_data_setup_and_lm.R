#----------------------------------------------------------------
# Init by deleting all variables and functions
rm(list=ls())
# Set the working directory
setwd(".")

# Use functions from the onlineforecast package
library(onlineforecast)

# Load the data
D <- readRDS("data_soenderborg.RDS")
#----------------------------------------------------------------


#----------------------------------------------------------------
# Learn how the data is setup

# It's a data.list, which is actually just a list
class(D)

# If you want more explanaition, see the setup-data vignette from the package
vignette("setup-data")

# Tip, see all vignettes available with (and more on http://onlineforecasting.org)
vignette(package="onlineforecast")

# Which variables
names(D)

# The class of each variable
sapply(D, class)

# NWPs are data.frames (i.e. matrices) and observations are vectors
str(D)

# From the onlineforecast package the summary function for a data.list
# If the variable has a ok all the way, it passed checks like length matches etc.
summary(D)

# The observed ambient temperature
D$Taobs
# "t" is time
plot(D$t, D$Taobs, type = "l")

# It's a vector
class(D$Taobs)

# We also have Numerical Weather Forecasts (NWPs) of ambient temperature
# Arranged as a forecast matrix
class(D$Ta)
dim(D$Ta)
names(D$Ta)

# See the forecast available at i
i <- 100
# The time
D$t[i]
# The forecast
D$Ta[i, ]

# Plot the observations and the k = 1 step ahead forecast
plot(D$t, D$Taobs, type = "l")
lines(D$t, D$Ta$k1, col = 2)

# Make a scatter plot
plot(D$Ta$k1, D$Taobs)

# Also of the k = 24 hour forecast
plot(D$Ta$k24, D$Taobs)

# Wuups, we need to lag the NWPs to be synced with the observations
# See how lagvec() works
x <- c(0,0,1,2,3,0,0)
lagvec(x, 1)
lagvec(x, 2)

# Lag the NWPs to match in time
plot(D$Taobs, lagvec(D$Ta$k1, 1))
plot(D$Taobs, lagvec(D$Ta$k24, 24))

# Which seems to be most accurate k = 1 or 24 steps ahead?
#----------------------------------------------------------------



#----------------------------------------------------------------
# Now let's make a model and calculate forecasts

# Make a data.frame with synced observations and NWPs

# Make the k = 1 steps ahead "design matrix"
# Use P4, which is the load from House 4
X <- data.frame(t = D$t, P = D$P4, Ta = lagvec(D$Ta$k1,1), I = lagvec(D$I$k1,1))
# Example of k=36 design matrix (uncomment to replace line above)
#X <- data.frame(t = D$t, P = D$P4, Ta = lagvec(D$Ta$k36,36), I = lagvec(D$I$k36,36))

# Make a training set, first 3 month, and a test set
# Just keep the indexes
tstart <- "2010-12-01"
ttest <- "2011-02-01"
tend <- "2011-04-01"

# Cut out the period
X <- X[in_range(tstart,X$t,tend), ]

# Index vectors for the two sets
itrain <- in_range(tstart, X$t, ttest)
itest <- in_range(ttest, X$t, tend)

# Fit a linear model on the training set
fit <- lm(P ~ Ta + I, X[itrain, ])

# Are the coefficients significant?
summary(fit)

# Predict 
X$PhatLm <- predict(fit, X)

# Plot the test set
plot(X$t[itest], X$P[itest], type = "l")
lines(X$t[itest], X$PhatLm[itest], col = 2)

# The score
rmse(X$P[itest] - X$PhatLm[itest])

# Normalized with average load (NRMSE)
rmse(X$P[itest] - X$PhatLm[itest]) / mean(X$P[itest], na.rm=TRUE)
#----------------------------------------------------------------
