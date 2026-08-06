# ----Initialize-------------------------------------------------
# Remove all in memory
rm(list = ls())

# Load the splines package (it is included in base R)
require(splines)

# Load the data
X <- readRDS("cache-soenderborg_2day.RDS")



# ----Base spline model-----------------------------------------
# Build a model using base splines
#
# The bs() function can be directly used in the formula
fit <- lm(P ~ bs(Ta, df=3), X)
# We get a coefficient for each base spline
summary(fit)
# Plot to see the estimated function between external temperature and heat load
plot(X$Ta, X$P)
# We need to use predict to see the estimated function
xseq <- seq(min(X$Ta), max(X$Ta), len=100)
lines(xseq, predict(fit, newdata=data.frame(Ta=xseq)))



# ----Degrees of freedom (df)-----------------------------------
# Build a model using base splines
#
# What should the df be? Try increasing it and see how the function
# becomes more flexible (and eventually over-fits, bending around to
# follow individual points)
#
fit <- lm(P ~ bs(Ta, df=10), X)
# We get a coefficient for each base spline
summary(fit)
# Plot the relation between external temperature and heat load
plot(X$Ta, X$P)
# We need to use predict to see the estimated function
lines(xseq, predict(fit, newdata=data.frame(Ta=xseq)))
# Try a few different values to compare under- vs. over-fitting
for(df in 3:10){
    fit <- lm(P ~ bs(Ta, df=df), X)
    lines(xseq, predict(fit, newdata=data.frame(Ta=xseq)), col=df)
}



# ----Intercept--------------------------------------------------
# Use an intercept in lm() or in bs() gives nearly the same result
#   using same number of parameters in the model
fit <- lm(P ~ bs(Ta, df=3), X)
summary(fit)
# Plot the relation between external temperature and heat load
plot(X$Ta, X$P)
# We need to use predict to see the estimated function
lines(xseq, predict(fit, newdata=data.frame(Ta=xseq)))
# 
fit <- lm(P ~ 0 + bs(Ta, df=4, intercept=TRUE), X)
summary(fit)
# We need to use predict to see the estimated function
lines(xseq, predict(fit, newdata=data.frame(Ta=xseq)), col=2)
