#----------------------------------------------------------------
# Init by deleting all variables and functions
rm(list=ls())
# Set the working directory
setwd(".")
#----------------------------------------------------------------


#----------------------------------------------------------------
# Exercise on RLS

# Init
rm(list = ls())
sapply(dir("functions",full.names=TRUE), source)


# A function for fitting a recursive least squares estimation
source("functions/rls.R")
rls
#----------------------------------------------------------------


#----------------------------------------------------------------
# Generate some data from a linear model
n <- 200
x <- runif(n)
beta0 <- 2
beta1 <- -3
y <- beta0 + beta1 * x + rnorm(n, sd=0.1)

# Estimate the coefficients
fit <- lm(y ~ x)
plot(x, y)
abline(fit)
fit

# Generate again with other coefficient values
x1 <- runif(n)
beta0 <- -2
beta1 <- 3
y1 <- beta0 + beta1 * x1 + rnorm(n, sd=0.1)

# Estimate again
fit1 <- lm(y1 ~ x1)
plot(x1, y1)
abline(fit1)
fit

# Combine them as two "periods",
# such that at the start of the the second part, at i=201, the 
# coefficients change and have different values
X <- data.frame(y=c(y,y1), x=c(x,x1))

# See clearly there is two "regimes"
plot(X$x, X$y)

# As a time series you only see the change in mean
plot(X$y)

# Fit a linear regression on the combined data
lm(y ~ x, X)
#----------------------------------------------------------------


#----------------------------------------------------------------
# Fit a recursive least squares (linear regression) on the combined data
val <- rls(y ~ x, lambda = 0.97, data = X, k = 1)

# Plot the tracked coefficients
colnames(val$Theta) <- c("beta0","beta1")
plot.ts(val$Theta)
#----------------------------------------------------------------
