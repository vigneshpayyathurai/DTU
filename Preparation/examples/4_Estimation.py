# Script 4: Estimation (Python port of 4_Estimation.R)
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import statsmodels.formula.api as smf
from scipy.optimize import minimize
from scipy.stats import norm

# Set the parameters for simulation
# The coefficient for the input
alpha = 2.4
# The standard deviation of the white noise (square root of the variance)
sigma = 0.5
# Number of points
N = 100
# Generate the input as a sine
x = np.sin(np.linspace(0, 4 * np.pi, N))
# Simulate the model
y = alpha * x + np.random.normal(0, sigma, N)
# Plot
fig, axes = plt.subplots(2, 1, figsize=(8, 6))
axes[0].plot(x); axes[1].plot(y)
plt.show()

# Question: Plot a scatter plot of x vs. y to see their functional relation.

# Estimate the parameters with matrix calculations
# Set up the X matrix: a single column
X = x.reshape(-1, 1)
# And the Y vector
Y = y.reshape(-1, 1)
# Calculate the parameter theta (here only alpha) by solving the normal equations
theta = np.linalg.solve(X.T @ X, X.T @ Y)
print(theta)

# Or use ols() for the same. Put the data in a DataFrame.
D = pd.DataFrame({"x": x, "y": y})
# "0 + x" means no intercept (see the formula docs)
fit = smf.ols("y ~ 0 + x", data=D).fit()
print(fit.summary())

# Investigate the uncertainty of the parameter estimates

# Estimate the variance (sigma^2) of the error noise process from the residual sum of squares
S = (Y - X @ theta).T @ (Y - X @ theta)
hatVarEps = S / (N - 1)
# Then the standard error (standard deviation of the parameter estimate theta)
print(np.sqrt(hatVarEps * np.linalg.inv(X.T @ X)))

# Or read it from the ols() result as the "std err"
fit = smf.ols("y ~ 0 + x", data=D).fit()
print(fit.bse)


np.random.seed(972)
# Not only is the value of the parameter estimated, but also its uncertainty.
# But what is the meaning of the "std err"?
# Under the assumed conditions (i.i.d. residuals) the parameter estimates are
# approximately normal distributed, which lets us construct confidence bands.

# "See" that the estimates are normal distributed by repeating the simulation and estimation.
Nrep = 500
N = 100
HatAlpha = np.zeros(Nrep)
for i in range(Nrep):
    # Simulate the model
    y = alpha * x + np.random.normal(0, sigma, N)
    # Estimate the parameter
    fit = smf.ols("y ~ 0 + x", data=pd.DataFrame({"x": x, "y": y})).fit()
    HatAlpha[i] = fit.params["x"]
# Now see the distribution of the estimates
plt.figure()
plt.hist(HatAlpha, density=True)
# Draw the estimated distribution of theta from the last fit
tmp = np.arange(2, 2.8, 0.01)
xStdError = fit.bse["x"]
plt.plot(tmp, norm.pdf(tmp, loc=fit.params["x"], scale=xStdError), color="red")
plt.show()
# A 95% confidence band is
print(fit.params["x"] + 1.97 * np.array([-xStdError, xStdError]))

# Question: Try to vary the number of generated samples (i.e. N).
# How does this affect the uncertainty of the estimates?

# Question: Is it true that the real parameter value falls inside the 95%
# confidence band on average 95% of the time? Verify by repeating the simulations.

# Question: Extend the simulation model by adding an intercept
# Y_t = mu + alpha X_t + eps_t
# and generate the data again. Now estimate the parameters either with matrix
# calculations (a column of ones must be added to the X matrix) or with ols()
# (the 0 must be changed to a 1 in the formula, or left out).

# Question: Try to investigate the impact of not using the right (suitable)
# model for estimation, are the parameter estimates un-biased?


np.random.seed(92780)
# Set the parameters for simulation
alpha = 2.4
sigma = 0.4
N = 100
x = np.sin(np.linspace(0, 4 * np.pi, N))
y = alpha * x + np.random.normal(0, sigma, N)
fig, axes = plt.subplots(2, 1, figsize=(8, 6))
axes[0].plot(x); axes[1].plot(y)
plt.show()

# Now data is available, hence the likelihood can be calculated. For this the pdf
# is needed; scipy.stats provides the pdf (and cdf, quantiles, random numbers) of
# many distributions. Here we need the normal pdf, scipy.stats.norm.pdf.

# As an example plot the pdf of the normal distribution with mean=2 and sd=3
xseq = np.arange(-15, 15, 0.1)
plt.figure(); plt.plot(xseq, norm.pdf(xseq, loc=2, scale=3)); plt.show()

# Now carry out maximum likelihood estimation of the two parameters

# Define a function which returns the negative log-likelihood. The first argument
# must be the vector of parameters.
def negloglik(theta, x, y):
    alpha = theta[0]
    sigma = theta[1]
    # Calculate the residuals
    res = y - alpha * x
    # With the normal pdf calculate the negative log-likelihood
    return -np.sum(norm.logpdf(res, scale=sigma))

# Use an optimizer to minimize the function (the analog of optim() in R)
fit = minimize(negloglik, x0=[1, 1], args=(x, y), method="Nelder-Mead")
# See what the result object holds
print(fit)
# The parameter estimates are
print(fit.x)

# When the error is white noise, the ML and the LS estimates of the parameters are
# equal, except for the estimate of the standard deviation (sigma) of the error.
fitlm = smf.ols("y ~ 0 + x", data=pd.DataFrame({"x": x, "y": y})).fit()
# The slope parameter (alpha, here named x) estimates are equal
print(fitlm.summary())
# The standard deviation is found by
print(np.std(fitlm.resid, ddof=1))
# Which is slightly different from the ML estimate, however this is a marginal
# difference and can only play a role if only few samples are available (N<30)
