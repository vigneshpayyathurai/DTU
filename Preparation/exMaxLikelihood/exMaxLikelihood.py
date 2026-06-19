# ----------------------------------------------------------------
# Maximum likelihood estimation of a simple mean model (Python version)
# ----------------------------------------------------------------
# Python port of exMaxLikelihood.R. It demonstrates the maximum likelihood (ML)
# principle on the simplest possible model: a sample from a normal distribution.
# The aim is to understand the likelihood, the negative log-likelihood, the
# optimization that finds the estimates, and the parameter uncertainty obtained
# from the curvature (Hessian / Fisher's information) of the log-likelihood. No
# data file is needed, the data is simulated.
#
# Packages used: numpy, scipy and matplotlib (all part of a standard scientific
# Python installation, e.g. "pip install numpy scipy matplotlib").

import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import minimize
from scipy.stats import norm


# ----------------------------------------------------------------
# Simulate a sample from a normal distributed population
# ----------------------------------------------------------------
# Specify the population parameters
mu = 150.0
sigma = 20.0
# Number of observations
n = 100
# Randomly sample n observations from the normal distribution
y = np.random.normal(loc=mu, scale=sigma, size=n)

# Plot the distribution of the sample
plt.figure()
plt.hist(y, density=True, bins=15, color="lightgray", edgecolor="white")
xseq = np.linspace(0, 300, 1000)
# Plot the distribution of the population
plt.plot(xseq, norm.pdf(xseq, loc=mu, scale=sigma), color="black")
plt.xlim(0, 300)
plt.xlabel("y")
plt.ylabel("Density")
plt.show()

# --------
# - Change the parameters mu and sigma, see how the values in the sample change (note the fixed xlim on the histogram)
# - Change the number of observations, when is the sample distribution closer to the population distribution?
# --------


# ----------------------------------------------------------------
# Maximum-likelihood function
# ----------------------------------------------------------------
# Calculate the likelihood your self

# The normal pdf for the first observation is the likelihood of the first observation!
# We collect the parameters in a vector theta to make it a bit more generic. The
# standard deviation is parameterized as log(sigma), so theta = (mu, log(sigma)).
# (the reason for the log is explained further down)
theta = np.array([150.0, np.log(20.0)])
# The likelihood (norm.pdf is the normal pdf, the analog of dnorm in R)
print(norm.pdf(y[0], loc=theta[0], scale=np.exp(theta[1])))

# Plot the normal pdf and the first observation and its likelihood value
xseq = np.linspace(-200, 400, 1000)
val = norm.pdf(y[0], loc=theta[0], scale=np.exp(theta[1]))
plt.figure()
plt.plot(xseq, norm.pdf(xseq, loc=theta[0], scale=np.exp(theta[1])), color="black")
plt.plot([y[0], y[0]], [-1, val], color="red")
plt.plot([-250, y[0]], [val, val], color="red")
plt.xlabel("y")
plt.ylabel("Normal pdf")
plt.text(y[0], 0, "y[0]", color="red", va="top", ha="center")
plt.text(xseq[0], val, "L(y[0]|theta)", color="red", va="bottom")
plt.ylim(bottom=0)
plt.show()

# Finally, do this for all observations and multiply: that is the likelihood of the sample given the parameter values in theta
print(np.prod(norm.pdf(y, loc=theta[0], scale=np.exp(theta[1]))))

# Take the log, the product of many small numbers underflows to zero
print(np.log(norm.pdf(y, loc=theta[0], scale=np.exp(theta[1]))))
print(np.sum(np.log(norm.pdf(y, loc=theta[0], scale=np.exp(theta[1])))))

# --------
# - Go up and change theta, what is the likelihood? Try some different values
# - What happens with the likelihood, does it always calculate nicely? Where is it highest?
# --------


# ----------------------------------------------------------------
# Negative log-likelihood is better for optimization
# ----------------------------------------------------------------

# Take the negative to pass it to a minimizer (norm.logpdf is log of the pdf)
print(-np.sum(norm.logpdf(y, loc=theta[0], scale=np.exp(theta[1]))))

# --------
# - This is the negative log-likelihood which is minimized by an optimizer
# - Its minimum is the maximum of the likelihood
# --------


# ----------------------------------------------------------------
# Maximum-likelihood estimation
# ----------------------------------------------------------------
# Run an optimization of the negative log-likelihood function

# Define the negative log-likelihood as a function of the parameters theta
def neg_loglike(theta):
    # The mean
    mu = theta[0]
    # The standard deviation as the exponential of theta[1]. We optimize over
    # log(sigma), which can take any value in (-Inf,Inf), while sigma=exp(theta[1])
    # stays positive (a standard deviation cannot be negative). This keeps the
    # optimizer from leaving the valid range and crashing.
    sigma = np.exp(theta[1])
    # Calculate the log of the pdf for each observation, sum, and negate
    nll = -np.sum(norm.logpdf(y, loc=mu, scale=sigma))
    # Another way: nll = n*np.log(sigma) + 0.5*np.sum((y - mu)**2/sigma**2)
    return nll

# Carry out the optimization (minimize is the analog of nlminb in R)
opt = minimize(neg_loglike, x0=np.array([0.0, 0.0]), method="BFGS")
print(opt)

# --------
# - Did it find estimates close to the population mu and sigma?
# - Should it have found the exact population mu and sigma!?
# - Have a look at the neg_loglike function to see how it takes the parameters in a vector
# --------


# ----------------------------------------------------------------
# Generate an animation of the optimization
# ----------------------------------------------------------------
# Re-run the optimization and record the optimizer path with a callback. Each
# entry of "trace" is the parameter vector (mu, log(sigma)) at one iteration.
trace = [np.array([0.0, 0.0])]
opt = minimize(neg_loglike, x0=trace[0], method="BFGS",
               callback=lambda xk: trace.append(np.array(xk)))
trace = np.array(trace)
trace_mu = trace[:, 0]
trace_lsd = trace[:, 1]
trace_ll = np.array([neg_loglike(th) for th in trace])

ymax = norm.pdf(trace_mu[-1], loc=trace_mu[-1], scale=np.exp(trace_lsd[-1])) * 1.2
xseq = np.linspace(-200, 400, 400)
fig, (axL, axR) = plt.subplots(1, 2, figsize=(10, 4))
for i in range(len(trace)):
    # The estimated distribution at iteration i
    axL.clear()
    axL.plot(xseq, norm.pdf(xseq, loc=trace_mu[i], scale=np.exp(trace_lsd[i])),
             color="black", label="Estimated")
    axL.plot(xseq, norm.pdf(xseq, loc=mu, scale=sigma), color="blue", label="Population")
    # The observations as a "rug" along the x-axis
    axL.plot(y, np.zeros_like(y), "|", color="red", label="Observations")
    axL.set_ylim(0, ymax)
    axL.set_xlabel("Observations")
    axL.set_ylabel("PDF")
    axL.legend(loc="upper right")
    # The negative log-likelihood per iteration
    axR.clear()
    axR.plot(np.arange(i + 1), trace_ll[:i + 1], "o", color="black")
    axR.set_xlim(0, len(trace) - 1)
    axR.set_yscale("log")
    axR.set_xlabel("Iteration")
    fig.suptitle(f"Iteration = {i},  -log(L) = {trace_ll[i]:.1f},  "
                 f"mu = {trace_mu[i]:.1f},  sigma = {np.exp(trace_lsd[i]):.1f}")
    plt.pause(0.8)
plt.show()

# --------
# - Try going all the way up and increase sigma to make the observations more spread on the axis (red ticks)
# --------


# ----------------------------------------------------------------
# Generate another animation of the optimization
# ----------------------------------------------------------------
# Contour plot of the negative log-likelihood over the parameter space, with the
# optimizer path drawn on top.
mu_seq = np.linspace(-20, 300, 100)
lsd_seq = np.linspace(0, 6, 100)
MU, LSD = np.meshgrid(mu_seq, lsd_seq)
llc = np.array([[neg_loglike([m, l]) for m in mu_seq] for l in lsd_seq])

fig, ax = plt.subplots(figsize=(6, 5))
levels = np.concatenate([np.linspace(np.log(llc.min()), 8, 20),
                         np.linspace(8, 20, 30)])
for i in range(len(trace)):
    ax.clear()
    ax.contour(MU, LSD, np.log(llc), levels=np.unique(levels))
    ax.plot(mu, np.log(sigma), "o", color="blue")  # the true parameter point
    ax.plot(trace_mu[:i + 1], trace_lsd[:i + 1], "-o", color="red", lw=2)
    ax.set_xlabel("mu")
    ax.set_ylabel("log(sigma)")
    ax.set_title(f"Iteration = {i},  -log(L) = {trace_ll[i]:.1f},  "
                 f"mu = {trace_mu[i]:.1f},  sigma = {np.exp(trace_lsd[i]):.1f}")
    plt.pause(0.4)
plt.show()

# --------
# - Dwell a bit over how the optimizer takes steps towards the minimum
# --------


# ----------------------------------------------------------------
# The Maximum Likelihood Estimates (MLE) and compare to regression
# ----------------------------------------------------------------

# The population mean
print(mu)
# The MLE mean
print(opt.x[0])

# The population standard deviation
print(sigma)
# The MLE standard deviation (remember theta[1]=log(sigma), so sigma=exp(theta[1]))
print(np.exp(opt.x[1]))

# Compare with the "linear regression" estimate of a mean-only model (lm(y ~ 1) in R):
# the intercept is just the sample mean, and its standard error is s/sqrt(n).
ybar = np.mean(y)
s = np.std(y, ddof=1)          # sample standard deviation (divides by n-1, as lm does)
se_mean = s / np.sqrt(n)       # "Std. Error" of the intercept in lm(y ~ 1)
print("intercept (mean):", ybar, " residual sd:", s, " Std. Error:", se_mean)

# --------
# - Are the estimates from the two methods exactly the same?
# - Note the exponential for the standard deviation. Because of the optimizer, the exponential was used such that the optimizer can work in the range from -Inf to Inf, while the value used for sigma stays positive (a standard deviation cannot be negative). If not, the optimizer will often crash.
# --------


# ----------------------------------------------------------------
# What about the estimated uncertainty of the parameters with MLE?
# ----------------------------------------------------------------
# I.e. the standard error ("Std. Error" in the regression summary above)

# A small central-difference Hessian (second derivatives), the analog of
# numDeriv::hessian() in R. The step is scaled with the magnitude of each
# parameter so it works both for mu (~150) and log(sigma) (~3).
def hessian(f, x, rel=1e-4):
    x = np.asarray(x, dtype=float)
    m = len(x)
    h = rel * np.maximum(np.abs(x), 1.0)
    H = np.zeros((m, m))
    for i in range(m):
        for j in range(m):
            ei = np.zeros(m); ei[i] = h[i]
            ej = np.zeros(m); ej[j] = h[j]
            H[i, j] = (f(x + ei + ej) - f(x + ei - ej)
                       - f(x - ei + ej) + f(x - ei - ej)) / (4 * h[i] * h[j])
    return H

# Approximate the Hessian of the negative log-likelihood at the optimum
H = hessian(neg_loglike, opt.x)

# Fisher's information matrix is the Hessian of the negative log-likelihood, and
# the covariance matrix of the estimates is its inverse
Imat = np.linalg.inv(H)

# Correlation matrix of the estimates (the analog of cov2cor in R)
d = np.sqrt(np.diag(Imat))
print("Correlation matrix:\n", Imat / np.outer(d, d))

# Standard errors (standard deviations of the estimates of mu and log(sigma))
print("Standard errors:", np.sqrt(np.diag(Imat)))

# --------
# - Compare the standard error of mu with the "Std. Error" of the intercept (se_mean above)
# - This is the basis for the parameter uncertainty reported for ARMAX and grey-box models
# --------
