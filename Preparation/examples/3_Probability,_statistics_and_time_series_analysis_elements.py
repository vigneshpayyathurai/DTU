# Script 3: Probability, statistics and time series analysis elements
# (Python port of 3_Probability,_statistics_and_time_series_analysis_elements.R)
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import statsmodels.formula.api as smf
from statsmodels.graphics.tsaplots import plot_acf

# Generate N values from a normal distribution with mean and sd (standard deviation)
N = 100
y = np.random.normal(loc=2, scale=2, size=N)
# The average (or sample mean)
print(np.mean(y))
# The sample variance (ddof=1 divides by N-1, like R's var)
print(np.var(y, ddof=1))
# The sample standard deviation
print(np.std(y, ddof=1))
print(np.sqrt(np.var(y, ddof=1)))
# The Beta distribution (a=alpha, b=beta)
x = np.random.beta(a=2, b=3, size=N)
print(np.mean(x))
print(np.var(x, ddof=1))
print(np.std(x, ddof=1))


# Example: Backshift operator and ACF

# Make a series of N values
N = 8
# Set x to the values 1,2,...,N
x = np.arange(1, N + 1)
# Lag (back-shift) x one step
print(np.concatenate([[np.nan], x[:N - 1]]))


# Define a helping function for lagging (shift x k steps to the right, pad with NaN)
def lagVec(x, k):
    x = np.asarray(x, dtype=float)
    return np.concatenate([np.full(k, np.nan), x[:len(x) - k]])


# Print to see x versus x lagged k steps
k = 2
print(pd.DataFrame({"x": x, "x.l2": lagVec(x, k)}))
# Test the function
print(lagVec(x, k=1))

np.random.seed(7987)
# Investigate the ACF.
# A vector of length N
N = 100
x = np.zeros(N)
# For each time point (here i) take 0.8 of the previous value and add a random number
x[0] = np.random.normal()
for i in range(1, N):
    x[i] = 0.8 * x[i - 1] + np.random.normal()
# Plot it
plt.figure(); plt.plot(x); plt.xlabel("t"); plt.show()
# Then plot it versus lagged versions to see how the spread increases with the lag
fig, axes = plt.subplots(1, 3, figsize=(11, 4))
axes[0].plot(x, x, "."); axes[1].plot(x, lagVec(x, 1), "."); axes[2].plot(x, lagVec(x, 2), ".")
plt.show()
# Now the ACF can be calculated by correlating x with its lagged versions (NaNs ignored)
print(pd.Series(x).corr(pd.Series(lagVec(x, 0))))
print(pd.Series(x).corr(pd.Series(lagVec(x, 1))))
print(pd.Series(x).corr(pd.Series(lagVec(x, 2))))
# go on, or simply call the ACF plot. The shaded band is a 95% confidence band.
plot_acf(x); plt.show()

np.random.seed(738)
# First a white noise time series is generated
N = 200
x = np.random.normal(size=N)
plt.figure(); plt.plot(x); plt.show()
# Then plot the sequence versus the sequence lagged: zero, one and two steps
fig, axes = plt.subplots(1, 3, figsize=(11, 4))
axes[0].plot(x, x, ".")
axes[1].plot(x, lagVec(x, 1), ".")
axes[2].plot(x, lagVec(x, 2), ".")
plt.show()
# Calculate the ACF for the generated white noise
plot_acf(x); plt.show()

# Set a vector of time
time = np.linspace(0, 4 * np.pi, 200)
# Make a sine
x = np.sin(time)
plt.figure(); plt.plot(x); plt.show()
# The ACF of a sine is a sine
plot_acf(x, lags=40); plt.show()
# Add two outliers
x[9] = 20
x[49] = -20
plt.figure(); plt.plot(x); plt.show()
# The ACF: it looks non-significant as for white noise, however the series is
# certainly not white noise
plot_acf(x); plt.show()


np.random.seed(749)
# Number of samples
N = 100
# A little function for simulation of an AR(1) process
def simAR1(phi1, N, Nburnin=30):
    Nsim = N + Nburnin
    # White noise
    x = np.random.normal(size=Nsim)
    # Output vector
    y = np.zeros(Nsim)
    for i in range(1, Nsim):
        y[i] = phi1 * y[i - 1] + x[i]
    # Remove the burn-in period
    return y[Nburnin:]


# Simulate the process, when it is stationary
y = simAR1(phi1=0.95, N=100)
# An exponentially decaying ACF indicates an AR process
fig, axes = plt.subplots(2, 1, figsize=(8, 6))
axes[0].plot(y); axes[0].set_xlabel("t")
plot_acf(y, lags=99, ax=axes[1])
plt.show()

# Question: Try changing the phi1 coefficient. How does this change the ACF?

# Now repeat the simulations multiple times to see the distribution of the process
Nrep = 200
N = 100
# Keep in a matrix (N rows = time, Nrep columns = repetitions)
yMat = np.full((N, Nrep), np.nan)
for i in range(Nrep):
    yMat[:, i] = simAR1(phi1=0.9, N=100)
# Make a plot of all the simulations and a boxplot per time point
fig, axes = plt.subplots(2, 1, figsize=(8, 6))
axes[0].plot(yMat, color="black", lw=0.5); axes[0].set_xlabel("t"); axes[0].set_ylabel("y")
axes[1].boxplot(yMat.T)  # one box per time point
plt.show()

# Question: Repeat simulations with a non-stationary AR process (phi1 >= 1)
# Does this change the distribution depending on the time? How?


np.random.seed(89734)
# Generate data from a very simple process
N = 10
x = np.arange(1, N + 1)
y = x + np.random.normal(loc=2, scale=1, size=N)
D = pd.DataFrame({"x": x, "y": y})
# An under-fitted model would be a constant, fit with LS (described later in text)
underfitted = smf.ols("y ~ 1", data=D).fit()
# An over-fitted model could be the one that simply looks up the data we have
def overfitted(xnew, x, y):
    # Find the y value closest to the data in x
    return y[np.argmin(np.abs(xnew - x))]
# The suitable model is not difficult to find here since we know the process
suitable = smf.ols("y ~ x", data=D).fit()

# Plot the three models
xseq = np.linspace(x.min(), x.max(), N * 10)
plt.figure()
plt.plot(x, y, "o", color="black", label="Observed output")
plt.plot(xseq, [overfitted(xn, x, y) for xn in xseq], color="red", label="over-fitted model")
plt.plot(xseq, underfitted.predict(pd.DataFrame({"x": xseq})), color="blue", label="under-fitted model")
plt.plot(xseq, suitable.predict(pd.DataFrame({"x": xseq})), color="green", label="suitable model")
plt.legend(loc="lower right")
plt.show()

np.random.seed(297)
# If we measure how well they fit the data, for example with the R^2
# (between zero, a model as poor as the constant model, and one, a perfect model)
def rSquared(ypred, x, y):
    return 1 - np.sum((y - ypred) ** 2) / np.sum((y - np.mean(y)) ** 2)

# The under-fitted model
print(rSquared(underfitted.predict(D), x, y))
# The over-fitted has a perfect prediction of the data
print(rSquared(np.array([overfitted(xn, x, y) for xn in x]), x, y))

# Hence if we just looked at this we would conclude the over-fitted model was very good!
# However when we try to predict new data from the same process
ynew = x + np.random.normal(loc=2, scale=1, size=N)
# Then neither the under-fitted nor the over-fitted are the best
print(rSquared(underfitted.predict(D), x, y))
print(rSquared(np.array([overfitted(xn, x, ynew) for xn in x]), x, y))
# Then the suitable model is the best to predict the new data
print(rSquared(suitable.predict(D), x, y))
