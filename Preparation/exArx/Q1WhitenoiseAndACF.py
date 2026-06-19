# Python port of Q1WhitenoiseAndACF.R
# Init: set the working directory to the folder where this script is located, so
# functions.py and databox.csv are found.
# Packages: numpy, scipy, statsmodels, matplotlib
import numpy as np
import matplotlib.pyplot as plt
from scipy.signal import lfilter
from statsmodels.graphics.tsaplots import plot_acf
from functions import lagVec

rng = np.random.default_rng()

# ----------------------------------------------------------------
# 1.1 White noise
# ----------------------------------------------------------------
# Make some white noise!
n = 1000
# Independent identically distributed (i.i.d.) normal numbers: eps ~ N(0,1)
eps = rng.normal(0, 1, n)
# eps is a (simulated) realization of the stochastic variable. Plot it
plt.figure(); plt.plot(eps, ".") ; plt.title("white noise"); plt.show()
# The mean and variance of the realization
print(eps.mean(), eps.var())
# See the distribution
plt.figure(); plt.hist(eps); plt.show()

# Scatter plot of x_t versus the one-step lagged x_{t-1}
plt.figure(); plt.plot(eps[:-1], eps[1:], "."); plt.show()
# Lagging is implemented in functions.lagVec. Correlation between x_t and x_{t-1}
print(np.corrcoef(eps[1:], lagVec(eps, 1)[1:])[0, 1])
# The auto-correlation function (ACF). Verify the bars equal the lagged correlations
plot_acf(eps, lags=30); plt.show()


# ----------------------------------------------------------------
# 1.2 ACF of an AR(1) process
# ----------------------------------------------------------------
# Simulation of an AR(1) process: Y_t = 0.8*Y_{t-1} + eps_t
y = np.zeros(n)
y[0] = eps[0]
for i in range(1, n):
    y[i] = 0.8 * y[i - 1] + eps[i]
# Or use a recursive filter: y = lfilter([1], [1, -0.8], eps)
plt.figure(); plt.plot(y); plt.show()
plot_acf(y, lags=100); plt.show()
# Play around with the filter coefficient (0.8) and see how it affects the ACF.


# ----------------------------------------------------------------
# 1.3 More ACF
# ----------------------------------------------------------------
# ACF of a sine
w = 10  # frequency
xsin = np.sin(np.arange(1, n + 1) * 2 * np.pi * (w / 1000))
plt.figure(); plt.plot(xsin); plt.show()
# The ACF is actually also a sine!
plot_acf(xsin, lags=100); plt.show()
# Verify that the bars are simply the correlation between lagged x
plt.figure(); plt.plot(xsin[1:], lagVec(xsin, 1)[1:], "."); plt.show()
print(np.corrcoef(xsin[1:], lagVec(xsin, 1)[1:])[0, 1])

# The ACF is a relative measure, i.e. you can multiply and it doesn't change
plot_acf(y * 1000, lags=100); plt.show()

# What happens to the ACF when random "spikes" or outliers are added to the series?
y2 = lfilter([1], [1, -0.8], eps)
# Put in some spikes at random positions, set the level of the spikes here
y2[rng.integers(0, n, 10)] = 10
plt.figure(); plt.plot(y2); plt.show()
plot_acf(y2, lags=100); plt.show()
plt.figure(); plt.plot(y2[1:], lagVec(y2, 1)[1:], "."); plt.show()
