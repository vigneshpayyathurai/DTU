# Python port of Q2AR.R
# ----------------------------------------------------------------
# 2.1 AR(1) with lm
# ----------------------------------------------------------------
# Estimate parameters in an AR(1) model using ols. Set the working directory to
# the folder where this script is located, so functions.py is found.
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.signal import lfilter
from scipy import stats
import statsmodels.formula.api as smf
from statsmodels.graphics.tsaplots import plot_acf
from functions import lagVec

rng = np.random.default_rng()

n = 1000
# White noise
eps = rng.normal(0, 1, n)
plt.figure(); plt.hist(eps); plt.show()
# Simulate an AR(1) model: Y_t = 0.8*Y_{t-1} + eps_t
y = lfilter([1], [1, -0.8], eps)
plot_acf(y, lags=30); plt.show()
# Put y and a one-step lagged y into a DataFrame
D = pd.DataFrame({"y_l0": y, "y_l1": lagVec(y, 1)})
# Fit the AR(1) model as a linear regression model, "0 +" means no intercept
fit = smf.ols("y_l0 ~ 0 + y_l1", data=D).fit()
print(fit.summary())

# Was the true value (0.8) included in a 95% confidence band (+- 1.96*std err)?
print(fit.conf_int())

# Model validation: plot the residuals and their ACF, histogram and QQ plot
plt.figure(); plt.plot(fit.resid); plt.show()
plot_acf(fit.resid, lags=30); plt.show()
fig, axes = plt.subplots(1, 2, figsize=(10, 4))
axes[0].hist(fit.resid)
stats.probplot(fit.resid, plot=axes[1])
plt.show()


# ----------------------------------------------------------------
# 2.2 AR(2) with lm
# ----------------------------------------------------------------
# Simulate an AR(2) model: Y_t = 0.6*Y_{t-1} + 0.3*Y_{t-2} + eps_t
y = lfilter([1], [1, -0.6, -0.3], rng.normal(0, 0.3, n))
plt.figure(); plt.plot(y); plt.show()
# Make a DataFrame with lagged series
D = pd.DataFrame({"y_l0": y, "y_l1": lagVec(y, 1), "y_l2": lagVec(y, 2), "y_l3": lagVec(y, 3)})

# Use one lag in the model, AR(1)
fit = smf.ols("y_l0 ~ 0 + y_l1", data=D).fit()
# Is the parameter value estimated well? Is there correlation left in the residuals (under-fitted)?
print(fit.summary())
plt.figure(); plt.plot(fit.resid); plt.show()
plot_acf(fit.resid, lags=30); plt.show()

# Use both lags as inputs, AR(2)
fit = smf.ols("y_l0 ~ 0 + y_l1 + y_l2", data=D).fit()
# Are the true values within a 95% confidence band? prm +- 2*std err
print(fit.summary())
plt.figure(); plt.plot(fit.resid); plt.show()
plot_acf(fit.resid, lags=30); plt.show()

# Use three lags as inputs, AR(3): if the model is too complex it is over-fitted
fit = smf.ols("y_l0 ~ 0 + y_l1 + y_l2 + y_l3", data=D).fit()
# Are all estimates significantly different from 0?
print(fit.summary())
plt.figure(); plt.plot(fit.resid); plt.show()
plot_acf(fit.resid, lags=30); plt.show()
