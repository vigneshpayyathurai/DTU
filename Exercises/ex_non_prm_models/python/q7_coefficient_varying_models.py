# ----Initialize-------------------------------------------------
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import statsmodels.formula.api as smf
from scipy.optimize import minimize_scalar
from patsy import dmatrix

# Interactive plotting (figures appear as you run, like in R)
plt.ion()

# Use a single plotting window: clear() empties figure 1 so each new plot
# replaces the previous one in the same window instead of opening a new one.
def clear():
    plt.figure(1)
    plt.clf()


# Load the data (run q1 first, it creates the pickle file)
X = pd.read_pickle("cache-soenderborg_2day.pkl")

# A numeric version of the time (seconds since epoch), needed because the
# kernel and the bs() spline work on numbers, not on datetime objects.
X["tnum"] = X["t"].astype("int64") / 1e9


# Define the triangular kernel function
def tri(x_i, x, h):
    val = 1 - np.abs((x - x_i) / h)
    val[val < 0] = 0
    return val


# Define the RMSE score function
def rmse(x):
    return np.sqrt(np.nanmean(x ** 2))


# Fix the spline boundary knots to the full range of the time axis, so that the
# left-out point in leave-one-out CV never falls outside the knots (R's bs()
# extrapolates, but patsy refuses unless the boundaries cover the point).
t_lo, t_hi = X["tnum"].min(), X["tnum"].max()


# ----Conditional on time t--------------------------------------
# Use t to calculate the weights used in the local fit

# Wrap the leave-one-out cross-validation in a function for an optimizer
def obj(h, X):
    P_hat = np.full(len(X), np.nan)
    for i in range(len(X)):
        d = X.drop(index=X.index[i])
        # The i'th observation will not be included in the fit
        w = tri(X["tnum"].iloc[i], d["tnum"], h=h * 24 * 3600)
        fit = smf.wls("P ~ Ta", data=d, weights=w).fit()
        # Now predict for the i'th observation
        P_hat[i] = fit.predict(X.iloc[[i]]).iloc[0]
    # The score value
    val = rmse(X["P"].values - P_hat)
    # Print it
    print(f"h = c({h}), val = {val}")
    # Return the score
    return val


# Tune the bandwidth
result = minimize_scalar(obj, bounds=(1, 100), method="bounded", args=(X,))
print(result)

# Use the bandwidth
h = result.x

# Fit the model for each time point
coef_intercept = np.full(len(X), np.nan)
coef_Ta = np.full(len(X), np.nan)
#
for i in range(len(X)):
    w = tri(X["tnum"].iloc[i], X["tnum"], h=h * 24 * 3600)
    fit = smf.wls("P ~ Ta", data=X, weights=w).fit()
    coef_intercept[i] = fit.params["Intercept"]
    coef_Ta[i] = fit.params["Ta"]

# Plot the coefficients as a function of time
clear()
ax = plt.gcf().subplots(2, 1)
ax[0].plot(X["t"], coef_intercept, "o"); ax[0].set_ylabel("Intercept")
ax[1].plot(X["t"], coef_Ta, "o"); ax[1].set_ylabel("Ta coefficient")


# ----BS conditional---------------------------------------------
# Do the same with base splines

# Wrap it in a function for an optimizer
def obj_bs(df, X):
    P_hat = np.full(len(X), np.nan)
    bst = f"bs(tnum, df={df}, include_intercept=True, lower_bound={t_lo}, upper_bound={t_hi})"
    frml = f"P ~ 0 + {bst} + {bst}:Ta"
    for i in range(len(X)):
        d = X.drop(index=X.index[i])
        # The i'th observation will not be included in the fit
        fit = smf.ols(frml, data=d).fit()
        # Now predict for the i'th observation
        P_hat[i] = fit.predict(X.iloc[[i]]).iloc[0]
    # The score value
    val = rmse(X["P"].values - P_hat)
    #
    print(f"df = {df} , val = {val}")
    #
    return val


for df in range(4, 11):
    obj_bs(df, X)

# Or use AIC
for df in range(4, 11):
    frml = (f"P ~ 0 + bs(tnum, df={df}, include_intercept=True)"
            f" + bs(tnum, df={df}, include_intercept=True):Ta")
    # Just fit it
    fit = smf.ols(frml, data=X).fit()
    # Calculate the AIC
    print(f"df = {df} , AIC = {fit.aic}")

# See the estimated function of time
frml = ("P ~ 0 + bs(tnum, df=7, include_intercept=True)"
        " + bs(tnum, df=7, include_intercept=True):Ta")
fit = smf.ols(frml, data=X).fit()
print(fit.summary())

# Plot them: multiply the base splines with their coefficients to get the
# intercept-function and the Ta-coefficient-function over time
B = np.asarray(dmatrix("bs(tnum, df=7, include_intercept=True) - 1", X, return_type="matrix"))
params = fit.params.values
clear()
ax = plt.gcf().subplots(2, 1)
ax[0].plot(X["t"], B @ params[0:7], "o"); ax[0].set_xlabel("Time"); ax[0].set_ylabel("Intercept")
ax[1].plot(X["t"], B @ params[7:14], "o"); ax[1].set_xlabel("Time"); ax[1].set_ylabel("Ta coefficient")

plt.show(block=True)
