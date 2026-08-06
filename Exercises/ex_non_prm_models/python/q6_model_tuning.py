# ----Initialize-------------------------------------------------
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import statsmodels.formula.api as smf
from scipy.optimize import minimize_scalar

# Interactive plotting (figures appear as you run, like in R)
plt.ion()

# Use a single plotting window: clear() empties figure 1 so each new plot
# replaces the previous one in the same window instead of opening a new one.
def clear():
    plt.figure(1)
    plt.clf()


# Load the data (run q1 first, it creates the pickle file)
X = pd.read_pickle("cache-soenderborg_2day.pkl")


# Define the triangular kernel function
def tri(x_i, x, h):
    val = 1 - np.abs((x - x_i) / h)
    val[val < 0] = 0
    return val


# Define the RMSE score function
def rmse(x):
    return np.sqrt(np.nanmean(x ** 2))


# Fix the spline boundary knots to the full range of Ta. This is needed because
# in leave-one-out CV the left-out point can be the min/max; R's bs() simply
# extrapolates, but patsy refuses unless the boundaries cover the point.
ta_lo, ta_hi = X["Ta"].min(), X["Ta"].max()


# ----Cross-validation-------------------------------------------
# What should the bandwidth h be set to?
#
# Optimize using cross-validation (leave-one-out):
#   Predict for each observation, WITHOUT using that observation when fitting

# So for observation i, drop row i from the data before fitting
i = 9
d = X.drop(index=X.index[i])
# The i'th observation will not be included in the fit
fit = smf.wls("P ~ Ta", data=d, weights=tri(X["Ta"].iloc[i], d["Ta"], h=10)).fit()
# Now predict for the i'th observation
print(fit.predict(X.iloc[[i]]))


# Put that in a loop and do it for all the points
P_hat = np.full(len(X), np.nan)
# Use bandwidth
h = 10
#
for i in range(len(X)):
    d = X.drop(index=X.index[i])
    # The i'th observation will not be included in the fit
    fit = smf.wls("P ~ Ta", data=d, weights=tri(X["Ta"].iloc[i], d["Ta"], h=h)).fit()
    # Now predict for the i'th observation
    P_hat[i] = fit.predict(X.iloc[[i]]).iloc[0]
#
clear()
plt.plot(X["Ta"], X["P"], "o")
plt.plot(X["Ta"], P_hat, "o", color="red")
plt.xlabel("Ta"); plt.ylabel("P")

# Calculate the RMSE score
print(rmse(X["P"].values - P_hat))


# ----Optimize---------------------------------------------------
# Use an optimizer to find the optimal value of the bandwidth h

# Wrap the leave-one-out in a function which returns the score
def obj(h, X):
    P_hat = np.full(len(X), np.nan)
    for i in range(len(X)):
        d = X.drop(index=X.index[i])
        # The i'th observation will not be included in the fit
        fit = smf.wls("P ~ Ta", data=d, weights=tri(X["Ta"].iloc[i], d["Ta"], h=h)).fit()
        # Now predict for the i'th observation
        P_hat[i] = fit.predict(X.iloc[[i]]).iloc[0]
    # The score value
    val = rmse(X["P"].values - P_hat)
    #
    print(f"h = {h} , val = {val}")
    #
    return val


# Try it
obj(h=1, X=X)
obj(h=10, X=X)
obj(h=100, X=X)

# The function can now be optimized automatically
result = minimize_scalar(obj, bounds=(1, 100), method="bounded", args=(X,))
print(result)


# ----The estimated function-------------------------------------
# Plot and see the function fitted with the optimal bandwidth
h = result.x

# Fit a locally weighted model for a sequence
x = np.linspace(X["Ta"].min(), X["Ta"].max(), 100)

# A vector for the predictions
P_hat = np.full(len(x), np.nan)
# Fit and predict for each point
for i in range(len(x)):
    fit = smf.wls("P ~ Ta", data=X, weights=tri(x[i], X["Ta"], h=h)).fit()
    P_hat[i] = fit.predict(pd.DataFrame({"Ta": [x[i]]})).iloc[0]
# Plot it
clear()
plt.plot(X["Ta"], X["P"], "o")
plt.plot(x, P_hat)
plt.xlabel("Ta"); plt.ylabel("P")


# ----BS cross-validation----------------------------------------
# Find the optimal df for the spline model using cross-validation
#
# Wrap it in a function for an optimizer
def obj_bs(df, X):
    P_hat = np.full(len(X), np.nan)
    for i in range(len(X)):
        d = X.drop(index=X.index[i])
        # The i'th observation will not be included in the fit
        fit = smf.ols(f"P ~ bs(Ta, df={df}, lower_bound={ta_lo}, upper_bound={ta_hi})", data=d).fit()
        # Now predict for the i'th observation
        P_hat[i] = fit.predict(X.iloc[[i]]).iloc[0]
    # The score value
    val = rmse(X["P"].values - P_hat)
    #
    print(f"df = {df} , val = {val}")
    #
    return val


for df in range(3, 11):
    obj_bs(df, X)


# ----BS selection score-----------------------------------------
# Or use AIC
for df in range(3, 11):
    # Just fit it
    fit = smf.ols(f"P ~ bs(Ta, df={df})", data=X).fit()
    # Calculate the AIC
    print(f"df = {df} , AIC = {fit.aic}")


# Or use BIC (punish larger models more than AIC)
for df in range(3, 11):
    # Just fit it
    fit = smf.ols(f"P ~ bs(Ta, df={df})", data=X).fit()
    # Calculate the BIC
    print(f"df = {df} , BIC = {fit.bic}")

plt.show(block=True)
