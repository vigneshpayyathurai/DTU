# ----------------------------------------------------------------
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

# A numeric version of the time (seconds since epoch) for the kernel
X["tnum"] = X["t"].astype("int64") / 1e9


# Define the triangular kernel function
def tri(x_i, x, h):
    val = 1 - np.abs((x - x_i) / h)
    val[val < 0] = 0
    return val


# Define the RMSE score function
def rmse(x):
    return np.sqrt(np.nanmean(x ** 2))
# ----------------------------------------------------------------


# ----------------------------------------------------------------
# The Epanechnikov kernel
def epanechnikov(x_i, x, h):
    u = np.abs(x - x_i) / h
    val = 3 / 4 * (1 - u ** 2)
    # Set values with |u|>1 to 0
    val[np.abs(u) > 1] = 0
    return val


# Wrap the leave-one-out cross-validation in a function for an optimizer.
# Note: the edges (first/last 30 points) are skipped here.
def obj(h, frml, data, kern):
    P_hat = np.full(len(data), np.nan)
    for i in range(30, len(data) - 30):
        d = data.drop(index=data.index[i])
        # The i'th observation will not be included in the fit
        w = kern(data["tnum"].iloc[i], d["tnum"], h * 24 * 3600)
        fit = smf.wls(frml, data=d, weights=w).fit()
        # Now predict for the i'th observation
        P_hat[i] = fit.predict(data.iloc[[i]]).iloc[0]
    # The score value
    val = rmse(data["P"].values - P_hat)
    # Print it
    print(f"h = c({h}), val = {val}")
    # Return the score
    return val


def fit_and_plot_coef(frml, X, kern):
    #
    result = minimize_scalar(obj, bounds=(1, 100), method="bounded", args=(frml, X, kern))
    # Use the bandwidth
    h = result.x
    # Fit the model for each time point
    coef_intercept = np.full(len(X), np.nan)
    coef_Ta = np.full(len(X), np.nan)
    #
    for i in range(len(X)):
        w = kern(X["tnum"].iloc[i], X["tnum"], h * 24 * 3600)
        fit = smf.wls(frml, data=X, weights=w).fit()
        coef_intercept[i] = fit.params["Intercept"]
        coef_Ta[i] = fit.params["Ta"]
    #
    # Plot the coefficients as a function of time (reuses the single window)
    clear()
    ax = plt.gcf().subplots(2, 1)
    ax[0].plot(X["t"], coef_intercept, "o"); ax[0].set_title(frml); ax[0].set_ylabel("Intercept")
    ax[1].plot(X["t"], coef_Ta, "o"); ax[1].set_ylabel("Ta coefficient")


# Tune the bandwidth
X["Ta2"] = X["Ta"] ** 2
X["I2"] = X["I"] ** 2
X["Ws2"] = X["Ws"] ** 2

fit_and_plot_coef("P ~ Ta", X, kern=tri)
fit_and_plot_coef("P ~ Ta + I", X, kern=tri)
fit_and_plot_coef("P ~ Ta + I + Ws", X, kern=tri)
fit_and_plot_coef("P ~ Ta + Ta2", X, kern=tri)
fit_and_plot_coef("P ~ Ta + Ta2 + I", X, kern=tri)
fit_and_plot_coef("P ~ Ta + Ta2 + I + I2", X, kern=tri)
fit_and_plot_coef("P ~ Ta + Ta2 + I + I2 + Ws", X, kern=tri)
fit_and_plot_coef("P ~ Ta + Ta2 + I + I2 + Ws + Ws2", X, kern=tri)

fit_and_plot_coef("P ~ Ta + I + Ws + Ta:Ws", X, kern=tri)

fit_and_plot_coef("P ~ Ta + Ta2 + I + I2 + Ws + Ws2 + Ta:Ws", X, kern=tri)


fit_and_plot_coef("P ~ Ta + I + Ws", X, kern=tri)

fit_and_plot_coef("P ~ Ta + I + Ws", X, kern=epanechnikov)

# NOTE: the lines below were left unfinished / broken in the original R script
# (an empty formula and a call to an undefined function). They are kept here,
# commented out, only to mirror the R file. Use fit_and_plot_coef() instead.
#
# frml =
# X["Ta2"] = X["Ta"] ** 2
# result = minimize_scalar(obj, bounds=(1, 100), method="bounded", args=(frml, X, tri))
# print(result)
# plot_coef(result, frml, X)
#
# frml = "P ~ Ta + Ta2 + I + I2"
# result = minimize_scalar(obj, bounds=(1, 100), method="bounded", args=(frml, X, tri))
# print(result)
# plot_coef(result, frml, X)

plt.show(block=True)
