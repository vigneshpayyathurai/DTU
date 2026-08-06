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


# Define the triangular kernel function
def tri(x_i, x, h):
    val = 1 - np.abs((x - x_i) / h)
    val[val < 0] = 0
    return val


# The Epanechnikov kernel
def epanechnikov(x_i, x, h):
    u = np.abs(x - x_i) / h
    val = 3 / 4 * (1 - u ** 2)
    # Set values with |u|>1 to 0
    val[np.abs(u) > 1] = 0
    return val


# Define the RMSE score function
def rmse(x):
    return np.sqrt(np.nanmean(x ** 2))


# ----Second order local fit-------------------------------------
# Extend the model using a second order input (simply square the input)

# Calculate squared terms
X["Ta2"] = X["Ta"] ** 2
X["I2"] = X["I"] ** 2
X["Ws2"] = X["Ws"] ** 2


# Wrap the leave-one-out cross-validation in a function for an optimizer.
# The local weights are calculated from Ta.
def obj(h, frml, data, kern):
    P_hat = np.full(len(data), np.nan)
    for i in range(len(data)):
        d = data.drop(index=data.index[i])
        # The i'th observation will not be included in the fit
        w = kern(data["Ta"].iloc[i], d["Ta"], h)
        fit = smf.wls(frml, data=d, weights=w).fit()
        # Now predict for the i'th observation
        P_hat[i] = fit.predict(data.iloc[[i]]).iloc[0]
    # The score value
    val = rmse(data["P"].values - P_hat)
    # Print it
    print(f"h = c({h}), val = {val}")
    # Return the score
    return val


# Tune the bandwidth and keep one result per kernel, so they can be compared
frml = "P ~ Ta"
result_tri = minimize_scalar(obj, bounds=(0.9, 100), method="bounded", args=(frml, X, tri))
result_epa = minimize_scalar(obj, bounds=(0.9, 100), method="bounded", args=(frml, X, epanechnikov))

frml = "P ~ Ta + Ta2 + I + I2 + Ws + Ws2 + Ta:Ws"
result_tri = minimize_scalar(obj, bounds=(0.9, 100), method="bounded", args=(frml, X, tri))
result_epa = minimize_scalar(obj, bounds=(0.9, 100), method="bounded", args=(frml, X, epanechnikov))

# Which is the best model?
# Does it seem like one of the kernel functions is better?


# ----Ta conditional on Ws---------------------------------------
# Investigate the effect of Ta conditional on Ws
# so how does the coefficient for Ta change as a function of Ws?

# First see the estimated mean conditioned on Ta and Ws

# Find index of summer and set measurements to NaN
doy = X["t"].dt.dayofyear
isummer = (doy > 151) & (doy <= 273)
X.loc[isummer, X.columns != "t"] = np.nan

# Plot the relation between external temperature and heat load
clear()
plt.plot(X["Ta"], X["P"], "o")
plt.xlabel("Ta"); plt.ylabel("P")

# Plot the points in 3D (matplotlib replaces R's rgl package here)
clear()
ax = plt.gcf().add_subplot(projection="3d")
ax.scatter(X["Ta"], X["Ws"], X["P"], color="red", s=10)
ax.set_xlabel("Ta"); ax.set_ylabel("Ws"); ax.set_zlabel("P")


# Wrap the leave-one-out cross-validation in a function for an optimizer.
# Now the local weights are calculated from Ws.
def obj_ws(h, frml, data, kern):
    P_hat = np.full(len(data), np.nan)
    for i in range(len(data)):
        if not np.isnan(data["Ws"].iloc[i]):
            d = data.drop(index=data.index[i])
            # The i'th observation will not be included in the fit
            w = kern(data["Ws"].iloc[i], d["Ws"], h)
            fit = smf.wls(frml, data=d, weights=w).fit()
            # Now predict for the i'th observation
            P_hat[i] = fit.predict(data.iloc[[i]]).iloc[0]
    # The score value
    val = rmse(data["P"].values - P_hat)
    # Print it
    print(f"h = c({h}), val = {val}")
    # Return the score
    return val


# Fit a model with Ta as input and Ws for local weighting
frml = "P ~ Ta"
result = minimize_scalar(obj_ws, bounds=(0.9, 100), method="bounded", args=(frml, X, epanechnikov))

# Plot and see the function fitted with the optimal bandwidth
h = result.x
# Fit a locally weighted model on a grid
x = np.linspace(X["Ta"].min(), X["Ta"].max(), 10)   # Ta
y = np.linspace(X["Ws"].min(), X["Ws"].max(), 10)   # Ws
Z = np.full((len(y), len(x)), np.nan)
for iy, ws in enumerate(y):
    fit = smf.wls(frml, data=X, weights=epanechnikov(ws, X["Ws"], h=h)).fit()
    for ix, ta in enumerate(x):
        Z[iy, ix] = fit.predict(pd.DataFrame({"Ta": [ta], "Ws": [ws]})).iloc[0]
Xg, Yg = np.meshgrid(x, y)
# Make a surface with the 'jet' colors
clear()
ax = plt.gcf().add_subplot(projection="3d")
ax.plot_surface(Xg, Yg, Z, cmap="jet", edgecolor="black", linewidth=0.3)
ax.set_xlabel("Ta"); ax.set_ylabel("Ws"); ax.set_zlabel("P")

# Can you explain the estimated surface?


# ----More-------------------------------------------------------
# Investigate the effect of Ta conditional on Ws
# so how does the coefficient for Ta change as a function of Ws?

# Use a local weighted model

# Fit a model with Ta as input and Ws for local weighting
frml = "P ~ Ta + Ws + I"
result = minimize_scalar(obj_ws, bounds=(0.9, 100), method="bounded", args=(frml, X, epanechnikov))

# Plot and see the function fitted with the optimal bandwidth
h = result.x

# Fit a locally weighted model for a sequence
Ws_seq = np.linspace(X["Ws"].min(), X["Ws"].max(), 50)
#
lower, est, upper = [], [], []
for ws in Ws_seq:
    fit = smf.wls(frml, data=X, weights=epanechnikov(ws, X["Ws"], h=h)).fit()
    ci = fit.conf_int().loc["Ta"]
    lower.append(ci[0]); est.append(fit.params["Ta"]); upper.append(ci[1])

# Plot the coefficient as a function of the Ws
clear()
plt.plot(Ws_seq, est)
plt.plot(Ws_seq, lower, linestyle="--", color="grey")
plt.plot(Ws_seq, upper, linestyle="--", color="grey")
plt.xlabel("Ws"); plt.ylabel("Ta coefficient")


# ----Use base splines-------------------------------------------
# Easy!
frml = "P ~ 0 + bs(Ws, df=4, include_intercept=True) + bs(Ws, df=4, include_intercept=True):Ta + I"

# Fit the model
Ws_seq = np.linspace(X["Ws"].min(), X["Ws"].max(), 50)
#
# Drop rows with missing values first: patsy's bs() cannot build the basis when
# the spline variable (Ws) contains NaN (R's lm drops them automatically).
Xfit = X.dropna(subset=["P", "Ws", "Ta", "I"])
fit = smf.ols(frml, data=Xfit).fit()
print(fit.summary())

# Plot the coefficient (for Ta) as a function of Ws: multiply the bs basis by
# the interaction coefficients (the ones ending in ":Ta")
B = np.asarray(dmatrix("bs(Ws_seq, df=4, include_intercept=True) - 1",
                       {"Ws_seq": Ws_seq}, return_type="matrix"))
ta_coef = fit.params[[n for n in fit.params.index if n.endswith(":Ta")]].values
est = B @ ta_coef
clear()
plt.plot(Ws_seq, est)
plt.xlabel("Ws"); plt.ylabel("Ta coefficient")

plt.show(block=True)
