# ----------------------------------------------------------------
# Initialize
# ----------------------------------------------------------------
# Python port of exLinearRegression.R. Run the working directory in the folder
# where this script is located (so the data file and functions.py are found).
# Packages used: numpy, pandas, statsmodels and matplotlib
#   pip install numpy pandas statsmodels matplotlib
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import statsmodels.formula.api as smf
from statsmodels.graphics.tsaplots import plot_acf
from scipy import stats
# Import the helping functions (the analog of source("sourceFunctions.R"))
from functions import resampleDF, asP, lagVec, setpar


# ----------------------------------------------------------------
# Start the modeling
# ----------------------------------------------------------------
# Read the data into a DataFrame. This is hourly average values.
X1 = pd.read_csv("soenderborg1hour.csv")
# Convert the time from string to a datetime, the class for representing time
X1["t"] = pd.to_datetime(X1["t"])

# Set which house to use
ihouse = 1
X1["P"] = X1[f"P{ihouse}"]

# Resample to 2-days values with the helping function, see functions.py
X = resampleDF(X1, 48 * 3600, asP("2009-12-01"))


# ----------------------------------------------------------------
# Exploratory analysis
# ----------------------------------------------------------------
# Summary of the data
print(X[["P", "Te", "G", "Ws"]].describe())

# Time-series plot, here using the helping function setpar
fig, axes = setpar(4)
for ax, nm in zip(axes, ["P", "Te", "G", "Ws"]):
    ax.plot(X["t"], X[nm])
    ax.set_ylabel(nm)
plt.show()

# Scatter plots of the data
pd.plotting.scatter_matrix(X[["P", "Te", "G", "Ws"]])
plt.show()

# Note the non-linear part of the function between P and Te, remove the summer period
# First make a True/False statement
isummer = (X["t"] > asP("2010-04-01")) & (X["t"] < asP("2010-10-15"))
print(isummer)
# One could also remove all data where the ambient temperature is above e.g. 10 degrees by "isummer = X['Te'] > 10"
# Set all the values, except the time (first column), to NaN
X.loc[isummer, X.columns != "t"] = np.nan
# Try to do the time series and scatter plots above again


# ----------------------------------------------------------------
# Question 1: First steps in modelling the heat load
# ----------------------------------------------------------------
# Fit the most simple model by estimating the parameters with linear regression ols()
# The model is specified as a formula (R style), which per default has an intercept (put "-1" for no intercept)
# P is the output and Te is the input.
fit = smf.ols("P ~ Te", data=X).fit()
# See help(smf.ols), the result "fit" holds the estimates, residuals, etc.
# Use summary() to see a summary of the result
print(fit.summary())
# The "coef" is the estimated value and "std err" is the standard deviation of the parameter estimates, Equation (3.25) in the TS book.
# The "P>|t|" is the p-value for the parameter estimates, which indicates if they are significantly different from zero.

# The heat loss coefficient value in (W/K) is now the coefficient of Te
print(-fit.params["Te"])

# Calculate an estimate of the indoor temperature (the intercept is fit.params["Intercept"])
print(-fit.params["Intercept"] / fit.params["Te"])

# Plot of the estimated linear function between P and Te
plt.figure()
plt.plot(X["Te"], X["P"], "o")
plt.xlim(-10, 25)
plt.ylim(0, 10000)
plt.title(f"House{ihouse}")
plt.xlabel("Ambient temperature (C)")
plt.ylabel("Heat load (W)")
plt.axhline(0, color="grey")                       # Grey horizontal line
xs = np.array([-10, 25])
plt.plot(xs, fit.params["Intercept"] + fit.params["Te"] * xs, color="red")  # the fitted line
plt.show()

# For exporting the plot to a file use e.g. plt.savefig("filepath.pdf")


# ----------------------------------------------------------------
# Question 2: Model selection
# ----------------------------------------------------------------
# Add more inputs to the model, one by one to see how it improves the model fit
print(smf.ols("P ~ Te", data=X).fit().summary())
# One important point is how to add the wind speed with the "interaction term"
# When this is added the Ws coefficient becomes a function of Te
# This is done by adding "Ws*Te" to the formula
# This is the same as adding both Ws and the multiplied input Ws*Te

# Add more inputs and find the most suitable model, watch if the inputs are significant (i.e. P>|t| is below 0.05)
# Watch if the "Adj. R-squared" value increases (fit.rsquared_adj).
...


# Keep your final model fit for model validation (Keep it in "fitFinal", which is used in the model validation below)
fitFinal = smf.ols("P ~ <REPLACE with your selected model>", data=X).fit()
# Discuss the findings. For example simply by comparing the scatter plots and the found significance of the inputs
# e.g. is it possible to see which inputs are most significant?
# and can correlation between the inputs cause problems for the estimation?
pd.plotting.scatter_matrix(X[["P", "Te", "G", "Ws"]])
plt.show()


# ----------------------------------------------------------------
# Question 3: Model validation
# ----------------------------------------------------------------
# statsmodels drops rows with NaN, and aligns the residuals to the rows used, so
# assigning them back to X puts NaN in the dropped (e.g. summer) rows.
X["residuals"] = fitFinal.resid

# Analyze the assumptions of i.i.d. normal distributed residuals, 2 by 3 plots
fig, axes = plt.subplots(2, 3, figsize=(11, 6))
# Error vs. input here Te
axes[0, 0].plot(X["Te"], X["residuals"], "o"); axes[0, 0].set_xlabel("Te"); axes[0, 0].set_ylabel("residuals")
# Time series plot of the residuals
axes[0, 1].plot(X["t"], X["residuals"], "o"); axes[0, 1].set_xlabel("t")
# Auto-correlation
plot_acf(fitFinal.resid, ax=axes[0, 2], title="ACF")
# Histogram of the residuals
axes[1, 0].hist(fitFinal.resid); axes[1, 0].set_title(f"House{ihouse}")
# QQ plot (probplot draws the points and the reference line)
stats.probplot(fitFinal.resid, plot=axes[1, 1])
axes[1, 2].axis("off")
plt.tight_layout()
plt.show()

# Plot a scatter plot with the residuals vs. the k-lagged residuals
# to illustrate how the auto-correlation is calculated.
k = 1
res = X["residuals"].to_numpy()
xt = res[:len(res) - k]    # without the k last elements
xtk = res[k:]              # without the k first elements
plt.figure()
plt.plot(xt, xtk, "o")
plt.xlabel(r"$\epsilon_{t-k}$"); plt.ylabel(r"$\epsilon_t$")
plt.show()
# The correlation between x_{t-k} and x_t (NaNs are ignored)
# Try it for different lags k and compare with the ACF calculated above.
print(pd.Series(xt).corr(pd.Series(xtk)))


# ----------------------------------------------------------------
# Question 4
# ----------------------------------------------------------------
# Now try to see what happens when a linear regression model, which does not include the dynamics, is used for hourly data
Xhour = X1.copy()
# Remove the summer period
isummer_h = (Xhour["t"] > asP("2010-03-15")) & (Xhour["t"] < asP("2010-12-15"))
Xhour.loc[isummer_h, Xhour.columns != "t"] = np.nan

# Scatter plots
pd.plotting.scatter_matrix(Xhour[["P", "Te", "G", "Ws"]])
plt.show()

# Time-series plot for a given period
x = Xhour[(Xhour["t"] > asP("2010-02-01")) & (Xhour["t"] < asP("2010-03-01"))]
fig, axes = setpar(4)
axes[0].plot(x["t"], x["P"]); axes[0].set_ylabel("P")
axes[0].set_title(f"House {ihouse}")
axes[1].plot(x["t"], x["Te"]); axes[1].set_ylabel("Te")
axes[2].plot(x["t"], x["G"]); axes[2].set_ylabel("G")
axes[3].plot(x["t"], x["Ws"]); axes[3].set_ylabel("Ws")
plt.show()

# Fit the model, remember to only include all significant parameters here
# (use the same model form you selected for the 2-days values above)
fitFinal = smf.ols("P ~ Te + G + Ws*Te", data=Xhour).fit()
print(fitFinal.summary())

# Validate the model: can we trust the parameter estimates? Analyze the residuals.
Xhour["residuals"] = fitFinal.resid
Xhour["Phat"] = fitFinal.fittedvalues

# See the lagged scatter plot
k = 1
res = Xhour["residuals"].to_numpy()
fig, axes = plt.subplots(1, 2, figsize=(10, 4))
axes[0].plot(res[:len(res) - k], res[k:], "o")
axes[0].set_xlabel(r"$\epsilon_{t-k}$"); axes[0].set_ylabel(r"$\epsilon_t$"); axes[0].set_title(f"k= {k}")
# The auto-correlation (ignore the NaNs)
plot_acf(Xhour["residuals"].dropna(), ax=axes[1], title="ACF")
plt.show()

# Time-series plot for a given period
x = Xhour[(Xhour["t"] > asP("2010-02-01")) & (Xhour["t"] < asP("2010-03-01"))]
fig, axes = setpar(5)
# The measured heat load and the predicted heat load
axes[0].plot(x["t"], x["P"], label="P")
axes[0].plot(x["t"], x["Phat"], color="red", label="Phat")
axes[0].legend(loc="upper right")
axes[0].set_title(f"House {ihouse}")
axes[1].plot(x["t"], x["Te"]); axes[1].set_ylabel("Te")
axes[2].plot(x["t"], x["G"]); axes[2].set_ylabel("G")
axes[3].plot(x["t"], x["Ws"]); axes[3].set_ylabel("Ws")
axes[4].plot(x["t"], x["Ws"] * x["Te"]); axes[4].set_ylabel("Ws*Te")
plt.show()
