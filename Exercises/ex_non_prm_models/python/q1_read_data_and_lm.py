# ----Initialize-----------------------------------------------
# Remember to set the working directory to the folder where you
# have the data and scripts
#
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import statsmodels.formula.api as smf
import statsmodels.api as sm
from statsmodels.graphics.tsaplots import plot_acf
from scipy import stats

# Turn on interactive plotting, so figures appear and update as you run the
# code line-by-line (similar to how plots work in R / RStudio). Without this,
# nothing is drawn until plt.show() is called.
plt.ion()


# Use a single plotting window: clear() empties figure 1 so each new plot
# replaces the previous one in the same window instead of opening a new one.
def clear():
    plt.figure(1)
    plt.clf()


# ----Read data------------------------------------------------
# Read the data into a DataFrame. The data consists of 2-day average values
Xorig = pd.read_csv("soenderborg_2day.csv")
# Convert the time from string to a datetime (the class in Python for representing time)
Xorig["t"] = pd.to_datetime(Xorig["t"], utc=True)

# Set which house to use (there are data from three houses in the data)
ihouse = 3
Xorig["P"] = Xorig[f"P{ihouse}"]

# Check the content
print(Xorig.info())
print(Xorig.describe())

# Save it in a binary format for later easy use
Xorig.to_pickle("cache-soenderborg_2day.pkl")

# Keep it in X
X = Xorig.copy()


# ----Only winter period----------------------------------------
# Set the summer period values to NaN

# Find the day of year for starting and ending summer
print(pd.Timestamp("2011-06-01").dayofyear)
print(pd.Timestamp("2011-10-01").dayofyear)
# Find index of summer and set measurements to NaN
doy = X["t"].dt.dayofyear
isummer = (doy > 151) & (doy <= 273)
X.loc[isummer, X.columns != "t"] = np.nan

# Plot the relation between external temperature and heat load
clear()
plt.plot(X["Ta"], X["P"], "o")
plt.xlabel("Ta"); plt.ylabel("P")

# Simplest linear model
fit_winter = smf.ols("P ~ Ta", data=X).fit()
print(fit_winter.summary())
# Add the regression line
xlim = np.array(plt.xlim())
plt.plot(xlim, fit_winter.params["Intercept"] + fit_winter.params["Ta"] * xlim)

# Model validation (check i.i.d. and distribution of residuals)
# The residuals are indexed by the rows actually used in the fit (NaN rows dropped)
res = fit_winter.resid
clear()
ax = plt.gcf().subplots(2, 2)
# Plot residuals
ax[0, 0].plot(res.values, "o"); ax[0, 0].set_title("residuals")
# Residuals vs. input Ta
ax[0, 1].plot(X.loc[res.index, "Ta"], res.values, "o"); ax[0, 1].set_xlabel("Ta")
ax[1, 0].hist(res.values)
# QQ-plot
sm.qqplot(res, line="q", ax=ax[1, 1])
plt.gcf().tight_layout()

# And of course ACF
clear()
ax = plt.gcf().subplots()
plot_acf(res.values, ax=ax)


# ----Both summer and winter-------------------------------------
# But what if we don't remove the summer period?
X = Xorig.copy()
clear()
plt.plot(X["Ta"], X["P"], "o"); plt.xlabel("Ta"); plt.ylabel("P")

# Simplest linear model
fit = smf.ols("P ~ Ta", data=X).fit()
print(fit.summary())
xlim = np.array(plt.xlim())
plt.plot(xlim, fit.params["Intercept"] + fit.params["Ta"] * xlim)

# Model validation (check i.i.d. and distribution of residuals)
res = fit.resid
clear()
ax = plt.gcf().subplots(2, 2)
# Plot residuals
ax[0, 0].plot(res.values, "o"); ax[0, 0].set_title("residuals")
# Residuals vs. input Ta: There shouldn't be any relation
ax[0, 1].plot(X.loc[res.index, "Ta"], res.values, "o"); ax[0, 1].set_xlabel("Ta")
# Check the distribution: Should not be too skewed
ax[1, 0].hist(res.values)
sm.qqplot(res, line="q", ax=ax[1, 1])
plt.gcf().tight_layout()

# And of course ACF
clear()
ax = plt.gcf().subplots()
plot_acf(res.values, ax=ax)

# Another great plot to check residuals
X["residuals"] = np.nan
X.loc[res.index, "residuals"] = res.values
# Use the time as a number for the scatter matrix
sub = pd.DataFrame({
    "residuals": X["residuals"],
    "t": X["t"].astype("int64"),
    "Ta": X["Ta"],
})
clear()
axes = plt.gcf().subplots(sub.shape[1], sub.shape[1])
pd.plotting.scatter_matrix(sub.dropna(), ax=axes, diagonal="hist")

# If you run the whole file at once (python q1_read_data_and_lm.py), this keeps
# the windows open at the end. When running line-by-line it is not needed.
plt.show(block=True)
