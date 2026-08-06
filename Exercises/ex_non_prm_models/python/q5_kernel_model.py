# ----Initialize-------------------------------------------------
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import statsmodels.formula.api as smf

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


# ----Locally weighted-------------------------------------------
# Fit a locally weighted model for some point
x_i = 5

# Fit the model using the kernel as weights (hence weighted linear regression model)
fit = smf.wls("P ~ Ta", data=X, weights=tri(x_i, X["Ta"], h=10)).fit()
print(fit.predict(pd.DataFrame({"Ta": [x_i]})))


# ----Bandwidth--------------------------------------------------
# Fit a locally weighted model for a sequence
x = np.linspace(X["Ta"].min(), X["Ta"].max(), 100)

# The bandwidth
h = 10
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

# The question is now: What should the bandwidth h be?

plt.show(block=True)
