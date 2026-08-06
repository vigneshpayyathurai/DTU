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


# ----Base spline model-----------------------------------------
# Build a model using base splines
#
# The bs() function (from patsy) can be used directly in the formula
fit = smf.ols("P ~ bs(Ta, df=3)", data=X).fit()
# We get a coefficient for each base spline
print(fit.summary())
# Plot to see the estimated function between external temperature and heat load
clear()
plt.plot(X["Ta"], X["P"], "o")
plt.xlabel("Ta"); plt.ylabel("P")
# We need to use predict to see the estimated function
xseq = np.linspace(X["Ta"].min(), X["Ta"].max(), 100)
plt.plot(xseq, fit.predict(pd.DataFrame({"Ta": xseq})))


# ----Degrees of freedom (df)-----------------------------------
# Build a model using base splines
#
# What should the df be? Try increasing it and see how the function
# becomes more flexible (and eventually over-fits, bending around to
# follow individual points)
#
fit = smf.ols("P ~ bs(Ta, df=10)", data=X).fit()
# We get a coefficient for each base spline
print(fit.summary())
# Plot the relation between external temperature and heat load
clear()
plt.plot(X["Ta"], X["P"], "o")
plt.xlabel("Ta"); plt.ylabel("P")
# We need to use predict to see the estimated function
plt.plot(xseq, fit.predict(pd.DataFrame({"Ta": xseq})))
# Try a few different values to compare under- vs. over-fitting
for df in range(3, 11):
    fit = smf.ols(f"P ~ bs(Ta, df={df})", data=X).fit()
    plt.plot(xseq, fit.predict(pd.DataFrame({"Ta": xseq})), color=plt.cm.viridis(df / 10))


# ----Intercept--------------------------------------------------
# Use an intercept in ols() or in bs() gives nearly the same result
#   using same number of parameters in the model
fit = smf.ols("P ~ bs(Ta, df=3)", data=X).fit()
print(fit.summary())
# Plot the relation between external temperature and heat load
clear()
plt.plot(X["Ta"], X["P"], "o")
plt.xlabel("Ta"); plt.ylabel("P")
# We need to use predict to see the estimated function
plt.plot(xseq, fit.predict(pd.DataFrame({"Ta": xseq})))
#
fit = smf.ols("P ~ 0 + bs(Ta, df=4, include_intercept=True)", data=X).fit()
print(fit.summary())
# We need to use predict to see the estimated function
plt.plot(xseq, fit.predict(pd.DataFrame({"Ta": xseq})), color="red")

plt.show(block=True)
