# ----Initialize-----------------------------------------------
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from patsy import dmatrix

# Turn on interactive plotting, so figures appear as you run the code
# line-by-line (similar to R / RStudio).
plt.ion()

# Use a single plotting window: clear() empties figure 1 so each new plot
# replaces the previous one in the same window instead of opening a new one.
def clear():
    plt.figure(1)
    plt.clf()



# A small helper that returns the base spline basis as a numpy matrix.
# It mirrors R's splines::bs() arguments (df, knots, degree, intercept).
# (Named bs_basis, not bs, so it does not shadow patsy's built-in bs() that
#  is used inside the formula string below.)
def bs_basis(x, df=None, knots=None, degree=3, intercept=False):
    x = np.asarray(x, dtype=float)
    args = ["x", f"degree={degree}", f"include_intercept={intercept}"]
    if df is not None:
        args.append(f"df={df}")
    if knots is not None:
        args.append(f"knots={list(np.asarray(knots, dtype=float))}")
    if df is None and knots is None:
        # R's bs() defaults to no internal knots; patsy requires df or knots,
        # so pass an empty knot set to get the same plain polynomial basis.
        args.append("knots=[]")
    spec = "bs(" + ", ".join(args) + ") - 1"
    return np.asarray(dmatrix(spec, {"x": x}, return_type="matrix"))


# See what it returns for a sequence from -1 to 1
x = np.linspace(-1, 1, 1000)
x_bs = bs_basis(x, intercept=True)
print(x_bs)
print(x_bs.shape)


# Make a function for plotting
def plot_bs(x, x_bs):
    clear()
    for i in range(x_bs.shape[1]):
        plt.plot(x, x_bs[:, i], color=plt.cm.tab10(i % 10))


plot_bs(x, x_bs)


# ----From base splines to the spline function-------------------
# Make a linear combination of the base splines to get the spline function
clear()
plt.plot(x, x_bs @ np.array([1, 1, 1, 1]))
plt.ylim(0, 1)

# Change the coefficients and make it bend around
coef = np.array([1, 0.1, 0.8, 0.3])
clear()
plt.plot(x, x_bs @ coef)
plt.ylim(0, 1)


# ----Degrees of freedom-----------------------------------------
# Change degrees of freedom (of the spline function)
df = 7
# Generate the base splines
x_bs = bs_basis(x, df=df, intercept=True)
# Plot
plot_bs(x, x_bs)
# The spline (change the coefficients to see how it can be shaped)
coef = np.array([0.9, 0.4, 0.1, 0.5, -0.2, 0.5, 0.2])
plt.plot(x, x_bs @ coef, color="black", linewidth=2)


# Change degree (of the piece-wise polynomials, i.e. the polynomials between the knot points)
df = 7
degree = 1
# Generate the base splines
x_bs = bs_basis(x, df=df, degree=degree, intercept=True)
# Plot the base splines
plot_bs(x, x_bs)
plt.plot(x, x_bs @ coef, color="black", linewidth=2)


# ----Specify knot points----------------------------------------
# Or specify the knot points directly
# As the quantiles
df = 7
knots = np.quantile(x, np.linspace(0, 1, df))
print(knots)

# Generate the base splines of degree = 1 with the knots as the quantiles
#
# Note that the inner knots are given by the "knots" argument, the
#   boundary knots are min(x) and max(x)
x_bs = bs_basis(x, knots=knots[1:-1], degree=1, intercept=True)
# Plot
plot_bs(x, x_bs)
for k in knots:
    plt.axvline(k, color="grey", linewidth=0.5)

# Another degree
degree = 3
# Generate the base splines of degree with the quantile knots
x_bs = bs_basis(x, knots=knots[1:-1], degree=degree, intercept=True)
# Plot
plot_bs(x, x_bs)
for k in knots:
    plt.axvline(k, color="grey", linewidth=0.5)


# ----Non-equidistant quantiles--------------------------------
# Another sequence, where the quantiles are not equidistant
x = np.concatenate([np.linspace(-1, 0, 200), np.linspace(0, 1, 100), np.linspace(1, 2, 500)])

# Set df and degree
df = 7
degree = 1

# Generate the base splines of degree with the quantile knots
x_bs = bs_basis(x, df=df, degree=degree, intercept=True)
# Plot
plot_bs(x, x_bs)
# Add the knots
knots = np.quantile(x, np.linspace(0, 1, df))
for k in knots:
    plt.axvline(k, color="grey", linewidth=0.5)

# Keeps windows open if you run the whole file at once.
plt.show(block=True)
