# ----Initialize-------------------------------------------------
import numpy as np
import matplotlib.pyplot as plt

# Interactive plotting (figures appear as you run, like in R)
plt.ion()

# Use a single plotting window: clear() empties figure 1 so each new plot
# replaces the previous one in the same window instead of opening a new one.
def clear():
    plt.figure(1)
    plt.clf()



# ----Plot a kernel-----------------------------------------------
# Make a kernel function, plot it and play a little with it
#
# Define the triangular kernel function
#   x_i: the point for which to center
#   x: the data points
#   h: the bandwidth
def tri(x_i, x, h):
    val = 1 - np.abs((x - x_i) / h)
    val[val < 0] = 0
    return val


# Make a sequence
x = np.linspace(-1, 1, 100)

# See the shape
clear()
plt.plot(x, tri(x_i=0, x=x, h=0.4), "o")
# Try to change the parameters (x_i and h) and add it to the plot
plt.plot(x, tri(x_i=0, x=x, h=0.7), "o", color="red")
# Add to the plot a kernel with some other bandwidth


# ----Play around------------------------------------------------
# Make a kernel function, plot it and play a little with it
#
# Define an Epanechnikov kernel function
def epanechnikov(x_i, x, h):
    # Epanechnikov kernel
    u = np.abs(x - x_i)
    u = u / h
    val = 3 / 4 * (1 - u ** 2)
    # Set values with |u|>1 to 0
    val[np.abs(u) > 1] = 0
    return val


# See the shape
clear()
plt.plot(x, epanechnikov(x_i=0, x=x, h=0.4), "o")
# Try to change the parameters (x_i and h) and add it to the plot
plt.plot(x, epanechnikov(x_i=0, x=x, h=0.7), "o", color="red")
# Add to the plot a kernel with some other bandwidth

plt.show(block=True)
